// Sample the final state once. All MPI reductions precede master-only I/O.
{
    const scalar dt = runTime.deltaTValue();
    mtcfd::SpeciesBudget total;
    scalar liquidVolume=0, meltedVolume=0, cooling=0, latent=0;
    scalar metalV=0, metalT=0, liquidT=0;
    for (auto& b : budgets)
    {
        b.liquid = b.melted = b.solidified = 0;
    }

    // Sample the new liquid fraction without changing the transport masks.
    forAll(T,c)
    {
        const scalar v = mesh.V()[c];
        const scalar metal = alpha1[c] > compositionAlphaMin ? alpha1[c] : 0;
        const scalar fl = T[c]>Tsolidus1.value() && epsilon1[c]>compositionAlphaMin
            ? epsilon1[c] : 0;
        const scalar peak = max(fl, melted[c]>compositionAlphaMin ? melted[c] : scalar(0));
        metalV += metal*v;
        metalT += metal*v*T[c];
        liquidVolume += metal*v*fl;
        liquidT += metal*v*fl*T[c];
        meltedVolume += metal*v*peak;
        cooling += Qv[c]*mag(gradAlpha[c])*thermalDamper[c]*v;
        latent += rho[c]*LatentHeat[c]*epsilon1[c]*v;
        for (int i=0; i<n_comp; ++i)
        {
            const scalar m = alphas[i][c]*rho_list[i]*v;
            budgets[i].liquid += m*fl;
            budgets[i].melted += m*peak;
            budgets[i].solidified += m*(peak-fl);
        }
    }
    for (scalar* x : {&liquidVolume,&meltedVolume,&cooling,&latent,&metalV,&metalT,&liquidT})
        reduce(*x,sumOp<scalar>());

    for (int i=0; i<n_comp; ++i)
    {
        auto& b = budgets[i];
        b.mass = rho_list[i]*mtcfd::integral(mesh,alphas[i]);
        b.sumOut += b.out;
        b.sumPredicted += b.predicted;
        reduce(b.liquid,sumOp<scalar>());
        reduce(b.melted,sumOp<scalar>());
        reduce(b.solidified,sumOp<scalar>());
        total.mass += b.mass;
        total.previous += b.previous;
        total.initial += b.initial;
        total.raw += b.raw;
        total.out += b.out;
        total.sumOut += b.sumOut;
        total.predicted += b.predicted;
        total.sumPredicted += b.sumPredicted;
        total.liquid += b.liquid;
        total.melted += b.melted;
        total.solidified += b.solidified;
    }
    const scalar absorbed = fvc::domainIntegrate(laser.deposition()).value();
    absorbedEnergy += absorbed*dt;
    evaporativeEnergy += cooling*dt;
    const scalar maxT = gMax(T.primitiveField());
    const scalar avgT = T.weightedAverage(mesh.Vsc()).value();
    const scalar maxU = gMax(magU.primitiveField());
    const scalar avgU = magU.weightedAverage(mesh.Vsc()).value();
    const scalar maxP = gMax(pVap.primitiveField());
    const scalar avgP = pVap.weightedAverage(mesh.Vsc()).value();
    const scalar avgK = kappa.weightedAverage(mesh.Vsc()).value();
    const scalar avgCp = cp.weightedAverage(mesh.Vsc()).value();
    const scalar avgRes = electrical_resistivity.weightedAverage(mesh.Vsc()).value();

    if (Pstream::master())
    {
        csv.begin(runTime);
        total.write(csv,"total_",dt);
        for (int i=0; i<n_comp; ++i)
        {
            auto& b = budgets[i];
            const std::string prefix = std::string(element_name[i])+"_";
            b.write(csv,prefix,dt);
            csv.ratio(prefix+"metal_wt_pct",100*b.mass,total.mass);
            csv.ratio(prefix+"liquid_wt_pct",100*b.liquid,total.liquid);
            csv.ratio(prefix+"melted_wt_pct",100*b.melted,total.melted);
            csv.ratio(prefix+"resolidified_wt_pct",100*b.solidified,total.solidified);
        }
        csv.add("Tmax_K",maxT);
        csv.add("Tavg_K",avgT);
        csv.ratio("Tmetal_K",metalT,metalV);
        csv.ratio("Tliquid_K",liquidT,liquidVolume);
        csv.add("Umax_m_s",maxU);
        csv.add("Uavg_m_s",avgU);
        csv.add("pVapMax_Pa",maxP);
        csv.add("pVapAvg_Pa",avgP);
        csv.add("kappaAvg_W_m_K",avgK);
        csv.add("cpAvg_J_kg_K",avgCp);
        csv.add("resistivityAvg_ohm_m",avgRes);
        csv.add("laserPower_W",laser.inputPower());
        csv.add("laser0_x_m",laser.firstPosition().x());
        csv.add("laser0_y_m",laser.firstPosition().y());
        csv.add("laser0_z_m",laser.firstPosition().z());
        csv.add("absorbedPower_W",absorbed);
        csv.ratio("absorptivity_pct",100*absorbed,laser.inputPower());
        csv.add("absorbedEnergy_J",absorbedEnergy);
        csv.add("evapCooling_W",cooling);
        csv.add("evapCoolingCum_J",evaporativeEnergy);
        csv.add("latentEnergy_J",latent);
        csv.add("liquidVolume_m3",liquidVolume);
        csv.add("meltedVolume_m3",meltedVolume);

        // Geometry retains the pre-energy sampling point in meltPool.H.
        const auto& g = geometry;
        const bool both = g.pool && g.keyhole;
        csv.add("poolDetected",g.pool);
        csv.add("keyholeInterfaceDetected",g.keyhole);
        csv.add("meltWidth_m",g.width,g.pool);
        csv.add("meltLength_m",g.length,g.pool);
        csv.add("meltDepth_m",g.meltDepth,g.depth);
        csv.add("keyholeDepth_m",g.keyDepth,g.keyhole);
        csv.add("keyholeZ_m",g.keyZ,g.keyhole);
        csv.add("headLength_m",g.head,both);
        csv.add("tailLength_m",g.tail,both);
        csv.add("tailHeadRatio",g.ratio,both && g.head>SMALL);
        csv.add("keyholeRelativePosition",g.relative,both && g.length>SMALL);
        csv.add("leftX_m",g.minX,g.pool);
        csv.add("leftY_m",g.leftY,g.pool);
        csv.add("rightX_m",g.maxX,g.pool);
        csv.add("rightY_m",g.rightY,g.pool);
        csv.add("tailX_m",g.tailX,g.pool);
        csv.add("tailY_m",g.tailY,g.pool);
        csv.add("tailZ_m",g.minZ,g.pool);
        csv.add("headX_m",g.headX,g.pool);
        csv.add("headY_m",g.headY,g.pool);
        csv.add("headZ_m",g.maxZ,g.pool);
        csv.finish();
    }
    for (auto& b : budgets) b.previous = b.mass;
}
