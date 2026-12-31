// Species loss, recoil and latent heat share the same pre-transport state.
{
    #include "activity.H"

    // --- Vapor pressure and interfacial Mach number

    // Compute partial pressures and solve for the interfacial Mach number.
    Ps_total *= 0.0;
    Alpha *= 0.0;
    Phi *= 0.0;

    for (int i = 0; i < n_comp; i++)
    {
        Pss[i] *= 0.0;
    }

    volScalarField MPs_temp
    (
        IOobject("MPs_temp", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE), mesh, dimensionedScalar("MPs_temp", dimensionSet(2, -1, -2, 0, -1), 0.0)
    );

    // Compute species partial pressures and the vapor mixture molar mass.
    for (int i = 0; i < n_comp; i++)
    {
        scalar Latentheatgas1 = Latentheatgas_list[i];
        scalar Tvap1 = Tvap_list[i];
        scalar molarmass1 = molarmass_list[i];
        scalar R = constant::physicoChemical::R.value();

        forAll(mesh.C(), celli)
        {
            if (T[celli] >= Tvaps && alpha1[celli] >= evaporationAlphaMin)
            {
                Pss[i][celli] = p0.value() * Foam::exp(Latentheatgas1 * molarmass1 * ((T[celli] - Tvap1) / (R * T[celli] * Tvap1)));
                scalar Psi = Xs[i][celli] * gammas[i][celli] * Pss[i][celli];
                Ps_total[celli] += Psi;
                MPs_temp[celli] += Psi * molarmass1;
            }
        }
    }

    forAll(mesh.C(), celli)
    {
        if (Ps_total[celli] == 0.0)
            continue;
        molarmass_total[celli] = MPs_temp[celli] / Ps_total[celli];
    }

    // Solve for the Mach number in evaporating cells.
    forAll(mesh.C(), celli)
    {
        if (T[celli] >= Tvaps && alpha1[celli] >= evaporationAlphaMin)
        {
            // Use a central difference for the Newton derivative.
            scalar Pi = constant::mathematical::pi;
            auto get_m = [&](scalar M3) {
                return Foam::pow(5.0 / 3.0 / 2.0, 0.5) * M3;
                };

            auto T3_Ts = [&](scalar m) {
                scalar term = (5.0 / 3.0 - 1.0) / (5.0 / 3.0 + 1.0) * m / 2.0;
                scalar part1 = Foam::pow(1 + Pi * Foam::pow(term, 2.0), 0.5);
                scalar part2 = -Foam::pow(Pi, 0.5) * term;
                return Foam::pow(part1 + part2, 2.0);
                };

            auto rho3_rhos = [&](scalar m) {
                scalar erfc_m = Foam::erfc(m);
                scalar exp_m2 = Foam::exp(m * m);

                scalar part1 = 1.0 / 2.0 * (2.0 * m * m + 1.0) * exp_m2 * erfc_m - m / Foam::pow(Pi, 0.5);
                scalar part2 = 1.0 - Foam::pow(Pi, 0.5) * m * exp_m2 * erfc_m;
                return Foam::pow(1.0 / T3_Ts(m), 0.5) * part1 + 1.0 / 2.0 / T3_Ts(m) * part2;
                };

            auto a3_a1 = [&](scalar m) {
                return Foam::pow(air_molarmass * T3_Ts(m) * T[celli] / molarmass_total[celli] / 300.0, 0.5);
                };

            auto f = [&](scalar M3) {
                scalar m = get_m(M3);
                scalar a31 = a3_a1(m);
                scalar term1 = (5.0 / 3.0 + 1.0) / 4.0 * M3 * a31;
                scalar part1 = 1.0 + 5.0 / 3.0 * M3 * a31 * (term1 + Foam::pow(1.0 + term1 * term1, 0.5));
                scalar part2 = 1.0 / rho3_rhos(m) / T3_Ts(m);
                scalar part3 = -Ps_total[celli] / p0.value();
                return part1 * part2 + part3;
                };

            auto f_prime = [&](scalar M3) {
                const scalar h = 1.0e-6;
                return (f(M3 + h) - f(M3 - h)) / (2.0 * h);
                };

            auto newton_raphson = [&](scalar initial_guess) {
                scalar M3 = initial_guess;
                const scalar tol = 1.0e-6;
                const int max_iter = 100;
                for (int i = 0; i < max_iter; ++i) {
                    scalar fv = f(M3);
                    scalar fp = f_prime(M3);
                    if (Foam::mag(fp) < 1e-12) {
                        throw std::runtime_error("Derivative too small");
                    }
                    scalar M3_new = M3 - fv / fp;
                    if (Foam::mag(M3_new - M3) < tol)
                        return M3_new;
                    M3 = M3_new;
                }
                Info << "Did not converge" << endl;
                return 0.0;
                };

            scalar M3_value = newton_raphson(1.0);
            if (M3_value < 0.0)
                M3_total[celli] = 0.0;
            else if (M3_value > 1.0)
                M3_total[celli] = 1.0;
            else
                M3_total[celli] = M3_value;

            // Evaluate the evaporation coefficient and recoil pressure ratio.
            Phi[celli] = Foam::pow(2.0 * Pi * 5.0 / 3.0, 0.5) * M3_total[celli] * rho3_rhos(get_m(M3_total[celli])) * Foam::pow(T3_Ts(get_m(M3_total[celli])), 0.5);
            Alpha[celli] = 1.0 / 2.0 * (1.0 + 1.0 / 2.0 * (1.0 - Phi[celli]) * (1.0 + rho3_rhos(get_m(M3_total[celli])) * T3_Ts(get_m(M3_total[celli]))));

        }
    }


    // --- Evaporation flux, recoil pressure and cooling

    // The source terms use the same pre-transport composition and temperature.
    // Retain the original product order for the exponential and kinetic flux.
    pVap *= 0.0;
    Qv *= 0.0;
    total_massflux *= 0.0;
    const scalar piValue = constant::mathematical::pi;
    for (int i = 0; i < n_comp; ++i)
    {
        const scalar L = Latentheatgas_list[i];
        const scalar Tb = Tvap_list[i];
        const scalar M = molarmass_list[i];
        volScalarField& flux = massfluxs[i];
        flux *= 0.0;
        forAll(T, celli)
        {
            const scalar t = T[celli];
            if (t < Tvaps || alpha1[celli] < evaporationAlphaMin) continue;
            const scalar x = Xs[i][celli];
            const scalar gamma = gammas[i][celli];
            const scalar phiEvap = Phi[celli];
            const scalar factor = Foam::exp(L*M*((t - Tb)/(R*t*Tb)));
            const scalar denom = Foam::pow(2*piValue*M*R*t, 0.5);
            pVap[celli] += x*gamma*p0.value()*factor;
            Qv[celli] += x*gamma*phiEvap*L*M*p0.value()*factor/denom;
            flux[celli] = phiEvap*x*gamma*M*p0.value()*factor/denom/rho_list[i];
            total_massflux[celli] += flux[celli];
        }
        // Use the same pre-VOF gradient and damping as the species sink.
        long double source = 0;
        forAll(flux, c)
            source += flux[c]*mag(gradAlpha[c])*damper[c]*mesh.V()[c];
        budgets[i].predicted = rho_list[i]*runTime.deltaTValue()
            *returnReduce(scalar(source),sumOp<scalar>());
    }

    // Subtract ambient pressure once, after summing the species contributions.
    forAll(T, celli)
    {
        if (T[celli] >= Tvaps && alpha1[celli] >= evaporationAlphaMin)
        {
            pVap[celli] = max(Alpha[celli]*pVap[celli] - p0.value(), scalar(0));
        }
    }

}
