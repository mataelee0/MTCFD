// --- Element fields in alloyProperties order

PtrList<volScalarField> Xs(metal_comp_num);

for (int i = 0; i < metal_comp_num; i++)
{
    Xs.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "X."+element_name[i],
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
                mesh,
                dimensionedScalar("X", dimensionSet(0, 0, 0, 0, 0), 0.0)
        )
    );

}


PtrList<volScalarField> Ws(metal_comp_num);

for (int i = 0; i < metal_comp_num; i++)
{
    Ws.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "W."+element_name[i],
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
                mesh,
                dimensionedScalar("W", dimensionSet(0, 0, 0, 0, 0), 0.0)
        )
    );

}



// Activity coefficients

PtrList<volScalarField> gammas(metal_comp_num);

for (int i = 0; i < metal_comp_num; i++)
{
    gammas.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "gamma."+element_name[i],
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("gamma", dimensionSet(0, 0, 0, 0, 0), 1.00)
        )
    );
}


// Vapor pressures and evaporation fields

volScalarField molarmass_total
(
    IOobject
    (
        "molarmass_total",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("molarmass_total", dimensionSet(1, 0, 0, 0, -1), 0.0)
);

volScalarField Ps_total
(
    IOobject
    (
        "Ps.total",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Ps.total", dimensionSet(1, -1, -2, 0, 0), 0.0)
);

PtrList<volScalarField> Pss(metal_comp_num);

for (int i = 0; i < metal_comp_num; i++)
{
    Pss.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "Ps."+element_name[i],
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("Ps", dimensionSet(1, -1, -2, 0, 0), 0.0)
        )
    );
}


volScalarField M3_total
(
    IOobject
    (
        "M3.total",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("M3.total", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

volScalarField Phi
(
    IOobject
    (
        "Phi",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Phi", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

volScalarField Alpha
(
    IOobject
    (
        "Alpha",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Alpha", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

// Elemental volume fractions in each cell and within the metal phase.
PtrList<volScalarField> alphas(metal_comp_num);

for (int i = 0; i < metal_comp_num; i++)
{
    alphas.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "alphas."+element_name[i],
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("alpha", dimensionSet(0, 0, 0, 0, 0), 0.0)
        )
    );
}

for (int i = 0; i < metal_comp_num; i++)
{
    forAll(alphas[i].boundaryField(), patchi)
    {
        alphas[i].boundaryFieldRef().set
        (
            patchi,
            fvPatchField<scalar>::New
            (
                "zeroGradient",
                mesh.boundary()[patchi],
                alphas[i]
            )
        );
    }
}


PtrList<volScalarField> Cs(metal_comp_num);

for (int i = 0; i < metal_comp_num; i++)
{
    Cs.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "C."+element_name[i],
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("C", dimensionSet(0, 0, 0, 0, 0), 0.0)
        )
    );
}

for (int i = 0; i < metal_comp_num; i++)
{
    forAll(Cs[i].boundaryField(), patchi)
    {
        Cs[i].boundaryFieldRef().set
        (
            patchi,
            fvPatchField<scalar>::New
            (
                "zeroGradient",
                mesh.boundary()[patchi],
                Cs[i]
            )
        );
    }
}


volScalarField total_mol_vol
(
    IOobject
    (
        "total_mol_vol",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("total_mol_vol", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

volScalarField total_weight
(
    IOobject
    (
        "total_weight",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("total_weight", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

int n_comp = metal_comp_num;

volScalarField zero_vol
(
    IOobject
    (
        "zero_vol",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero_vol", dimensionSet(0, 0, -1, 0, 0), 0.0)
);

volScalarField temp_vol
(
    IOobject
    (
        "temp_vol",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("temp_vol", dimensionSet(0, 0, -1, 0, 0), -1e-5)
);

PtrList<volScalarField> massfluxs(metal_comp_num);

for (int i = 0; i < metal_comp_num; i++)
{
    massfluxs.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "massflux."+element_name[i],
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("massfluxC", dimensionSet(0, 1, -1, 0, 0), 0.0)
        )
    );
}


volScalarField total_massflux
(
    IOobject
    (
        "total_massflux",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("massfluxC", dimensionSet(0, 1, -1, 0, 0), 0.0)
);

volScalarField melted
(
    IOobject
    (
        "melted",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("melted", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

volScalarField melted_metal
(
    IOobject
    (
        "melted_metal",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("melted_metal", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

// --- Initial composition and restart reconstruction

// Convert mass fractions to volume and mole fractions, or restore the saved state.

// Reference mole fraction and volume fraction
scalarList xf_list(metal_comp_num, 0.0);
scalarList vf_list(metal_comp_num, 0.0);

// Powder mole fraction and volume fraction
scalarList xf_powder_list(metal_comp_num, 0.0);
scalarList vf_powder_list(metal_comp_num, 0.0);

// Convert substrate mass fractions to mole and volume fractions.

scalar total_mole = 0.0;
scalar total_vol = 0.0;

for (int i = 0; i < metal_comp_num; i++)
{
    total_mole += wf_list[i] / molarmass_list[i];
    total_vol  += wf_list[i] / rho_list[i];
}

for (int i = 0; i < metal_comp_num; i++)
{
    xf_list[i] = (wf_list[i] / molarmass_list[i]) / total_mole;
    vf_list[i] = (wf_list[i] / rho_list[i]) / total_vol;
}

// Powder composition
scalar total_mole_powder = 0.0;
scalar total_vol_powder = 0.0;

for (int i = 0; i < metal_comp_num; i++)
{
    total_mole_powder += wf_powder_list[i] / molarmass_list[i];
    total_vol_powder  += wf_powder_list[i] / rho_list[i];
}

for (int i = 0; i < metal_comp_num; i++)
{
    xf_powder_list[i]
        = (wf_powder_list[i] / molarmass_list[i]) / total_mole_powder;

    vf_powder_list[i]
        = (wf_powder_list[i] / rho_list[i]) / total_vol_powder;
}

// Initialize fresh fields or reconstruct them from the saved state.
if (runTime.timeName() == "0")
{
    Info << "Initializing substrate and powder composition fields at time 0" << endl;

    forAll(alpha1, celli)
    {
        scalar y = mesh.C()[celli].y();

        bool isPowder =
        (
            y >= powderYmin
         && y <  powderYmax
        );

        for (int i = 0; i < metal_comp_num; i++)
        {
            if (isPowder)
            {
                // Powder composition
                Xs[i][celli] = xf_powder_list[i];
                Cs[i][celli] = vf_powder_list[i];
                Ws[i][celli] = wf_powder_list[i] * 100.0;

                // Actual volume fraction of each element
                alphas[i][celli]
                    = alpha1[celli] * vf_powder_list[i];
            }
            else
            {
                // Substrate/reference composition
                Xs[i][celli] = xf_list[i];
                Cs[i][celli] = vf_list[i];
                Ws[i][celli] = wf_list[i] * 100.0;

                // Actual volume fraction of each element
                alphas[i][celli]
                    = alpha1[celli] * vf_list[i];
            }
        }
    }

    for (int i = 0; i < metal_comp_num; i++)
    {
        Xs[i].correctBoundaryConditions();
        Cs[i].correctBoundaryConditions();
        Ws[i].correctBoundaryConditions();
        alphas[i].correctBoundaryConditions();
    }

    Info << "Finished initializing substrate and powder compositions" << endl;
}

else
{
    Info << "Restart case: reconstructing Xs and Ws from alphas/Cs" << endl;

    scalar alpha_min_init = compositionAlphaMin;

    // Sum the saved elemental volume fractions.
    volScalarField sumAlpha_init
    (
        IOobject
        (
            "sumAlpha_init",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("sumAlpha_init", dimless, 0.0)
    );

    sumAlpha_init *= 0.0;

    for (int i = 0; i < metal_comp_num; i++)
    {
        sumAlpha_init += alphas[i];
    }

    // Recover the relative volume fractions in the metal.
    for (int i = 0; i < metal_comp_num; i++)
    {
        forAll(Cs[i], celli)
        {
            if (alpha1[celli] > alpha_min_init && sumAlpha_init[celli] > alpha_min_init)
            {
                Cs[i][celli] = alphas[i][celli]/sumAlpha_init[celli];
            }
            else
            {
                Cs[i][celli] = vf_list[i];
            }
        }

        Cs[i].correctBoundaryConditions();
        Cs[i] = min(max(Cs[i], 0.0), 1.0);
    }

    // Reconstruct mole fractions.
    volScalarField total_mol_vol_init
    (
        IOobject
        (
            "total_mol_vol_init",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("total_mol_vol_init", dimless, 0.0)
    );

    total_mol_vol_init *= 0.0;

    for (int i = 0; i < metal_comp_num; i++)
    {
        total_mol_vol_init += Cs[i]*rho_list[i]/molarmass_list[i];
    }

    for (int i = 0; i < metal_comp_num; i++)
    {
        scalar rhoI = rho_list[i];
        scalar molarMassI = molarmass_list[i];

        forAll(Xs[i], celli)
        {
            if (alpha1[celli] > alpha_min_init && total_mol_vol_init[celli] > SMALL)
            {
                Xs[i][celli] =
                    Cs[i][celli]*rhoI/molarMassI/total_mol_vol_init[celli];
            }
            else
            {
                Xs[i][celli] = xf_list[i];
            }
        }

        Xs[i].correctBoundaryConditions();
        Xs[i] = min(max(Xs[i], 0.0), 1.0);
    }

    // Reconstruct mass percentages.
    volScalarField total_weight_init
    (
        IOobject
        (
            "total_weight_init",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("total_weight_init", dimless, 0.0)
    );

    total_weight_init *= 0.0;

    for (int i = 0; i < metal_comp_num; i++)
    {
        total_weight_init += Cs[i]*rho_list[i];
    }

    for (int i = 0; i < metal_comp_num; i++)
    {
        scalar rhoI = rho_list[i];

        forAll(Ws[i], celli)
        {
            if (alpha1[celli] > alpha_min_init && total_weight_init[celli] > SMALL)
            {
                Ws[i][celli] =
                    Cs[i][celli]*rhoI/total_weight_init[celli]*100.0;
            }
            else
            {
                Ws[i][celli] = wf_list[i]*100.0;
            }
        }

        Ws[i].correctBoundaryConditions();
        Ws[i] = min(max(Ws[i], 0.0), 100.0);
    }

    Info << "Finished reconstructing Xs and Ws from alphas/Cs" << endl;
}
