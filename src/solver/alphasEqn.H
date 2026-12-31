// Advect elemental volume fractions with the metal flux. The sink is a
// density-scaled evaporation flux times interface area per cell volume.
scalar alpha_min = compositionAlphaMin;

volScalarField sumAlpha
(
    IOobject
    (
        "sumAlpha",
        mesh.time().timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar(dimless, 0.0)
);
for (int i = 0; i < n_comp; i++)
{
    volScalarField& alpha = alphas[i];
    // The volume integral of the exact discrete divergence gives signed
    // net export, including the cancellation of internal processor faces.
    const tmp<volScalarField> adv = fvc::div(alphaPhi1, Cs[i]);
    budgets[i].out = rho_list[i]*runTime.deltaTValue()*mtcfd::integral(mesh,adv());
    fvScalarMatrix alphasEqn
    (
        fvm::ddt(alpha)
        + adv()
        == - massfluxs[i] * mag(gradAlpha) * damper
    );

    alphasEqn.solve();
    budgets[i].raw = rho_list[i]*mtcfd::integral(mesh,alpha);
}

// Correct the sum to the transported VOF, then reconstruct C, X and W.
sumAlpha *= 0.0;
for (int i = 0; i < n_comp; i++)
{
    sumAlpha += alphas[i];
}

for (int i = 0; i < n_comp; i++)
{
    volScalarField& alpha = alphas[i];

    forAll(alpha, celli)
    {
        if (alpha1[celli] > alpha_min)
        {
            scalar sA = sumAlpha[celli];
            if (sA > alpha_min)
            {
                scalar correctionFactor = alpha1[celli] / sA;
                alpha[celli] *= correctionFactor;
            }
            alpha[celli] = max(min(alpha[celli], alpha1[celli]), 0.0);
        }
        else
        {
            alpha[celli] = 0.0;
        }
    }

    alpha.correctBoundaryConditions();
}
sumAlpha *= 0.0;
for (int i = 0; i < n_comp; i++)
{
    sumAlpha += alphas[i];
}

// Recover volume fractions within the metal phase.
for (int i = 0; i < n_comp; i++)
{
    forAll(Cs[i], celli)
    {
        if (sumAlpha[celli] > alpha_min)
        {
            Cs[i][celli] = alphas[i][celli] / sumAlpha[celli];
        }
    }
    Cs[i].correctBoundaryConditions();
    Cs[i] = min(max(Cs[i], 0.0), 1.0);
}

// Convert volume fractions to mole fractions.
total_mol_vol *= 0.0;

for (int i = 0; i < n_comp; i++)
{
    total_mol_vol += Cs[i] * rho_list[i] / molarmass_list[i];
}

for (int i = 0; i < n_comp; i++)
{
    scalar rho1 = rho_list[i];
    scalar molarmass1 = molarmass_list[i];

    forAll(mesh.C(), celli)
    {
        if (alpha1[celli] > alpha_min && total_mol_vol[celli] > SMALL)
        {
            Xs[i][celli] = Cs[i][celli] * rho1 / molarmass1 / total_mol_vol[celli];
        }
        else
        {
            Xs[i][celli] = xf_list[i];
        }
    }

    Xs[i].correctBoundaryConditions();
}

// Convert volume fractions to mass percentages.
total_weight *= 0.0;

for (int i = 0; i < n_comp; i++)
{
    total_weight += Cs[i] * rho_list[i];
}

for (int i = 0; i < n_comp; i++)
{
    scalar rho1 = rho_list[i];

    forAll(mesh.C(), celli)
    {
        if (alpha1[celli] > alpha_min && total_weight[celli] > SMALL)
        {
            Ws[i][celli] = Cs[i][celli] * rho1 / total_weight[celli] * 100;
        }
        else
        {
            Ws[i][celli] = wf_list[i] * 100;
        }
    }
}
// --- Liquid composition and melt history

// Keep the liquid and history masks used by the powder model.
forAll(mesh.C(), celli)
{
    if ((melted[celli] < epsilon1[celli]) && (T[celli] > Tsolidus1.value()))
    {
        melted[celli] = epsilon1[celli];
    }
}

volScalarField liquid_vol_fraction
(
    IOobject
    (
        "liquid_vol_fraction",
        mesh.time().timeName(),
        mesh
    ),
    melted
);

volScalarField melted_vol_fraction
(
    IOobject
    (
        "melted_vol_fraction",
        mesh.time().timeName(),
        mesh
    ),
    melted
);

liquid_vol_fraction = 0.0;
melted_vol_fraction = 0.0;

forAll(mesh.C(), celli)
{
    if ((alpha_min < alpha1[celli]) && (alpha_min < epsilon1[celli]) && (T[celli] > Tsolidus1.value()))
    {
        liquid_vol_fraction[celli] = epsilon1[celli] * alpha1[celli];
    }

    if (alpha_min < alpha1[celli] && alpha_min < melted[celli])
    {
        melted_vol_fraction[celli] = melted[celli] * alpha1[celli];
    }
}

liquid = liquid_vol_fraction;
melted_metal = melted_vol_fraction;
