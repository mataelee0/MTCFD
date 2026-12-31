// VOF uses the selected phase-change source. Species sinks are separate.
tmp<volScalarField::Internal> Sp
(
    volScalarField::Internal::New
    (
        "Sp",
        mesh,
        dimensionedScalar(dimless/dimTime, 0)
    )
);

tmp<volScalarField::Internal> Su
(
    volScalarField::Internal::New
    (
        "Su",
        mesh,
        dimensionedScalar(dimless/dimTime, 0)
    )
);

// Phase change alpha1 source
Pair<tmp<volScalarField::Internal>> phaseChangeS
(
    phaseChange.Salpha(alpha1)
);

if (phaseChangeS[0].valid())
{
    Su = phaseChangeS[0];
    Sp = phaseChangeS[1];
}

tmp<volScalarField> divU;

if (Sp.valid())
{
    divU =
        (
            mesh.moving()
            ? fvc::div(phiCN() + mesh.phi())
            : fvc::div(phiCN())
        );
}
