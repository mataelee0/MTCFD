// Refresh gravity and face fluxes when the mesh changes.
if (pimple.firstPimpleIter() || moveMeshOuterCorrectors)
{
    if
    (
        correctPhi
     && !isType<twoPhaseChangeModels::noPhaseChange>(phaseChange)
     && !divU.valid()
    )
    {
        // Construct and register divU for correctPhi
        divU = new volScalarField
        (
            "divU0",
            fvc::div(fvc::absolute(phi, U))
        );
    }

    // Move the mesh
    mesh.move();

    if (mesh.changing())
    {
        gh = (g & mesh.C()) - ghRef;
        ghf = (g & mesh.Cf()) - ghRef;

        MRF.update();

        if (correctPhi)
        {
            #include "correctPhi.H"

            // Update rhoPhi
            rhoPhi = fvc::interpolate(rho)*phi;
        }

        mixture.correct();

        if (checkMeshCourantNo)
        {
            #include "meshCourantNo.H"
        }
    }

    divU.clear();
}
