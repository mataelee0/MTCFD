// Solid and gas damping, thermocapillarity and pressure prediction.
MRF.correctBoundaryVelocity(U);

// Powder simulations use the smoothed liquid mask in the Darcy resistance.
const volScalarField& fraction = laser.powderSim() ? epsilon1mask : epsilon1;
DC = DarcyConstantlarge*Foam::pow(1.0 - fraction, 2)
    /(Foam::pow(fraction, 3) + DarcyConstantsmall);

// Interpolate gas damping across the interface.
gasMask =
    scalar(1)
  - min
    (
        max
        (
            (alpha1 - alphaGasLow)
           /(alphaGasHigh - alphaGasLow),
            scalar(0)
        ),
        scalar(1)
    );

gasMask.correctBoundaryConditions();

// Add gas damping to the solid resistance.
DC += DarcyConstantGas*gasMask;

gradAlpha = fvc::grad(alpha1);

nHatM = gradAlpha/(mag(gradAlpha) + deltaN);

Marangoni =
    epsilon1*Marangoni_Constant*(gradT - nHatM*(nHatM & gradT))*mag(gradAlpha);

const scalar Tliquidus1Value = Tliquidus1.value();
const scalarField& TI = T;
vectorField& MarangoniI = Marangoni;
forAll(MarangoniI, celli)
{
    if(TI[celli] < Tliquidus1Value)
    {
        MarangoniI[celli] = vector::zero;
    }
}

Marangoni.correctBoundaryConditions();

if (damperSwitch)
{
    // To account for high density difference
    damper = 2.0*rho/(rho1 + rho2);
}

fvVectorMatrix UEqn
(
    fvm::ddt(rho, U)
  + fvm::div(rhoPhi, U)
  + MRF.DDt(rho, U)
  + turbulence.divDevTau(rho, U)
  + fvm::Sp(DC, U)
  - Marangoni*damper
 ==
    phaseChange.SU(rho, rhoPhi, U)
  + fvModels.source(rho, U)
);

UEqn.relax();

fvConstraints.constrain(UEqn);

if (pimple.momentumPredictor())
{
    solve
    (
        UEqn
     ==
        fvc::reconstruct
        (
            (
                mixture.surfaceTensionForce()*fvc::interpolate(damper)
              + fvc::interpolate(pVap)
               *fvc::snGrad(alpha1)
               *fvc::interpolate(damper)
              - ghf*fvc::snGrad(rho*rhok)
              - fvc::snGrad(p_rgh)
            )*mesh.magSf()
        )
    );

    fvConstraints.constrain(U);
}
