// --- Alloy data and interaction parameters

// Read once, before field allocation. All temperatures are numerical kelvins.
const IOdictionary alloy
(
    IOobject("alloyProperties", runTime.constant(), mesh,
             IOobject::MUST_READ, IOobject::NO_WRITE)
);

auto property = [&](const word& key, bool positive = true)
{
    const scalar v = alloy.lookup<scalar>(key);
    if (!std::isfinite(v) || (positive && v <= 0))
    {
        FatalIOErrorInFunction(alloy) << "Invalid " << key << ": " << v
            << exit(FatalIOError);
    }
    return v;
};
const wordList element_name(alloy.lookup("elements"));
const int metal_comp_num = element_name.size();
if (!metal_comp_num)
{
    FatalIOErrorInFunction(alloy) << "Empty elements list" << exit(FatalIOError);
}
forAll(element_name, i)
{
    const word& symbol = element_name[i];
    if (symbol.empty() || symbol.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz") != std::string::npos)
    {
        FatalIOErrorInFunction(alloy) << "Invalid element symbol " << symbol << exit(FatalIOError);
    }
    for (label j=0; j<i; ++j)
    {
        if (strcasecmp(symbol.c_str(), element_name[j].c_str()) == 0)
        {
            FatalIOErrorInFunction(alloy) << "Duplicate element " << symbol << exit(FatalIOError);
        }
    }
}
Info << "Alloy elements " << element_name << endl;
auto elementValues = [&](const word& key, bool weights = false)
{
    const scalarList values(alloy.lookup(key));
    if (values.size() != metal_comp_num)
    {
        FatalIOErrorInFunction(alloy) << key << " requires one value per element in " << element_name
            << exit(FatalIOError);
    }
    scalar total = 0;
    for (const scalar v : values)
    {
        if (!std::isfinite(v) || (weights ? v < 0 : v <= 0))
        {
            FatalIOErrorInFunction(alloy) << "Invalid " << key << ": " << v
                << exit(FatalIOError);
        }
        total += v;
    }
    if (weights && mag(total-1) > 1e-8)
    {
        FatalIOErrorInFunction(alloy) << key << " must sum to 1, got " << total
            << exit(FatalIOError);
    }
    return values;
};

const scalarList Latentheatgas_list = elementValues("latentHeatGas");
const scalarList Tvap_list = elementValues("vaporTemperature");
const scalarList molarmass_list = elementValues("molarMass");
const scalarList rho_list = elementValues("density");
const scalarList wf_list = elementValues("substrateWeights", true);
const scalarList wf_powder_list = elementValues("powderWeights", true);
const scalar air_molarmass = property("gasMolarMass");
const scalar powderYmin = property("powderYmin", false);
const scalar powderYmax = property("powderYmax", false);
const scalar surfaceY = property("surfaceY", false);
const scalar evaporationAlphaMin = property("evaporationAlphaMin");
const scalar compositionAlphaMin = property("compositionAlphaMin");
const scalar gasLow = property("alphaGasLow", false);
const scalar gasHigh = property("alphaGasHigh");
if (powderYmin >= powderYmax || gasLow < 0 || gasLow >= gasHigh
 || gasHigh > 1 || evaporationAlphaMin > 1 || compositionAlphaMin >= 1)
{
    FatalIOErrorInFunction(alloy) << "Check powder bounds, gas and alpha thresholds"
        << exit(FatalIOError);
}

mtcfd::Database interactions
(
    std::vector<std::string>(element_name.begin(), element_name.end())
);
if (metal_comp_num == 1)
{
    Info << "Single element: no interaction terms" << endl;
}
else if (alloy.found("thermodynamics"))
{
    const dictionary& thermo = alloy.subDict("thermodynamics");
    if (thermo.lookup<word>("type") != "TDB" || alloy.found("binary") || alloy.found("ternary"))
    {
        FatalIOErrorInFunction(alloy) << "Specify TDB alone or legacy binary/ternary"
            << exit(FatalIOError);
    }
    const fileName path = runTime.globalPath()/runTime.constant()/thermo.lookup<fileName>("database");
    const word phase = thermo.lookup<word>("phase");
    Info << "Reading TDB " << path << " phase " << phase << endl;
    try
    {
        interactions.load(path, phase);
    }
    catch (const std::exception& err)
    {
        FatalIOErrorInFunction(alloy) << err.what() << exit(FatalIOError);
    }
}
else
{
    // Existing cases with explicit (c p q) terms keep their original meaning.
    auto readInteraction = [](const dictionary& dict, const wordList& keys, mtcfd::Function* functions)
    {
        for (const word& key : dict.toc())
        {
            const label index = findIndex(keys, key);
            if (index < 0)
            {
                FatalIOErrorInFunction(dict) << "Unknown interaction key " << key
                    << ", expected " << keys << exit(FatalIOError);
            }
            const List<vector> terms(dict.lookup(key));
            mtcfd::Interval interval{0, HUGE_VAL, {}};
            for (const vector& term : terms)
            {
                if (!std::isfinite(term.x()) || !std::isfinite(term.y())
                 || !std::isfinite(term.z()) || term.z() < 0 || term.z() != std::floor(term.z()))
                {
                    FatalIOErrorInFunction(dict) << "Invalid (c p q) in " << key
                        << ". q must be a non-negative integer" << exit(FatalIOError);
                }
                interval.terms.push_back({term.x(), term.y(), term.z()});
            }
            functions[index].ranges.push_back(interval);
        }
    };
    const dictionary& pairs = alloy.subDict("binary");
    const dictionary& triples = alloy.subDict("ternary");
    const label pairCount = metal_comp_num*(metal_comp_num-1)/2;
    const label tripleCount = pairCount*(metal_comp_num-2)/3;
    if (pairs.size() != pairCount || triples.size() != tripleCount)
    {
        FatalIOErrorInFunction(alloy) << "Expected " << pairCount << " pairs and " << tripleCount << " triples. Use {} for zero."
            << exit(FatalIOError);
    }
    for (int i=0; i<metal_comp_num; ++i)
        for (int j=i+1; j<metal_comp_num; ++j)
        {
            const word pairName = element_name[i] + element_name[j];
            readInteraction(pairs.subDict(pairName), {"L0","L1","L2","L3"}, interactions.binary[i][j].data());
            for (int k=j+1; k<metal_comp_num; ++k)
            {
                readInteraction(triples.subDict(pairName + element_name[k]),
                    {"base", element_name[i], element_name[j], element_name[k]}, interactions.ternary[i][j][k].data());
            }
        }
}

auto evaluateL = [](const mtcfd::Function& f, scalar t, scalar logT)
{
    const scalar value = f.value(t, logT);
    if (!std::isfinite(value))
    {
        FatalErrorInFunction << "T outside interval or non-finite L at T=" << t
            << " K for " << f.name.c_str() << exit(FatalError);
    }
    return value;
};

// --- Mesh and flow fields

#include "createRDeltaT.H"

const dimensionedScalar deltaN = property("normalStabilizer")/pow(average(mesh.V()), 1.0/3.0);

Info<< "Reading field p_rgh\n" << endl;
volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field Temperature\n" << endl;
volScalarField T
(
    IOobject
    (
        "T",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"

Info<< "Reading metal and gas properties\n" << endl;
immiscibleIncompressibleTwoPhaseMixture mixture(U, phi);

autoPtr<twoPhaseChangeModel> phaseChangePtr
(
    twoPhaseChangeModel::New(mixture)
);

// Need to store rho for ddt(rho, U)
volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT
    ),
    mixture.rho()
);

rho.oldTime();

#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"

volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p_rgh + rho*gh
);

pressureReference pressureReference(p, p_rgh, pimple.dict());

if (p_rgh.needReference())
{
    p +=
        dimensionedScalar
        (
            "p",
            p.dimensions(),
            pressureReference.refValue()
          - getRefCellValue(p, pressureReference.refCell())
        );

    p_rgh = p - rho*gh;
}

mesh.schemes().setFluxRequired(p_rgh.name());

volScalarField& alpha1(mixture.alpha1());

mesh.schemes().setFluxRequired(alpha1.name());

// --- Phase properties and temperature functions

// Read phase constants and temperature functions before constructing the fields.
IOdictionary transportProperties_metal
(
    IOobject
    (
        "physicalProperties.metal",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

IOdictionary transportProperties_gas
(
    IOobject
    (
        "physicalProperties.gas",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

const dimensionedScalar Tsolidus1
(
    "Tsolidus1",
    dimensionSet(0, 0, 0, 1, 0),
    transportProperties_metal.lookup("Tsolidus")
);

const dimensionedScalar Tsolidus2
(
    "Tsolidus2",
    dimensionSet(0, 0, 0, 1, 0),
    transportProperties_gas.lookup("Tsolidus")
);

const dimensionedScalar Tliquidus1
(
    "Tliquidus1",
    dimensionSet(0, 0, 0, 1, 0),
    transportProperties_metal.lookup("Tliquidus")
);

const dimensionedScalar Tliquidus2
(
    "Tliquidus2",
    dimensionSet(0, 0, 0, 1, 0),
    transportProperties_gas.lookup("Tliquidus")
);

const dimensionedScalar LatentHeat1
(
    "LatentHeat1",
    dimensionSet(0, 2, -2, 0, 0),
    transportProperties_metal.lookup("LatentHeat")
);

const dimensionedScalar LatentHeat2
(
    "LatentHeat2",
    dimensionSet(0, 2, -2, 0, 0),
    transportProperties_gas.lookup("LatentHeat")
);

const dimensionedScalar beta1
(
    "beta1",
    dimensionSet(0, 0, 0, -1, 0),
    transportProperties_metal.lookup("beta")
);

const dimensionedScalar beta2
(
    "beta2",
    dimensionSet(0, 0, 0, -1, 0),
    transportProperties_gas.lookup("beta")
);

const dimensionedScalar Marangoni_Constant
(
    "Marangoni_Constant",
    dimensionSet(1, 0, -2, -1, 0),
    transportProperties_metal.lookup("dsigmadT")
);

const dimensionedScalar p0
(
    "p0",
    dimensionSet(1, -1, -2, 0, 0, 0, 0),
    transportProperties_gas.lookup("p0")
); // atmospheric pressure

const dimensionedScalar R
(
    "R",
    dimensionSet(1, 2, -2, -1, -1, 0, 0),
        8.314
);

autoPtr<Function1<scalar>> kappaPtr = Function1<scalar>::New("kappa", transportProperties_metal);
autoPtr<Function1<scalar>> kappasPtr = Function1<scalar>::New("kappas", transportProperties_metal);
autoPtr<Function1<scalar>> cpPtr = Function1<scalar>::New("cp", transportProperties_metal);
autoPtr<Function1<scalar>> cpsPtr = Function1<scalar>::New("cps", transportProperties_metal);


const dimensionedScalar kappa2l
(
    "kappa2l",
    dimensionSet(1, 1, -3, -1, 0),
    transportProperties_gas.lookup("kappa")
);

const dimensionedScalar kappa2s
(
    "kappa2s",
    dimensionSet(1, 1, -3, -1, 0),
    transportProperties_gas.lookup("kappasolid")
);

const dimensionedScalar Cp2l
(
    "Cp2l",
    dimensionSet(0, 2, -2, -1, 0),
    transportProperties_gas.lookup("Cp")
);

const dimensionedScalar Cp2s
(
    "Cp2s",
    dimensionSet(0, 2, -2, -1, 0),
    transportProperties_gas.lookup("Cpsolid")
);


volScalarField cp
(
    IOobject
    (
        "cp",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("cp", dimensionSet(0, 2, -2, -1, 0), 0.0)
);

volScalarField kappa
(
    IOobject
    (
        "kappa",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("kappa",dimensionSet(1, 1, -3, -1, 0),0.0)
);

volScalarField TSolidus
(
    IOobject
    (
        "TSolidus",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    alpha1*Tsolidus1 + (1.0 - alpha1)*Tsolidus2
);

volScalarField TLiquidus
(
    IOobject
    (
        "TLiquidus",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    alpha1*Tliquidus1 + (1.0 - alpha1)*Tliquidus2
);

volScalarField DC
(
    IOobject
    (
        "DC",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("DC", dimensionSet(1,-3,-1,0,0), property("initialDC"))
);

volScalarField metalaverage
(
    IOobject
    (
        "metalaverage",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    fvc::average(alpha1)
);

volScalarField epsilon1
(
    IOobject
    (
        "epsilon1",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    max(min((T - TSolidus)/(TLiquidus - TSolidus), 1.0), 0.0)
);

volVectorField n_filtered
(
    IOobject
    (
        "n_filtered",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("n_filtered", dimless, vector::zero)
);

volScalarField epsilon1mask
(
    IOobject
    (
        "epsilon1mask",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("epsilon1mask",dimless,0.0)
);

volScalarField epsilon1mask2
(
    IOobject
    (
        "epsilon1mask2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("epsilon1mask2", dimless, 0.0)
);

volVectorField gradT
(
    IOobject
    (
        "gradT",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("gradT", dimensionSet(0, -1, 0, 1, 0), vector::zero)
);

volScalarField LatentHeat
(
    IOobject
    (
        "LatentHeat",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    alpha1*LatentHeat1 + (1.0 - alpha1)*LatentHeat2
);

volScalarField TRHS
(
    IOobject
    (
        "TRHS",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("TRHS", dimensionSet(1, -1, -3, 0, 0), 0.0)
);

volScalarField Tcorr
(
    IOobject
    (
        "Tcorr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Tcorr", dimensionSet(0, 0, 0, 1, 0), 0.0)
);

volScalarField beta
(
    IOobject
    (
        "beta",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    alpha1*beta1 + (1.0-alpha1)*beta2
);

volScalarField rhok
(
    IOobject
    (
        "rhok",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("rhok", dimless, 0.0)
);

volScalarField Num_divU
(
    IOobject
    (
        "Num_divU",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Num_divU", dimensionSet(0,0,-1,0,0), 0.0)
);

volVectorField Marangoni
(
    IOobject
    (
        "Marangoni",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("Marangoni", dimensionSet(1, -2, -2, 0, 0), vector::zero)
);

// Recoil Pressure
volScalarField pVap
(
    IOobject
    (
        "pVap",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimensionSet(1,-1,-2,0,0,0,0), 0.0)
);

// Evaporation Cooling
volScalarField Qv
(
    IOobject
    (
        "Qv",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimensionSet(1,0,-3,0,0,0,0), 0.0)
);

volScalarField damper
(
    IOobject
    (
        "damper",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("damper", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField thermalDamper
(
    IOobject
    (
        "thermalDamper",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("thermalDamper", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField alpha_filtered
(
    IOobject
    (
        "alpha_filtered",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("alpha_filtered", dimensionSet(0, 0, 0, -0, 0), 0.0)
);

volVectorField gradepsilon1(fvc::grad(alpha_filtered));
volScalarField e1temp(fvc::average(epsilon1));
volScalarField e2temp(fvc::average(epsilon1mask));

autoPtr<Function1<scalar>> resistivityPtr = Function1<scalar>::New("elec_resistivity", transportProperties_metal);

// Electrical resistivity of condensate only
volScalarField electrical_resistivity
(
    IOobject
    (
        "electrical_resistivity",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
    IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("elec_resistivity",dimensionSet(1, 3, -3, 0, 0),0.0)
);

volScalarField liquid
(
    IOobject
    (
        "liquid",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("liquid", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

#include "updateProperties.H"

// The initial heat capacity is needed before constructing rhoCp.
updateThermalProperties();
#include "createAlphaFluxes.H"

// Construct incompressible turbulence model
incompressibleInterPhaseTransportModel turbulence
(
    U,
    phi,
    alphaPhi1,
    mixture
);

#include "createMRF.H"
#include "createFvModels.H"
#include "createFvConstraints.H"

// Create laser heat source
laserHeatSource laser(mesh);

volScalarField rhoCp(rho*cp);
rhoCp.oldTime();

surfaceScalarField rhoPhi("rhoPhi", fvc::interpolate(rho)*phi);
surfaceScalarField rhophicp(fvc::interpolate(cp)*rhoPhi);

updateProperties(laser);

const dimensionedScalar DarcyConstantlarge
(
    "DarcyConstantlarge", dimensionSet(1,-3,-1,0,0), property("DarcyConstantlarge")
);

const dimensionedScalar DarcyConstantsmall
(
    "DarcyConstantsmall", dimless, property("DarcyConstantsmall")
);

// Gas velocity damping coefficient
const dimensionedScalar DarcyConstantGas
(
    "DarcyConstantGas",
    dimensionSet(1,-3,-1,0,0),
    property("DarcyConstantGas")
);

// alpha1 <= alphaGasLow:
// nearly pure gas, full gas damping
const dimensionedScalar alphaGasLow
(
    "alphaGasLow",
    dimless,
    gasLow
);

// alpha1 >= alphaGasHigh:
// interface/metal region, no gas damping
const dimensionedScalar alphaGasHigh
(
    "alphaGasHigh",
    dimless,
    gasHigh
);

Info << "alphaGasHigh: " << alphaGasHigh << endl;

volScalarField gasMask
(
    IOobject
    (
        "gasMask",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar
    (
        "gasMask",
        dimless,
        0.0
    ),
    zeroGradientFvPatchScalarField::typeName
);

volVectorField gradAlpha(fvc::grad(alpha1));

volVectorField nHatM(gradAlpha/(mag(gradAlpha) + deltaN));

// Count time steps for which the cell satisfies both melt thresholds.
volScalarField meltHistory
(
    IOobject
    (
        "meltHistory",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("meltHistory", dimensionSet(0, 0, 0, -0, 0), 0.0)
);

// Instantaneous melt indicator for the history counter.
volScalarField condition
(
    IOobject
    (
        "condition",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("condition", dimensionSet(0, 0, 0, -0, 0), 0.0)
);

volScalarField depth_y
(
    IOobject
    (
        "depth_y",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("depth_y", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

volScalarField melt_depth_y
(
    IOobject
    (
        "melt_depth_y",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("melt_depth_y", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

volScalarField magU
(
    IOobject
    (
        "magU",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("magU", dimensionSet(0, 1, -1, 0, 0), 0.0)
);

// Both the solver and OpenFOAM post-processing need the species fields.
#include "createSpeciesFields.H"
