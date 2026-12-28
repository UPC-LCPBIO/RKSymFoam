Info<< "Reading transportProperties\n" << endl;

IOdictionary transportProperties
(
    IOobject
    (
        "transportProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

dimensionedScalar nu
(
    "nu",
    dimViscosity,
    transportProperties
);

surfaceScalarField nuf
(
    IOobject
    (
        "nuf",
        runTime.constant(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    nu
);

Info<< "Reading field p\n" << endl;

volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

// Auxiliary pressures use a plain fixedValue where p is prescribed: types such as
// uniformFixedValue cannot be constructed without their dictionary, and the patch
// values are set by the solver
wordList pAuxTypes(p.boundaryField().types());

forAll(pAuxTypes, patchi)
{
    if (p.boundaryField()[patchi].fixesValue() && !p.boundaryField()[patchi].coupled())
    {
        pAuxTypes[patchi] = fixedValueFvPatchScalarField::typeName;
    }
}

// Poisson solver solves only for the pressure correction
volScalarField pCorr
(
    IOobject
    (
        "pCorr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("pCorr", p.dimensions(), 0),
    pAuxTypes
);

// Extra pressure field to store pressure at the previous time step
volScalarField pn
(
    IOobject
    (
        "pn",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("pn", p.dimensions(), 0),
    pAuxTypes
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

// Volumetric interpolation used, see references at top of RKSymFoam.C
surfaceScalarField phi
(
    IOobject
    (
        "phi",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    reverseLinear<vector>(mesh).dotInterpolate(mesh.Sf(), U)
);

autoPtr<RungeKuttaScheme> schemePtr
(
    RungeKuttaScheme::New(mesh, U, phi, pCorr)
);

RungeKuttaScheme& scheme = schemePtr();

// Read the coefficient to determine the weight of the previous time step
// in setting the pressure predictor
// pnPredCoef = 0 equals Chorin method, see references at the top of RKSymFoam.C
// pnPredCoef = 1 equals Van Kan method, see references at the top of RKSymFoam.C
const scalar pnPredCoef(readScalar(scheme.dict().lookup("pnPredCoef")));

Info<< "Running with predictor pressure = " << pnPredCoef << " * previous time step pressure" << endl;

label pRefCell = 0;
scalar pRefValue = 0.0;

setRefCell(p, scheme.dict(), pRefCell, pRefValue);

// Turbulence model is required, to run DNS, set:
// 1. <transportModel Newtonian;> in constant/transportProperties, and
// 2. <simulationType laminar;> in constant/turbulenceProperties
singlePhaseTransportModel laminarTransport(U, phi);

autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, laminarTransport)
);

IOdictionary turbulenceProperties
(
    IOobject
    (
        "turbulenceProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

bool noModelNewtonian;

if ((transportProperties.get<word>("transportModel") == "Newtonian") && (turbulenceProperties.get<word>("simulationType") == "laminar"))
{
    noModelNewtonian = true;
}else
{
    noModelNewtonian = false;
}

if (!noModelNewtonian)
{
    Info<< "Using turbulence model, N.B. fvSchemes entry used for turbulence->divDevRhoReff(U)" << endl;
}

// * * * * * * * * * * * * * * Lagrangian particles * * * * * * * * * * * * * //

#include "readGravitationalAcceleration.H"

const word kinematicCloudName
(
    args.getOrDefault<word>("cloud", "kinematicCloud")
);

// Density and dynamic viscosity are needed by the cloud, which works with
// dimensional quantities, while the solver is incompressible and uses the
// kinematic pressure and viscosity
const dimensionedScalar rhoRef
(
    "rho",
    dimDensity,
    transportProperties.getOrDefault<scalar>("rho", 1.0)
);

volScalarField rhoc
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    rhoRef
);

volScalarField muc
(
    IOobject
    (
        "mu",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    rhoc*nu
);

Info<< "Constructing kinematicCloud " << kinematicCloudName << endl;

basicKinematicCollidingCloud kinematicCloud
(
    kinematicCloudName,
    rhoc,
    U,
    muc,
    g
);

// The momentum source of the particles is only added to the momentum equation
// if the cloud is two-way coupled, which requires rho in transportProperties
const Switch particleCoupling(kinematicCloud.solution().coupled());

if (particleCoupling && !transportProperties.found("rho"))
{
    FatalErrorInFunction
        << "A coupled cloud needs the density rho in transportProperties"
        << exit(FatalError);
}

if (particleCoupling)
{
    Info<< "Particles are two-way coupled, with rho = " << rhoRef.value()
        << endl;
}
