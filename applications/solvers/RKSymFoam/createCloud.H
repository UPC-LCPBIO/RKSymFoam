// Lagrangian particles, only if constant/<cloudName>Properties is present.
// The cloud is one-way coupled: it does not act on the flow.

word cloudName("kinematicCloud");
const bool cloudRequested = args.readIfPresent("cloud", cloudName);

autoPtr<uniformDimensionedVectorField> gPtr;
autoPtr<volScalarField> rhocPtr;
autoPtr<volScalarField> mucPtr;
autoPtr<basicKinematicCollidingCloud> cloudPtr;

if
(
    IOobject
    (
        cloudName + "Properties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ).typeHeaderOk<IOdictionary>(false)
)
{
    gPtr.reset
    (
        new uniformDimensionedVectorField
        (
            IOobject
            (
                "g",
                runTime.constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    // The flow is solved with kinematic pressure and viscosity, but the forces on
    // the particles need the density and dynamic viscosity of the fluid
    rhocPtr.reset
    (
        new volScalarField
        (
            IOobject("rho", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar("rho", dimDensity, transportProperties)
        )
    );

    mucPtr.reset
    (
        new volScalarField
        (
            IOobject("mu", runTime.timeName(), mesh),
            rhocPtr()*turbulence->nu()
        )
    );

    Info<< "Constructing cloud " << cloudName << endl;

    cloudPtr.reset
    (
        new basicKinematicCollidingCloud
        (
            cloudName,
            rhocPtr(),
            U,
            mucPtr(),
            gPtr()
        )
    );

    if (cloudPtr->solution().coupled())
    {
        FatalErrorInFunction
            << "Two-way coupling is not implemented, set coupled to false in "
            << cloudName << "Properties" << exit(FatalError);
    }
}
else if (cloudRequested)
{
    FatalErrorInFunction
        << "Cannot find constant/" << cloudName << "Properties"
        << exit(FatalError);
}
