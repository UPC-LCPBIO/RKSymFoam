// Predictor velocity U*:
//   (U* - U^n)/dt = K + A*conv(phi, U*) + B*diff(U*) - C*pnPredCoef*grad(pn) + C*f
// K holds convection and diffusion of the previous stages.

const volVectorField gradpn
(
    fv::gaussGrad<scalar>::gradf(linear<scalar>(mesh).interpolate(pn), "gradpn")
);

if (nonOrthCorrection && scheme.implicitStageB() && scheme.firstOuter())
{
    // The non-orthogonal correction is evaluated from the last known velocity.
    // Start from an extrapolation to the stage, to preserve second order
    U +=
        scheme.C()*(runTime.deltaT()/runTime.deltaT0())
       *(U.oldTime() - U.oldTime().oldTime());
    U.correctBoundaryConditions();
    setStageBoundary(U, scheme.C());
}

// All terms but implicit diffusion
fvVectorMatrix UEqn0
(
    scheme.D(U)
 ==
    scheme.K()
  - scheme.C()*gradpn*pnPredCoef
  + scheme.C()*fvOptions(U)
  + (
        particleCoupling
      ? (scheme.C()/rhoRef)*kinematicCloud.SU(U)
      : scheme.C()*fvm::Su(dimensionedVector(dimAcceleration, Zero), U)
    )
);

// Convection is only added if it is implicit in this stage, such that the matrix
// remains symmetric for IMEX schemes
if (scheme.implicitStageA())
{
    UEqnSourceA =
    (
      - fv::gaussConvectionScheme<vector>
        (
            mesh,
            phi,
            midPoint<vector>(mesh)
        ).fvmDiv(phi, U)
    );

    UEqn0 -= scheme.A()*UEqnSourceA;
}

if (scheme.explicitStage())
{
    fvOptions.constrain(UEqn0);

    // Diagonal system
    U = UEqn0.H()/UEqn0.A();

    U.correctBoundaryConditions();
    setStageBoundary(U, scheme.C());
}
else
{
    // Repeated with updated non-orthogonal correction, if any
    const label nUCorr = scheme.implicitStageB() ? nNonOrthCorr : 0;

    for (label nonOrth = 0; nonOrth <= nUCorr; ++nonOrth)
    {
        fvVectorMatrix UEqn(UEqn0);

        if (scheme.implicitStageB())
        {
            if (noModelNewtonian)
            {
                UEqnSourceB =
                (
                    fv::gaussLaplacianScheme<vector, scalar>
                    (
                        mesh,
                        reverseLinear<scalar>(mesh),    // Scheme is not used
                        fv::uncorrectedSnGrad<vector>(mesh)
                    ).fvmLaplacian(nuf, U)
                );

                if (nonOrthCorrection)
                {
                    UEqnSourceB += nonOrthDiffusion(nuf, U);
                }
            }
            else
            {
                UEqnSourceB = -turbulence->divDevRhoReff(U);
            }

            UEqn -= scheme.B()*UEqnSourceB;
        }

        fvOptions.constrain(UEqn);

        UEqn.solve(mesh.solver("U"));

        U.correctBoundaryConditions();
        setStageBoundary(U, scheme.C());
    }

    // Implicit diffusion is stored from the velocity that was solved for. If it
    // were evaluated after the projection, the slip velocity left at walls by the
    // pressure correction would enter later stages multiplied by nu*dt/dy^2, which
    // is unstable on wall-refined meshes. The difference is of second order in dt.
    // The non-orthogonal correction is included as it was used in the solution.
    if (scheme.implicitStageB() && !scheme.lastStage())
    {
        scheme.stageSourceB() = - UEqnSourceB.H() + UEqnSourceB.A()*U;
    }
}
