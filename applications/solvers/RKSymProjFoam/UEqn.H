// Predictor velocity U*:
//   (U* - U^n)/dt = K + A*conv(phi, U*) + B*diff(U*) - C*pnPredCoef*grad(pn) + C*f
// K holds convection and diffusion of the previous stages.

const volVectorField gradpn
(
    fv::gaussGrad<scalar>::gradf(linear<scalar>(mesh).interpolate(pn), "gradpn")
);

tmp<fvVectorMatrix> tUEqn
(
    scheme.D(U)
 ==
    scheme.K()
  - scheme.C()*gradpn*pnPredCoef
  + scheme.C()*fvOptions(U)
);

fvVectorMatrix& UEqn = tUEqn.ref();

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

    UEqn -= scheme.A()*UEqnSourceA;
}

if (scheme.implicitStageB())
{
    if (noModelNewtonian)
    {
        UEqnSourceB =
        (
            fv::gaussLaplacianScheme<vector, scalar>
            (
                mesh,
                reverseLinear<scalar>(mesh),        // Scheme is not used
                fv::uncorrectedSnGrad<vector>(mesh)
            ).fvmLaplacian(nuf, U)
        );
    }
    else
    {
        UEqnSourceB = -turbulence->divDevRhoReff(U);
    }

    UEqn -= scheme.B()*UEqnSourceB;
}

fvOptions.constrain(UEqn);

if (scheme.explicitStage())
{
    // Diagonal system
    U = UEqn.H()/UEqn.A();
}
else
{
    UEqn.solve(mesh.solver("U"));
}

U.correctBoundaryConditions();
setStageBoundary(U, scheme.C());

// Implicit diffusion is stored from the velocity that was solved for. If it were
// evaluated after the projection, the slip velocity left at walls by the pressure
// correction would enter later stages multiplied by nu*dt/dy^2, which is unstable
// on wall-refined meshes. The difference is of second order in dt.
if (scheme.implicitStageB() && !scheme.lastStage())
{
    scheme.stageSourceB() = - UEqnSourceB.H() + UEqnSourceB.A()*U;
}
