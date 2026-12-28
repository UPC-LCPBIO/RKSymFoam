// Store convection and diffusion of this stage for later stages. Implicit
// diffusion has already been stored in UEqn.H
if (!scheme.lastStage())
{
    // Re-evaluated with the final flux and velocity of this stage
    UEqnSourceA =
    (
      - fv::gaussConvectionScheme<vector>
        (
            mesh,
            phi,
            midPoint<vector>(mesh)
        ).fvmDiv(phi, U)
    );

    scheme.stageSourceA() = - UEqnSourceA.H() + UEqnSourceA.A()*U;

    if (scheme.explicitStageB())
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

            if (nonOrthCorrection)
            {
                UEqnSourceB += nonOrthDiffusion(nuf, U);
            }
        }
        else
        {
            UEqnSourceB = -turbulence->divDevRhoReff(U);
        }

        scheme.stageSourceB() = - UEqnSourceB.H() + UEqnSourceB.A()*U;
    }
}
