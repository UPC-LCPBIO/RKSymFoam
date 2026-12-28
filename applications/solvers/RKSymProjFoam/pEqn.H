// Projection of U* with a constant coefficient, the stage time step
const dimensionedScalar dtStage("dtStage", scheme.C()*runTime.deltaT());

// Volumetric interpolation used, see references at top of RKSymFoam.C
surfaceScalarField phiStar
(
    "phiStar",
    reverseLinear<vector>(mesh).dotInterpolate(mesh.Sf(), U)
);

// Only needed for fixedFluxPressure patches
constrainPressure
(
    pCorr,
    U,
    phiStar,
    volScalarField
    (
        IOobject("rDt", runTime.timeName(), mesh),
        mesh,
        dtStage
    )
);

// Prescribed pressures: p = pnPredCoef*pn + pCorr also has to hold on the patch
forAll(pCorr.boundaryField(), patchi)
{
    if (p.boundaryField()[patchi].fixesValue() && !p.boundaryField()[patchi].coupled())
    {
        const scalarField pCorrPatch
        (
            p.boundaryField()[patchi] - pnPredCoef*pn.boundaryField()[patchi]
        );

        pCorr.boundaryFieldRef()[patchi] == pCorrPatch;
    }
}

// Reference value accounts for the fact that pCorr is solved, pRefCell = -1 if it
// is not on this processor
const scalar pCorrRefValue =
    (pRefCell >= 0) ? pRefValue - pnPredCoef*pn[pRefCell] : 0.0;

for (label nonOrth = 0; nonOrth <= nNonOrthCorr; ++nonOrth)
{
    fvScalarMatrix pCorrEqn
    (
        fv::gaussLaplacianScheme<scalar, scalar>
        (
            mesh,
            reverseLinear<scalar>(mesh),        // Scheme is not used
            fv::uncorrectedSnGrad<scalar>(mesh)
        ).fvmLaplacian
        (
            surfaceScalarField
            (
                IOobject("one", runTime.timeName(), mesh),
                mesh,
                dimensionedScalar("one", dimless, 1.0)
            ),
            pCorr
        )
     ==
        fvc::div(phiStar)/dtStage
    );

    // The same correction has to be used in the flux, such that it is solenoidal
    tmp<surfaceScalarField> tCorrection;

    if (nonOrthCorrection)
    {
        tCorrection =
            mesh.magSf()*fv::correctedSnGrad<scalar>(mesh).correction(pCorr);

        pCorrEqn += fvc::div(tCorrection());
    }

    pCorrEqn.setReference(pRefCell, pCorrRefValue);

    pCorrEqn.solve
    (
        mesh.solver
        (
            scheme.lastOuter() && nonOrth == nNonOrthCorr
          ? word(pCorr.name() + "Final")
          : pCorr.name()
        )
    );

    if (nonOrth == nNonOrthCorr)
    {
        phi =
            phiStar
          - dtStage*mesh.magSf()*fv::uncorrectedSnGrad<scalar>(mesh).snGrad(pCorr);

        if (nonOrthCorrection)
        {
            phi -= dtStage*tCorrection;
        }
    }
}

#include "continuityErrs.H"

U -=
    dtStage
   *fv::gaussGrad<scalar>::gradf(linear<scalar>(mesh).interpolate(pCorr), "gradpCorr");
U.correctBoundaryConditions();
setStageBoundary(U, scheme.C());

fvOptions.correct(U);

p = pnPredCoef*pn + pCorr;

// First guess for the same stage in the next time step
scheme.stagePressure() = pCorr;
