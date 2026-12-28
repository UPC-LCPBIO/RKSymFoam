/* RKSymProjFoam: projection variant of RKSymFoam. See RKSymFoam.C for the
references of the symmetry-preserving discretisation, which is unchanged.

Each stage of the Butcher tableau consists of
1. a predictor velocity: explicit update, or linear solve for implicit terms
2. one Poisson equation with constant coefficient (the stage time step)
3. a correction of face fluxes, cell velocities and pressure

Differences with RKSymFoam:
- Implicit terms are solved, instead of iterated with nInner PISO corrections.
  Entry nInner is not used.
- For implicit convection (DIRK schemes) the convecting flux is extrapolated in
  time to the stage, which gives second order without outer iterations.
  Switch off with "phiExtrapolation no;" in the RungeKutta dictionary.
- Prescribed velocities are imposed at the stage time and prescribed pressures at
  the middle of the stage interval. Non-zero and time-varying prescribed pressures
  are taken into account. The initial p has to be consistent with its patches.
- Optional non-orthogonal correction of diffusion and of the Poisson equation, by
  "nonOrthogonalCorrection yes;" in the RungeKutta dictionary (default no). The
  operators are then consistent on non-orthogonal meshes, at the cost of their
  exact symmetry. */


#include "fvCFD.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "RungeKuttaScheme.H"
#include "fvOptions.H"
#include "basicKinematicCollidingCloud.H"
#include "stageBoundary.H"

// Include spatial discretisation schemes needed to preserve symmetry
#include "midPoint.H"
#include "linear.H"
#include "reverseLinear.H"
#include "gaussConvectionScheme.H"
#include "gaussLaplacianScheme.H"
#include "uncorrectedSnGrad.H"
#include "nonOrthDiffusion.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Symmetry-preserving solver based on Runge-Kutta methods for temporal"
        " integration, with one projection per stage."
    );

    #include "postProcess.H"

    argList::addOption
    (
        "cloud",
        "name",
        "Name of the particle cloud, default kinematicCloud"
    );

    #include "addCheckCaseOptions.H"
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "initContinuityErrs.H"
    #include "createTimeControls.H"
    #include "createFields.H"
    #include "createFvOptions.H"
    #include "CourantNo.H"
    #include "setInitialDeltaT.H"

    turbulence->validate();

    // Two time levels are needed for extrapolation to the stages
    phi.oldTime().oldTime();
    U.oldTime().oldTime();

    // Forced assignment, to include the values on fixed-value patches
    pn == p;

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // With frozenFlow the velocity and pressure are kept as they are read and
    // only the particles are advanced, which is much cheaper for a steady flow
    const Switch frozenFlow
    (
        scheme.dict().lookupOrDefault<Switch>("frozenFlow", false)
    );

    if (frozenFlow)
    {
        Info<< "Frozen flow: only the particles are advanced" << endl;
    }

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        runTime++;

        Info << "Time = " << runTime.timeName() << endl;

        if (!frozenFlow)
        {
            #include "readTimeControls.H"
            #include "CourantNo.H"
            #include "setDeltaT.H"

            // Volumetric interpolation used, see references at top of RKSymFoam.C
            nuf = reverseLinear<scalar>(mesh).interpolate(turbulence->nuEff());

            const Switch phiExtrapolation
            (
                scheme.dict().lookupOrDefault<Switch>("phiExtrapolation", true)
            );

            // Without correction the operators are symmetric, but not consistent on
            // non-orthogonal meshes
            const Switch nonOrthCorrection
            (
                scheme.dict().lookupOrDefault<Switch>("nonOrthogonalCorrection", false)
            );

            // Number of times the Poisson equation is repeated with updated correction
            const label nNonOrthCorr
            (
                nonOrthCorrection
              ? scheme.dict().lookupOrDefault<label>("nNonOrthogonalCorrectors", 1)
              : 0
            );

            while (scheme.stageLoop())
            {
                // Convection (A) and diffusion (B), stored for later stages
                fvVectorMatrix UEqnSourceA(U, dimVolume*dimVelocity/dimTime);
                fvVectorMatrix UEqnSourceB(U, dimVolume*dimVelocity/dimTime);

                // C = 0 in an explicit first stage: values at t^n
                setStageBoundary(U, scheme.C());

                // The pressure of a stage acts as the average over [t^n, t^n + C*dt].
                // Prescribing it at the middle of this interval gives second order,
                // while its value at the end would only give first order.
                setStageBoundary(p, 0.5*scheme.C());

                if (scheme.solve())
                {
                    // A linear combination of solenoidal fluxes is solenoidal
                    if (scheme.implicitStageA() && phiExtrapolation)
                    {
                        phi +=
                            scheme.C()*(runTime.deltaT()/runTime.deltaT0())
                           *(phi.oldTime() - phi.oldTime().oldTime());
                    }

                    while (scheme.outerLoop())
                    {
                        nuf = reverseLinear<scalar>(mesh).interpolate(turbulence->nuEff());

                        #include "UEqn.H"
                        #include "pEqn.H"
                    }
                }

                #include "storeStage.H"
            }

            // Keep the pressure as used in the last stage for the next predictor, and
            // leave the prescribed values at t^{n+1} on the patches of p. The interior
            // of p is the average over the time step.
            pn == p;
            setStageBoundary(p, 1.0);
        }

        if (!frozenFlow)
        {
            turbulence->correct();
        }

        if (cloudPtr.valid())
        {
            Info<< nl << "Evolving " << cloudPtr->name() << endl;

            mucPtr() = rhocPtr()*turbulence->nu();
            cloudPtr->evolve();
        }

        runTime.write();

        Info << "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
             << "  ClockTime = " << runTime.elapsedClockTime() << " s"
             << nl << endl;
    }

    Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //
