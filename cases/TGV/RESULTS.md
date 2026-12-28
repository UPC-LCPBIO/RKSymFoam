# Taylor-Green: kinetic energy conservation

The case sets `nu = 0`, so the exact solution conserves kinetic energy and any
loss is numerical. This is the sharpest check available on a projection method,
because the pressure projection is exactly where a symmetry-preserving
discretisation can start leaking energy.

Mesh 65 x 65, `deltaT = 0.01`, 1000 steps to `t = 10`, energy sampled every 0.1
at 14-digit output precision.

| solver | scheme | max abs(E - E0)/E0 |
| --- | --- | --- |
| icoFoam | PISO | 7.99e-02 |
| RKSymFoam | BackwardEuler | 2.19e-09 |
| RKSymFoam | Kutta | 1.46e-09 |
| RKSymProjFoam | BackwardEuler | 5.60e-14 |
| RKSymProjFoam | Kutta | 1.46e-09 |

`RKSymProjFoam` conserves kinetic energy at least as well as `RKSymFoam`, and
with `BackwardEuler` about five orders of magnitude better. The projection solves
the pressure Poisson equation to convergence once per Runge-Kutta stage where
PISO takes a fixed two inner iterations; the time step continuity errors show the
same ordering, around 1e-12 for `RKSymProjFoam` against 1e-9 for `RKSymFoam` and
1e-8 for `icoFoam`.

The two `Kutta` runs agree to three digits, as they should: the two solvers are
equivalent for explicit schemes, and were previously shown to give bitwise
identical velocities on that case.

`icoFoam` loses 8 % of the energy over the same interval, which is the control
showing the test has teeth.

Reproduce with:

    cd validation && ./launchCases.sh
    cd ../postProcess && python3 plotEnergyError.py

`plot.py` draws energy against time; `plotEnergyError.py` draws the conservation
error above and writes `results/energyConservation.png`, which is not committed
because the repository ignores generated pictures.

`launchCases.sh` runs all five; `run.sh` accepts `RKSymProjFoam` and any scheme
registered in `libraries/RungeKuttaSchemes`.
