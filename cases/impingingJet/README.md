# impingingJet: colloid deposition without an energy barrier

Deposition of 0.2, 0.5, 1.0 and 2.0 um polystyrene spheres from an impinging jet
of water, after Johnson & Tong (2006), Environ. Sci. Technol. 40, 5015-5021,
doi:10.1021/es060450c. The jet leaves a 1 mm capillary, 1 mm above the substratum,
at 0.01, 0.03 or 0.05 mL/min. Without an energy barrier every particle that
reaches the wall stays, so the case tests the transport to the wall and not the
adhesion model.

    ./run.sh [level] [depositions per case]

1. RKSymProjFoam computes the 3D flow. The four outlets of the cell are replaced by
   an opening all around at a radius of 4 mm
2. The particles are moved through the frozen flow by colloidTransport: drift and
   diffusion with the mobility corrected for the wall, gravity and retarded van der
   Waals attraction (see ColloidTransport.H)
3. extract.py counts the depositions in the observed window of 450 x 336 um
4. compare.py compares with theory.py, a separate solution of the
   convection-diffusion equation on the axis, and with the measurements

## Result

Flux divided by the concentration of the jet [1e-8 m/s], about 10000 depositions
per case, statistical error 1%:

| d [um] | U [mm/s] | axis, solver | axis, theory | window, solver | J&T simulation | glass | quartz |
|---|---|---|---|---|---|---|---|
| 0.2 | 0.21 | 11.5 +- 0.3 | 11.8 | 11.5 |  9.4 | 22.1 |      |
| 0.2 | 0.64 | 16.6 +- 0.4 | 17.0 | 16.8 | 11.8 | 31.4 |      |
| 0.2 | 1.06 | 20.9 +- 0.4 | 20.2 | 20.0 | 16.2 | 41.1 |      |
| 0.5 | 0.21 |  6.7 +- 0.1 |  6.5 |  6.4 |  6.1 |  9.4 | 10.2 |
| 0.5 | 0.64 |  8.9 +- 0.2 |  9.0 |  8.8 |  8.4 | 15.1 | 13.7 |
| 0.5 | 1.06 | 10.7 +- 0.2 | 10.6 | 10.3 |  9.8 | 18.8 | 21.4 |
| 1.0 | 0.21 |  5.5 +- 0.1 |  5.3 |  5.3 |  5.5 |  7.6 |  4.8 |
| 1.0 | 0.64 |  6.7 +- 0.1 |  6.6 |  6.5 |  7.1 |  9.7 | 10.6 |
| 1.0 | 1.06 |  7.6 +- 0.2 |  7.4 |  7.3 |  8.6 | 14.2 | 11.1 |
| 2.0 | 0.21 | 11.2 +- 0.2 | 11.2 | 11.3 |  7.6 | 12.5 | 18.6 |
| 2.0 | 0.64 | 10.8 +- 0.2 | 10.5 | 10.6 |  7.8 | 15.2 | 18.9 |
| 2.0 | 1.06 | 10.6 +- 0.2 | 10.3 | 10.4 |  7.9 | 16.5 | 27.3 |

* Solver against theory: they agree within the statistical error (rms 1.15 standard
  errors, mean +1.3%). The theory shares the formulas for the mobility and the
  stagnation flow of step 1, but nothing else.
* Against the measurements: the minimum at 1 um and, up to 1 um, the increase with
  velocity are reproduced. 20 of the 21 measured points are higher, and
  averaged over glass and quartz the ratio is 1.15 to 2.06, 1.67 in the mean.
* The simulation of Johnson & Tong is below their measurements as well. They
  mention the influent concentration and the flow field as possible causes.
* For 2 um the measured flux increases with velocity, the computed one does not. It is
  dominated by settling and depends on the particle density: 1055 kg/m3 is assumed,
  the paper does not give it; 1040 kg/m3 lowers the flux by 22-26%.

The case does not discriminate between models of the hydrodynamic retardation.
Leaving it out raises the flux by 4-6% at 0.2 um and 22-51% at 2 um (theory.py),
which is towards the measurements, but less than the unexplained difference.

## Assumptions

Hamaker constant 1e-20 J: a factor of three either way changes the flux by less than
6%. Contact at a gap of 1 nm: 2 nm gives the same flux. Electrostatic attraction is
not modelled.

## Time step of the flow

In the cells on the wall, 1 um high, nu dt/dz^2 is 1e5 at dt = 0.1 s. The tangential
slip velocity left by the projection then disappears slowly: after 50 time steps, with
the residuals converged, the velocity in the first cell was twice too high. A second
stage of 0.75 s at dt = 0.005 s removes it. This matters to any case in which
particles deposit from cells this thin: check the velocity near the wall.
