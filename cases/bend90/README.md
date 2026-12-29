# 90 degree bend, Pui et al. (1987)

Inertial deposition of particles in a 90 degree bend at Re = 1000 and curvature
ratio 5.7, compared with Table 2 of

    Pui, D. Y. H., Romay-Novas, F., & Liu, B. Y. H. (1987). Experimental study of
    particle deposition in bends of circular cross section. Aerosol Science and
    Technology, 7(3), 301-315.

`setup.py [level]` writes the mesh, the parabolic inlet profile and one injector
per Stokes number; `compare.py` prints the deposition efficiency of the bend
against the experiment. Level 1 gives 97920 cells and runs in about 20 minutes on
four cores. Once the flow no longer changes, `frozenFlow yes` in system/fvSolution
advances only the particles, which is several times cheaper.

## Status: over-predicts by about 10 points at intermediate Stokes number

Deposition efficiency against Pui et al. (1987), Re = 1000, curvature ratio 5.7,
glass tube. The default mesh, 3000 parcels per Stokes number, level 1:

| St | simulation | experiment |
| --- | --- | --- |
| 0.17 | 13.0 % | 6.3 % |
| 0.28 | 37.4 % | 25.4 % |
| 0.33 | 67.9 % | 36.5 % |
| 0.37 | 77.3 % | 63.6 % |
| 0.44 | 85.1 % | 75.4 % |
| 0.57 | 90.8 % | 85.6 % |
| 0.90 | 95.3 % | 94.2 % |
| 1.12 | 96.5 % | 95.5 % |

Mean absolute error 10.1 points. The curve has very nearly the right steepness
but is displaced to the left by about 0.04 to 0.05 in Stokes number: the 50 %
crossing falls at St = 0.30 against the measured 0.35. The discrepancy is a
**shift of about 15 % in Stokes number, not an error of shape**.

**The experimental values in an earlier version of this file were wrong.** They
were mis-transcribed from Table 2 and were too low by 26 to 31 points at
St = 0.37, 0.44 and 0.57, which made the disagreement look about three times
worse than it is. The values above are the glass-tube series of Table 2, as
plotted in Figure 4 of Vasquez, Walters and Walters (2015,
doi:10.1080/02786826.2015.1062466); they are read from that figure and carry a
point or two of digitising error.

### Comparison with the published Lagrangian result

Breuer, Baytekin and Matida (2006, doi:10.1016/j.jaerosci.2006.01.013) used LES
with Lagrangian tracking on this case and report excellent agreement. Their curve,
digitised from the same figure, gives a mean absolute error of 13.2 points, and a
50 % crossing at St = 0.26. This case is therefore **not an outlier**: it sits
slightly closer to the experiment than the published Lagrangian result, and both
over-predict in the same Stokes range.

### What has been excluded as the cause

* **The solver.** Tracking the same cloud on the velocity field of standard steady
`simpleFoam`, on the same mesh, changes deposition by at most 1.4 points for every
St >= 0.28. OpenFOAM's own `icoUncoupledKinematicParcelFoam` reproduces our numbers
exactly, though it shares the cloud library, so that check tests our solver's
handling of the cloud rather than the tracking itself.
* **Numerical dissipation.** `cases/TGV` shows `RKSymProjFoam` conserving kinetic
energy to 5.6e-14.
* **The curved-geometry flow.** `cases/curvedPipe` reproduces the friction factor
of a torus at this curvature to within 10 % of Ito's correlation over
De = 209 to 628.
* **Particle injection.** The flux weighting is correct: the empirical radial CDF
is within 0.001 of the theoretical `2s - s^2`, the azimuthal distribution uniform
to 1 %, and the parcels sample a mean velocity of 5.151 m/s against the exact
4 Um/3 = 5.147.
* **The seeding convention.** Releasing at the bend entrance rather than 3 D
upstream changes deposition by at most 1.4 points; area-weighted instead of
flux-weighted seeding moves the 50 % crossing only from St = 0.299 to 0.323.
* **The deposition count.** Counting only parcels that are both stuck and inside
the bend differs from the positional count by at most 0.3 points.
* **Tracking parameters.** Tracking Courant number 0.05 instead of 0.3 changes the
result by at most 4.9 points; removing gravity by at most 6.9 points.

### Near-wall resolution makes it worse, not better

Regrading the wall layer with `setup.py <level> <firstCell_um>`, at fixed cell
count, from a 32.7 um first cell to 2 um, well below the 4.3 to 14.5 um particles:

| St | 32.7 um | 8 um | 2 um | experiment |
| --- | --- | --- | --- | --- |
| 0.17 | 13.0 % | 25.4 % | 27.5 % | 6.3 % |
| 0.28 | 37.4 % | 53.0 % | 52.3 % | 25.4 % |
| 0.33 | 67.9 % | 73.9 % | 74.4 % | 36.5 % |
| 0.57 | 90.8 % | 91.2 % | 91.7 % | 85.6 % |

Refinement raises deposition by up to 15 points and the result converges between
8 and 2 um. The coarse cell was **masking** part of the discrepancy: a cell larger
than the particle smears the near-wall velocity field and keeps marginal particles
away from the wall. Mean absolute error rises from 10.1 to 15.6 points. The
default mesh is kept because it is the one the table above refers to, not because
it is better resolved.

### Lubrication resistance over-corrects

`libraries/lagrangianAdhesion` provides a `lubrication` particle force, Brenner's
near-wall normal resistance, verified against the analytic settling solution in
`cases/lubricationSettling` to 1.88 %. Added here on the 2 um mesh with the gap cut
off at the 68 nm air mean free path, it moves the 50 % crossing from 0.28 out to
0.49, past the measured 0.35, and flattens the curve to 42-44 % across
St = 0.33 to 0.44 where the experiment rises from 36.5 % to 75.4 %. Mean absolute
error 15.5 points. Cloud sub-stepping ten times finer changes this by at most 5.5
points, so it is converged and not an artefact of the force's stability limiter.

The force is too stiff at contact by roughly an order of magnitude. A hard gap
cutoff with continuum `a/h` gives a maximum enhancement of `a/lambda` ~ 53,
whereas in a rarefied film the resistance saturates logarithmically, at about
`ln(a/lambda)` ~ 4 (Hocking 1973; Sundararajakumar and Koch). A slip-corrected
ceiling is the next thing to try, and is set by the mean free path and the
particle radius rather than being a free coefficient.

### Still not checked

The orientation of the bend with respect to gravity, whether the experiment's
mass-based efficiency is reproduced by counting parcels, and the sensitivity to
the inlet profile and to the length of the straight sections.
