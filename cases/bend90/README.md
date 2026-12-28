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

## Status: not validated

The deposition efficiency is over-predicted at low and intermediate Stokes
numbers. With 3000 parcels per Stokes number at level 1:

| St | simulation | experiment |
| --- | --- | --- |
| 0.10 | 6.0 % | 1.5 % |
| 0.23 | 26.8 % | 13.3 % |
| 0.33 | 72.3 % | 31.7 % |
| 0.44 | 85.2 % | 44.6 % |
| 0.70 | 93.4 % | 69.3 % |
| 1.12 | 96.6 % | 94.8 % |

The simulated curve rises too steeply and reaches 50 % near St = 0.30 instead of
the measured St = 0.49. The gap is concentrated between St = 0.23 and St = 0.44;
at high Stokes number the simulation agrees.

### What has been excluded

* **The solver.** Tracking the same cloud on the velocity field of standard
steady `simpleFoam`, on the same mesh, changes deposition by at most 1.4 points
for every St >= 0.28, and by 5 to 8 points at the lowest Stokes numbers, in the
direction of the experiment. The two fields differ by 3.4 % of Um in the mean and
23 % locally, concentrated in the bend at r/R = 0.4 to 0.95, so the difference is
real but does not drive the deposition. OpenFOAM's own
`icoUncoupledKinematicParcelFoam` also reproduces our numbers exactly, but it
shares the same cloud library, so that check tests our solver's handling of the
cloud and not the tracking itself.
* **Numerical dissipation.** `cases/TGV` shows `RKSymProjFoam` conserving kinetic
energy to 5.6e-14, so there is no dissipation to suppress the secondary flow.
* **The curved-geometry flow.** `cases/curvedPipe` reproduces the friction factor
of a torus at this curvature to within 10 % of Ito's correlation across
De = 209 to 628.
* **Particle injection.** The flux weighting is correct: the empirical radial CDF
is within 0.001 of the theoretical `2s - s^2`, the azimuthal distribution is
uniform to 1 %, and the parcels sample a mean velocity of 5.151 m/s against the
exact 4 Um/3 = 5.147.
* **The seeding convention.** Releasing at the bend entrance rather than 3 D
upstream changes deposition by at most 1.4 points. Area-weighted instead of
flux-weighted seeding changes it by up to 16 points but moves the 50 % crossing
only from St = 0.299 to St = 0.323, and drops below the experiment at high
Stokes number. Flux weighting is in any case the correct convention for a
uniformly mixed aerosol.
* **The deposition count.** Counting only parcels that are both stuck and inside
the bend differs from the positional count by at most 0.3 points.
* **Tracking parameters.** Tracking Courant number 0.05 instead of 0.3 changes
the result by at most 4.9 points; removing gravity by at most 6.9 points, and in
the direction of more deposition. Velocity interpolation matters only at low
Stokes number: `cell` instead of `cellPoint` moves St = 0.10 from 10.9 % to
2.8 %, close to the measured 1.5 %, while pushing St = 0.28 from 38.5 % to
65.8 %.
* **Flow development.** Injecting at t = 0.02 s and into the much more developed
field at t = 0.15 s gives the same result.
* **The particle sizes.** The case gives 7.26 um at St = 0.28, where Table 1 of
the paper gives 7.20 um; the difference is the slip correction. The Stokes
number definition was checked against Table 1: with rho_p = 895 kg/m3, the tube
*radius* and the Cunningham correction, Dp = 7.20 um gives St = 0.281.

### Not mesh converged

Refinement moves St = 0.10 from 10.8 % to 6.0 %, toward the measured 1.5 %, but
moves St = 0.28 from 38.2 % to 51.6 %, away from 24.5 %. The two meshes disagree
by 13 points in the transition region, so the case is **not** mesh converged
there. An earlier version of this file claimed the meshes agreed to a few per
cent; that was wrong.

### Context in the literature

Published results on this case disagree among themselves. Breuer, Baytekin and
Matida (2006, doi:10.1016/j.jaerosci.2006.01.013) report excellent agreement
with Pui at Re = 1000 using LES with Lagrangian tracking over 0.001 <= St <= 1.5.
Pilou et al. (2011, doi:10.1080/02786826.2011.596171) report agreement with the
Cheng and Wang analytical result at low Stokes number and slight overestimation
at high. Vasquez, Walters and Walters (2015,
doi:10.1080/02786826.2015.1062466) found Pilou's Re = 1000 results trending
toward underestimation as Stokes number rose, and reported their own low-Stokes
results as closer to experiment than earlier computational studies, which
implies those earlier studies over-predicted there as we do. Nicolaou and Zaki
(2016, doi:10.1016/j.jaerosci.2016.09.003) report the low-to-intermediate Stokes
regime as the most sensitive to grid resolution, which matches the mesh
behaviour above.

Every one of these reports its deposition curve as a figure only, so none of
their mid-Stokes numbers has been read and compared with ours. Until one is, it
is not known whether this case is an outlier among Lagrangian codes or typical.

### Still not checked

The orientation of the bend with respect to gravity, whether the experiment's
mass-based efficiency is reproduced by counting parcels, and the sensitivity to
the inlet profile and to the length of the straight sections.
