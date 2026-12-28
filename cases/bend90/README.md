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

The deposition efficiency is over-predicted at intermediate Stokes numbers. With
3000 parcels per Stokes number at level 1:

| St | simulation | experiment |
| --- | --- | --- |
| 0.10 | 6.0 % | 1.5 % |
| 0.23 | 26.8 % | 13.3 % |
| 0.33 | 72.3 % | 31.7 % |
| 0.44 | 85.2 % | 44.6 % |
| 0.70 | 93.4 % | 69.3 % |
| 1.12 | 96.6 % | 94.8 % |

The simulated curve rises too steeply and reaches 50 % near St = 0.28 instead of
St = 0.5. What has been excluded so far:

* the mesh: level 0.6 (19656 cells) and level 1 (97920 cells) agree to a few per
cent, and level 1 is not closer to the experiment
* the development of the flow: injecting at t = 0.02 s and into the much more
developed field at t = 0.15 s gives the same result
* the solver: OpenFOAM's own icoUncoupledKinematicParcelFoam, given the same
frozen field and the same cloud dictionary, deposits exactly the same particles,
so the tracking is not the cause
* the particle sizes: the case gives 7.26 um at St = 0.28, where Table 1 of the
paper gives 7.20 um at St = 0.28
* the flow field itself looks right: the profile in the straight section is
parabolic to 1-2 %, and the secondary flow in the bend reaches 0.7 Um at 45
degrees, as expected at De = 419

What has not been checked: the orientation of the bend with respect to gravity,
the slip correction of the Stokes number, whether the experiment's efficiency
(deposited in the bend over deposited plus penetrating) is reproduced by counting
parcels, and the sensitivity to the inlet profile and to the length of the
straight sections.
