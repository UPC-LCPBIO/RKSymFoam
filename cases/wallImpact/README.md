# wallImpact: single particles against Wall et al. (1990)

Normal impact of single particles on a wall, to test the `hardSphere` model of
wallAdhesion with nothing else in the way: no flow, no drag, no gravity. The
reference is Table 1 of Wall, John, Wang & Goren (1990), Aerosol Sci. Technol.
12, 926-946, doi:10.1080/02786829008959404: ammonium fluorescein spheres of 2.58,
3.44, 4.90 and 6.89 um on molybdenum, silicon, mica and Tedlar.

    ./run.sh [RKSymProjFoam|RKSymFoam]      a few seconds, both give identical output

Each run fires 801 speeds from 0.02 to 200 m/s (1.2% apart) at each diameter,
with the restitution coefficient that Wall et al. measured for that pair.

## Three sets of coefficients

* shipped: those of cases/particleChannel, which are placeholders
* physical: no fit. Ehat = kappa_p + kappa_s and the surface energy dGamma from
  Table 2, with Hamaker = 12 pi delta0^2 dGamma, such that the van der Waals force
  Hamaker r/(6 delta0^2) is the pull-off force 2 pi r dGamma. C = 0.5; the force
  acting for a full Hertzian contact gives 2.87/6 = 0.478
* calibrated: as physical, with C fitted to the four critical velocities of each
  target. Only the product C Hamaker/delta0^2 Ehat^(2/5) can be determined

## Result

The implementation is right: all 48 critical velocities bracket the closed form of
the criterion. The critical velocities of the model are not:

| target | exponent of d, measured | model | V*/V*_Wall, physical | calibrated | C |
|---|---|---|---|---|---|
| molybdenum | -1.23 | -0.85 | 1.56-2.26 | 0.84-1.21 | 0.237 |
| silicon    | -1.40 | -0.91 | 1.36-2.20 | 0.80-1.29 | 0.265 |
| mica       | -1.59 | -0.86 | 1.10-2.29 | 0.71-1.48 | 0.293 |
| tedlar     | -1.80 | -0.87 | 0.96-2.39 | 0.64-1.60 | 0.309 |

With the shipped coefficients V* is 10 to 50 times too low.

1. Magnitude. Without any fit V* is within a factor 2.4, mostly too high. One
   constant per target brings it to 22% on average.
2. Size dependence. At fixed e the criterion gives V* ~ d^(-5/6) whatever its
   coefficients, so no calibration can reproduce the measured slope. A calibrated
   model deposits too few of the small particles and too many of the large ones,
   and should not be extrapolated beyond the sizes it was fitted to.
3. Rebound. The model loses the adhesion energy, Vr^2 = e^2 (Vi^2 - V*^2), as in the
   paper, and reproduces the measured curves as far as its V* is right. Before this
   was added, particles rebounded with the full e from V* on.

The rebound curves of the paper are compared through its two-parameter fit
(Eq. 1 with Table 1), not through the measured points. V* of the paper is itself an
extrapolation of that fit to zero rebound.

Not tested here: oblique impact, the tangential coefficient mu, the DLVO model.
