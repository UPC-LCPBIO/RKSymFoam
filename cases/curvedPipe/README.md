# Fully developed laminar flow in a curved pipe

Validation of the secondary (Dean) flow produced by `RKSymFoam` and
`RKSymProjFoam` in a curved geometry. The straight-channel cases
(`womersleyChannel`, `channel180`) and the Taylor-Green case do not exercise
curvature, and `bend90` has no independent reference for its flow field, so this
case fills that gap.

A straight O-grid pipe is meshed with `blockMesh` and its points are then bent
onto a torus arc, the same construction `bend90` uses. The arc spans 270 degrees,
which leaves the flow fully developed over a long measurement window. The
geometry matches `bend90`: pipe radius `R = 1.975 mm`, curvature ratio
`R0 = Rc/R = 5.7`, so the curvature is `delta = 1/R0 = 0.175`.

## Running

    ./run.sh [Re] [level] [solver]        # defaults: 1000, 0.7, RKSymProjFoam
    python3 compare.py .

`level` scales the mesh: 0.7 gives 28,938 cells, 1.0 gives 87,580. The time
integration uses `DIRK2`, which is fully implicit, so a large time step reaches
steady state in a few hundred steps rather than resolving the transient.

## Result

Fanning friction factor over 120-220 degrees of arc, by a least-squares fit of
mean cross-sectional pressure against arc length, against Ito's (1959) laminar
correlation `f_c/f_s = 21.5 De/(1.56 + log10 De)^5.73`:

| Re   | De    | cells  | f_c/f_s computed | Ito   | difference |
|------|-------|--------|------------------|-------|------------|
| 500  | 209.4 | 28,938 | 2.067            | 1.900 | +8.8 %     |
| 1000 | 418.9 | 28,938 | 2.723            | 2.477 | +9.9 %     |
| 1500 | 628.3 | 28,938 | 3.167            | 2.934 | +7.9 %     |
| 1000 | 418.9 | 87,580 | 2.687            | 2.477 | +8.5 %     |

The offset is systematic, between +8 % and +10 % over a threefold range of Dean
number, and it is not a numerical artefact of the measurement:

- the pressure-against-arc-length fit has a residual of about 1 % of the drop;
- moving the fit window over 110-230 degrees changes the ratio by under 0.03;
- halving the run time changes it by 0.09 % (2.6975 against 2.6999), so it is
  converged in time;
- tripling the cell count changes it by 1.3 %, and moves it slightly toward Ito.

The axial-velocity peak starts at the pipe centre, migrates outward to +0.77 R
by 90 degrees and holds there through 210 degrees, which is the expected Dean
signature and confirms the flow is developed inside the measurement window. It
falls back to +0.70 R at 240 degrees, so the outlet makes itself felt roughly 30
degrees upstream; the window stops at 220 degrees for that reason.

## How much the comparison is worth

Ito's correlation is a function of the Dean number alone. Canton, Orlu and
Schlatter (2017, *Int. J. Heat Fluid Flow* **66**, 95-107,
doi:10.1016/j.ijheatfluidflow.2017.05.014) computed over 110,000 laminar
toroidal-pipe solutions across the whole curvature range and found that beyond
very low curvature no flow feature scales on the Dean number alone, the friction
factor included, and that predicting `f` from `De` alone carries an uncertainty
of between 17 % and 340 %. This case has `delta = 0.175`, which is strongly
curved.

So agreement within 10 %, holding its shape across De = 209 to 628, is better
than the correlation's own stated reliability, and it rules out a gross error in
the curved-geometry flow. It does not settle anything at the 10 % level. Doing
that needs Canton et al.'s own data at this curvature, which has not been
obtained; that paper is paywalled and its results are reported graphically.

## Not checked

- Any reference other than Ito. In particular the secondary-flow *structure* has
  been checked only qualitatively, through the axial-peak position.
- `RKSymFoam` on this case. Only `RKSymProjFoam` has been run; the two are known
  to agree bitwise for explicit schemes, but `DIRK2` is implicit.
- Sensitivity to the straight inlet and outlet lengths, both 1 D here.
