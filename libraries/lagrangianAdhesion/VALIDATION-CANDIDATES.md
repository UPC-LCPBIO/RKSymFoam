# Experiments for validating the adhesion models

Reference data for `hardSphere` and `DLVO`, collected after the `cases/bend90`
exercise showed that Pui et al. (1987) cannot test either model.

Two papers have now been read in full and are the basis of what follows:
Wall, John, Wang & Goren (1990) and Johnson & Tong (2006). The rest are
marked where they are cited.

## Why the bend was the wrong test

Pui's aerosol is oleic-acid-tagged liquid droplets. A liquid droplet that
touches the wall stays there, so the sticking criterion never fires: every
wall contact is a deposition whatever the model says. Switching adhesion on
and off changes nothing. The 10-point discrepancy we chased is a near-wall
transport problem, not an adhesion problem.

A useful adhesion test needs **solid** particles under conditions where a
measurable fraction of wall contacts does *not* result in deposition.

---

## 1. `hardSphere` — Wall et al. (1990)

[Wall, John, Wang & Goren 1990](https://doi.org/10.1080/02786829008959404),
*Aerosol Sci. Technol.* **12**:926-946.

**This is a tabulated dataset, not a figure to digitise.** Table 1 gives, for
four target materials at four particle diameters: the fitted adhesion energy,
the coefficient of restitution, the critical velocity for rebound, and the
critical energy. Transcribed in `reference-data/wall1990-table1.csv`;
Table 2's Rogers-Reed fitting parameters in `wall1990-table2.csv`.

**What was measured.** Incoming and rebounding velocities by laser Doppler
velocimetry, as close as 10 um from the surface to minimise extrapolation to
the values at impact. Solid monodisperse ammonium fluorescein spheres
(density 1350 kg/m3, diameters accurate to +/-1%) at 2.58, 3.44, 4.90 and
6.89 um, plus a 0.516 um tracer used to establish the flow field. Targets:
polished molybdenum and silicon, cleaved muscovite mica, and Tedlar (a
deformable fluorocarbon polymer). Impact velocities 1 to 100 m/s. Second
bounces were used to reach the lowest velocities.

**What it constrains.** At low velocity (< 20 m/s) the velocity ratio depends
on target material through the adhesion surface energy; above ~40 m/s it does
not, because plastic deformation in the particle dominates and the particle
has a lower elastic yield limit than molybdenum, silicon or mica. Critical
velocities run 1.07-3.55 m/s on molybdenum and 1.64-9.60 m/s on Tedlar.
Auxiliary experiments with a Po-210 discharge source on mica, and with a
gold-coated Tedlar target, showed no significant electrostatic contribution
to adhesion -- so the model does not need an electrostatic term here.

### Two caveats that bound what this can validate

**(a) Normal incidence only.** Every impact in this paper is normal to the
surface. The paper itself notes that Wang and John (1988) found bounce can
occur at smaller impact angles even when the normal velocity component is
below the critical velocity for 90-degree bounce. So Table 1 validates the
normal-impact criterion and says nothing about the oblique behaviour that
dominates in a bend or a vessel. [Konstandopoulos
2006](https://doi.org/10.1016/j.jaerosci.2005.05.019) (not read in full)
extends the criterion to oblique impact and is the companion to read.

**(b) The adhesion surface energy is a fit, not a prediction.** This is the
important one. Fitting the Rogers & Reed elastic-plastic model to the data
required surface energies of 0.34 and 0.38 J/m2 for molybdenum and silicon
(Table 2), whereas dispersive surface energies give 0.13-0.17 J/m2 for these two.
For mica the fitted 0.28 J/m2 agrees with direct measurements. The paper
states the discrepancy plainly and concludes that the particle size
dependence can be fitted by the Rogers and Reed theory, consistent with a
contribution to particle adhesion from both plastic deformation and surface
energy, but that the required surface energy parameter is considerably
higher than expected -- and that there is currently no comprehensive theory
for particle impact which incorporates all the components of energy loss.
It also reports that the Fichman and Pnueli model greatly underestimates the
critical velocity and its particle-size dependence, even with its equations
corrected.

Consequence for us: a momentum/impulse adhesion model reproducing a
deposition dataset is a **fit with a tuned surface energy**, not a prediction
from independently measured material properties. Worth saying so in any paper
that uses one.

### Done: cases/wallImpact

The implementation reproduces its own criterion, but the model does not reproduce
Table 1: V* ~ d^(-5/6) for any coefficients, against a measured d^(-1.23) to
d^(-1.80). The rebound has since been corrected for the energy lost to adhesion.

---

## 2. `DLVO` — Johnson & Tong (2006), and a warning

[Johnson & Tong 2006](https://doi.org/10.1021/es060450c),
*Environ. Sci. Technol.* **40**:5015-5021.

Impinging jet, fully specified geometry: suspension injected downward through
a 1 mm i.d. capillary onto a transparent glass or quartz substratum 1 mm away,
with four 0.5 mm i.d. outlets 12.5 mm from the inlet. Carboxylate-modified
polystyrene latex microspheres at 0.2, 0.5, 1.0 and 2.0 um. Flow rates 0.01,
0.03 and 0.05 mL/min, i.e. jet velocities 2.12e-4 to 1.06e-3 m/s. pH 6.72
(MOPS buffer), 22 C. Deposition counted directly by total internal reflection
fluorescence microscopy over a 450 x 336 um window, the evanescent field
reaching under ~150 nm. 42 experiments in all.

### The warning: Figure 2 is not a DLVO validation

With an energy barrier present (0.05 M NaCl), the calculated DLVO barriers
are 102, 423, 1176 and 2655 kT for the 0.2, 0.5, 1.0 and 2.0 um spheres.
Classical DLVO therefore predicts **no deposition at all** -- and the paper's
own simulations confirm it: simulated deposition fluxes to a like-charged
impinging surface were zero under the experimental conditions, insensitive to
the zeta potentials wherever the resulting barrier exceeded several tens of
kT. Yet deposition is observed for all four sizes. The paper concludes that
the observed deposition cannot be explained without local features that
reduce or eliminate the energy barrier, and reproduces the measurements only
by adding ~3e6 randomly distributed 35 nm "hetero domains" to the surface.

So fitting our `DLVO` model to Figure 2 would not validate DLVO. It would be
validating a surface-heterogeneity model wearing a DLVO coat. Any agreement
would come from the heterogeneity parameters, which are unconstrained.

### Figure 1 *is* the validation target

In the **absence** of a barrier (favourable deposition, achieved either with
amine-functionalised spheres at 0.001 M or at pH 2 and 0.05 M), the
measurements are absolute deposition fluxes, ~1e-8 to 1e-6 m/s, for four
sizes x three velocities x two substrata. The paper reports that the observed
increase of deposition flux with fluid velocity was well matched by
simulations including electric double layer, van der Waals, gravity,
diffusion and fluid drag, and -- the useful part -- that the **observed
minimum deposition flux at 1 um diameter was also well matched**, this
minimum being explained by the interplay of diffusion, settling and fluid
drag forces.

That non-monotonic size dependence is a genuinely sharp test, and it is a
test of exactly the machinery that `bend90` left ambiguous: near-wall
transport with hydrodynamic retardation. Note the authors thank a colleague
for help developing the hydrodynamic retardation functions -- they had to
solve the same lubrication problem `LubricationForce` ran into, and the
dataset is sensitive to getting it right.

Also convenient: re-entrainment was negligible, even when the fluid velocity
was raised by a factor of 200 after deposition. So "stick means stick" and
no detachment model is needed.

### Done: cases/impingingJet

The transport agrees with a separate solution within 1-2%, and reproduces the minimum
at 1 um. The measured fluxes are higher by 1.67 on average. The dataset is a less
sharp test of the near-wall hydrodynamics than expected above: that difference, which
the paper's own simulation shows too, is as large as the whole effect of the wall.

---

## Others not yet read

- [Dahneke 1971](https://doi.org/10.1016/0021-9797%2871%2990302-X) and
  [Dahneke 1975](https://doi.org/10.1016/0021-9797%2875%2990083-1)
  (neither read in full) -- the original critical-velocity theory and
  latex-sphere bounce measurements, the criterion `hardSphere` descends from.
- [Kvasnak, Ahmadi, Bayer & Gaynes 1993](https://doi.org/10.1016/0021-8502%2893%2990047-D)
  (not read in full) -- deposition rate in a horizontal turbulent channel,
  irregular dust particles, deposition velocity vs relaxation time. The
  system-level dry case, used by
  [Almohammed & Breuer 2016](https://doi.org/10.1016/j.ijmultiphaseflow.2016.06.013)
  (not read in full) to validate a momentum-based adhesion model of the same
  family as ours. Caveats: irregular particles; horizontal, so gravitational
  settling contributes.
- [Adamczyk & Weroński 1999](https://doi.org/10.1016/S0001-8686%2899%2900009-3)
  (not read in full) -- review confronting DLVO with impinging-jet and
  packed-bed data; the place to look for further datasets.
- [Elimelech & O'Melia 1990](https://doi.org/10.1021/es00080a012)
  (not read in full) -- packed-bed attachment efficiency vs ionic strength.
- [Meinders, Noordmans & Busscher 1992](https://doi.org/10.1016/0021-9797%2892%2990026-I)
  (not read in full) -- parallel-plate flow chamber, in-situ adsorption and
  desorption rates.

## Order of work

1. Wall Table 1, single-particle normal impact. Done, see cases/wallImpact.
2. (Done, cases/impingingJet) Johnson & Tong Figure 1, favourable deposition. Tests the
   near-wall transport and the lubrication treatment, with no adhesion model
   in the way.
3. Konstandopoulos oblique criterion, if bends matter.
4. Only then a barrier case, with heterogeneity acknowledged.
