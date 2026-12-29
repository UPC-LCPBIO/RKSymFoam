# Experiments for validating the adhesion models

Candidate reference data for `hardSphere` and `DLVO`, collected after the
`cases/bend90` exercise showed that Pui et al. (1987) cannot test either model.

## Why the bend was the wrong test

Pui's aerosol is oleic-acid-tagged liquid droplets. A liquid droplet that
touches the wall stays there, so the sticking criterion never fires: every
wall contact is a deposition whatever the model says. Switching adhesion on
and off changes nothing. The 10-point discrepancy we chased is a
near-wall-transport problem, not an adhesion problem.

A useful adhesion test needs **solid** particles under conditions where a
measurable fraction of wall contacts does *not* result in deposition.

## Two kinds of data, and the order to use them

1. **Single-particle impact.** Incident and rebound velocity measured
   directly, giving the restitution coefficient or the critical sticking
   velocity. No flow solver stands between the model and the measurement, so
   a disagreement is the model's. This is the first test.
2. **System-level deposition.** Deposition rate or efficiency against a
   control parameter, with the criterion embedded in the Lagrangian solver.
   Necessary, but convolved with the turbulence and near-wall modelling —
   exactly the ambiguity that made `bend90` unresolvable.

## For the hard-sphere (momentum/impulse) model — dry aerosol

- **[Wall, John, Wang & Goren 1990](https://doi.org/10.1080/02786829008959404)**
  (not read in full). The canonical dataset. Incoming and rebounding
  velocities measured by laser Doppler velocimetry within several particle
  diameters of the surface; monodisperse ammonium fluorescein spheres
  2.6–6.9 µm; targets polished molybdenum and silicon, cleaved mica, and a
  fluorocarbon polymer; normal impacts from ~1 m/s (near the bounce
  threshold) to 100 m/s (well into plastic damage). Yields restitution
  coefficient against incident normal velocity — precisely the curve a
  momentum-based adhesion model predicts. Widely reused as the benchmark
  (e.g. Kim & Dunn, *J. Aerosol Sci.* **38** (2007) 532–549). Normal impacts
  only.

- **[Dahneke 1971](https://doi.org/10.1016/0021-9797%2871%2990302-X)** and
  **[Dahneke 1975](https://doi.org/10.1016/0021-9797%2875%2990083-1)**
  (not read in full). The original critical-approach-velocity theory and
  bounce measurements on ~1.3 µm polystyrene latex spheres against quartz.
  Smaller and older than Wall's, but it is the criterion our `hardSphere`
  model descends from, and it is still the second curve people plot.

- **[Konstandopoulos 2006](https://doi.org/10.1016/j.jaerosci.2005.05.019)**
  (not read in full). Extends the sticking/rebound criterion to oblique
  impact, including the critical impact angle. Relevant because in a bend or
  a vessel almost no impact is normal, and the two experiments above are
  normal-incidence only.

- **[Kvasnak, Ahmadi, Bayer & Gaynes 1993](https://doi.org/10.1016/0021-8502%2893%2990047-D)**
  (not read in full). Deposition rate in a horizontal turbulent channel
  (duct 15 cm wide, 2.5 cm high), irregularly shaped dust particles.
  Deposition velocity against particle relaxation time.

  This is the system-level case that
  **[Almohammed & Breuer 2016](https://doi.org/10.1016/j.ijmultiphaseflow.2016.06.013)**
  (not read in full) used to validate a momentum-based particle–wall
  adhesion model — the same family as our `hardSphere`, with the adhesive
  impulse built from the compression and restitution intervals, and a
  sticking/sliding distinction after impact. They compare against Kvasnak's
  data, against the energy-based model of Fan & Ahmadi (1993), and against
  Wood's (1981) empirical correlation. So unlike Pui, there is a published
  computational result in the same regime to check against.

  Caveats: the particles are irregular rather than spherical, and in a
  *horizontal* duct gravitational settling contributes to floor deposition
  (Kvasnak & Ahmadi 1996 added a correction for it). A vertical channel
  removes that but also removes part of the deposition signal.

## For the DLVO model — liquid, and the family relevant to ADHERE

The decisive advantage here: **ionic strength tunes the energy barrier over
orders of magnitude while leaving the hydrodynamics unchanged.** That
isolates the quantity the model actually computes, which a deposition-vs-Stokes
curve never does. Reported attachment efficiencies range from ~0.02 at a few
mM to ~0.7 at a few hundred mM — a two-decade swing from one knob.

- **[Elimelech & O'Melia 1990](https://doi.org/10.1021/es00080a012)**
  (not read in full). Packed-bed columns of monodisperse spheres; attachment
  efficiency against ionic strength. The reference point for the deviation
  of measured attachment from DLVO-predicted barriers.

- **[Adamczyk & Weroński 1999](https://doi.org/10.1016/S0001-8686%2899%2900009-3)**
  (not read in full). Review confronting DLVO theory with impinging-jet cells
  and packed-bed columns of monodisperse spheres. The right entry point:
  it collects the datasets and states where the theory fails.

- **[Johnson & Tong 2006](https://doi.org/10.1021/es060450c)**
  (not read in full). Impinging jet with carboxylate microspheres over NaCl
  0.001–0.1 M, with direct (evanescent-field) observation of deposition, and
  — note — explicit treatment of fluid drag and hydrodynamic retardation near
  the surface. That is the same lubrication problem `LubricationForce` ran
  into, addressed by people who had to get it right to interpret their own
  data.

- **[Meinders, Noordmans & Busscher 1992](https://doi.org/10.1016/0021-9797%2892%2990026-I)**
  (not read in full). Parallel-plate flow chamber with a phase-contrast
  microscope, giving adsorption *and* desorption rates in situ as functions
  of time, with clear trends in ionic strength and flow rate. Time-resolved
  rather than endpoint, so it also tests detachment.

## Suggested order

1. **Wall et al. 1990** — restitution vs impact velocity, no flow solver in
   the loop. A unit test for `hardSphere`, runnable as a single-particle
   impact case.
2. **Kvasnak 1993 / Almohammed & Breuer 2016** — the dry system-level case,
   with a published computational comparison in the same regime.
3. **An impinging-jet ionic-strength sweep** (Johnson & Tong, or a dataset
   from Adamczyk's review) for `DLVO`.

For ADHERE the impinging jet is the best geometry to build: stagnation-point
flow is axisymmetric with an analytic near-wall solution, so a 2D
axisymmetric mesh is cheap and the flow field is not in question — and the
only thing varying across the dataset is the energy barrier.
