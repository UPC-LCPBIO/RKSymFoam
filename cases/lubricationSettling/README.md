# Lubrication force: settling onto a wall

Verification of `lubrication` in `libraries/lagrangianAdhesion`. A 10 um particle
is released 200 um above a wall in still air and settles under gravity. The
quasi-steady balance against Brenner's near-wall normal resistance gives

    v(h) = v_t h/(h + a)

with `h` the gap from the particle surface to the wall and `a` the radius, so

    h + a ln h = h0 + a ln h0 - v_t t

The particle approaches the wall ever more slowly and never deposits: its surface
reaches the wall asymptotically, at centroid height `y = a`.

Run `./run.sh 1` for the force and `./run.sh 0` without it.

## Result

Trajectory against the analytic solution: maximum error **1.88 %** over 41
samples with gap > 0.2a. Without the force the particle deposits at t = 0.082 s;
with it the centroid settles at 4.79 um against a 5.00 um radius.

The mesh has 100 um cells and the particle is 10 um, so this also tests the
sub-cell gap reconstruction: a model reading only the cell-centre wall distance
would see nothing here.

The early samples sit about 0.7 um above the free-settling line in both runs.
That is the start-up transient from rest, worth `v_t tau = 0.72 um`, which the
analytic comparison does not include.

## Note on the cutoff

`minGap` is 1 nm here, which is below the validity of continuum lubrication but
makes the test a clean comparison against the continuum solution. In air the
continuum breaks down near the mean free path, about 68 nm, and that is the value
to use for a real case; it caps the enhancement at a/h ~ 50 for a 7 um particle.
