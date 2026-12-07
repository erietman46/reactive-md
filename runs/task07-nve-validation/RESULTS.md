# Task 7 results: NVE validation and the time step

**Status: not yet run.** The tables between the `auto` markers are written
by `collect.py --update-results` from the sweep campaign; the text outside
them is to be written when the numbers are in.

Model family | justified dt* | dt (fs) | used in config.sh
---|---|---|---
NO2 baseline | (pending) | (pending) | `NO2_TIME_STEP_FS`
generator toys | (pending) | (pending) | `TOY_TIME_STEP_FS`

## Criteria

A time step passes a system when the run completed and, over the same
physical duration for every step (20 ps for the two-molecule systems,
100 ps for the fluids):

- rms e_E <= 1e-3 and |drift of e_E| <= 1e-3 per ns, with
  e_E(t) = (E(t) - E(0)) / (N epsilon);
- |P_tot| / sqrt(N m kT) <= 1e-8 (the momentum is zero after the start and
  never removed again);
- the largest rod-length residual | |D|/2l - 1 | and rod-velocity residual
  |D.u|/|D| <= 1e-8;
- for the isolated two-molecule systems the change of the angular momentum
  |L - L0| / sqrt(I kT) is reported (conserved until a molecule meets an
  image).

The justified step of a model is the largest dt* that passes every system
and below which every step passes; rms e_E must fall as dt^2 on refinement
(the convergence order column).

## Time steps

<!-- auto:timesteps:begin -->
(pending: `python3 collect.py $RUNS_ROOT/task07-sweep --update-results --plots`)
<!-- auto:timesteps:end -->

## The sweep

<!-- auto:sweep:begin -->
(pending)
<!-- auto:sweep:end -->

## Plots

`collect.py --plots` writes, for the justified step of every model and
system, the kinetic, potential and total energy, e_E, and the momentum,
angular momentum and constraint residuals against time, and rms e_E
against dt* per model, to `$RUNS_ROOT/task07-sweep/plots/`. Copy the ones
the report needs into this directory.

## Conclusions

(to be written)
