# Task 9: the constrained hybrid Monte Carlo

The hybrid move of the rods (`HybridMC` in a Monte Carlo system;
src/moves/molecule_mc/hybrid.rs) follows the roadmap's algorithm: bead
velocities drawn Maxwell-Boltzmann and projected onto the rod
constraints (mass-weighted), the centre-of-mass velocity removed,
H0 = U + K (rotation included), exactly `FixedSteps` RATTLE steps (or a
length drawn from 1..`MaximumSteps`, the original mode), acceptance
min(1, exp(-beta dH)), and on rejection the full configuration with its
images restored and the forces, virials and lists invalidated. The time
step is tuned towards 65% acceptance in the equilibration only.

Checked by the unit tests (`cargo test --release molecule_mc`): forward
and reverse recovery of a trajectory, the velocity constraints, exact
rollback, the free rotor, the sampling of a small system against exact
averages and against the local moves.

This campaign compares the sampling, per model and density (N = 256,
3 seeds):

| method | moves |
|---|---|
| local | translations, rotations, reorientations, AVBMC |
| hmc100 | local + HybridMC, FixedSteps 100 |
| hmcmax100 | local + HybridMC, MaximumSteps 100 |
| hmconly | HybridMC FixedSteps 100 + AVBMC |
| nvtmd | NVT MD (SVR) from the final state of `local` |

The hybrid chain is not physical time: use it only to equilibrate and
start physical MD, never for rates, diffusion or Green-Kubo transport.

## Run

```bash
cd runs/task09-hmc
python3 make_inputs.py
../submit.sh $RUNS_ROOT/task09-hmc
# when it has finished:
python3 make_inputs.py md
../submit.sh $RUNS_ROOT/task09-hmc-md
python3 collect.py $RUNS_ROOT/task09-hmc --update-results
```

About 10 core-hours for the default models (set the MD time step in
config.sh from task 7 first: it is the initial hybrid step).

## Check without the cluster

```bash
T=/tmp/$USER-t09; MC=../../target/release/mc
python3 make_inputs.py --test --root $T && ../run_local.sh $MC 4 $T/task09-hmc
python3 make_inputs.py md --test --root $T && ../run_local.sh $MC 4 $T/task09-hmc-md
python3 collect.py $T/task09-hmc
```
