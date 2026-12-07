# Runs: tasks 7-13 of the KickAnchored campaign

Everything needed for the main simulations on Snellius: one folder per
task with

| file | does |
|---|---|
| `make_inputs.py` | writes the run directories (one `input.json` each) of a campaign under `$RUNS_ROOT`, its `tasks.txt`, `jobs.json` (time estimate) and `manifest.json` (metadata for collect.py) |
| `collect.py` | reads the finished runs of a campaign, prints the tables, writes CSV files into the campaign and, with `--update-results`, the tables of `RESULTS.md` |
| `README.md` | the physics, the series, the commands |
| `RESULTS.md` | the results file: generated tables between `<!-- auto:...-->` markers, written conclusions around them |

Every MD run follows the same protocol: a model (NO2 or a record of the
toy model generator, `models/generator/seeds.json`), a start state (for
the fluids an AVBMC Monte Carlo state with the equilibrium composition),
SVR (NVT) equilibration, then NVE production without thermostat.

Models are named as in `scripts/kickanchored_model.py`: `no2`, or
`seed:T=1,D=4,B=4` (the generator record of T* = 1, dimer class D = 4,
barrier class B = 4; `rec` marks the recommended record of a class).

## Snellius: once

```bash
git clone <this repository> && cd <repository>/runs
vi config.sh        # ACCOUNT, PARTITION, CORES_PER_JOB, RUNS_ROOT, PYTHON_MODULES
module load $(grep ^PYTHON_MODULES config.sh | cut -d'"' -f2)
./setup.sh          # Rust into $HOME, then the build on a compute node -> $MC_BIN
source config.sh    # exports RUNS_ROOT, MC_BIN and the production time steps
```

**The settings in `config.sh` are not verified** (partition names and
sizes, the minimum allocation, the scratch path, the module names): check
them with `sinfo -s`, `accinfo`, `module spider` and the SURF
documentation before the first submission.

`submit.sh CAMPAIGN` packs the serial runs of a campaign into job-array
elements of `CORES_PER_JOB` cores (`pack.slurm`), with a time limit of
1.5x the estimate; completed runs are skipped, so resubmitting finishes
what is left. A run that fails prints a `FAILED` line in the job output
and leaves `stderr.txt` in its directory.

## Order

1. **Task 7** first: it fixes the production time steps. Write them into
   `NO2_TIME_STEP_FS` and `TOY_TIME_STEP_FS` of `config.sh` (and
   `source config.sh` again) before generating any later campaign.
2. Tasks 8-13 in any order; each MD campaign needs its Monte Carlo
   `states` (or `mc`) campaign to have finished first (the generator
   stops with a message otherwise).
3. `collect.py ... --update-results --plots`, look at the plots, adjust
   the fit windows, write the conclusions in `RESULTS.md`, commit.

| task | folder | campaigns (in order) | runs | core-hours (estimate) |
|---|---|---|---|---|
| 7 NVE validation, dt sweep | task07-nve-validation | task07-prepare, task07-sweep | 10 + 180 | ~2 |
| 8 Kn, Kp, dH, dCp, trimers, R_c | task08-equilibrium | task08-equilibrium, task08-md-from-mc | 102 + 30 | ~45 |
| 9 HMC, ESS against MC and MD | task09-hmc | task09-hmc, task09-hmc-md | 48 + 12 | ~10 |
| 10 stress tensor checks | task10-stress | task10-stress | 27 | ~2 |
| 11 pressure, viscosity | task11-viscosity | task11-states, task11-viscosity | 42 + 53 | ~50 |
| 12 kinetics, matched families | task12-kinetics | task12-states, task12-kinetics | 57 + 57 | ~80 |
| 13 D, lambda, eta | task13-transport | task13-states, task13-transport | 75 + 75 | ~80 |

About 270 core-hours in all with the default series (the estimates come
from the generators' cost model: some 2 us per molecule and MD step on
one rome core, 4 us per MC move); the 1/8-node allocations bill 16 cores
whether used or not, which the packing fills. Longer production
(`--ns` of tasks 12 and 13), more replicas (`--replicas`) or other models
(`--models`) scale the cost linearly.

## Check without the cluster

Every generator has `--test` (tiny runs with the same samplers and the
same directory layout), and `run_local.sh MC JOBS CAMPAIGN` runs a
campaign without Slurm, exactly as `pack.slurm` does:

```bash
cargo build --release
T=/tmp/$USER-test
cd runs/task12-kinetics
python3 make_inputs.py states --test --root $T --replicas 1
../run_local.sh ../../target/release/mc 4 $T/task12-states
python3 make_inputs.py md --test --root $T --replicas 1
../run_local.sh ../../target/release/mc 4 $T/task12-kinetics
python3 collect.py $T/task12-kinetics
```

All seven tasks passed this check end to end (generation, runs,
collection) before the campaign. The numbers of `--test` runs mean
nothing.

## Shared code

| file | contents |
|---|---|
| `config.sh` | Snellius settings and the production time steps |
| `setup.sh`, `build.slurm` | Rust and the optimised build on a compute node |
| `submit.sh`, `pack.slurm`, `run_one.sh` | packing serial runs into array jobs; skip completed runs; SIGUSR1 to `mc` 10 minutes before the limit |
| `run_local.sh` | the same without Slurm |
| `lib/common.py` | models, unit constants, MD and MC input builders, the cost model, `Campaign` |
| `lib/states.py` | hand-built two-rod start states (task 7) |
| `lib/analysis.py` | readers, block averages, autocorrelations, Green-Kubo, fits, reduced units |
| `lib/results.py` | Markdown tables and the update of the `RESULTS.md` blocks |
