# Runs: the campaigns of the KickAnchored and the PatchyLJ rods

Everything needed for the main simulations on a Slurm cluster (DelftBlue
or HAL, the profiles of `config.sh`), one folder per pair potential:

| folder | potential | campaigns |
|---|---|---|
| `kickanchored/` | KickAnchored (the controlled-barrier anchor model, `models/controlled_barrier`) | tasks 7-14, stages 1-3, `full.sh`, `pilots.sh`, `report/`; campaigns in `$RUNS_ROOT` |
| `patchylj/` | PatchyLJ (the patchy Lennard-Jones toys, `models/patchy_lj`) | task 7 and stage 1 again, `full.sh`; campaigns in `$RUNS_ROOT/patchylj` |

Both use the shared scripts here: `config.sh`, `setup.sh`,
`build.slurm`, `submit.sh`, `pack.slurm`, `run_one.sh`, `run_local.sh`,
`check_phase.py` and `lib/` (the model and input builders take a
`patchy:D=4,B=3` model as well as a KickAnchored one). The PatchyLJ
reruns are described in `patchylj/README.md`, which starts with an
important note on the K of its table. The rest of this file is about the
KickAnchored campaigns (`kickanchored/`).

## The KickAnchored campaigns

One folder per task in `kickanchored/`, with

| file | does |
|---|---|
| `make_inputs.py` | writes the run directories (one `input.json` each) of a campaign under `$RUNS_ROOT`, its `tasks.txt`, `jobs.json` (time estimate) and `manifest.json` (metadata for collect.py) |
| `collect.py` | reads the finished runs of a campaign, prints the tables, writes CSV files into the campaign and, with `--update-results`, the tables of `RESULTS.md` |
| `README.md` | the physics, the series, the commands |
| `RESULTS.md` | the results file: generated tables between `<!-- auto:...-->` markers, written conclusions around them |

Every MD run follows the same protocol: a model (the controlled-barrier
NO2 model or one of the toys of `models/controlled_barrier/`), a
start state (for the fluids an AVBMC Monte Carlo state with the
equilibrium composition), SVR (NVT) equilibration, then NVE (or NVT)
production. The three simulation methods are AVBMC Monte Carlo (NVT),
NVT MD (SVR) and NVE MD; task 9 checks that they agree.

Models are named as in `scripts/kickanchored_model.py`: `no2`,
`toy:D=4,B=3` (well depth D = 1, 1.5, ... 10 and barrier B = 2, ... 10 in
k_B T* at the design temperature T* = 1 = 262.17 K), or your own axis
profile `knots:FILE.csv` (97 knots in the format of
`models/controlled_barrier/NO2_Uaxis_knots.csv`). Toy selections for the
table-wide series: `all` (171 toys), `D=4` (a row), `B=3` (a column).
The toys with B = 1 are left out of every campaign: their shelf contacts
are not chemical bonds, and the generators stop on one (`lib/common.py`).
The model table itself still has them.

## Pilots first

Every generator takes `--pilot`: the same runs with at most 128 molecules,
one replica and a tenth of the length (at most 20000 steps or cycles per
stage; the kinetics and transport pilots a tenth of the NVE time), written
to `<campaign>-pilot`. The pilot numbers are real but rough: they check
the model, the time step, the samplers, the fit windows and the cost per
run before the production. `collect.py --update-results` on a pilot
campaign writes separate `*-pilot` blocks into `RESULTS.md`, never the
production ones.

`kickanchored/pilots.sh` runs every pilot campaign (tasks 7-14, stages 1-3) in three
rounds, each needing the round before it to have finished:
`./pilots.sh a`, then `./pilots.sh b`, then `./pilots.sh c`, with
`./pilots.sh status` (completed runs per pilot campaign, the queue) in
between.

Or all three rounds in one job, which needs no waiting in between:
`cd kickanchored && sbatch pilots.slurm` (24 cores of compute-p1, about an hour for some
10 core-hours of pilots; resubmit to finish what a time limit left).

## After the pilots: task 7, stage 1 and stage 2 in full

`kickanchored/full.sh` runs the next full campaigns (no `--pilot`) in two rounds:
- **Task 7:** the full time-step sweep (20 ps isolated systems, 100 ps
  fluids).
- **Stage 1:** the final toy screening, D = 4 and 6 × B = 3, 4, 5, 6, 7, 10
  at N = 256, and the N = 1024 check.
- **Stage 2:** the MD validation at the four points of the stage 1 pilot
  (D = 4 at ρ* = 0.02, D = 6 at ρ* = 0.01, B = 5 and 7), with the
  composition series `mclong`, `starts` and `relax`.

`./full.sh submit` (from `runs/kickanchored`) sends two jobs of `full.slurm`:

| job | runs | when |
|---|---|---|
| round a | Monte Carlo: about 27 core-hours | 24 cores, about 1 h |
| round b | MD: about 71 core-hours | 8 cores, about 12 h (the N = 4096 runs) |

Round b starts when round a has ended. Each job collects at its end:
`RESULTS.md`, `screening_database.json` and `validation.json`.
`./full.sh status` shows the progress.

**Done (December 2026):** task 7 fixed the production time steps (NO2
0.214 fs, toys with D >= 4 0.85 fs, in `config.sh`), and stage 1 selected
D = 4 at rho* = 0.015 and D = 6 at rho* = 0.0075 (T* = 1, B = 3-10; in
`stage1-screening/screening_database.json`). The conclusions and figures
are in `report/task7_stage1_report.pdf` (`python3
report/task7_stage1_report.py`). The stage 2 run of `full.sh` used the
pilot points; the next stage 2 runs at the final densities, which the
stage 2 generator reads from the database when no `--points` are given.

**Stage 2 follow-up:** `./full.sh submit-s2` sends rounds s2a (Monte
Carlo, 24 cores, at most 4 h) and s2b (MD, 24 cores, about 13 h), s2b
after s2a. They run the MC-MD composition test from both sides at the
four December points, and every stage 2 series at the final stage 1
points; the end of s2b collects (`./full.sh collect-s2`):
`stage2-validation/validation.json` (final points, for stage 3) and
`validation-composition.json` (the December points). See
`stage2-validation/RESULTS.md`, Conclusions, for why.

## HAL (hal9000): once

`config.sh` has a second profile for the HAL9000 cluster: Ubuntu 24.04,
Slurm, no modules or account, jobs up to 168 h.
- **Campaigns:** `submit.sh` sends each as job arrays to the `serial`
  queue, one run per core and element.
- **Rounds:** `full.sh` sends its rounds to one 28-core `parallel-28`
  node, with three times DelftBlue's time limits.
- **Build:** for AVX2 (`x86-64-v3`, the nodes differ), and every job asks
  for AVX2 nodes (`--constraint=AVX2`).
- **Data:** the runs go to `$HOME/kickanchored` (the PatchyLJ ones to
  `$HOME/kickanchored/patchylj`).
- **Python:** numpy (and matplotlib) come from a virtual environment that
  `setup.sh` makes.

```bash
echo 'export CLUSTER=hal' >> ~/.bashrc && source ~/.bashrc   # the jobs inherit it
git clone https://github.com/erietman46/reactive-md.git && cd reactive-md/runs
sinf; df -h ~                                                 # partitions, AVX2 feature, space
./setup.sh                                                    # Rust, the build, the Python environment
```

Not verified on HAL yet:
- the feature name `AVX2` (see `sinf`);
- whether `parallel-28` and `parallel-short` accept `--cpus-per-task`
  and `--mem-per-cpu=2G`;
- the space in `$HOME`.

Edit the hal profile of `config.sh` if any of these differ. A campaign
that needs Monte Carlo states made on DelftBlue needs them copied over:
the stage 2 composition collect, for example, skips with a message.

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
   (Done: NO2 0.214 fs, toys with D >= 4 0.85 fs.)
2. Tasks 8-13 in any order; each MD campaign needs its Monte Carlo
   `states` (or `mc`) campaign to have finished first (the generator
   stops with a message otherwise).
3. `collect.py ... --update-results --plots`, look at the plots, adjust
   the fit windows, write the conclusions in `RESULTS.md`, commit.

| task | folder | campaigns (in order) | runs | core-hours (estimate) |
|---|---|---|---|---|
| 7 NVE validation, dt sweep | task07-nve-validation | task07-prepare, task07-sweep | 8 + 144 | ~2 |
| 8 Kn, Kp, dH, dCp, trimers, R_c | task08-equilibrium | task08-equilibrium, task08-md-from-mc | 102 + 30 | ~45 |
| 9 AVBMC MC, NVT MD, NVE MD: agreement and ESS | task09-sampling | task09-sampling, task09-sampling-md | 24 + 24 | ~8 |
| 10 stress tensor checks | task10-stress | task10-stress | 27 | ~2 |
| 11 pressure, viscosity | task11-viscosity | task11-states, task11-viscosity | 42 + 53 | ~50 |
| 12 kinetics, matched families | task12-kinetics | task12-states, task12-kinetics | 63 + 63 | ~95 |
| 13 D, lambda, eta | task13-transport | task13-states, task13-transport | 69 + 69 | ~85 |
| 13 the toy table: transport over (D, B) | task13-transport | task13-states, task13-toys (`--series toys --toys all`) | 342 + 342 | ~315 |
| 8 the toy table: K against the generator | task08-equilibrium | task08-equilibrium (`--series toy-table`) | 513 | ~45 |

## Stages 1-3: controlled single-phase transport experiments

The next campaign moves from potential development to controlled
transport experiments. Each stage feeds the next through a committed
file:

| stage | folder | campaigns (in order) | runs | core-hours (estimate) | writes |
|---|---|---|---|---|---|
| 1 MC phase and equilibrium screening | stage1-screening | stage1-grid; stage1-size, -distance, -hot, -minimum | 72; 36 + 36 + 72 + 12 | ~30 | `screening_database.json`: the homogeneous, matched-equilibrium densities |
| 2 MD validation (8 checks) | stage2-validation | stage2-states; stage2-md, -nvt, -dt, -size | 16; 12 + 8 + 12 + 6 | ~70 | `validation.json`: dt, N, replicas, ns, fit window |
| 3 reactive transport production | stage3-production | stage3-states; stage3-md, -frozen, -size | 120; 75 + 15 + 30 | ~260 | `production.json`, plots vs B and tau_r |

All three use the chemical bond criterion (`Clusters.BondEnergy`, a
pair inside R_c whose KickAnchored energy is below −3 ε). They also use
the two-body predictions of `scripts/pair_integrals.py`: K, B2_nb,
dH_diss, and the higher-temperature refit. Every generator has
`--pilot` and `--test`. The order:

```bash
cd runs/kickanchored/stage1-screening && python3 make_inputs.py --pilot      # then the full series, collect, commit
cd ../stage2-validation && python3 make_inputs.py states --pilot # then md nvt dt size, collect, commit
cd ../stage3-production && python3 make_inputs.py states --pilot # then md frozen size, collect
```

The pilots: 10 to 190 runs per campaign, minutes each (one to a few
core-hours per campaign).

About 300 core-hours in all with the default series (the toy-table series on top) (the estimates come
from the generators' cost model: some 2 us per molecule and MD step on
one rome core, 4 us per MC move); the 1/8-node allocations bill 16 cores
whether used or not, which the packing fills. Longer production
(`--ns` of tasks 12 and 13), more replicas (`--replicas`) or other models
(`--models`) scale the cost linearly.

## Check without the cluster

Every generator has `--test` (tiny runs with the same samplers and the
same directory layout: numbers meaningless, unlike `--pilot`), and
`run_local.sh MC JOBS CAMPAIGN` runs a campaign without Slurm, exactly as
`pack.slurm` does:

```bash
cargo build --release
T=/tmp/$USER-test
cd runs/kickanchored/task12-kinetics
python3 make_inputs.py states --test --root $T --replicas 1
../../run_local.sh ../../../target/release/mc 4 $T/task12-states
python3 make_inputs.py md --test --root $T --replicas 1
../../run_local.sh ../../../target/release/mc 4 $T/task12-kinetics
python3 collect.py $T/task12-kinetics
```

All seven tasks passed this check end to end (generation, runs,
collection) with the controlled-barrier potential. In the task-7 check
the energy drift scaled as dt^2 for NO2 and the four toys, and only the
largest step (dt* = 0.005, 8.6 fs) blew up. Apart from that, the numbers
of `--test` runs mean nothing.

## Shared code

| file | contents |
|---|---|
| `config.sh` | the cluster profiles (DelftBlue, HAL) and the production time steps (NO2, KickAnchored toys, PatchyLJ toys) |
| `setup.sh`, `build.slurm` | Rust and the optimised build on a compute node |
| `submit.sh`, `pack.slurm`, `run_one.sh` | packing serial runs into array jobs; skip completed runs; SIGUSR1 to `mc` 10 minutes before the limit |
| `run_local.sh` | the same without Slurm |
| `lib/common.py` | models and toy selections of both potentials, unit constants, MD and MC input builders, the cost model, `--pilot` / `--test` sizing, `Campaign` |
| `lib/states.py` | hand-built two-rod start states (task 7) |
| `lib/analysis.py` | readers, block averages, autocorrelations, Green-Kubo, fits, reduced units |
| `lib/results.py` | Markdown tables and the update of the `RESULTS.md` blocks |
| `lib/structure.py` | trajectory frames: g(R), S(k_min), cell dispersion, largest linked group, the homogeneity test (stages 1-3) |
| `lib/reacting.py` | one reactive MD run: composition, K_hard / K_committed / K_kin, rates, recrossing, D (Einstein, VACF, Yeh-Hummer), eta, lambda and its split, D_MS, Butler-Brokaw, Damkohler; replica statistics and the required length (stages 2-3) |
| `lib/reactive_md.py` | the MC start state and the MD production protocol of stages 2 and 3, the temperature refit |
