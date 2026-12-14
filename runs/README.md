# Runs: the campaigns of the PatchyLJ monomers

Everything needed for the main simulations on a Slurm cluster (DelftBlue
or HAL, the profiles of `config.sh`):

| folder / file | does |
|---|---|
| `patchylj/` | the PatchyLJ campaigns (the patchy Lennard-Jones toys of `models/patchy_lj`): task 7 and stage 1, `full.sh`; campaigns in `$RUNS_ROOT/patchylj` |
| `patchylj-k5/` | the constant-K family K = 5 sigma^3 (`models/patchy_lj/K5`): task 7 with 200 ps dimers, stage 1 (with a pilot) the dilute stage 1 (ρ* ≤ 0.05) and the stage 2 kinetics and transport pilot, `full.sh`, with the generators of `patchylj/`; campaigns in `$RUNS_ROOT/patchylj-k5` |
| `config.sh` | the cluster profiles (DelftBlue, HAL) and the production time step (`PATCHY_TIME_STEP_FS`) |
| `setup.sh`, `build.slurm` | Rust and the optimised build on a compute node |
| `submit.sh`, `pack.slurm`, `run_one.sh` | packing serial runs into array jobs; skip completed runs; SIGUSR1 to `mc` 10 minutes before the limit |
| `run_local.sh` | the same without Slurm |
| `check_phase.py` | one uniform fluid or a drop plus vapour, from the final configurations |
| `lib/common.py` | the models and toy selections (`scripts/patchylj_model.py`), unit constants, MD and MC input builders, the cost model, `--pilot` / `--test` sizing, `Campaign` |
| `lib/states.py` | hand-built two-monomer start states (task 7) |
| `lib/analysis.py` | readers, block averages, autocorrelations, Green-Kubo, fits, reduced units |
| `lib/results.py` | Markdown tables and the update of the `RESULTS.md` blocks |
| `lib/structure.py` | trajectory frames: g(R), S(k_min), cell dispersion, largest linked group, the homogeneity test |

The campaigns, the model and the commands are described in
`patchylj/README.md`. Each task folder has

| file | does |
|---|---|
| `make_inputs.py` | writes the run directories (one `input.json` each) of a campaign under `$RUNS_ROOT/patchylj`, its `tasks.txt`, `jobs.json` (time estimate) and `manifest.json` (metadata for collect.py) |
| `collect.py` | reads the finished runs of a campaign, prints the tables, writes CSV files into the campaign and, with `--update-results`, the tables of `RESULTS.md` |
| `README.md` | the physics, the series, the commands |
| `RESULTS.md` | the results file: generated tables between `<!-- auto:...-->` markers, written conclusions around them |

Models are named as in `scripts/patchylj_model.py`: `patchy:D=4,B=3`
(well depth D = 1, 1.5, ... 10 and barrier B = 2, ... 10 in k_B T* at
the design temperature T* = 1 = 262.17 K), or `patchy:K=5,B=3` for a
member of a constant-K family (`scripts/patchylj_family.py`). Toy selections for
table-wide series: `all` (171 toys), `D=4` (a row), `B=3` (a column).
The toys with B = 1 are left out of every campaign: their shelf contacts
are not chemical bonds, and the generators stop on one (`lib/common.py`).
The model table itself still has them.

## Pilots first

Every generator takes `--pilot`: the same runs with at most 128 molecules,
one replica and a tenth of the length (at most 20000 steps or cycles per
stage), written to `<campaign>-pilot`. The pilot numbers are real but
rough: they check the model, the time step, the samplers and the cost per
run before the production. `collect.py --update-results` on a pilot
campaign writes separate `*-pilot` blocks into `RESULTS.md`, never the
production ones. `--test` is smaller still: tiny runs with the same
samplers and directory layout, a check of the inputs only.

## HAL (hal9000): once

`config.sh` has a second profile for the HAL9000 cluster: Ubuntu 24.04,
Slurm, no modules or account, jobs up to 168 h.
- **Campaigns:** `submit.sh` sends each as job arrays to the `serial`
  queue, one run per core and element.
- **Rounds:** `patchylj/full.sh` sends its rounds to one 28-core
  `parallel-28` node, with three times DelftBlue's time limits.
- **Build:** for AVX2 (`x86-64-v3`, the nodes differ), and every job asks
  for AVX2 nodes (`--constraint=AVX2`).
- **Data:** the runs and the binary go to `$RUNS_ROOT` =
  `$HOME/reactive-md-runs` (the campaigns to `$RUNS_ROOT/patchylj`).
- **Python:** numpy (and matplotlib) come from the virtual environment
  `$PYTHON_VENV` = `$HOME/venv-reactive-md` that `setup.sh` makes.

A `RUNS_ROOT` or `PYTHON_VENV` exported before `config.sh` (in
`~/.bashrc`, say) wins over these defaults.

```bash
echo 'export CLUSTER=hal' >> ~/.bashrc && source ~/.bashrc   # the jobs inherit it
git clone https://github.com/erietman46/reactive-md.git && cd reactive-md/runs
sinf; df -h ~                                                 # partitions, AVX2 feature, space
./setup.sh                                                    # Rust, the build, the Python environment
```

Not verified on HAL yet:
- whether `parallel-28` and `parallel-short` accept `--cpus-per-task`
  and `--mem-per-cpu=2G`;
- the space in `$HOME`.

Edit the hal profile of `config.sh` if any of these differ.

## DelftBlue: once

```bash
git clone <this repository> && cd <repository>/runs
vi config.sh        # ACCOUNT, PARTITION, CORES_PER_JOB, RUNS_ROOT, PYTHON_MODULES
./setup.sh          # Rust into $HOME, then the build on a compute node -> $MC_BIN
source config.sh    # exports RUNS_ROOT, MC_BIN and the production time step
```

The runs go to `/scratch/$USER/reactive-md-runs`: scratch is not backed
up and is cleaned after some weeks, so commit the collected results.

`submit.sh CAMPAIGN` packs the serial runs of a campaign into job-array
elements of `CORES_PER_JOB` cores (`pack.slurm`), with a time limit of
1.5x the estimate; completed runs are skipped, so resubmitting finishes
what is left. A run that fails prints a `FAILED` line in the job output
and leaves `stderr.txt` in its directory.

## Order

1. **Task 7** first: it fixes the production time step. Write it into
   `PATCHY_TIME_STEP_FS` of `config.sh` (and `source config.sh` again)
   before generating any later MD campaign.
2. **Stage 1**: the Monte Carlo screening (no MD, so it does not wait for
   task 7).
3. `collect.py ... --update-results --plots`, look at the plots, write
   the conclusions in `RESULTS.md`, commit.

## Check without the cluster

`run_local.sh MC JOBS CAMPAIGN` runs a campaign without Slurm, exactly as
`pack.slurm` does; `patchylj/README.md` ends with the commands.
