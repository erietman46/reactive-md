# Runs: the campaigns of the PatchyLJ monomers

Everything needed for the main simulations on a Slurm cluster (DelftBlue,
HAL or Snellius, the profiles of `config.sh`). The campaigns of the current
model, the K5 family, are the three stages of [patchylj/](patchylj/README.md)
(equilibrium, MD validation and kinetics, the transport production).

| folder / file | does |
|---|---|
| `config.sh` | the cluster profiles (DelftBlue, HAL, Snellius) and the production time step (`PATCHY_TIME_STEP_FS`) |
| `setup.sh`, `build.slurm` | Rust and the optimised build on a compute node |
| `submit.sh`, `pack.slurm`, `run_one.sh` | packing serial runs into array jobs; skip completed runs; SIGUSR1 to `mc` 10 minutes before the limit |
| `run_local.sh` | the same without Slurm |
| `check_phase.py` | one uniform fluid or a drop plus vapour, from the final configurations |
| `lib/common.py` | the models and model selections (`scripts/patchylj_model.py`), unit constants, MD and MC input builders, the cost model, `--pilot` / `--test` sizing, `Campaign` |
| `lib/analysis.py` | readers, block averages, autocorrelations, Green-Kubo, fits, reduced units |
| `lib/results.py` | Markdown tables and the update of the `RESULTS.md` blocks |
| `lib/structure.py` | trajectory frames: g(R), S(k_min), cell dispersion, largest linked group, the homogeneity test |
| `lib/reactive_md.py` | the run protocol of stages 2 and 3: the Monte Carlo start states and the MD production (two-site LINCS monomers, SVR then NVE, every sampler), the stable states of the events |
| `lib/reacting.py` | one MD run of the reacting gas: energy and temperatures, composition, association and dissociation rates, the PMF transition-state estimate, transport coefficients, Chapman-Enskog |
| `patchylj/` | the three stages of the K5 family ([README](patchylj/README.md)) |

The campaigns of the earlier PatchyLJ toys and of the earlier constant-K
family (task 7, stage 1, stage 2) were removed with that potential; their
generators, results and reports stay in the git history. A campaign of the
current models is a task folder (`patchylj/stage*`) with

| file | does |
|---|---|
| `make_inputs.py` | writes the run directories (one `input.json` each) of a campaign under `$RUNS_ROOT/patchylj`, its `tasks.txt`, `jobs.json` (time estimate) and `manifest.json` (metadata for collect.py), with `lib/common.py` |
| `collect.py` | reads the finished runs of a campaign, prints the tables, writes CSV files into the campaign and, with `--update-results`, the tables of `RESULTS.md` (`lib/results.py`) |
| `RESULTS.md` | the results file: generated tables between `<!-- auto:...-->` markers, written conclusions around them |

Models are named as in `scripts/patchylj_model.py` and
`models/patchy_lj/README.md`: `patchy:W1=-3,DW=7` (the single-bond models
of Table 2: PMF well w_1 = -2, -3, -4, -10 k_B T and barrier
dW = 6.5, 7, 8, 9 k_B T at T* = 1 = 262.17 K) or a model file that
`patchylj_model.py save` writes. Selections for table-wide series
(`lib/common.py`, `model_specs`): `all` (16 models), `W1=-3` (a row),
`DW=7` (a column), `K5` (the constant-K family of `models/patchy_lj/K5`,
`K5:Shifted` its Shifted-core members), `K=5,DW=7` (one member).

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

## Snellius: once (the Stage 3 production)

The `snellius` profile of `config.sh` (selected by `CLUSTER=snellius` or a
host name with `snellius`): the `rome` partition, 16 cores (an eighth of a
node) per array element, 1 GB per core, jobs up to 120 h, the runs under
`/scratch-shared/$USER/reactive-md-runs`, Python from the modules of 2024.

```bash
echo 'export CLUSTER=snellius' >> ~/.bashrc && source ~/.bashrc
git clone https://github.com/erietman46/reactive-md.git && cd reactive-md/runs
vi config.sh        # ACCOUNT (accinfo), the module names (module avail Python SciPy-bundle)
./setup.sh          # Rust, the build on a rome node
```

Not verified on Snellius yet:
- the partition names and the eighth-node allocation;
- the module names;
- the budget account;
- the cleaning policy of scratch-shared.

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

1. The production time step is `PATCHY_TIME_STEP_FS` of `config.sh`
   (0.4 fs). Check it for a new kind of run with a short NVE series at
   0.1-0.4 fs before a production campaign.
2. Monte Carlo (with AVBMC) for the composition and the equilibrated start
   states; MD restarts from them.
3. `collect.py ... --update-results --plots`, look at the plots, write
   the conclusions in `RESULTS.md`, commit.

## Check without the cluster

`run_local.sh MC JOBS CAMPAIGN` runs a campaign without Slurm, exactly as
`pack.slurm` does.
