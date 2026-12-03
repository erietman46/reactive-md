# Production runs on DelftBlue

Job scripts for the TU Delft cluster DelftBlue (Slurm), one directory
per campaign of the roadmap. The binary `mc` is serial: a run uses one
core, so every campaign is a Slurm job array of single-core tasks.
Each campaign's README has the physics, the series and the checks.

| directory | roadmap task | what it runs | core-hours |
|-----------|--------------|--------------|------------|
| `task07-nve-validation/` | 7, NVE validation | the time-step sweep of NO2 and 5 toy models: two-molecule tests and two fluids | 1 (NO2) + 2 (toys) |
| `task08-equilibrium/` | 8, equilibrium and trimers | AVBMC Monte Carlo over 7 temperatures x 5 densities, the dilute check, the start checks, an MD cross-check | 45 (pilot 3) |
| `task09-hmc/` | 9, hybrid MC | Monte Carlo with and without `HybridMC` at rho* 0.2, 0.4, 0.6 | 7 |
| `task11-viscosity/` | 11, viscosity (+ 13, transport) | Monte Carlo, then NVE MD: viscosity, thermal conductivity, diffusion, VACF at rho* 0.2, 0.4, 0.6; the phase-separation check (2048 molecules); an argon sanity point | 31 (pilot 2) |
| `task12-kinetics/` | 12, reaction kinetics | the toy families and the NO2 baseline (NVE, clusters sampler) | 98 (needs `TOY_TIME_STEP_FS`) |
| `task12-kinetics/no2-temperature/` | 12, reaction kinetics | NO2 rates at 450-700 K, Monte Carlo then NVE, Arrhenius extrapolation to 300 K | 65 (pilot 2; rho* 0.05: +26) |
| `task12-kinetics/shi-sweep/` | 12, the s_hi barrier sweep | `fits/quintic-fit/fit_radial`: one histogram job, then 12 refits | 6 |
| `campaign-B-mc-then-md/` | 7/8, the time-step control | Monte Carlo, then NVE at the production step and at half of it, 256 and 2048 molecules | 6 |
| all | | | about 270, plus 26 for rho* 0.05 |

The core-hours are estimates from the rates measured on one core of a
local machine (`md/time_limit.py`, which also sets every array's time
limit to 2.5 times its longest run; the account is charged for the time
used). Shared files:

```
config.sh      the one place for every setting: account, partition, paths, the NO2 sites, the time steps
setup.sh       install Rust, fetch the crates, build the binary on a compute node (build.slurm)
md/            the NO2 template and helpers (template.py), the toy models, run.slurm (one array
               task = one run directory), time_limit.py
run_local.sh   a campaign's arrays without Slurm: the --test check
```

## The model, everywhere

NO2 always runs with `CorePatchDistance` 1.211275 A (a = 0.325 sigma),
`PatchMass` 2.913844 amu (core 43.091656 amu, I* = 0.006266) and the
production time step 0.21402559 fs (dt* = 1.25e-4, from task 7); the
campaigns with a time-step control run it at 0.10701279 fs. All four
come from `config.sh` through `md/template.py`; every input records
them. Molecular dynamics of the dimer-rich fluid starts from an AVBMC
Monte Carlo state (`RestartFile`, velocities drawn at
`ExternalTemperature`), as MD from a random start dimerises only over
nanoseconds.

**HybridMC.** Every campaign input with a `HybridMC` move (task 9) gives
it `MaximumSteps`, a trajectory length drawn uniformly per trial, never
`FixedSteps`: a fixed length can resonate with the vibration of the
bonded dimer (or the libration of the light patch) and bring the box
back to where it started, a correct chain that hardly mixes
(`docs/molecules.md`, "HybridMC trajectory length").

## 1. Set up (once, and after every `git pull`)

```sh
ssh <netid>@login.delftblue.tudelft.nl
git clone <repository URL> reactive_wf_test && cd reactive_wf_test/runs
nano config.sh     # ACCOUNT: yours, from `sacctmgr show assoc user=$USER format=account`
./setup.sh         # Rust in ~/.cargo, the build on a node of PARTITION -> /scratch/$USER/no2-runs/bin/mc
```

`ACCOUNT` is a placeholder that every script refuses until it is
filled in. **Not verified** (DelftBlue's documentation was not
reachable when these scripts were written): the partition names
(`compute-p1`, 48 Intel cores; `compute-p2`, 64 AMD cores: check with
`sinfo -s`), and the module names used for Python with numpy
(`module load 2024r1 python py-numpy`) and for GCC in the s_hi sweep
(`module load 2024r1 gcc`): check with `module avail` or `module spider
numpy`. The binary is built for the CPU of `PARTITION` and runs only
there: rebuild after changing it.

## 2. The pilot round (about 8 core-hours): submit, then check

```sh
cd ~/reactive_wf_test/runs
(cd task07-nve-validation && ./submit.sh prepare)          # wait for it (squeue --me), then:
(cd task07-nve-validation && ./submit.sh sweep && ./submit.sh toys ind_D4_B10)
(cd task08-equilibrium && ./submit.sh pilot)
(cd task12-kinetics/no2-temperature && ./submit.sh pilot)
(cd task11-viscosity && ./submit.sh pilot)
```

When they have finished (`R=/scratch/$USER/no2-runs`):

| check | command | look for |
|-------|---------|----------|
| task 7 | `python3 task07-nve-validation/analyse.py $R/task07-nve-validation` (and `.../toys/ind_D4_B10`) | the production step passes the fluids; the toy's largest passing step, for `TOY_TIME_STEP_FS` |
| task 8 | `python3 task08-equilibrium/collect.py $R/task08-equilibrium-pilot` | grid and dimers meet (\|z\| <= 2); the run times |
| kinetics | `python3 task12-kinetics/no2-temperature/collect.py $R/task12-no2-temperature-pilot` | dissociations per replica expected in 20 ns (some hundred); energy drift well below 0.1 kT/ns; whether rho* 0.05 is worth it |
| transport | `python3 task11-viscosity/collect.py $R/task11-viscosity-pilot` | **no phase separation flagged**; a linear Helfand regime from about 1 ps; drift; eta* and lambda* of argon near 3.24 and 7.1 |

## 3. The campaigns

```sh
(cd campaign-B-mc-then-md && ./submit.sh)
(cd task08-equilibrium && ./submit.sh full)
(cd task09-hmc && ./submit.sh)
(cd task11-viscosity && ./submit.sh full)
(cd task12-kinetics/no2-temperature && ./submit.sh full)        # or: full --rho 0.4 0.05
(cd task12-kinetics/shi-sweep && ./submit.sh)
(cd task12-kinetics && TOY_TIME_STEP_FS=<from the toys of task 7> ./submit.sh)
(cd task07-nve-validation && ./submit.sh toys)                  # the other four toys, if wanted
```

Each `submit.sh` writes its inputs under `/scratch/$USER/no2-runs/` and
prints the `collect.py` command for its results. A resubmission skips
the runs that completed; a run near its time limit stops cleanly with
status `interrupted` and is run again from the start on resubmission.

## Checking the inputs without the cluster

Every generator takes `--test` (every run a few hundred steps or
cycles), and `run_local.sh MC JOBS DIR [TASKS]` runs a series as the
array would, e.g. for task 11:

```sh
MC=../../target/release/mc     # or /scratch/$USER/no2-runs/bin/mc
cd task11-viscosity && python3 make_inputs.py /tmp/$USER-t11 --test
for s in mc phase-mc argon md phase; do ../run_local.sh "$MC" 4 /tmp/$USER-t11/$s ../tasks_$s.txt; done
python3 collect.py /tmp/$USER-t11        # numbers meaningless
```

Each campaign README gives its own lines. All of them were run this way,
generator to `collect.py`, before these scripts were committed.
