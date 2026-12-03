# Task 12: independently adjustable reaction kinetics (roadmap 13)

The scripts for the reaction-kinetics campaign. `submit.sh` reads the
shared settings (`ACCOUNT`, `PARTITION`, `RUNS_ROOT`, `MC_BIN`, the
production time step) from `../config.sh` and runs every array task
with `../md/run.slurm`, as every campaign in `runs/`.

| file | what |
|------|------|
| `model.py` | units (sigma 3.727 A, epsilon/kB 262.17 K, m 46.0055 amu), the NO2 baseline (roadmap Table 1) and the engine input of a model; patch mass for I* = 0.006266 (2.913844 amu at a = 0.325 sigma, 8.947 amu at a = 0.2 sigma) |
| `select_families.py` | 13.2: matched-equilibrium toy families from `fits/quintic-fit/toy_models.tsv` (branch `fit7-optimization`) |
| `models/` | its output: `families.tsv` and one model file per selected toy |
| `make_inputs.py` | the run directories: per model 8 replicas, 256 molecules at rho* = 0.4, 1000 tau of SVR equilibration, then 1000 tau of NVE production with the clusters sampler |
| `submit.sh` | one Slurm array task per run (`../md/run.slurm`) |
| `no2-temperature/` | the NO2 rates at 450-700 K and their Arrhenius extrapolation to 300 K (below) |
| `shi-sweep/` | the s_hi barrier sweep with `fits/quintic-fit/fit_radial` (below) |
| `collect.py` | per model the mean +- standard error over the replicas of the rates, lifetimes, waiting times and tau_r; pooled lifetime and waiting-time distributions |

## Time step

NO2 runs at dt* = 1.25e-4 = 0.21402559 fs, the task 7 production step
(`NO2_TIME_STEP_FS`, which `submit.sh` sets from
`PRODUCTION_TIME_STEP_FS` of `../config.sh`). The toys have a = 0.2 sigma and a heavier patch,
so they need their own task 7 sweep: `TOY_TIME_STEP_FS` has no default,
and `make_inputs.py` refuses the toys without it (except with `--test`,
which borrows the NO2 step to check the inputs).

## Running

```sh
cd runs/task12-kinetics
TOY_TIME_STEP_FS=<from task 7> ./submit.sh            # NO2 + every toy in models/
./submit.sh no2-baseline                              # NO2 only
TOY_TIME_STEP_FS=<...> ./submit.sh models/toy-D4-*.json --production-tau 3000
python3 collect.py /scratch/$USER/no2-runs/task12-kinetics
```

Check before submitting (a few hundred steps per run, seconds):

```sh
python3 make_inputs.py /tmp/$USER-t12 --test --replicas 1
../run_local.sh "$MC" 4 /tmp/$USER-t12
python3 collect.py /tmp/$USER-t12      # numbers meaningless, runs too short
```

What the code measures (13.1) is defined in `docs/cluster-sampling.md`
(tables `cluster_events`, `cluster_waiting_times`,
`cluster_fraction_correlation`, `cluster_relaxation`). Every run must
last at least 20 relaxation times of the dimer fraction: the run warns
on stderr otherwise, and `collect.py` counts those replicas under
`short`; lengthen them with `--production-tau MODEL=TAU`. The production
must also start in equilibrium (NO2 dimerises slowly from a monomer
start): compare the dimer fraction of `equilibration` and `production`
in `clusters.*.csv`, and lengthen `--equilibration-tau` if it drifts.

## The toy families (`models/`)

`python3 select_families.py toy_models.tsv models` (defaults: K_n within
5% and D within 0.05 epsilon of a reference model, the facing-geometry
bond length R_min within 0.005 sigma, B up to 12 kT). B is the PMF barrier
from the outer minimum at T* = 1. Per D_target, fast/intermediate/slow:

| family | B (kT) | K_n (sigma^3) | K_n spread | R_h spread (sigma) |
|--------|--------|---------------|------------|--------------------|
| D1 | 10.0 / 11.5 / 12.0 | 0.64 - 0.67 | 4.9% | 0.006 |
| D2 | 9.5 / 10.5 / 12.0 | 1.90 - 2.00 | 4.9% | 0.010 |
| D3 | 9.0 / 10.5 / 11.5 | 6.54 - 6.95 | 6.0% | 0.009 |
| D4 | 8.5 / 10.5 / 12.0 | 18.5 - 19.1 | 3.2% | 0.020 |
| D5 | 8.5 / 10.0 / 12.0 | 48.3 - 49.8 | 3.1% | 0.025 |
| D6 | 8.5 / 10.0 / 11.5 | 130 - 140 | 7.1% | 0.009 |
| D7 | 8.5 / 10.0 / 12.0 | 353 - 365 | 3.6% | 0.026 |

D matches to 0.001 epsilon and R_min to 0.004 sigma in every family. The
table reaches B = 20 kT (`--max-barrier inf`: spans of 10 - 11.5 kT at
the same tolerances), but exp(B) sets the MD time a reaction needs, and
even B = 8.5 kT may be slow; the first runs decide which families are
feasible. Matching D, K_n and R_min does not match the dimer fraction
at rho* = 0.4 or the local structure: check them in the runs (13.2).
The cluster criteria of a toy are set from its barrier top R_h (bond
below R_h, stable dimers below R_h - 0.15 sigma, stable monomers beyond
R_h + 0.10 sigma): starting points, to check against its bond-length
histogram.

## NO2 at high temperature (`no2-temperature/`)

At 298 K a stable NO2 dimer needs some 16 kT to break (a lifetime of
about 1 us): the `no2-baseline` runs above see almost no dissociation,
and their k_d is not measurable. `no2-temperature/` measures the rates
where the barrier is a few kT lower, at 450, 500, 550, 600 and 700 K,
and extrapolates them to 300 K along an Arrhenius line.

The NO2 anchor model with the sites and the production step of
`../config.sh` (dt = 0.21402559 fs), 256 molecules at rho* 0.4, 4
replicas per temperature. Each run starts from the final state of its
own AVBMC Monte Carlo run at its temperature (`mc/`; the MC -> MD
restart, as task 11 and campaign B): the production starts in chemical
equilibrium, which MD from a random start, as the toy runs above,
reaches only after nanoseconds. Then 20 ps of SVR (100 fs) and 20 ns of
NVE production (no thermostat perturbs the kinetics), with the clusters
sampler of the runs above: bonds and stable dimers below 0.70 sigma,
stable monomers beyond 0.88 sigma (the top of the NO2 radial PMF at
298.15 K, 0.875 sigma), samples every 0.001 tau.

```sh
cd runs/task12-kinetics/no2-temperature
./submit.sh pilot          # 2 ns at 500 and 600 K, rho* 0.4 and 0.05, 2 replicas: 2 core-hours
python3 collect.py /scratch/$USER/no2-runs/task12-no2-temperature-pilot
./submit.sh full           # 450-700 K at rho* 0.4: about 65 core-hours
./submit.sh full --rho 0.4 0.05    # rho* 0.05 too: about 26 core-hours more
python3 collect.py /scratch/$USER/no2-runs/task12-no2-temperature
```

The pilot tells the dissociations per replica to expect in 20 ns at each
temperature (some hundred per replica give ln k_d to a few per cent),
whether rho* 0.05 sees enough events to be worth its cost, and the
drift of the conserved energy at high temperature, where the light
patch turns faster than at the 300 K of task 7's validation (it should
stay well below 0.1 kT per molecule per ns).

`collect.py` gives per run the numbers of `../collect.py` and the energy
drift (`runs.csv`); per state the mean +- standard error over the
replicas of ln k_d (1/ps) and ln k_a (A^3/ps), each replica's own
logarithm, of f_d, the event counts, the lifetimes, the waiting times
and tau_r (`states.csv`); and per density the weighted Arrhenius fit of
each: E_a (kJ/mol and kT at 300 K) and ln A with their standard errors,
and ln k at 300 K with its error from the covariance of the fit
(`arrhenius.csv`). That value is printed as an EXTRAPOLATION: it holds
only if the mechanism and the barrier do not change between 300 K and
450 K. Cost: 20 ns is 9.3e7 steps; at the measured 7700 steps per
second (256 molecules, rho* 0.4, clusters every 8 steps) 3.4 h per run,
65 core-hours for the 20 runs.

## The s_hi barrier sweep (`shi-sweep/`)

The sweep of roadmap 13 (intro): the PMF barrier of NO2 falls from
about 17.5 to 2.5 kT as the upper size switch s_hi goes from 0.25 to
1.0 sigma, each model refitted to the thermodynamics (JANAF K_p and
Delta H). `fits/quintic-fit/fit_radial` does the refit, driven from
its command line only (its logic is not changed):

    fit_radial Delta T Rb samples s_hi k0 s_lo z_hi

`make_inputs.py OUT_DIR` writes one directory per s_hi (0.25, 0.30,
..., 0.60, 0.70, 0.80, 0.90, 1.00), each with `args.txt`
(`26.975 298.15 0.70 1e8 <s_hi> 0.5906 0.005397 0.072561`: the NO2
baseline as the start of the fit) and a symlink to the orientation
histogram in `OUT_DIR/histogram/`. That histogram does not depend on
s_hi: it is 117 MB (1e8 samples per R) and takes about 70 minutes on
4 cores, so it is built once, by its own job (`histogram/args.txt`,
`fit_radial` with only the first four arguments), and every fit loads
it instead of sampling again. A histogram already on disk is reused by
later submissions; delete it only to change the sampling.

```sh
cd runs/task12-kinetics/shi-sweep
./submit.sh          # build fit_radial, then the histogram job, then 12 fits (afterok)
squeue --me
python3 collect.py /scratch/$USER/no2-runs/task12-shi-sweep
```

`submit.sh` chains three jobs: the build of `fit_radial` on a compute
node (`module load 2024r1 gcc`: the module names are not verified for
DelftBlue), the histogram (4 cores, 3 h limit), and the array of fits
(`fit.slurm`, one core each, 4 h limit). A fit took 5 to 6 minutes on
one core locally (with a small test histogram; the fit's cost does not
grow with the samples once the histogram exists). In all about 5
core-hours for the histogram and 1 to 2 for the fits.

`collect.py OUT_DIR` writes `shi_sweep.csv`: per s_hi the refitted
parameters (`fit_parameters.dat`), the RMS errors of ln K_p and Delta H
(`Kp_fit.dat`) and from the radial PMF at 298.15 K (`radial_pmf.dat`,
column 4, W/kT) the well, the barrier top and its position, and the
barrier B from the outer minimum. The models it gives go to the MD
kinetics like the toys (`make_inputs.py`).

Check before submitting (2000 samples per R: a 17 MB histogram in
seconds, then each fit for some minutes):

```sh
make -C ../../../fits/quintic-fit fit_radial
python3 make_inputs.py /tmp/$USER-shi --test
FIT_RADIAL=$PWD/../../../fits/quintic-fit/fit_radial bash fit.slurm /tmp/$USER-shi/histogram
FIT_RADIAL=... SLURM_ARRAY_TASK_ID=0 bash fit.slurm /tmp/$USER-shi
python3 collect.py /tmp/$USER-shi      # numbers meaningless, histogram too small
```
