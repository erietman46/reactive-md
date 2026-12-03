# Task 12: independently adjustable reaction kinetics (roadmap 13)

The scripts for the reaction-kinetics campaign. They follow `runs/` on
branch `delftblue-runs`: `submit.sh` reads the shared settings (`ACCOUNT`,
`PARTITION`, `RUNS_ROOT`, `MC_BIN`) from `runs/config.sh` there; without
that file, export them first.

| file | what |
|------|------|
| `model.py` | units (sigma 3.727 A, epsilon/kB 262.17 K, m 46.0055 amu), the NO2 baseline (roadmap Table 1) and the engine input of a model; patch mass for I* = 0.006266 (2.913844 amu at a = 0.325 sigma, 8.947 amu at a = 0.2 sigma) |
| `select_families.py` | 13.2: matched-equilibrium toy families from `fits/quintic-fit/toy_models.tsv` (branch `fit7-optimization`) |
| `models/` | its output: `families.tsv` and one model file per selected toy |
| `make_inputs.py` | the run directories: per model 8 replicas, 256 molecules at rho* = 0.4, 1000 tau of SVR equilibration, then 1000 tau of NVE production with the clusters sampler |
| `run.slurm`, `submit.sh` | one Slurm array task per run |
| `collect.py` | per model the mean +- standard error over the replicas of the rates, lifetimes, waiting times and tau_r; pooled lifetime and waiting-time distributions |

## Time step

NO2 runs at dt* = 1.25e-4 = 0.21402559 fs, the task 7 production step
(`NO2_TIME_STEP_FS`). The toys have a = 0.2 sigma and a heavier patch,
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
cd /tmp/$USER-t12 && for d in $(cat tasks.txt); do (cd $d && "$MC" input.json > stdout.txt 2> stderr.txt) || echo "FAILED $d"; done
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

## The s_hi barrier sweep: blocked

The sweep (13 intro: PMF barriers from 17.5 to 2.5 kT as s_hi goes from
0.25 to 1.0 sigma, with thermodynamic refitting) needs `fit_radial` to
take s_hi from its command line. It does not: `fits/quintic-fit/fit_radial.cpp`
declares `const double s_hi = 0.55;`, and its arguments are only
`[Delta] [T] [Rb] [samples per R]`. The fit code is not to be changed
except to drive it, so no driver is written yet. What a driver needs:
an s_hi argument (and the starting s_lo, z_hi and k0, now hard-coded),
an output directory (it writes `fit_parameters.dat`, `Kp_fit.dat`,
`radial_pmf.dat` and others into the working directory), and the PMF
barrier, which a driver can take from `radial_pmf.dat` (column 4, W/kT).
