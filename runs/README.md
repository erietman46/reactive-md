# Production runs on DelftBlue

Job scripts for the TU Delft cluster DelftBlue (Slurm). The binary `mc` is
serial: one run uses one core (no threads, no MPI). A campaign is
therefore many independent single-core runs, submitted as Slurm job
arrays; Slurm packs 48 of them on a Phase 1 node.

```
runs/
├── config.sh              account, partition, scratch paths: edit once
├── setup.sh               install Rust, build the binary on a compute node
├── build.slurm            the build job (setup.sh submits it)
├── collect.py             per-replica outputs -> one summary table
├── plot_energy.gp         conserved energy against time, per time step
├── campaign-A-md-check/   MD check: time step, ensemble and size (ready)
└── campaign-B-mc-then-md/ Monte Carlo equilibration, then MD (placeholder)
```

Not checked against the DelftBlue documentation (it was not reachable when
these scripts were written): the partition names (`compute-p1`, 48 cores;
`compute-p2`, 64 cores) and the module names in step 3. Check them with
`sinfo -s` and `module spider numpy`.

## 1. Clone and build (once)

On a login node (`ssh <netid>@login.delftblue.tudelft.nl`):

```sh
cd ~
git clone <repository URL> reactive_wf_test
cd reactive_wf_test
git checkout delftblue-runs
cd runs
nano config.sh       # set ACCOUNT (research-<faculty>-<department>); see the comment there
./setup.sh
```

`setup.sh` installs Rust with rustup into `~/.cargo` and `~/.rustup` if
`cargo` is missing (minimal profile, well under 1 GB of the home quota),
downloads the crates on the login node (the compute nodes have no
internet), then submits `build.slurm` and waits for it: the release build
runs on a node of `PARTITION` with `RUSTFLAGS="-C target-cpu=native"`, so
the binary uses that CPU's instruction set. It ends by printing the
binary path, `/scratch/$USER/no2-runs/bin/mc`. The build directory is on
scratch too. The binary runs only on the partition it was built on: to
switch partition, change `PARTITION` and run `setup.sh` again (also after
`git pull`).

## 2. Campaign A: MD check

```sh
cd ~/reactive_wf_test/runs/campaign-A-md-check
./submit.sh
squeue --me
```

`submit.sh` writes the inputs to `/scratch/$USER/no2-runs/campaign-A/`
and submits two job arrays of 64 single-core tasks, one per size. Each
task runs one directory, e.g. `N2048/nve_dt0.25_r03/`, and writes its
tables (`*.production.csv`), `output.h5` and `stdout.txt` there; the Slurm
logs go to `campaign-A/logs/`. Running `./submit.sh` again resubmits
everything but skips the runs whose `stdout.txt` says `completed`.

### What it runs

Rigid NO2 (anchor potential, the parameters of
`examples/md-nve-anchor-no2.json`) at rho* = 0.4 and 300 K:

| | |
|-|-|
| sizes | 256 and 2048 molecules |
| ensembles | NVT (SVR thermostat, tau = 100 fs) and NVE |
| time steps | 0.25, 0.5, 1.0 and 2.0 fs |
| replicas | 8 per combination, each with its own seed: 128 runs |
| equilibration | 50 ps at 0.5 fs from a random start, SVR at 300 K (NVE: only here) |
| production | 2 ns (NVE and NVT) |
| samples | energy, T, P every 100 fs; clusters every 2 fs; trajectory every 50 ps |

All lengths are physical times, so every time step samples at the same
times (the clusters every 2 fs, the longest step, so all lifetimes share
one lag grid). The inputs come from one template, `template.json`,
filled in by `make_inputs.py` (sizes, time steps, replicas and lengths
at its top).

Bonds and stable states (`Sampling.Clusters`):

- `BondCutoff` = `DimerCutoff` = 2.6089 A = 0.70 sigma: the model's bond
  criterion R_c (roadmap, Table 1).
- `MonomerCutoff` = 3.2798 A = 0.88 sigma: just past the barrier top of
  the converged NO2 radial PMF at 298.15 K
  (`fits/quintic-fit/results/no2_pmf_quintic_n1e8_298K.dat` on branch
  `fit7-optimization`, column 4 = W/kT): the well is at 0.65 sigma
  (-11.9 kT), the barrier a broad plateau from about 0.69 to 0.875 sigma
  with its top (4.37 kT) at 0.875 sigma. A bond that stretches into the
  plateau and comes back is no event.

### Cost

Timed on a 2.1 GHz Xeon (the 2-ns lengths extrapolated from short runs):
256 molecules about 8000 time steps per second, 2048 about 700.

| size | per run, dt = 0.25 / 0.5 / 1.0 / 2.0 fs | 64 runs | time limit |
|------|------------------------------------------|---------|-----------|
| 256 | 17 / 8 / 4 / 2 min | ~9 core-hours | 2 h |
| 2048 | 3.2 / 1.6 / 0.8 / 0.4 h (+ 3 min equilibration) | ~100 core-hours | 10 h |

About 110 core-hours in all, finished within half a day once the jobs
start. The account is charged for the time used, not the time limit. A
run that reaches the limit stops cleanly 5 minutes before it
(`--signal`), with status `interrupted` and all its tables.

## 3. Collect

```sh
module load 2024r1 python py-numpy      # or any Python 3 with numpy
cd ~/reactive_wf_test/runs
python3 collect.py /scratch/$USER/no2-runs/campaign-A
gnuplot -e "root='/scratch/$USER/no2-runs/campaign-A'; n=256"  plot_energy.gp
gnuplot -e "root='/scratch/$USER/no2-runs/campaign-A'; n=2048" plot_energy.gp
```

`collect.py` prints one line per (size, ensemble, time step), mean +-
standard error over the completed replicas, and writes next to the runs
`runs.csv` (one row per run), `summary.csv` (every column) and
`energy/energy_N<size>_dt<dt>.dat`, the conserved energy against time
(replica mean and error, NVE and NVT), which `plot_energy.gp` draws into
`energy/energy_N<size>.png`. The columns, defined in the docstring of
`collect.py`:

- `drift_K_per_ns`: the linear drift of the conserved energy, K per
  molecule per ns;
- `at_ratio`: the Allen-Tildesley ratio rms(E_conserved) / rms(E_kinetic)
  of the fluctuations (about a fitted line);
- T, P, the dimer fraction (hard cut-off) and the mean core-core bond
  length (from the bond-length histogram);
- the association events and rate, the dimer lifetime from the events
  (time in committed pairs per dissociation), the integrals of the
  lifetime correlations and the relaxation time of the dimer fraction.

## 4. What to expect from campaign A

**The runs start from monomers and are not at equilibrium.** The model
dimerises almost completely at 300 K (about 97% dimers once equilibrated
by Monte Carlo), but MD from a random start gets there slowly: in a test
of 256 molecules (NVT, 1 fs) the dimer fraction went from 6% after
100 ps to 70% after 1.5 ns and was still rising. During the production
the dimer fraction grows, the potential energy falls and in NVE the
released bond energy heats the system: in a test (256, NVE, 1 fs) T rose
from 312 K to 520 K in 500 ps, while the conserved energy stayed within
0.5 K per molecule. So:

1. **Energy conservation (the main result).** Per time step, the NVE
   drift and the Allen-Tildesley ratio. Both are valid away from
   equilibrium. Expect both to grow as dt^2; the drift should stay well
   below kT = 300 K per molecule per ns, and the ratio should stay below
   the 0.01-0.05 of Allen and Tildesley. Tests: 1 fs gave -1.6 K/ns and a
   ratio of 0.003 over 500 ps; 2 fs gave 35 K/ns and 0.023 over 50 ps.
   The longest step that keeps the drift small is the step to use.
2. **Time-step dependence of everything else.** Within one ensemble,
   every time step runs the same protocol, so the dimer fraction, the
   bond length (about 2.40 A), the event counts and the lifetimes should
   agree across time steps within the error bars; the step whose numbers
   break away from those of 0.25 fs is too long.
3. **Size.** The rates per molecule of N = 256 and 2048 should agree.
4. **NVE against NVT**: not comparable here (NVE heats as it
   dimerises), apart from the conserved energy.

Association events: in the tests about 1.3 per ps per 256 molecules
early on, falling to about 0.2 per ps as the monomers run out. That makes
roughly 800-1000 per 2-ns run of 256 molecules (several thousand over
the 8 replicas) and about 8 times as many per run of 2048.

These runs say little about the stability of bonded dimers, since they
start from mostly monomers. The decisive test is NVE from a
Monte-Carlo-equilibrated state (about 97% dimers), campaign B.

## Quick local check of the inputs

Every generated input can be run for a few hundred steps (seconds each,
fine on a login node) to check that the binary accepts it:

```sh
cd runs/campaign-A-md-check
python3 make_inputs.py /tmp/$USER-A-test --test
for d in /tmp/$USER-A-test/N*/*/; do (cd "$d" && "$MC" input.json > stdout.txt) || echo "FAILED: $d"; done
python3 ../collect.py /tmp/$USER-A-test       # numbers meaningless, runs too short
```

with `MC=/scratch/$USER/no2-runs/bin/mc` (or `../../target/release/mc`).

## Campaign B: Monte Carlo, then MD

A placeholder: see `campaign-B-mc-then-md/README.md`.
