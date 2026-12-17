# Reactive patchy-gas pipeline (single-bond double-well patchy LJ, RATTLE)

Goal: show whether a change of a transport coefficient is caused by the
**reaction barrier** — not by a change of equilibrium composition, numerical
accuracy or sampling. Within each family the equilibrium constant K is held
fixed (relative error < 1e-6) while the association barrier ΔW varies; every
other residual difference between the models (actual PMF depth, ΔU/ΔH of
reaction, B2, structure) is recorded in the model database and reported next
to the transport results.

Reduced units σ0 = ε0 = m = k_B = 1; T* = 1; each monomer is a rigid two-site
body (A = LJ centre, B = dummy site, |AB| = 1, m_A = m_B = 1/2, I = 1/4),
integrated in Cartesian site coordinates with RATTLE (no rotational
integrator). The potential is the exact one of the generator and of
Tasks 3/4: U = (1 − G1G2)U0 + G1G2 Ub, evaluated through the complement
H1 + G1H2, quintic angular switch 24°–30°, C² double well, LJ truncated at
2.5 and shifted in energy. Nothing in the model is softened.

## Repository layout

```
src/rattle/                Rust engine (reduced units)
  potential.rs             U0, Ub, switch, pair energy and the four site forces (+ tests)
  state.rs                 sites, unwrapped images, momenta; m_B = 0 gives point particles (benchmark)
  neighbors.rs             cell + Verlet list on A sites (canonical pair order)
  forces.rs                forces, site and molecular virials, per-monomer energies
  integrator.rs            velocity Verlet + RATTLE (exact SHAKE root, velocity projection), OBABO Langevin
  observables.rs           pressure tensor (site + molecular), energy currents J, J_A
  correlate.rs             multiple-tau correlator, order-n MSD, state-conditioned VACF
  kinetics.rs              committed-state events, r_t crossings, intermittent bond correlation
  analysis.rs              bond graph, clusters, g(R), angular histograms, low-k S(k), dispersion
  mc.rs                    Metropolis + AVBMC (bond-forming moves; detailed balance) equilibrium sampler
  run.rs, config.rs        staged runs (Langevin prep → NVE eq → NVE production), checkpoint/restart
  timestep.rs              the six-scenario time-step scan
src/bin/patchy_md.rs       CLI: md | mc | timestep | pair | bench
docs/rattle-transport.md   derivation of the microscopic currents and GK/Helfand formulas

pipeline/
  generate_models.py       constant-K model database (port of the HTML generator)
  models/database.json     single source of model parameters (+ .csv, profiles/<id>.json)
  models/lj_reference.json Chapman–Enskog reference of the truncated LJ (stage3.py reference)
  models/benchmarks.json   seconds per step (stage2.py bench) for the cost estimates
  patchy/                  Python library
    potential.py, models.py    numpy reference potential, PMF/K/ΔW quadrature, Newton solver
    theory.py                  ideal composition (incl. finite N), K estimators, kinetics,
                               relaxation (isothermal and NVE), Butler–Brokaw, Mandelstam–Leontovich
    collision.py               Chapman–Enskog collision integrals by direct scattering (any cutoff)
    stats.py                   blocking, inefficiency, FFT ACF, replica CIs, bootstrap, KM, Poisson bounds
    equilibrium.py             composition (K_naive, K_comb), clusters, trimer bounds, homogeneity, thermo
    kinetics.py                k_f, k_b, survival, τ_chem, detailed balance, TST/κ
    transport.py               GK with inspectable window selection, Helfand from stored moments, D
    numerics.py                time-step acceptance criteria
    workflow.py                configs, deterministic ids/seeds, task lists, SLURM arrays, job states
    figures.py                 figures 1–16 (+ CSV of every plotted number)
  stage1.py, stage2.py, stage3.py   the three independently executable stages
  gates/stage1.json, gates/stage2.json   the approval files written by the gates (version-controlled)
  IMPLEMENTATION_REPORT.md the implementation status, local test and pilot results, open questions, costs
  local_pilots/            reports, summaries and figures of the short local pilots (not results)
  models/cost_estimate.csv per-state cost estimate (stage2.py estimate)
  slurm/env.sh, run_task.sh, build.sh   cluster environment, task runner, build
  reference/               the generator (HTML), its JS core and Fortran routine (cross-checks)
  tests/                   pytest suite
```

Run directories live under `$PATCHY_RUNS` (default `pipeline/runs/`, not in
git; on Snellius `env.sh` defaults to `/scratch-shared/$USER/patchy-runs`).

## Building and testing

```bash
cargo build --release --bin patchy_md
```

```bash
cargo test --release --lib rattle
```

```bash
python3 -m pytest -q pipeline/tests
```

Python needs numpy, scipy is not required; matplotlib for the figures;
`node` and `gfortran` enable the cross-checks against the generator's own
JavaScript and Fortran (skipped when absent).

## Stage 1 — potential and equilibrium validation

```bash
python3 pipeline/generate_models.py
```

```bash
python3 pipeline/stage1.py verify
```

```bash
python3 pipeline/stage1.py prepare-mc
```

```bash
sbatch $PATCHY_RUNS/stage1/tasks/mc.sbatch
```

```bash
python3 pipeline/stage1.py prepare-timestep
```

```bash
sbatch $PATCHY_RUNS/stage1/tasks/timestep.sbatch
```

```bash
python3 pipeline/stage1.py status --resubmit
```

```bash
python3 pipeline/stage1.py collect
```

```bash
python3 pipeline/stage1.py gate --write
```

Defaults: families D = 2, 3, 4 (`--families 1 2 3 4 5 6` for all), barriers
6.5, 7, 8, 9, densities 0.005–0.05, N = 1000 plus the finite-size series 256,
512, 2000 on D3/ΔW = 7, 4 MC replicas of 2·10⁵ cycles; time steps 5e-5 … 5e-4,
8 initial conditions per few-body scenario (odd ones aimed at the patch
edge), fluid scenario from the densest MC state that `collect` marked
homogeneous (`--fluid-rho` to choose), 50 τ per few-body run and 1000 τ
per fluid run (shorter fluid slopes are dominated by the energy
fluctuations: locally, 200 τ × 4 replicas could not decide Δt = 1e-4). `prepare-timestep` needs the MC states (it leaves the fluid
scenario out otherwise). The gate writes approved/rejected (model, ρ)
combinations with reasons, the common time step and the criteria used.

## Stage 2 — kinetics, benchmarks and pilots

```bash
python3 pipeline/stage2.py bench
```

```bash
python3 pipeline/stage2.py estimate --families 1 2 3 4 5 6
```

```bash
python3 pipeline/stage2.py prepare --dt-check 0.5 2 --tau-scale 15
```

```bash
sbatch $PATCHY_RUNS/stage2/tasks/pilot.sbatch
```

```bash
python3 pipeline/stage2.py collect
```

```bash
python3 pipeline/stage2.py gate --write
```

`estimate` is the a-priori cost of the whole matrix (before any pilot):
database estimates of τ_chem (with an *assumed* transmission coefficient),
the GK error scaling measured in the LJ benchmark and the slow chemical tail
of the bulk viscosity; it writes `models/cost_estimate.csv`. The gate
replaces it with pilot-based numbers. `prepare` refuses to run without a Stage-1 gate that is `ready_for_stage2`
(`--allow-ungated` exists for local tests and is recorded in each run's
provenance). Pilots start from independent Stage-1 MC states (equilibrium
composition), Langevin preparation (γ = 1, 20 τ), unthermostatted NVE
equilibration (≥ 2 τ_chem), NVE production (≥ 20 τ_chem by default). The gate
classifies each state (resolved / marginal / rare-events / unresolved) and
writes the production matrix with durations and core-hours; it is written
with `"reviewed": false` — set it to true after reviewing the costs and the
pilot convergence. Finite-size pilots: `--N 256 512 1000 2000`.

Two kinds of committed bond. The pilots showed that most committed
formations at ρ = 0.01 are collision complexes that break again within a few
τ (a two-body encounter cannot keep the energy it gains in the well); only
some become stable dimers that live ≫ the collision time. `collect`
therefore reports (i) the rates of every committed event — these measure the
barrier-crossing flux and are compared with TST — and (ii) lag-filtered
rates k_f(L), k_b(L) of bonds that survive at least L, with the plateau lag
chosen by a nested Poisson test (no excess dissociations at ages ≥ L).
τ_chem, the resolution class, the gate and Stage 3 use (ii); the database
τ estimates use (i)-type TST rates and underestimate τ_chem (by 15× for
D3/ΔW = 7 at ρ = 0.01). Fig. 5b shows k(L).

## Stage 3 — production and transport

```bash
python3 pipeline/stage3.py reference
```

```bash
python3 pipeline/stage3.py prepare-validation --reactive D3_dW7:0.01
```

```bash
sbatch $PATCHY_RUNS/stage3/tasks/validation.sbatch
```

```bash
python3 pipeline/stage3.py collect --group validation
```

```bash
python3 pipeline/stage3.py prepare-production
```

```bash
sbatch $PATCHY_RUNS/stage3/tasks/production.sbatch
```

```bash
python3 pipeline/stage3.py collect --group production
```

The validation group contains the monatomic LJ benchmark (point particles,
same cutoff convention, compared with the exact Chapman–Enskog reference of
the truncated potential), the nonreactive two-site benchmark, and, for a
reactive state, sampling-frequency (5× coarser current sampling) and
time-step (2Δt) checks. `prepare-production` only accepts a reviewed Stage-2
matrix.

## Cluster profiles and DelftBlue

`slurm/clusters.json` holds the SLURM defaults per cluster (partition,
cores per array element, memory, wall-time cap, whether `--account` is
mandatory, scratch root, modules); `slurm/env.sh` picks the profile from the
host name (`*delftblue*`, `*snellius*`, else `local`) or from
`PATCHY_CLUSTER`. **The DelftBlue and Snellius values were written without
access to the machines or their documentation** (listed under
`unverified` in the file): check `sinfo`, `module avail` and the cluster
docs once and correct the file if needed.

Stage 1 on DelftBlue, from a login node:

```bash
git clone -b claude/gifted-newton-ga9n6v https://github.com/erietman46/reactive-md.git
```

```bash
cd reactive-md && source pipeline/slurm/env.sh
```

```bash
pipeline/slurm/build.sh
```

```bash
pipeline/slurm/launch_stage1.sh --account research-FACULTY-DEPARTMENT --dry-run
```

```bash
pipeline/slurm/launch_stage1.sh --account research-FACULTY-DEPARTMENT
```

`env.sh` loads `2024r1 python py-numpy py-matplotlib` (override with
`PATCHY_MODULES`); the verification job also needs `pytest`
(`pip install --user pytest`) and the build needs cargo (`module load rust`
if available, else rustup in the home directory; `build.sh` says so).
`build.sh` fetches every crate first, so jobs can build offline, and
compiles for x86-64-v3 so a login-node build runs on any compute node.

`launch_stage1.sh` submits a verification job (the test suites), the MC
array (only if verification passed) and a follow-up job
(`slurm/stage1_next.sh`) that resubmits unfinished runs (up to 3 arrays,
continuing from checkpoints), then runs `collect`, prepares and submits
the time-step scans, and finally collects again and *evaluates* the gate
into `$PATCHY_RUNS/stage1/gate_evaluation.txt`. Writing the gate
(`stage1.py gate --write`) is left to the reviewer. Progress:
`$PATCHY_RUNS/stage1/tasks/launch.log`. Runs go to
`/scratch/$USER/patchy-runs` on DelftBlue (scratch is not backed up; copy
`stage1/report.md`, `summary.json` and `figures/` home). Defaults: 240 MC
runs (~26 core-hours, 5 array jobs of 48 cores) and 12 time-step scans
(~2 core-hours each).

## Cluster notes (Snellius)

* Build once: `pipeline/slurm/build.sh` (native CPU flags; build on the
  partition you run on).
* Each array element runs up to `--cores` tasks side by side (one serial run
  per core; Snellius `rome` allocates in 16-core units). SLURM sends TERM 15
  minutes before the time limit; `patchy_md` writes a checkpoint and exits 2.
  Submitting the same script again continues every unfinished run;
  completed runs return immediately.
* `stageN.py status` lists completed / incomplete / failed / stale (a
  "running" status not updated for 2 h: a killed job) runs; `--resubmit`
  writes a rerun array for incomplete/stale ones and lists failed runs
  separately (a blown-up step is a result to inspect, not to rerun blindly).
* Restarts are bit-for-bit: the checkpoint holds the state, the random
  generator, the correlators and the series row counts; the series are
  truncated to the checkpoint and continued (tested).
* NOT verified on Snellius itself: partition and module names in
  `slurm/env.sh`, the budget account, the scratch policy.
