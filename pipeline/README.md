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
    plan3.py                   Stage-3 criteria (CRITERIA3), control-variate estimators, equivalence
                               tests, adaptive extension, budget, bulk-viscosity desk assessment
    plan_text.py               text of the Stage-3 plan and report
  stage1.py, stage2.py, stage3.py   the three independently executable stages
  gates/stage1.json        Stage-1 approval; gates/stage2.json: Stage-2 closure (closed-unresolved)
  gates/stage3_plan.json   the Stage-3 plan (approved: false until the project lead approves it)
  IMPLEMENTATION_REPORT.md the implementation status, local test and pilot results, open questions, costs
  local_pilots/            reports, summaries and figures of the short local pilots (not results)
  models/cost_estimate.csv per-state cost estimate (stage2.py estimate)
  slurm/env.sh, run_task.sh, build.sh   cluster environment, task runner, build
  slurm/stage2_next.sh, stage3_next.sh  follow-up jobs (resubmission, extension rounds, collect)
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

### Revised validation (2026-12-20)

After the first DelftBlue campaign the single criterion (every replica
within max(5 %, 3 SE) of the dilute-limit K) was replaced by two separate
validations (`patchy/gate1.py`, report `validation_report.md`):

1. **Potential design**, per model: K/K_design − 1 extrapolated to ρ* = 0
   (weighted fit over ρ* = 0.005, 0.01, 0.02; cross-check divided by the
   second-virial density dependence), accepted when its 90 % CI lies within
   ±3 %; and **barrier matching** within each family at each density: all
   six pairwise differences equivalent within ±3 % (90 % CI), with the
   chi-squared test reported alongside. Equivalence is shown by an
   interval, never by a non-significant difference.
2. **Dilute gas**, per state point: K_app/K − 1 and Z/Z_ideal − 1 within
   ±5 % (90 % CI), against the second-virial theory of the associating
   monomer–dimer gas (`patchy/virial.py`, `models/virial_mixture.json`:
   B_MM, B_MD, B_DD); S(k_min) against 1 + f_units and the second-virial
   S(0). ρ* = 0.005 is the dilute reference, 0.01 the primary candidate,
   0.02 an optional finite-density sensitivity study, 0.05 excluded.

Plus convergence (≥ 200 effective samples per replica, equilibration
halves, replica consistency, error-estimate agreement), homogeneity, finite
size (D2_dW7, D3_dW7, D4_dW7) and the unchanged time-step criteria.
`stage1.py extend-mc` brings the MC there: runs below 200 effective samples
continue from their checkpoints with a longer production (bit-identical to
a longer run, `rattle::tests::an_extended_monte_carlo_production_equals_a_longer_run`,
recorded in each run's `provenance.json`), states with a pooled error
above 0.005 get more replicas, and the finite-size series are added.
`stage1.py gate` writes `validation_report.md`, `validation.json` and
`equilibrium_reference.json` (the measured K_app(ρ), the reference of the
Stage-2 MD validation); `--write` records the approved production states.

## Stage 2 — MD pilots at the common production density

**Closed 2026-12-28 as UNRESOLVED** under its original criteria (no state
reached run/τ_chem ≥ 20; the size requirement and the D3_dW7 MD-vs-MC
composition remained open). `python3 pipeline/stage2.py close --write` wrote
`gates/stage2.json` and `results/stage2/closure.md`: the original gate and
its evaluation, every unresolved finding, why 20 τ_chem in separate pilots
is inefficient (7,323 core-hours more for the pilots, 34 days for the
slowest one, and the 28,574 core-hours of the original production plan on
top), and a post-hoc analysis at the replica temperatures (D3_dW7 still not
resolved). `gate --write` is refused after the closure. The open questions
are answered inside the Stage-3 production validation.

On the cluster: `./full.sh submit-s2` (after `./full.sh gate-s1 --write`
has written a `ready_for_stage2` gate, committed and pulled), then
`./full.sh status-s2`, `extend-s2`, `collect-s2`, `gate-s2 [--write]`. By hand:

```bash
python3 pipeline/stage2.py prepare
```

```bash
python3 pipeline/stage2.py extend-md --campaign pilotr1
```

```bash
python3 pipeline/stage2.py collect
```

```bash
python3 pipeline/stage2.py gate --write
```

Correction of 2026-12-26 (after extension round 1; see the methodology
table at the top of the Stage-2 report): the stable-bond rates use a grid of
bond ages in units of the collision time, up to half the run (before: fixed
ages up to 100, too short at ρ* = 0.005). `collect` analyses every run that
has a results.json at its time, also runs stopped by a time limit or a
cancel (`--completed-only`: finished runs only).

The pilot campaign (2026-12-21, common-density policy; `patchy/pilot2.py`):

* **States**: the production states of `gates/stage1.json` — all 12 models
  (D2, D3, D4 × ΔW = 6.5, 7, 8, 9) at ρ* = 0.005, N = 1000, Δt* = 5·10⁻⁵ from
  the gate; 4 replicas, each from the final state of a *distinct* Stage-1 MC
  run. ρ* = 0.01 and 0.02 only with `--include-sensitivity` (finite-density
  sensitivity studies, never production).
* **System size**: D2_dW7, D3_dW7, D4_dW7 also at N = 2000 (Stage-1 MC
  states), 4096 and 8000 (2³ copies of an N = 512 or 1000 MC state,
  `pilot2.tile_state`, equilibrated ≥ 1000 τ so the copies decorrelate). The
  relative differences of η, λ, D, k_f and k_b against N = 1000 must lie
  within ±10 % (90 % CI; twice the 5 % production target) to keep N = 1000;
  only resolved pilots are compared.
* **Protocol**: Langevin preparation (γ = 1, 20 τ), NVE equilibration of the
  kinetic degrees of freedom (max(200, 10 collision times); the composition
  is already the MC equilibrium, so it no longer scales with τ_chem), NVE
  production of max(2000, 5 database τ_chem) in the first round.
* **Adaptive length**: `extend-md` (one round; `submit-s2` chains up to four)
  lengthens the production of every replica of a state that is not yet
  resolved — ≥ 50 stable-bond formations and dissociations, a run ≥ 20
  *measured* τ_chem, Green-Kubo plateaus of η and λ with a relative error
  ≤ 10 % (size series: the precision of their comparison) — by
  1.3 × the largest requirement, within 1.5–8× per round and a budget of
  250 core-hours per replica (`--budget`). The run continues from its
  checkpoint bit-identically to a run planned that long
  (`rattle::tests::a_longer_last_md_stage_extends_a_completed_run_exactly`
  and `tests/test_engine_integration.py`); the extension is recorded in
  `provenance.json` and the previous `results.json` kept.
* **Collect** reports the stable-bond rates and τ_chem, the MD composition
  against the Stage-1 K_app (`equilibrium_reference.json`), the correlation
  times and Green-Kubo estimates of η, λ and η_bulk, D, the size table and
  the measured cost (`stage2/report.md`, `summary.json`).
* **Gate**: a state goes to the production matrix only if resolved, its MD
  composition is not different from the Stage-1 K_app, and its family's
  production N is established by the size series; the matrix records the
  production length (≥ 50 τ_chem and the 5 % Green-Kubo target with 5
  replicas) and its cost, `"reviewed": false` until a person reviews it.
  Stage 3 is not started from an unreviewed matrix.

`prepare --dry-run` prints the campaign (states, N, replicas, tiling,
durations, core-hours) from the committed Stage-1 results without writing
anything. `collect` also estimates the Stage-3 production cost per state
from the pilots.

`estimate` (no pilot data) is the a-priori cost at the common density from
the database τ_chem estimates (`--tau-scale` for the pilot/database ratio).
`prepare` refuses to run without a Stage-1 gate that is `ready_for_stage2`
(`--allow-ungated` exists for local tests and is recorded in each run's
provenance).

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

## Stage 3 — production (scope A)

D, η, λ and the reaction kinetics of all 12 models at ρ* = 0.005, T* = 1,
Δt* = 5·10⁻⁵, N = 1000, potentials unchanged; no bulk-viscosity production.
The plan with criteria and budget is `results/stage3/plan.md` (from
`patchy/plan3.py`, pinned by `tests/test_stage3_plan.py`). **Approved
2026-12-30: option B, phase 1 only** (`stage3.py approve` records it in
`gates/stage3_plan.json`, `approved_phases`). `prepare` and `extend` refuse a
phase that is not approved, and any change of `CRITERIA3` after approval.

On the cluster, after approval: `./full.sh submit-s3` (phase 1: prepare,
array, follow-up jobs; stops after phase 1), then review
`pipeline/results/stage3/phase1/report.md` and `./full.sh extend-s3 2`
(phase 2). `./full.sh status-s3 | collect-s3 | cancel-s3`. By hand:

```bash
python3 pipeline/stage3.py plan --write --write-gate
```

```bash
python3 pipeline/stage3.py prepare --dry-run
```

```bash
python3 pipeline/stage3.py extend --phase 1 --campaign p1r1
```

```bash
python3 pipeline/stage3.py collect
```

* **Replicas**: 8 per state (D4_dW7: 6, its number of Stage-1 MC states).
  The 4 Stage-2 pilots are copied to `stage3/production` (Stage 2 stays
  untouched) and continued; new replicas get pilot 0's input with only the
  id, seed and initial MC state changed.
* **Errors** from the scatter of independent replicas only. The replica
  ensemble is canonical (MC start, NVE), so replica means are unbiased at
  any run/τ_chem. Temperature control variate ȳ − b(T̄ − 1), unbiased for
  any b, b common to a family; Green-Kubo prefactors at the replica
  temperature; composition covariate f − f_MC (secondary).
* **Adaptive extension**: phase 1 to 5 %, phase 2 to 1.5 % (option B;
  kinetics 5 %; the target is confirmed at the phase-1 review, since 1.5 %
  gives the ±5 % barrier test ~59 % power and 80 % needs ~1.24 %),
  with the slow composition part of the variance decaying as an
  Ornstein-Uhlenbeck time average with the measured τ_chem, a slow-tail test
  of every Green-Kubo integral, ≤ 600 core-hours per replica, ≤ 4 rounds per
  phase.
* **Size**: N = 1000 vs 8000 for D2/D3/D4_dW7 per observable (margins ±5 %
  D and k_f(all), ±10 % η, λ, lasting-dimer kinetics, K), the Stage-2
  N = 2000/4096 pilots in a 1/L trend fit.
* **Analyses** (`collect` → `stage3/report.md`): MD vs MC composition with
  Holm's correction and pooled equivalence; k_f, k_b, lasting probability,
  lifetimes, τ_chem; barrier trend per family with a ±5 % equivalence
  margin (power from a simulation of the test itself, plan section 6;
  insignificance is reported as inconclusive, never as no effect);
  theory comparison (Chapman–Enskog, Eucken, Butler–Brokaw; the project's own
  predictions from `models/analytical_predictions.json` when supplied);
  composition, well-depth and chemical-timescale influences separately.
* **Bulk viscosity**: desk assessment only (plan section 9).

The earlier validation group (monatomic LJ and nonreactive benchmarks,
sampling and time-step checks) is kept: `stage3.py reference`,
`prepare-validation`, `collect-validation`.

**Checks of the reference theory and of the Green-Kubo cutoff (2027-01-01,
read-only, nothing in the campaign changed)**:

* `dilute_check.py` (`patchy/dilute.py`) → `results/dilute_check/report.md`:
  independent Chapman–Enskog collision integrals of the untruncated and the
  truncated-shifted LJ core, validated against the Monchick–Mason tables;
  the first approximation of D for the actual two-site monomer and for the
  monomer–dimer mixture by classical-trajectory Monte Carlo; local
  chemistry-free MD baselines (point particles and nonreactive two-site
  monomers, `md-prepare` / `md`). Outcome: the 17–20 % excess of D over the
  sphere reference is the two-site mechanics of the monomer, not an error.
* `./full.sh helfand-s3 [--states ...] [--out DIR]` runs `gk_check.py
  --helfand` as a batch job (pipeline/slurm/gkcheck.sh): the Einstein-Helfand
  analysis of eta (patchy/helfand.py; curves, window slopes, offsets, drift,
  restart artefacts, blocks), the evaluation of the recorded barrier-9
  predictions, and the cost of converged eta at longer windows per state and
  observable (patchy/visc_cost.py; from the campaign's summary.json).
* `gk_check.py` (`./full.sh gkcheck-s3 [--states ...]`) →
  `results/stage3/gkcheck/gkcheck.md` (run on the cluster, where the
  correlation functions are): the running Green-Kubo integrals of
  every finished state beyond its cutoff, at common cutoffs for all states,
  per replica, and the Einstein–Helfand estimate (`--helfand`).

## Cluster profiles and DelftBlue

**Stage 1 on DelftBlue (or HAL, Snellius)**, from the repository root on a
login node, with the settings of `runs/config.sh` (account, partition,
cores per job, job-time limit, Python modules, `RUNS_ROOT`), the same file
the PatchyLJ campaigns use:

```bash
cd /scratch/$USER/reactive-md && git pull && ./full.sh submit-s1
```

The first time, `runs/setup.sh` must have run once (it installs Rust in the
home directory). `submit-s1` checks Python: numpy comes from the modules;
pytest and matplotlib, if missing, from the modules `py-pytest` /
`py-matplotlib`, else pip into `$RUNS_ROOT/patchy-pipeline/pylib`, else (pytest
only; DelftBlue's python module has no pip) the pure-Python wheels from
PyPI (`slurm/fetch_wheels.py`). Without matplotlib the figures are skipped
and everything else runs. It then fetches
the crates on the login node, and submits one chain of jobs, then returns:

1. the build of `patchy_md` on a compute node (`BUILD_PARTITION`,
   `BUILD_CPUS`, `BUILD_RUSTFLAGS`; `slurm/build_patchy.slurm`) into
   `$RUNS_ROOT/bin/patchy_md`;
2. the verification (Rust RATTLE tests and the Python test suite), after 1;
3. the MC array, after 2: 240 runs (D = 2, 3, 4 × ΔW = 6.5, 7, 8, 9 ×
   ρ* = 0.005, 0.01, 0.02, 0.05 × 4 replicas at N = 1000, plus the
   finite-size series), `CORES_PER_JOB` runs side by side per element
   (about 26 core-hours in all);
4. a follow-up job (`slurm/stage1_next.sh`): resubmits unfinished runs (up
   to 3 arrays, continuing from checkpoints), collects, submits the 12
   time-step scans, and after them collects again, *evaluates* the gate
   and copies report, summaries, gate evaluation and figures into
   `pipeline/results/stage1/` (commit them: scratch is cleaned).

```bash
./full.sh status-s1
```

```bash
./full.sh collect-s1
```

```bash
./full.sh gate-s1 --write
```

```bash
./full.sh cancel-s1
```

```bash
./full.sh resume-s1
```

```bash
./full.sh extend-s1
```

`status-s1` lists the runs per campaign, the launch log and the queue;
`cancel-s1` cancels the queued Stage 1 jobs (by job name; the PatchyLJ
jobs are left alone); `resume-s1` finishes a Stage 1 whose MC is complete
but whose time-step scans are not (after the chain gave up): it rebuilds,
submits an array of only the unfinished scans and the follow-up job that
collects, evaluates the gate and copies the results. A scan keeps every
finished sub-run (scenario × replica × Δt) in
`timestep_results.partial.jsonl` and a restarted scan continues after the
last one (the sub-runs are deterministic, so the result equals that of an
uninterrupted scan; `rattle::tests::an_interrupted_time_step_scan_resumes_to_the_same_result`);
the chain's resubmissions likewise contain only the unfinished runs; a submission that DelftBlue refuses cancels the jobs
of the chain already queued;
`extend-s1` runs the revised validation on a finished Stage 1: rebuild,
verify, then up to four rounds of `stage1.py extend-mc` (each an array of
the runs to extend or add and a check job), then collect, the two-part
evaluation and the copy of the results (`S1_EXTEND_ARGS` adds arguments to
`extend-mc`, e.g. `--max-replicas 8`; running it again continues the
round numbering, up to four more rounds);
The validation methodology is frozen ("2026-12-21 final"): the block-error
inflation is fixed at 1.0926 (the recomputed calibration and its effect on
every verdict are reported, section 3a of `validation_report.md`), and
`tests/test_stage1_validation.py::test_the_validation_methodology_is_frozen`
pins every criterion. `stage1.py gate --from-results` evaluates the
committed `results/stage1` (how the final gate was written);
`gate-s1` uses the common density policy by default (2026-12-21: ρ* = 0.005
is the production density of all 12 models; `--density-policy per-family`
gives the earlier densest-per-family choice for comparison);
`collect-s1` collects again and copies the results; `gate-s1` evaluates the
gate (with `--write`, after reviewing the report, it records the approval
that Stage 2 requires). `./full.sh dry-s1` prepares the inputs and job
scripts and submits nothing. Running `submit-s1` again is safe: completed
runs are skipped and unfinished ones continue. A smaller first test:
`S1_MC_ARGS="--families 3 --barriers 7 9" ./full.sh submit-s1`.

Runs go to `$RUNS_ROOT/patchy-pipeline` (DelftBlue:
`/scratch/$USER/reactive-md-runs/patchy-pipeline`), the build to
`$RUNS_ROOT/cargo-target`.

Without `full.sh`: `slurm/clusters.json` holds the SLURM defaults per
cluster (the DelftBlue profile copies `runs/config.sh`; the Snellius
values were written without access to the machine and are listed under
`unverified`); `slurm/env.sh` picks the profile from the host name or
`PATCHY_CLUSTER`, and `PATCHY_PARTITION`, `PATCHY_CORES`,
`PATCHY_MAX_HOURS`, `PATCHY_MEM_PER_CPU`, `PATCHY_ACCOUNT` override it.
Then `pipeline/slurm/build.sh` and `pipeline/slurm/launch_stage1.sh
[--account A] [--dry-run]` do steps 1–4 (the build on the login node).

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
