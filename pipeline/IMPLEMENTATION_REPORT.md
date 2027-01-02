# Implementation report — reactive patchy-gas transport pipeline

Status at commit time (December 2026). This report separates three things
strictly: (A) code that is implemented, (B) tests and calculations that were
actually run and passed in the development container (4 cores, no cluster),
(C) everything that requires Snellius and has **not** been run. No production
result exists yet; every number quoted under (B) is a local test or a short
pilot, labelled as such. The physical model was not modified: the potential,
the switching function, the cutoff convention and the model database are
those of the generator and of Tasks 3/4, cross-checked against the generator's
own JavaScript and Fortran code.

## 1. What is implemented

| Requirement (request section) | Implementation |
|---|---|
| Exact single-bond double-well patchy LJ, complement form H1 + G1H2, quintic switch 24–30°, C² double well, LJ truncated-shifted at 2.5 | `src/rattle/potential.rs` (+ unit tests), numpy reference `pipeline/patchy/potential.py`, model generator port `pipeline/patchy/models.py`, `pipeline/generate_models.py` |
| Rigid two-site monomers with RATTLE, m_A = m_B = m/2 | `src/rattle/integrator.rs`: velocity Verlet + RATTLE (exact quadratic SHAKE root, velocity projection), OBABO Langevin for preparation only; point-particle mode (m_B = 0) for the monatomic benchmark |
| Constant-K families D = 1…6 × ΔW = 6.5, 7, 8, 9 | `pipeline/models/database.json` (24 valid models, K reproduced to < 1e-11; residual differences D_act, ΔW_diss, r_t, ΔU_rxn, B2 recorded per model) |
| Stage 1: PMF, MC equilibrium with finite-N estimator, unit vs particle fractions, trimer bounds, homogeneity, bond-definition sensitivity, time-step scan over six scenarios incl. patch-edge encounters | `src/rattle/mc.rs` (Metropolis + AVBMC), `src/rattle/timestep.rs`, `pipeline/patchy/equilibrium.py`, `pipeline/patchy/numerics.py`, `pipeline/stage1.py` (verify / prepare-mc / prepare-timestep / status / collect / gate) |
| Stage 2: MC-initialised pilots, constrained velocities, zero momentum, Langevin prep → NVE, committed-state kinetics with censoring, convention dρ_D/dt = k_f ρ_M² − k_b ρ_D, 1/τ_chem = k_b + 4 k_f ρ_M, TST audit on the A-site coordinate, feasibility, classification | `src/rattle/kinetics.rs`, `pipeline/patchy/kinetics.py`, `pipeline/stage2.py` (bench / estimate / prepare / status / collect / gate) |
| Stage 3: derived currents, GK + Einstein–Helfand for λ, η, η_V, D from MSD and VACF, validation and UQ | `src/rattle/observables.rs`, `correlate.rs`, `run.rs` (running integrals of all 30 current channels for Helfand), `pipeline/patchy/transport.py`, `pipeline/patchy/collision.py`, `pipeline/stage3.py`, derivation in `docs/rattle-transport.md` |
| Snellius workflow: independent stages, SLURM arrays, gates, deterministic ids/seeds, checkpoint/restart without duplication, failed-job detection, provenance | `pipeline/patchy/workflow.py`, `pipeline/slurm/{env.sh,run_task.sh,build.sh}`, gate files in `pipeline/gates/` |
| Figures 1–16 with uncertainties + machine-readable data | `pipeline/patchy/figures.py` (every figure also written as CSV) |

Design decisions worth knowing:

* **Bulk viscosity**: NVE, only the mean is subtracted; no projection of the
  chemical composition is applied (as requested). The frequency-dependent
  η_V(ω) is computed from the same ACF (`transport.bulk_viscosity_omega`).
* **Heat current**: the total energy current J of the one-component system
  (zero total momentum enforced at the start of every NVE stage) — no
  enthalpy subtraction is needed or applied. The A-site-localised current
  J_A is a second, equivalent definition used as a consistency check.
* **Site vs molecular pressure tensor**: both are accumulated; their scalar
  parts are identical, the off-diagonal parts differ by dΘ/dt (derivation in
  `docs/rattle-transport.md`) and therefore give the same GK integral; the
  code reports both.
* **Window selection**: the GK cut t_c is the first lag where the ACF is
  within 2.5 SE of zero and the running integral is flat within 2 SE over
  [t_c, 3 t_c]; otherwise the coefficient is reported as *unresolved* and
  not given a value. A t^{-3/2} tail estimate is reported separately.
* **Kinetics: collision complexes vs stable dimers** (added after the
  Stage-2 pilots, §3.4): rates are reported for every committed event (the
  barrier-crossing flux, compared with TST) and for bonds surviving a lag L
  (plateau chosen by a nested Poisson test). τ_chem, the classes and the
  production planning use the stable-bond rates.

## 2. Tests that passed locally

Commands (from the repository root):

```bash
cargo test --release --lib rattle
```

```bash
python3 -m pytest -q pipeline/tests
```

| Suite | Result | What it checks |
|---|---|---|
| `cargo test --release --lib rattle` | **21 passed** | forces = −∇U everywhere and in the switch region (finite differences), translation/rotation/relabelling invariance, smoothness at the switch boundaries and the cutoff step, nonreactive limit = plain LJ, stability of the complement form near full alignment, refusal of bad parameters; free rigid rotor, second-order energy error of a bonded dimer, momentum and angular momentum of an isolated cluster, time reversibility, exact SHAKE/velocity constraints with unequal masses, Langevin equipartition, energy current = d/dt of the energy moment, site vs molecular pressure differ by a time derivative, multiple-tau correlator vs direct ACF, order-n MSD, neighbour list vs all pairs, two-monomer MC vs the exact bonded probability, point-particle LJ gas |
| `pipeline/tests/test_potential.py` | **5 passed** | numpy vs Rust `pair` (1e-10), vs the generator's JavaScript core (1e-12), vs the generator's Fortran `patchforce.f` (1e-9, gfortran), Task 3/4 reference values, finite-difference forces on 300 random configurations |
| `pipeline/tests/test_models_theory.py` | **11 passed** | database validity and constant K, the plan's K values, reproduction of D3/ΔW = 8, composition identities, finite-N estimator, relaxation and bulk moduli, AR(1) blocking, Kaplan–Meier/Poisson bounds, Neufeld Ω fits, hard-sphere limit of the collision integrals, Eucken relation |
| `pipeline/tests/test_analysis.py` | **10 passed** | GK window selection on a known exponential, unresolved detection, Helfand of an OU process vs its GK integral, monotone time-step selection, deterministic ids/seeds, refusal to overwrite run inputs, task states and resubmission lists, Stage-1 gate rejections, fluid-state selection for the time-step scan, lag-filtered rates on synthetic complex + stable-bond events |
| `pipeline/tests/test_engine_integration.py` | **2 passed** | SIGTERM → checkpoint → restart gives bit-identical series, state and correlators; NVE zero momentum, energy conservation, stored Helfand moments consistent with the currents |

The full-crate `cargo test --release` (also the pre-push hook) passed:
427 + 56 + 1 tests, 0 failures; the 6 ignored tests are slow or
file-writing tests of the existing crate, unchanged by this work.

## 3. Local pilots (short, NOT production; for code-path validation only)

### 3.1 Monatomic LJ benchmark (Stage-3 validation group, run locally)

Point particles, same truncated-shifted cutoff 2.5, ρ = 0.01, T = 1, N = 1000,
4 replicas × 20 000 τ, Δt = 0.005. Reference: Chapman–Enskog second
approximation of the *truncated-shifted* potential computed by direct
classical scattering (`collision.py`; full-LJ Ω(2,2)* = 1.5929 vs Neufeld
1.5931 as a check).

| coefficient | MD (95 % CI, 4 replicas) | dilute-gas reference | GK vs Helfand |
|---|---|---|---|
| η | 0.1177 ± 0.015 | 0.1116 | −0.5 % |
| λ | 0.451 ± 0.059 | 0.418 | −1.0 % |
| η_V | 3.8e-4 ± 0.7e-4 | 0 in the dilute limit | +1.3 % |
| D | 14.56 ± 0.84 (MSD), 14.73 ± 0.70 (VACF) | 14.83 | — |

All four agree with the reference within their 95 % intervals; the residual
total momentum was 8e-12. This benchmark exposed and fixed two bugs
(residual Langevin momentum in NVE; a factor 2 in the λ reference). The
nonzero η_V is expected at finite density (second virial-order effects) and
is small (0.3 % of η); it has not been compared with an Enskog-type estimate.

### 3.2 Stage-1 MC (D3/ΔW = 7 and 9, ρ = 0.01 and 0.05, N = 1000, 2 replicas, 2·10⁴ cycles)

| state | K_comb/K − 1 | trimer bound per unit | S(k_min)/(1+f) | homogeneous |
|---|---|---|---|---|
| ρ = 0.01 (4 runs) | −3 % … +4 % (within 1–2 SE) | 1–2·10⁻⁴ | 1.06–1.13 | yes |
| ρ = 0.05 (4 runs) | +8 % … +22 % | 4–7·10⁻⁴ | 1.8–2.65 | 3 of 4 no |

At ρ = 0.05 the potential energy was still drifting and the low-k structure
factor is 2–2.7× the ideal value: the state clusters at T* = 1. These runs
are far too short for the gate (n_eff ≈ 20 < 200); they only show that the
gate logic flags the problem. See §6.

### 3.3 Time-step scan (D3/ΔW = 7 and 9)

Few-body scenarios (8 initial conditions, odd ones aimed at the patch edge,
50 τ each): max |ΔE| ≤ 0.0024 at Δt = 5e-5, 0.006–0.011 at 1e-4,
0.015–0.06 at 2e-4 (fails the 0.02 k_BT criterion), 0.07–0.15 at 3e-4,
0.2–1.0 at 5e-4. There was no SHAKE failure at any Δt, and no isolated dimer
or dimer pair broke artificially at any Δt. Fluid scenario (ρ = 0.01 MC state):
see the table below.

Fluid scenario: 4 replicas × 200 τ from the ρ = 0.01 MC state, N = 1000.
"Systematic" is |mean| + 2 SE of the signed per-replica drifts (criterion
2e-7 k_BT per particle per τ); the temperature criterion is 0.5 % and the
event counts must agree with the smallest Δt within 2 Poisson σ.

| Δt | D3/ΔW = 7: drift mean / systematic | rms/particle | D3/ΔW = 9: drift mean / systematic | rms/particle | verdict |
|---|---|---|---|---|---|
| 5e-5 | −1.1e-8 / 2.6e-8 | 1.6e-6 | −0.8e-8 / 1.4e-8 | 1.0e-6 | pass (both) |
| 1e-4 | −7.3e-8 / **2.8e-7** | 2.3e-5 | +2.6e-8 / 1.2e-7 | 1.1e-5 | ΔW = 7 fails on the statistical bound only |
| 2e-4 | +4.5e-7 / 9.0e-7 | 8.0e-5 | −3.6e-7 / 1.3e-6 | 9.5e-5 | fail (also few-body max ΔE 0.03–0.06) |
| 3e-4 | −0.7e-7 / 3.4e-6 | 3.0e-4 | +1.4e-6 / 3.3e-6 | 2.8e-4 | fail |
| 5e-4 | +3.1e-6 / 2.1e-5 | 1.8e-3 | +1.9e-5 / 3.8e-5 | 2.8e-3 | fail |

No Δt changed the temperature by more than 0.3 % or the event counts
beyond 2σ. The Stage-1 gate logic therefore selects **Δt = 5e-5** as the
common time step from this local evidence. The signed mean drift at 1e-4 is
consistent with zero, and the 1500 τ NVE pilots at Δt = 1e-4 drifted by
only 2.5e-8 and 7e-8 per particle per τ. Deciding 1e-4 needs longer fluid
runs; the default is now 1000 τ per fluid replica: 2–5 core-hours per
model, depending on the fluid density (measured fluid cost at N = 1000:
3.6e-5 s per step at ρ* = 0.01, 7.8e-5 s at 0.05). (An earlier 50 τ scan was
fluctuation-dominated and was replaced.)

### 3.4 Stage-2 kinetics pilots (D3/ΔW = 7 and 9, ρ = 0.01, N = 1000, 2 replicas × 1500 τ production, Δt = 1e-4)

Every committed event (pooled, Poisson 95 %):

| model | k_f | k_b | k_f / k_f,TST | K_kin / K_eq | events f/d |
|---|---|---|---|---|---|
| D3/ΔW = 7 | 0.00644 ± 0.00095 | 0.00237 ± 0.00036 | 1.06 | 1.03 | 175/171 |
| D3/ΔW = 9 | 0.00040 ± 0.00024 | 0.00021 ± 0.00011 | 0.48 | 0.81 | 11/13 |

The crossing flux at ΔW = 7 agrees with TST on the A-site coordinate
within 6 %, and K_kin = k_f/k_b reproduces the equilibrium K. **But** the
lifetimes of the bonds formed during the run are bimodal: at ΔW = 7, of the
175 bonds formed during production 87 broke within 0.5 τ and 149 within 5 τ
(collision complexes),
whereas the bonds present at the start of production mostly survived the
whole 1500 τ. Lag-filtered rates (bonds surviving ≥ L) reach a plateau at
L = 20 τ:

| model | plateau lag | k_f (rel. err.) | k_b (rel. err.) | stabilised fraction | K_kin/K_eq | τ_chem | events f/d | class |
|---|---|---|---|---|---|---|---|---|
| D3/ΔW = 7 | 20 τ | 6.3e-4 (0.24) | 2.0e-4 (0.27) | 0.10 | 1.23 (±0.36) | ≈ 4.5·10³ τ | 17/14 | marginal |
| D3/ΔW = 9 | none | — | — | — | — | ≳ 10⁴ τ | 2 stable dissociations, 0 stable formations | rare-events |

Consequences: (i) the composition relaxes ~15× slower than the database
estimate (TST rates count complexes); (ii) the pilots were far too short
(run/τ_chem = 0.3), so no state passes the Stage-2 gate — as it should; (iii)
the barrier controls the crossing flux as TST predicts, but whether a
crossing becomes a dimer depends on energy removal (rotation or a third
body), which is a separate mechanism (§6). Energy drift in these pilots:
2.5e-8 and 7e-8 k_BT per particle per τ.

### 3.5 Computational benchmark

`stage2.py bench` (this container, measured while two other runs shared
the 4 cores, so pessimistic): N = 1000 at ρ = 0.01: 3.3e-5 s/step
(5.7e-5 with every-step current sampling); the pilots ran at 4.1e-5 s/step
with production sampling. Scaling is ~linear in N from 256 to 4000.

### 3.6 Stage 1 on DelftBlue: first campaign and revised validation (December 2026)

The first DelftBlue campaign (240 MC runs, 12 time-step scans; commit
011d6b5, archived unchanged in `results/stage1/archive/2026-12-19_initial/`)
gave, under the original single criterion, 5 approved and 43 rejected
(model, ρ) combinations and the common time step Δt* = 5e-5. Re-analysis of
the same data (`archive/.../revised_criteria_preliminary.md`):

* **Design.** K_app/K_design − 1 extrapolates to zero density consistently
  with 0 for all 12 models (intercepts −0.027 … +0.008, SE 0.011–0.017);
  7 of 12 intervals already lie within ±3 %, the rest are too wide, not
  displaced. Within each family the barriers agree at every density
  (chi-squared p 0.20–0.90), but with four replicas the pairwise 90 % CIs
  (up to ±0.06) do not yet show equivalence within ±3 %.
* **Dilute gas.** The second-virial theory of the associating gas (B_MM ≈
  −4.17, B_MD ≈ −10.2, B_DD ≈ −28.3 for every model; limiting slope of
  K_app/K: 4B_MM − 2B_MD ≈ +3.7) reproduces the measured Z within 1 % and S(k_min) within 3 % at
  ρ* ≤ 0.02, and K_app/K within 2 SE at ρ* ≤ 0.02 (2.9–6.5 SE above it at 0.05). Nonideality:
  ≈ 2 % at ρ* = 0.005, 4–5 % at 0.01 (Z/Z_ideal − 1 = −4.3 % (D2), −4.5 %
  (D3), −4.9 % (D4)), 8–11 % at 0.02; ρ* = 0.05 condenses (S(k_min) grows
  with N) and is excluded. ρ* = 0.01 is therefore at 86–97 % of the 5 %
  dilute-gas margin by theory: D4 at ρ* = 0.01 cannot be shown dilute
  within 5 % by more sampling, D2 and D3 only with pooled errors ≲ 0.005.
* **Convergence.** Many replicas, chiefly D3 and D4 at ρ* ≥ 0.01, have
  fewer than 200 effective samples (D4, ρ* = 0.02: 13–62). `stage1.py
  extend-mc` / `./full.sh extend-s1` extends them from their checkpoints,
  adds replicas where the pooled error exceeds 0.005 and adds the finite-size
  series of D2_dW7 and D4_dW7 (≈ 85 core-hours at the first campaign's
  error levels).
* **Time step.** Δt* = 1e-4 fails deterministic few-body energy criteria
  (max |ΔE| over fixed trajectories, the same initial conditions at every
  Δt) for D2_dW7, D3_dW8 and D4_dW8, i.e. in every family; longer runs cannot
  lower that maximum, so no extended 1e-4 runs were made and Δt* = 5e-5 is
  kept with unchanged criteria (1e-4 would have halved the MD cost).

**Extended campaign (December 20-21; `results/stage1/`, commit e2a523a).**
Four extension rounds (735 MC runs). Results:

* Design: all 12 models equivalent to K_design within ±3 % at zero density
  (intercepts −0.013 … +0.009, 90 % CIs within ±0.026).
* Barrier matching: shown at 7 of 9 (family, density) combinations; one
  pair each at D2/ρ* 0.02 and D4/ρ* 0.005 inconclusive (90 % CI reaching
  −0.032 and +0.032), chi-squared p 0.33–0.98 everywhere.
* Finite size: N = 256/512/2000 equivalent to N = 1000 within ±3 % for
  D2_dW7, D3_dW7 and D4_dW7 at ρ* = 0.005, 0.01, 0.02 (one inconclusive).
* Dilute gas: every model at ρ* = 0.005 within ±5 %; at ρ* = 0.01 D2 3 of
  4, D3 inconclusive (K_app/K − 1 = +0.042…+0.046, upper limits 0.052–0.060),
  D4_dW7 not dilute (Z/Z_ideal − 1 = −0.050); ρ* = 0.02 not dilute (8–11 %).
* Convergence: every replica has ≥ 200 effective samples; 12 replicas of
  506 lack a blocking plateau or have differing halves (extended in the
  next round). The replica-consistency test was mis-calibrated (chi-squared
  null for estimated errors) and was corrected after these results were
  seen (disclosed in the change log); over all states the replicas scatter
  19 % more in variance than the block errors predict, so all block errors
  are now inflated by 1.09.
* Gate: D2 accepted at ρ* = 0.005 with N = 1000; D3 and D4 wait for the
  flagged replicas and, for D4 at 0.005, more replicas (next
  `./full.sh extend-s1`, ≈ 50 core-hours). Not ready for Stage 2.

Every change of criterion is listed with its reason in section 10 of
`validation_report.md` (`patchy/report1.py`, `CHANGES`). Stage 2 is not
prepared until `stage1.py gate` on the extended campaign reports
`ready_for_stage2`; Stage 3 is not started.

**Common production density (decision of December 21).** ρ* = 0.005 is the
production density of all 12 models, so that transport is compared across
barrier heights and well depths without density as a confounding variable;
ρ* = 0.01 and 0.02 remain optional finite-density sensitivity studies.
`stage1.py gate` now uses `--density-policy common` (ρ* = 0.005) by default:
a family is approved only at that density, and Stage 2 needs all three
families (all 12 models) accepted there. Every statistical criterion is
unchanged, including the 1.09 inflation of the block errors. On the extended
campaign the common-policy evaluation gives: D2 accepted at ρ* = 0.005
(N = 1000); D3 blocked by one replica without a blocking plateau
(D3_dW9 r5); D4 blocked by two flagged replicas (D4_dW6.5 r1 with differing
halves, D4_dW8 r1 without a plateau) and the inconclusive D4 dW7–dW8 pair
(−0.0088 ± 0.0111, Welch dof 4.8). The next `./full.sh extend-s1` (round 5)
doubles the flagged replicas and adds replicas; for an inconclusive barrier
pair the planner (`stage1.py matching_targets`) now asks for the error that
gives ~80 % power to show equivalence within the unchanged ±3 % if the true
difference equals the observed one (D4_dW7/D4_dW8 at 0.005: 0.0058 per
state; the general 0.005 target is tighter, so D4_dW8 goes from 4 to ~16
replicas, D4_dW6.5 to ~10, D4_dW9 to ~8).

**Final Stage 1 (December 21; rounds 5-7, commit 2567202).** With the
block-error inflation fixed at 1.0926 (frozen before rounds 5-7, no longer
recomputed) every one of the 12 models passes at ρ* = 0.005: design
equivalence (intercepts −0.013 … +0.007), barrier matching in all three
families (all 18 pairs, 90 % CIs within ±0.021), dilute gas (K_app/K − 1 =
+0.017 … +0.028, every 90 % CI inside ±5 %; Z likewise), convergence
(min n_eff ≥ 203, replica p ≥ 0.017) and homogeneity; finite size N = 512
and 2000 (and 256 for D3) equivalent to 1000 within ±3 % for D2/D3/D4_dW7. `gates/stage1.json`
is written with `ready_for_stage2 = true` (methodology "2026-12-21 final
(frozen)", pinned by `test_the_validation_methodology_is_frozen`).
Sensitivity, disclosed in section 3a and the change log of
`validation_report.md`: the inflation recomputed from all data is 1.0534
(variance ratio 1.110); with it D3_dW6.5 at ρ* = 0.005 fails the replica-
consistency test (p = 0.0094 < 0.01; 24 replicas, no single outlier) and
Stage 1 would not be ready. The fixed, larger inflation makes that test
more lenient (and the interval tests stricter); it is the only verdict that
depends on the choice. No further Stage-1 extension is planned.

**Stage 2 pilot campaign (prepared, not run).** `./full.sh submit-s2`
(after the gate is written) runs the 12 models at ρ* = 0.005, N = 1000,
Δt* = 5e-5, 4 replicas from distinct MC states, plus the size series of
D2/D3/D4_dW7 at N = 2000, 4096, 8000 (larger boxes from 2³ copies of an MC
state), and lengthens unresolved pilots in rounds (stage2.py extend-md;
patchy_md now continues a completed MD run whose last stage is lengthened,
bit-identically; the checkpoint of a finished run keeps its open bond
events uncensored for that purpose). `stage2.py prepare --dry-run` on the committed results: 84 pilots (12
models × 4 replicas at N = 1000, T* = 1, ρ* = 0.005, Δt* = 5e-5, plus 36
size-series pilots), first round ≈ 170 core-hours by the local benchmark;
the per-replica budget is 250 core-hours. The Stage-2 report adds an
estimate of the Stage-3 production cost from the pilots (≥ 50 τ_chem and
the 5 % Green-Kubo target with 5 replicas); the a-priori estimate from the
database (`stage2.py estimate`, before any pilot) is ≈ 5,100 core-hours for
the 12 models with the database τ_chem and ≈ 77,000 if τ_chem is 15× the
database value, as the earlier D3_dW7 pilot at ρ* = 0.01 suggested. Methodology
changes relative to the earlier Stage-2 design, all fixed before any
Stage-2 data: (i) the NVE equilibration no longer scales with τ_chem
(max(200, 10 collision times); the MC initial state already has the
equilibrium composition, and the MD composition is checked against the
Stage-1 K_app instead); (ii) the run length follows the measured, not the
database, τ_chem; (iii) the production N is established by the size series
(±10 % on η, λ, D, k_f, k_b, only between resolved pilots); (iv) the
Green-Kubo error used for production planning is taken at the plateau cut
(select_window) rather than the running integral at the last lag; (v) a
state is rejected if its MD composition differs from the Stage-1 K_app.

**Stage 2 pilots, rounds 0-2, and a correction (2026-12-26).** The first
round (84 pilots) and extension round 1 (all 84 lengthened; four 24-h job
segments, finished 2026-12-25) left none of the 21 pilot states resolved;
round 2 was booked at 6,583 core-hours. 15 of the 21 states were blocked by
"no plateau of the lag-filtered rates". Cause, an error in the design of the
campaign found after seeing the data: the stable-bond rates were computed on
a fixed grid of bond ages 0-100 time units, and the plateau test of a lag
needs a later one, so no plateau beyond 50 could be found. The grid had been
chosen at ρ* = 0.05 (collision time ≈ 3); at the common density 0.005 the
collision time is 28.2, a bond needs several collisions to be stabilised,
and the rates still change with age beyond 50, so no run length could have
resolved those states. Round 2 was stopped by the investigator after about
20 h (`scancel`; every run keeps its checkpoint and can be continued). The
grid is now in units of the collision time of the state (0 and the 1-2-5
sequence from 0.02 t_coll up to half the run, `kinetics.stable_lags`); the
plateau test and its 5 % level are unchanged. Test: bonds born excited,
breaking at rate 0.05 or stabilised at rate 1/56 and then breaking at
2·10⁻⁴ (10 random seeds): the old grid finds no plateau in any of them, the
new one finds it at 5-10 collision times in all ten and recovers the
stable-bond rate within 1.5 standard errors
(`tests/test_stage2_pilots.py::test_the_collision_time_lag_grid_finds_the_plateau_the_fixed_grid_cannot`).
`collect` now analyses every run at the time of its results.json (patchy_md
rewrites it with the checkpoint at every save, also at a time limit or a
cancel); later series rows are left out and the bonds open at that time
are censored from the checkpoint (`kinetics.events_at`; exact against a run
that ended there, and against an independent reconstruction from the event
rows, `tests/test_engine_integration.py`). Provisional, from the round-1
plan with the old grid (6 states with a plateau): the chemical relaxation
time is 10-30× the database estimate (D2_dW8 ≈ 5,400, D3_dW7 ≈ 7,600,
D4_dW6.5 ≈ 11,400, D2_dW9 ≈ 17,000, D4_dW9 ≈ 92,000 time units). With the
criterion of 20 τ_chem per replica, D4_dW9 alone would need ≈ 1.8·10⁶ time
units per replica, beyond the 250 core-hour budget. Both statements are to
be checked by the re-analysis with the corrected grid.

**Stage 2 closed as unresolved; Stage 3 scope A planned (2026-12-28).**
With the corrected lag grid (commit 2a1d76e, results in 7fde061) none of the
12 states passes the original gate (run/τ_chem 2.4-19.8 < 20 everywhere,
size requirement inconclusive, D3_dW7 MD composition +0.178 [+0.058,
+0.298] against the Stage-1 K_app). The project lead closed Stage 2 as
unresolved under that gate (not passed) and moved to Stage 3, scope A.
`stage2.py close --write` keeps the gate, its evaluation and every finding
(`gates/stage2.json`, `results/stage2/closure.md`); the Stage-2 report,
summary and gate evaluation are unchanged. Findings recorded there, all
from the existing data:

* τ_chem from the lasting-dimer rates is 12-28× the database estimate; a
  committed bond lasts with probability 0.045-0.083.
* 20 τ_chem in the 4 existing pilots of each state would cost 7,323 more
  core-hours (34 days for the slowest pilot), and the original production
  plan another 28,574: the pilots would become the production runs. It is
  also not needed for unbiased estimates (next point).
* The NVE replicas run at their own temperatures, 0.957-1.033, and the
  composition, rates and transport follow them. Because the replicas start
  from canonical MC states, the replica temperature has canonical mean 1 and
  is a valid control variate. With a coefficient common to all runs
  (dlnK/dT = −4.99 ± 1.00) the D3_dW7 difference becomes +0.096 [−0.076,
  +0.268]: not significant, not within 5 % either, so **not resolved**. Over
  the 21 states one raw difference at 5 % is what chance gives; with Holm's
  correction none is significant. Post hoc, not a change of the gate.
* The Green-Kubo prefactors used the target T = 1 instead of the replica
  temperature (adds replica scatter, up to ~6 % for λ). Stage 3 corrects it.
* The D4 bulk-stress correlation time (0.007-0.011 vs 10-830 for D2/D3) is
  not understood (plausibly fast bond vibrations; untested).

The Stage-3 plan (`results/stage3/plan.md`, criteria `patchy/plan3.py`,
`gates/stage3_plan.json` with `approved: false`) was prepared and NOT
launched: 8 replicas per state (the 4 pilots continued), errors from
replica scatter only, the temperature control variate with family-pooled
coefficients, phase 1 to 5 % and phase 2 to 2.5 %, a slow-tail test of every
Green-Kubo integral, an extension model with the slow composition part
decaying as an Ornstein-Uhlenbeck time average, a size comparison N = 1000
vs 8000, Holm-corrected composition tests, barrier-equivalence tests within
±5 % per family. Budget: 6,602 new core-hours (upper estimate 10,005), the
longest replica ≈ 250 h. With 2.5 % per state the barrier test has 80 %
power only for margins of ≈ ±8 %; powering it for ±5 % needs ≈ 1.5 % per
state, 10,488 core-hours (option B in the plan). [Corrected 2026-12-30,
below: 1.5 % gives ~59 % power, 80 % needs ~1.24 %.] Bulk viscosity: desk
assessment only; the Mandelstam-Leontovich prediction truncated at the
Green-Kubo cut fits the preliminary values with slope 0.55 ± 0.04 and
χ² = 39.2 / 19 (p ≈ 0.004), so it is not validated by them. Tested
locally: the estimators (`tests/test_stage3_plan.py`), a toy campaign
end to end with the engine (`tests/test_stage3_campaign.py`), and the
follow-up job chain with a stand-in sbatch (resubmission, extension, stop
after phase 1, phase 2). Not tested: anything on DelftBlue.

**Approval of Stage 3 (option B, phase 1 only) and a correction of the
power calculation (2026-12-30).** The project lead approved option B
(phase-2 target 1.5 % per state, intended for 80 % power of the ±5 % barrier
test) and phase 1 only. Checking the assumptions before recording the
approval showed an error in my power formula: the precision for "80 %
power" used z = 0.84, the one-sided quantile, but an equivalence test (two
one-sided tests) must clear both bounds, which needs z = 1.28 at zero true
change. A simulation of `plan3.barrier_test` itself (8 replicas per barrier,
errors estimated from the replicas, 20,000 data sets per cell) gives 59 %
power at 1.5 % per state and 80 % at 1.24 % (normal approximation: 1.27 %);
for a true change of 2 % (3 %) the power at 1.24 % is 56 % (35 %). The
criteria now use z = 1.2816 for the barrier test (`power_z`); the phase-2
target stays at the approved 1.5 % and is confirmed at the phase-1 review
(80 % at 1.24 % would cost 14,460 instead of 10,488 core-hours). The size
comparison keeps its budgeted lengths (`size_power_z` 0.84, ~60 % power
within its margins), because the project lead put the precision of the
barrier comparison before an extensive finite-size campaign. Phase 1 is
the same under both targets: its lengths did not change. The same z = 0.84
was used for the "80 % power" run lengths of Stage 1 (`report1`) and
Stage 2 (`pilot2.POWER_Z`); both stages are closed and are left as they
are. Power only sets how likely a run is to reach a verdict, so no Stage-1
or Stage-2 verdict changes. Also found in the simulation: when the
straight-line fit is rejected at p < 0.01 the test switches to pairwise
comparisons, and with estimated errors that happens in ~3 % of data sets
without any curvature (nominally 1 %). Approval is recorded with
`stage3.py approve` (`approved_phases`); `extend --phase 2` refuses until
phase 2 is approved. Tests: `tests/test_stage3_plan.py` (simulated power,
the phase gate).

**Phase-1 deviation: continued pilots ran past the phase-1 length
(found 2027-01-01, during phase 1).** After two 24-h segments 46 of 116
runs were still going where the plan predicted about 34. The measured
seconds per step equal the Stage-2 benchmark (e.g. 8.13·10⁻⁵ for D4_dW9,
6.32·10⁻⁴ for D4_dW7 at N = 8000), so the runs are not slower; a first
reading in chat that they were about 1.5× slower was wrong. The cause is an
error in `stage3.py prepare`: a copied Stage-2 pilot was only ever
lengthened to the phase-1 length, never shortened, but the pilots still
carried the targets of the extension round that was cancelled on
2026-12-26. So the continued pilots of D2/D3/D4_dW9 and of the three
N = 8000 states run on to those targets (for D4_dW9 about 460,000 instead
of 230,000; the 103 h left that was measured matches this). The new
replicas have the planned length. Consequences, estimated from the
measured hours left: about 3,000 core-hours more than planned for phase 1
(about 8,300 instead of 5,300) and about one day later (the D4_dW7 N = 8000
pilots end about 20 h after the new replicas of that state, which set the
end of phase 1 in any case). No data are lost or biased: every replica
starts from an equilibrium MC state, so replicas of unequal length are
still unbiased; the longer pilots give those replicas smaller errors.
Decision: the running pilots are left as they are (shortening a run
already past its new target is an untested engine path). Fixes, not
affecting the runs in progress or the frozen criteria: a freshly copied
pilot gets the phase-1 length; `extend` never shortens a replica
(`needs_lengthening`), which matters for the automatic phase-1 extension
round because it takes the shortest replica as the current length. Tests:
`tests/test_stage3_campaign.py` (a pilot with a leftover longer target;
fails on the old code) and `test_an_extension_never_shortens_a_replica`.

**Helfand analysis of the 9 finished states (interim, 2027-01-02).** The
cluster output in `results/stage3/gkcheck/` covers D2-D4 at barriers 6.5,
7 and 8. It is interpreted in `analysis.md`:
* all numerical checks are clean; repairing the outliers changes eta by
  <= 0.01 %;
* there is no general tail (p = 0.13);
* the barrier-6.5 tail pattern persists on the same data (post hoc);
* the eta barrier comparison depends on the window.

The cost preview from these 9 states is in `analysis.md`. The final
12-model run follows phase 1, and the barrier-9 predictions are pending.

**Phase-1 review preparation: viscosity cost and the eta label
(2027-01-02).** The project lead accepted the D2 Helfand checks and
retained the campaign and the frozen estimator. Added:
* `patchy/visc_cost.py` and the cost section of `gk_check.py`, tested in
  `tests/test_visc_cost.py`. Per state it gives the time factor,
  core-hours, wall-hours, extension rounds and the 80 % upper bound needed
  to bring each observable, and eta at longer windows, to 1.5 % or 1.27 %.
  It compares observable-specific and uniform extension totals.
* A display-only eta convergence limitation in the Stage-3 report, with
  the eta barrier verdicts marked provisional. Values, verdicts and
  criteria are unchanged; a test checks that the summary is untouched.
* A fix to the barrier table's separator row.

Interim D2 preview and the post-phase-1 procedure:
`results/stage3/gkcheck/analysis.md`. No production run is proposed.

**Einstein-Helfand results for D2 (2027-01-02).** Source:
`results/stage3/gkcheck_helfand/`; interpretation in
`results/stage3/gkcheck/analysis.md`.
* GK and Helfand agree: 0.1-0.3 % at t_cut (a correlator systematic of the
  same sign in all states), inside the noise beyond.
* No stress offsets (chi^2 p 0.07-0.44), no energy drift (<= 6e-5 per
  particle per run), no non-stationarity (halves and blocks).
* The increment-residual "restart artefact" flag was a mis-calibrated
  screening threshold on a heavy-tailed quantity. G is exact (local
  full-resolution runs give 4e-9; uninterrupted runs at production spacing
  reach 67 SD), and stops and kills mid-production are
  bit-exact: new Rust test
  `an_md_run_stopped_and_killed_mid_production_resumes_bit_for_bit`. The
  flag is replaced by tail counts and the eta change on repairing outliers.
* The D2 tail is at noise level with opposite signs (+5.2, -3.1, +1.1 %).
  The D2 barrier effect on eta (+5-6 % for barriers 7 and 8 over 6.5) holds
  for all estimators up to lag about 300 and is undecided at lag 1000.

The frozen estimator, criteria and campaign are unchanged.

**Einstein-Helfand analysis of eta (option C, approved 2027-01-02).**
`patchy/helfand.py` and `gk_check.py --helfand` (batch job `./full.sh
helfand-s3`, `pipeline/slurm/gkcheck.sh`) compute, from the stored running
integrals of the traceless stress:
* the mean-square curves, window slopes (raw and mean-removed,
  bridge-corrected) and the classical coefficient;
* paired comparisons with the frozen Green-Kubo value and the fixed cutoffs
  300 and 1000;
* the Green-Kubo integral against the Helfand local slope;
* stress-offset chi^2 tests, energy drift, storage-grid and restart-artefact
  checks, and block and half-run sampling checks.

The windows and checks were fixed before any production Helfand result
(`results/stage3/gkcheck/analysis.md`). The barrier-9 predictions are
evaluated by `gk_check.barrier9_predictions` as recorded. Tests:
`tests/test_helfand.py` covers synthetic stress with a known eta, an
injected offset and jump, and the prediction evaluation with mock barrier-9
states; the toy campaign covers the rest. The frozen estimator, the
criteria, the running chain (stage3_next.sh is unchanged) and the phase-2
budget are unchanged.

**Green-Kubo cutoff check on the cluster (2027-01-02).** `gk_check.py` on
the 9 finished states (`results/stage3/gkcheck/`, interpretation in
`analysis.md`): the D2_dW6.5 flag survives leave-one-out; eta rises beyond
the plateau cutoff in general (+3.3 +- 1.4 % at 10 t_cut, 9 of 9 positive
at 20 t_cut), more at barrier 6.5 (post hoc, z 2.4); the eta barrier
comparison depends on the cutoff. lambda is not affected. Predictions for
barrier 9 are recorded before its data. `gk_check.py --from-json` adds
grouped tables without the trajectories. Nothing in the campaign changed.

**Check of the self-diffusion reference and of the Green-Kubo cutoff
(2027-01-01, after the interim phase-1 report; read-only).** The interim
report showed D 16-20 % above its Chapman-Enskog reference in every state.
`dilute_check.py` (module `patchy/dilute.py`, tests `tests/test_dilute.py`,
report `results/dilute_check/report.md`):

* The production core is LJ between the A sites truncated at 2.5 and
  shifted in energy (not shifted-force). An independent collision-integral
  code (adaptive quadrature, orbiting and cutoff breakpoints) reproduces the
  Monchick-Mason LJ tables (Cantera, delta* = 0) to <= 0.013 % for
  Omega11* and <= 0.07 % for Omega22* at T* = 0.5-5. The cutoff lowers
  Omega11* by 0.94 % (D +0.96 %); the report's reference already used it
  (29.659 vs 29.669 now). The earlier module (`patchy/collision.py`,
  `models/lj_reference.json`) has a 0.45 % error at low energy from its
  b grid (0.13 % in the untruncated Omega11*, 0.04 % in the truncated one);
  it is not changed, the difference is documented and tested.
* Prefactors, units (m = 1, mu = m/2), density (units per volume) and the
  MSD estimator are confirmed by local point-particle MD of the same core:
  D = 29.58 +- 0.16 vs CE 29.67.
* The cause is the monomer itself: a rigid two-site body (m_A = m_B = 1/2,
  |AB| = 1) whose core sits 1/2 from the centre of mass. Local nonreactive
  MD with the production mechanics gives D = 35.46 +- 0.20 (+19.5 %); the
  first CE approximation of that body by classical-trajectory Monte Carlo
  (checked against the exact sphere result, time step converged) gives
  +18.5 +- 1.1 %. With the MC dimer fraction and dimer collision rates the
  production D of D2, D3 and D4 is reproduced to 0.0, -0.4 and -0.2 % (+-0.6 %).
  eta and lambda of the nonreactive two-site gas agree with the sphere
  (+Eucken) values within its 3 % precision.
* Not applied (proposal in the report): nonreactive two-site baselines on
  the cluster as the chemistry-free reference; the theory column is not used
  by any criterion.

`gk_check.py` (read-only, run on the cluster; toy-campaign test) applies
one procedure to every finished state: running integrals beyond the
state's cutoff, at common cutoffs for all states (the barrier comparison
with one cutoff), per replica with leave-one-out, and optionally the
Einstein-Helfand estimate. `stage3.gk_curves` factors out the curves of
`replica_values` unchanged. From the interim summary alone: one flag in 18
tail tests (chance level about 1 in 6), pooled eta change +3.3 +- 1.4 %,
largest at barrier 6.5 in all three families (post hoc, z 2.5); undecided
until gk_check runs.

**Report display fixes (2027-01-01, after the interim phase-1 report).**
The 95 % intervals of the lasting-dimer lifetime and of τ_chem were drawn
with 1 degree of freedom instead of the replica dof (about 5× too wide; the
relative errors were right). The barrier table was headed "6.5 -> 9" while
barrier 9 was still missing; it now lists the barriers used. Estimates and
verdicts are unchanged.

Test change (2026-12-28):
`test_engine_integration.py::test_a_cancelled_run_is_analysed_at_its_last_checkpoint`
sent the stop signal after a fixed 12 s and then required t > 30; on a
slower container the run reached 28 and the test failed (2 of 3 runs). It
now sends the signal once results.json is past t = 31 (at most 300 s); the
assertions are unchanged.

## 4. What requires the cluster (not run)

* Stage 1 at full statistics: 2·10⁵ MC cycles × 4 replicas for D = 2, 3, 4 ×
  4 barriers × 4 densities, the finite-size series (256, 512, 1000, 2000) and
  the gate (n_eff ≥ 200, |K/K_db − 1| ≤ 5 %, trimer bound ≤ 10⁻³, homogeneity).
* Time-step scans for every model (only D3/ΔW = 7, 9 were run locally).
* Stage-2 pilots long enough to resolve τ_chem (≥ 20 τ_chem ≈ 10⁵ τ at
  ΔW = 7, more at higher barriers), finite-size pilots, the Δt check of the
  rates (`--dt-check 0.5 2`).
* The nonreactive two-site benchmark and the reactive sampling/Δt checks of
  the Stage-3 validation group.
* All Stage-3 production, the replica/multi-tau/bootstrap UQ on production
  data, isotropy, finite-size and long-time-tail analyses, figures 8–16 with
  real data and the theory comparison.
* The DelftBlue profile takes the values of `runs/config.sh` (in use
  there for the PatchyLJ campaigns); the Snellius values were not verified
  on the machine (`pipeline/slurm/clusters.json` lists them).
* First DelftBlue run of Stage 1 (December 2026): the build, the
  verification and all 240 MC runs completed; 7 of the 12 time-step scans
  completed, and 5 (D2_dW7 and the D4 models) ran past the 5.1 h job limit
  three times. The estimate had assumed 4e-5 s per fluid step at any
  density, and a scan restarted from zero. Fixed: the estimate uses the
  measured density dependence; a scan resumes after its last finished
  sub-run; resubmissions contain only the unfinished runs; `./full.sh
  resume-s1` finishes the stage. The Stage-1 results are not in the
  repository yet. The Stage-1
  launch chain (verification → MC → resubmission → collect → time-step
  scans → gate evaluation) was tested end to end in the container with a
  stand-in `sbatch`, including the resubmission of an unfinished run, and
  `./full.sh submit-s1` (build job → chain) with the DelftBlue settings of
  `runs/config.sh`.

## 5. Exact execution commands

Stage 1 in one command (DelftBlue, HAL or Snellius login node, settings
from `runs/config.sh`; see `pipeline/README.md`, "Cluster profiles and
DelftBlue"):

```bash
cd /scratch/$USER/reactive-md && git pull && ./full.sh submit-s1
```

then `./full.sh status-s1`, `./full.sh collect-s1` and, after reviewing
`pipeline/results/stage1/report.md`, `./full.sh gate-s1 --write`.

Step by step, from the repository root on a login node (after checking
the cluster profile in `pipeline/slurm/clusters.json`):

```bash
pipeline/slurm/build.sh
```

```bash
python3 pipeline/stage1.py verify
```

Stage 1:

```bash
python3 pipeline/stage1.py prepare-mc
```

```bash
sbatch $PATCHY_RUNS/stage1/tasks/mc.sbatch
```

```bash
python3 pipeline/stage1.py collect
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

Stage 2:

```bash
python3 pipeline/stage2.py bench
```

```bash
python3 pipeline/stage2.py estimate --families 2 3 4 --tau-scale 15
```

```bash
python3 pipeline/stage2.py prepare --dt-check 0.5 2 --tau-scale 15
```

```bash
sbatch $PATCHY_RUNS/stage2/tasks/pilot.sbatch
```

```bash
python3 pipeline/stage2.py status --resubmit
```

```bash
python3 pipeline/stage2.py collect
```

```bash
python3 pipeline/stage2.py gate --write
```

Review `pipeline/gates/stage2.json` and set `"reviewed": true`. Then Stage 3:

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
python3 pipeline/stage3.py status --resubmit
```

```bash
python3 pipeline/stage3.py collect --group production
```

Every `sbatch` script can be resubmitted unchanged: completed runs return
immediately, interrupted runs continue bit-for-bit from their checkpoint.

## 6. Outstanding scientific questions

1. **Stabilisation vs barrier crossing.** The pilots show that the barrier
   sets the crossing flux (TST holds within 6 % at ΔW = 7), but only ~10 %
   of crossings become stable dimers at ρ = 0.01. If stabilisation needs a
   third body, the stable k_f and k_b grow with ρ (fall-off kinetics) while K
   stays fixed, and τ_chem ∝ 1/ρ. That changes the interpretation "the
   barrier controls the chemistry": it controls the attempt flux, and energy
   transfer controls the fraction that sticks. Needed: pilots at 2–3
   densities per model to measure k(ρ). An energy-based definition of a
   stable dimer (pair energy below 0 after the crossing) would be a sharper
   alternative to the lag filter; the engine does not yet record pair
   energies at events.
2. **ρ = 0.05 at T* = 1** clusters in the local MC (S(k_min) 2–2.7× ideal,
   K 8–22 % high). T* = 1 is below the critical temperature of the
   truncated-shifted LJ fluid (≈ 1.08 for r_c = 2.5 in the literature —
   quoted from memory, to be checked) and dimerisation adds attraction.
   Long, larger-N MC will decide whether ρ = 0.05 is excluded.
3. **Time step**: Δt = 5e-5 passes everywhere; Δt = 1e-4 is undecided
   (§3.3) and halves the cost if it passes the 1000 τ cluster scans. Independently
   of Δt, a drift of 2e-7 per particle per τ would heat a 10⁶ τ production by
   ~8 %. The Stage-2 gate now converts the pilots' measured drift into the
   temperature change over each planned production and warns above 0.5 %;
   long productions may have to be split into NVE segments with a rescale
   in between (not automated yet).
4. **Bulk viscosity cost**: a slow chemical tail with relaxation time τ
   needs T·replicas ≈ 6 τ/ε² for a relative error ε. With τ_chem ≈ 4.5·10³ τ
   (ΔW = 7) and ε = 5 %, that is ~10⁷ τ in total per state; ΔW = 9 is ~10×
   worse. The zero-frequency η_V at high barriers is likely unreachable by
   GK at acceptable cost; η_V(ω) above 1/τ_chem plus the measured τ_chem and
   relaxation strength (Mandelstam–Leontovich) is the feasible
   alternative. This decision belongs to the Stage-2 review.
5. **Which λ is compared with theory**: the code reports λ from the total
   energy current at k = 0. Whether that equals frozen + Butler–Brokaw
   (equilibrium-chemistry) conductivity, and on which time scale the
   reactive part appears in the ACF, has to be settled before the
   theory comparison. The reactive dilute-gas theory "supplied with the
   research project" was not available here; `theory.reactive_transport_theory`
   is a clearly labelled baseline (Chapman–Enskog monomer + Eucken + Butler–Brokaw
   + Mandelstam–Leontovich), to be replaced or extended by that theory.
6. **TST at ΔW = 9**: k_f/k_f,TST = 0.48 from only 11 events; needs the
   longer pilots.
7. **Fortran cross-check**: the generator listing lacks the `Sstep`
   function; a driver implementing it from the HTML was used for the
   Fortran comparison (agreement 1e-9).

## 7. Estimated computational requirements

From `stage2.py estimate` with the measured per-step cost (container
timings; Snellius `rome` cores are expected to be comparable or faster —
re-run `bench` there), N = 1000, 5 replicas, Δt = 1e-4 (rows at 5e-5 —
the step the local Stage-1 evidence selects — cost twice as much), families D = 2, 3, 4
× 4 barriers × 4 densities (48 states). Production length is the largest of
50 τ_chem, the GK statistics measured in the LJ benchmark, and the
chemical-tail term of η_V:

| scenario | total core-hours |
|---|---|
| database τ_chem (TST, assumed κ), ε = 5 % | 1.5·10³ (D2) + 2.6·10³ (D3) + 3.8·10³ (D4) ≈ 8·10³ |
| τ_chem × 15 (pilot-measured at D3/ΔW = 7), ε = 5 % | ≈ 1.2·10⁵ |
| τ_chem × 15, ε = 10 % | ≈ 3·10⁴ |
| τ_chem × 15, ε = 5 %, Δt = 5e-5 | ≈ 2.4·10⁵ |
| all six families, database τ, ε = 5 % | ≈ 2.2·10⁴ |

Single states (τ × 15, ε = 10 %): D3/ΔW = 7, ρ = 0.01: T ≈ 5·10⁵ τ, ~45
core-hours per replica, ~4 GB per replica; D3/ΔW = 9, ρ = 0.01: T ≈ 4·10⁶ τ,
~320 core-hours and ~28 GB per replica. Stage 1 (MC + scans) is
≈ 10²–10³ core-hours; Stage-2 pilots that resolve τ_chem are ≈ 10 core-hours
per replica at ΔW = 7 and ≈ 10² at ΔW = 9. The η_V chemical term dominates
the high-barrier states (question 4); dropping the ε = 5 % requirement for
the zero-frequency η_V alone removes most of the cost.
`models/cost_estimate.csv` holds the per-state numbers of the τ × 15,
ε = 5 % scenario.
