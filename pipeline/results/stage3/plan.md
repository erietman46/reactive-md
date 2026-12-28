# Stage 3 plan (scope A): production of D, eta, lambda and the reaction kinetics

Generated from the Stage-2 summary of 2026-12-26T14:47:11 (commit `2a1d76e0d574c991697ffbfc5768615515b4e94b`). **Nothing has been submitted.** The plan becomes binding when `pipeline/gates/stage3_plan.json` is approved; the criteria are then frozen (pinned by `tests/test_stage3_plan.py`).

## 1. In short

* All 12 models (D2, D3, D4 x barriers 6.5, 7, 8, 9) at rho* = 0.005, T* = 1.0, dt* = 5e-05, N = 1000, potentials unchanged; no bulk-viscosity production.
* 8 independent replicas per state (D4_dW7: 6, the number of its Stage-1 MC states): the 4 Stage-2 pilots are copied and continued, the others start from further MC states with the identical protocol.
* Phase 1 to 5.0 % relative standard error, then phase 2 to 2.5 % where it is not yet met, by lengthening the runs to what the measured errors require.
* System size: N = 1000 against N = 8000 for one barrier per family, per observable, with predefined margins.
* **Budget: 6,602 core-hours** of new simulation (upper estimate 10,005), reusing 2,851 core-hours of pilots. Longest single replica: 247 h (N = 8000); production: 102 h.

## 2. Stage 2 status

Stage 2 is closed as **unresolved** under its original 20-relaxation-time criterion (not passed); the gate, its evaluation and every unresolved finding are kept in `pipeline/gates/stage2.json` and `pipeline/results/stage2/closure.md`, which also explains why meeting that criterion with separate pilots is inefficient. Stage 3 answers the open questions inside the production validation:

| Stage-2 open item | where Stage 3 answers it |
|---|---|
| run/tau_chem < 20 | not needed for unbiased estimates (replicas start canonical); slow chemistry in the errors through independent replicas, the composition covariate and the extension model (section 3) |
| size requirement inconclusive | targeted size comparison per observable (section 5) |
| MD vs MC composition (D3_dW7) | predefined composition test with 8 replicas, the temperature control variate and Holm's correction (section 6) |
| bulk viscosity unresolved | desk assessment only, no jobs (section 9) |

## 3. Estimation and uncertainty

* **Independent replicas only.** Each replica starts from its own Stage-1 MC state: an equilibrium sample of the same Hamiltonian at T = 1, composition included. The replica ensemble is canonical and stays so under NVE, so replica means are unbiased at any run length relative to tau_chem, and the scatter of independent replicas contains every slow chemical fluctuation. Errors come only from that scatter (dof = replicas - 1), never from time blocks or from the short velocity, stress or heat-current correlation times.
* **Temperature control variate.** In NVE every replica runs at its own temperature (Stage 2: 0.957-1.033). Its canonical mean is exactly 1, so each observable is reported as ybar - b (Tbar - 1), unbiased for any b. b is fitted in common over the four barriers of a family (more dof than per state). In the Stage-2 data this cut the error of D 2-5 fold; for eta and lambda phase 1 will measure it (the budget does not assume it).
* **Green-Kubo at the replica temperature.** The prefactors 1/(V T) and 1/(V T^2) use each replica's temperature (Stage 2 used the target 1).
* **Slow chemical relaxation.** (a) The replica-mean composition minus its MC value is a second covariate: it gives the composition-adjusted estimate (secondary) and the slow part of each error. (b) An extension is planned with the fast part of the variance falling as 1/t and the slow part as the time average of an Ornstein-Uhlenbeck process with the measured tau_chem, so a run much shorter than tau_chem is not lengthened in the belief that time alone helps. (c) Every Green-Kubo integral is tested for a slow tail beyond its plateau cut, up to max(10 t_cut, 1000) (at most 5% of the run): flagged when the change differs from 0 at z > 2.576 and exceeds half the precision target; a flag forces an extension.
* **Kinetics.** Lasting-dimer rates at the plateau lag (collision-time lag grid), the lasting probability, the mean lifetimes and tau_chem = 1/(k_b + 4 k_f rho_M); error = the larger of the counting error and the replica scatter after the temperature adjustment (dissociation is activated: a 3 % temperature spread moves k_b by up to 40 %).

## 4. Convergence criteria (frozen on approval)

| criterion | value |
|---|---|
| precision (relative SE at T = 1) of D, eta, lambda | phase 1 5.0 %, phase 2 2.5 % |
| precision of k_f, k_b, lasting probability (lasting dimers) | 5.0 % (the rates of all committed bonds come with < 1 %) |
| replicas | 8 (at least 6) |
| slow-tail test | lag max(10 t_cut, 1000), z > 2.576, > 50% of the target |
| size test | N = 1000 vs 8000 (D2_dW7, D3_dW7, D4_dW7), 8 replicas at N = 8000; margins: D +-5%, kf_all +-5%, eta +-10%, lambda +-10%, kf_stable +-10%, kb_stable +-10%, p_stable +-10%, K +-10% |
| barrier equivalence margin | +-5% total change over dW 6.5 -> 9 within a family |
| composition | Holm-corrected difference at 5%; equivalence +-5% (pooled over states and per family) |
| extension per round | x1.2 the requirement, within [1.25, 4.0] x the current length |
| budget caps | 600 core-h per replica; 4 rounds per phase; the chain stops after phase 1 for review |

Equivalence always means that the 90 % interval lies inside the margin (two one-sided tests). A difference that is not significant is reported as inconclusive, never as no effect.

## 5. Production system size

N = 1000 is not assumed sufficient. For D2_dW7, D3_dW7 and D4_dW7 every observable is compared between N = 1000 and N = 8000 (box 58.5 vs 117, mean free path ~45); the Stage-2 pilots at 2000 and 4096 enter a 1/L trend fit as supporting evidence. Verdict per observable: equivalent -> N = 1000 for that observable in its family; different -> the observable needs the larger box (contingency, not in this budget); inconclusive -> the size series is extended.

Why these margins: D and the formation rate of all bonds are cheap to measure precisely at both sizes (+-5 %). For the collective currents (eta, lambda) the error per unit of simulated time does not fall with N (measured in Stage 2), so their cost grows with N: a +-5 % size test of eta and lambda would cost 14,505 core-hours at N = 8000 alone, against 2,854 for the Stage-2 margin of +-10 %. The error budget of each pair is split between the two sizes at the least cost. Within a family the barrier comparisons are made at the same N, density and K, so a size bias largely cancels there; it matters for the absolute values and the theory comparison. The all-bond dissociation rate is not a size test quantity: its bound time is dominated by the lasting dimers, so it follows the slow composition (Stage-2 replica scatter 3-16 %).

## 6. Analyses

1. **MD vs MC composition and finite size:** T = 1 estimate of K_md per state against the Stage-1 K_app; Holm over all states; pooled ratio within +-5%. Stage 1 already showed by MC that K_app does not depend on N within +-3 % (N = 256-2000).
2. **Kinetics:** k_f, k_b, the lasting probability, lifetimes and tau_chem with errors, per state.
3. **Barrier dependence per family:** weighted linear trend of each transport coefficient over dW = 6.5-9 (K is the same within a family), equivalence within +-5% of the total change; pairwise differences when the trend is not linear; the smallest margin the data support is reported as well.
4. **Theory:** Chapman-Enskog (second approximation, exact scattering of the truncated LJ) for eta, D and the translational lambda, the Eucken rotational term, Butler-Brokaw for the reactive lambda. **Your own analytical dilute-gas predictions were never supplied to the pipeline**; they are compared too as soon as they are put in `pipeline/models/analytical_predictions.json` (`{"source": ..., "models": {"D2_dW6.5": {"D": ..., "eta": ..., "lambda": ...}}}`).
5. **Influences, separately:** equilibrium composition (within-state coefficient d q/d f_units: the replicas share one Hamiltonian and differ only in composition history), well depth (family against family, beyond what the composition predicts), chemical timescale (within a family, d ln q / d ln tau_chem at fixed K).

### Power of the barrier test (read before approving)

At the 2.5 % target the trend test has 80 % power only for margins of about +-8 %. The predefined margin of +-5% needs about 1.5 % per state: 10,488 core-hours instead of 6,602 (option B below). With the default budget an outcome 'inconclusive at +-5 %' is likely for lambda (perhaps eta), together with the margin that is supported. D will very probably reach it (its errors after the temperature adjustment are ~0.3-1 %).

## 7. Replicas and protocol

Protocol of the pilots: Langevin preparation (gamma = 1), NVE equilibration, NVE production; no velocity rescaling (it would fix the kinetic energy instead of sampling the canonical energy, and the temperature control variate relies on that). New replicas copy the stages and sampling of the state's pilot replica 0; seeds follow the run id. The Stage-2 directories are copied, never changed.

## 8. Computational budget

From the Stage-2 pilot errors: an error falls as 1/sqrt(replicas x production), so the production per replica t = max over observables (c / target)^2 / replicas, c = relative error x sqrt(total pilot time). Transport constants are the root mean square over the four states of a family (a 4-replica error is itself uncertain by ~40 %); kinetics constants are per state. Measured seconds per step. Upper estimate: transport errors x 1.24 (80 % bound).

| model | N | reps | pilot t | phase 1 t | new core-h (phase 1) | phase 2 t | driver | new core-h (phases 1+2) | wall h / replica | t / tau_chem |
|---|---|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 1000 | 8 | 42,000 | 42,000 | 72 | 112,696 | lambda | 313 | 48 | 53.1 |
| D2_dW7 | 1000 | 8 | 52,000 | 52,000 | 89 | 182,427 | lambda | 533 | 78 | 52.2 |
| D2_dW8 | 1000 | 8 | 68,259 | 74,195 | 137 | 112,696 | lambda | 269 | 48 | 16.7 |
| D2_dW9 | 1000 | 8 | 103,674 | 209,442 | 536 | 209,442 | kf_stable | 536 | 89 | 12.5 |
| D3_dW6.5 | 1000 | 8 | 42,000 | 42,000 | 72 | 42,000 | eta | 72 | 18 | 8.5 |
| D3_dW7 | 1000 | 8 | 62,865 | 62,865 | 109 | 101,745 | kf_stable | 245 | 44 | 12.2 |
| D3_dW8 | 1000 | 8 | 36,000 | 72,727 | 189 | 72,727 | kb_stable | 189 | 31 | 4.8 |
| D3_dW9 | 1000 | 8 | 159,776 | 182,601 | 357 | 182,601 | kb_stable | 357 | 79 | 4.3 |
| D4_dW6.5 | 1000 | 8 | 61,835 | 61,835 | 110 | 92,549 | lambda | 219 | 41 | 9.0 |
| D4_dW7 | 1000 | 6 | 71,078 | 71,078 | 63 | 199,751 | lambda | 406 | 89 | 11.4 |
| D4_dW8 | 1000 | 8 | 113,827 | 113,827 | 201 | 113,827 | lambda | 201 | 50 | 2.9 |
| D4_dW9 | 1000 | 8 | 229,989 | 229,989 | 409 | 229,989 | kb_stable | 409 | 102 | 2.5 |

Size comparison (N = 8000; the N = 1000 dW7 states carry their share in phase 2 above):

| model | N | reps | pilot t | t | driver | new core-h | wall h / replica |
|---|---|---|---|---|---|---|---|
| D2_dW7 | 8000 | 8 | 22,196 | 66,439 | lambda | 1,478 | 222 |
| D3_dW7 | 8000 | 8 | 22,114 | 23,071 | lambda | 326 | 78 |
| D4_dW7 | 8000 | 6 | 30,988 | 70,623 | lambda | 1,049 | 247 |

| core-hours (new) | central | upper |
|---|---|---|
| production, phase 1 (to 5 %) | 2,344 | 2,348 |
| production, phases 1+2 (to 2.5 %) | 3,749 | 5,066 |
| size comparison | 2,854 | 4,940 |
| **campaign** | **6,602** | **10,005** |
| pilots reused (already spent) | 2,851 | |

| option | campaign core-hours | what it buys |
|---|---|---|
| A (default) | 6,602 | 2.5 % on D, eta, lambda; size within +-10 % (eta, lambda) |
| B: barrier test powered for +-5 % | 10,488 | 1.5 % per state on D, eta, lambda |
| C: size test of eta, lambda within +-5 % | 22,006 | stricter size claim |

Not included: a larger production box for an observable that fails the size test, and anything for bulk viscosity.

## 9. Bulk viscosity: desk assessment (no jobs)

The preliminary Stage-2 Green-Kubo values are kept. The Mandelstam-Leontovich chemical bulk viscosity eta_V = (K_S,frozen - K_S,equilibrium) tau_UV needs only thermodynamics (database) and the measured lasting-dimer rates, i.e. no dedicated simulation. A Green-Kubo integral cut at t_cut contains only the fraction 1 - exp(-t_cut / tau_UV) of a Debye relaxation; that truncated prediction is what the preliminary values can be compared with:

| model | N | tau_UV | eta_V (M-L) | t_cut | fraction decayed | M-L truncated | GK (Stage 2) |
|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 1000 | 2,014 | 0.189 | 430 | 0.19 | 0.0364 | 0.0805 +- 0.014 |
| D2_dW7 | 1000 | 3,388 | 0.321 | 307 | 0.09 | 0.0278 | 0.053 +- 0.0068 |
| D2_dW7 | 2000 | 3,207 | 0.304 | 1.31e+03 | 0.34 | 0.102 | 0.121 +- 0.022 |
| D2_dW7 | 4096 | 3,207 | 0.304 | 81.9 | 0.03 | 0.00766 | 0.0371 +- 0.0034 |
| D2_dW7 | 8000 | 3,200 | 0.303 | 118 | 0.04 | 0.0109 | 0.0361 +- 0.002 |
| D2_dW8 | 1000 | 6,710 | 0.644 | 369 | 0.05 | 0.0344 | 0.0615 +- 0.0087 |
| D2_dW9 | 1000 | 18,966 | 1.84 | 1.72e+03 | 0.09 | 0.159 | 0.112 +- 0.013 |
| D3_dW6.5 | 1000 | 3,550 | 0.917 | 3.28e+03 | 0.60 | 0.553 | 0.619 +- 0.12 |
| D3_dW7 | 1000 | 5,270 | 1.37 | 5.24e+03 | 0.63 | 0.862 | 1.12 +- 0.23 |
| D3_dW7 | 2000 | 5,536 | 1.44 | 1.31e+03 | 0.21 | 0.303 | 0.223 +- 0.035 |
| D3_dW7 | 4096 | 5,414 | 1.4 | 1.97e+03 | 0.30 | 0.428 | 0.496 +- 0.11 |
| D3_dW7 | 8000 | 5,632 | 1.46 | 76.8 | 0.01 | 0.0198 | 0.0611 +- 0.013 |
| D3_dW8 | 1000 | 12,822 | 3.35 | 92.2 | 0.01 | 0.024 | 0.0448 +- 0.0059 |
| D3_dW9 | 1000 | 31,520 | 8.29 | 8.19e+03 | 0.23 | 1.9 | 0.915 +- 0.16 |
| D4_dW6.5 | 1000 | 4,978 | 2.49 | 2.05e+03 | 0.34 | 0.838 | 0.96 +- 0.3 |
| D4_dW7 | 1000 | 8,093 | 4.05 | 2.95e+03 | 0.31 | 1.24 | 0.566 +- 0.072 |
| D4_dW7 | 2000 | 7,389 | 3.7 | 266 | 0.04 | 0.131 | 0.0914 +- 0.021 |
| D4_dW7 | 4096 | 8,465 | 4.24 | 56.3 | 0.01 | 0.0281 | 0.0557 +- 0.014 |
| D4_dW7 | 8000 | 7,679 | 3.84 | 819 | 0.10 | 0.389 | 0.218 +- 0.048 |
| D4_dW8 | 1000 | 18,474 | 9.29 | 1.72e+03 | 0.09 | 0.826 | 0.659 +- 0.21 |
| D4_dW9 | 1000 | 44,472 | 22.4 | 1.44e+04 | 0.28 | 6.22 | 4.95 +- 1.6 |

Weighted fit GK = a + b x (M-L truncated): a = 0.032 +- 0.002, b = 0.55 +- 0.04, chi2 = 39.2 for 19 dof.

Reading: relaxation theory predicts a chemical bulk viscosity of 0.2-22 at T = 1 (the frozen, non-chemical part was not measured separately). The preliminary GK values follow the truncated prediction in trend, but with a slope b of about half, an offset, and a chi-square (p ~ 0.004) that rejects this simple model. The GK windows cover only 1-63 % of the chemical relaxation, so the preliminary values are not converged estimates of eta_V, and the relaxation-theory prediction is NOT validated by them. A validated low-cost estimator would be: (1) relaxation theory with the measured rates (cost: none), validated on one or two states by (2) the frequency-dependent eta_V(omega) of the stored correlators at omega >> 1/tau_UV (the frozen part) plus (3) the composition response to a small adiabatic volume step (a non-equilibrium relaxation experiment over a few tau_UV, expected to be much cheaper than a Green-Kubo integral converged over many tau_UV; to be costed before any decision). Nothing is submitted; proposed for a decision after Stage 3.

## 10. Launch procedure (after approval only)

1. You approve this plan (criteria, margins, option A/B/C). I then set `approved: true` in `pipeline/gates/stage3_plan.json`, push, and you pull on DelftBlue.
2. On DelftBlue: `cd /scratch/erietman/reactive-md && git pull && ./full.sh submit-s3` (prepare, phase-1 array, follow-up jobs; the chain stops after phase 1 and copies the report to `pipeline/results/stage3`).
3. After reviewing phase 1: `./full.sh extend-s3 2` starts phase 2.
