# Stage 2 closure

Closed 2026-12-28 (commit `7fde06114cdb04c10a9d2527b1ce0ad590265cc9`), from the Stage-2 summary of 2026-12-26T14:47:11 (commit `2a1d76e0d574c991697ffbfc5768615515b4e94b`). The record is `pipeline/gates/stage2.json`; report.md, summary.json and gate_evaluation.txt in this directory are unchanged.

## Decision

Stage 2 is closed as UNRESOLVED under its original criteria (in particular run/tau_chem >= 20 per pilot replica), not as passed. The original gate and its evaluation are kept unchanged. The project lead decided on 2026-12-28 to proceed with Stage 3, scope A (D, eta, lambda and the reaction kinetics of all 12 models at rho* = 0.005, T* = 1, dt* = 5e-5, potentials unchanged; no bulk-viscosity production), with the open Stage-2 questions answered inside the Stage-3 production validation.

## The original gate, unchanged

Criteria (2026-12-21): min_events = 50, min_tau = 20, kin_tol = 0.1, prod_tau = 50, target_rel_err = 0.05, replicas = 5, max_core_hours_per_replica = 2000; size margin +-10%.

Evaluation: **0 production states, 12 unresolved**.

| model | N | reasons |
|---|---|---|
| D2_dW6.5 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 19.8 < 20 |
| D2_dW7 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 14.9 < 20 |
| D2_dW8 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 10.1 < 20 |
| D2_dW9 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 6.2 < 20 |
| D3_dW6.5 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 8.5 < 20 |
| D3_dW7 | 1000 | size requirement not established (inconclusive): extend the size series; MD composition differs from the Stage-1 K_app: +0.178 [+0.058, +0.298]; run/tau_chem 7.5 < 20 |
| D3_dW8 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 2.4 < 20 |
| D3_dW9 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 3.8 < 20 |
| D4_dW6.5 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 6.0 < 20 |
| D4_dW7 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 4.1 < 20 |
| D4_dW8 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 2.9 < 20 |
| D4_dW9 | 1000 | size requirement not established (inconclusive): extend the size series; run/tau_chem 2.5 < 20 |

## Unresolved findings and other findings

* **run_over_tau_chem** (unresolved): run/tau_chem per pilot replica 2.4-19.8 < 20 for all 12 states.
* **tau_chem_vs_estimate** (finding): measured tau_chem (lasting-dimer rates) is 12-28 times the database estimate (all committed bonds): most bonds are collision complexes that redissociate; a bond lasts with probability 0.045-0.083.
* **size** (unresolved): size requirement not established for any family (size pilots N = 2000, 4096, 8000 not resolved; comparison inconclusive).
* **md_vs_mc_composition** (unresolved): MD vs Stage-1 MC composition: D3_dW7 N 1000: +0.178 [+0.058, +0.298] (different); the other 20 states not shown within 5 %.
* **replica_temperature** (finding (post hoc); D3_dW7 still unresolved): the NVE replicas run at their own temperatures, 0.957-1.033 (canonical energy fluctuation of the starting states plus the composition-energy coupling), and the composition, rates and transport follow them. With the replica temperature as control variate (common coefficient dlnK/dT = -4.99 +- 1.00 over all runs, 62 dof; the database values -7.6 to -9.7 are larger because the composition lags the replica temperature in runs of a few tau_chem) the D3_dW7 difference becomes +0.096 [-0.076, +0.268]: no longer significant, but not shown within 5 % either, so NOT resolved. Over the 21 states one raw difference significant at 5 % is about what chance gives (1.1 expected); with a Holm correction none is (0 significant). This is an analysis of the existing data, not a change of the Stage-2 gate; Stage 3 tests the composition with 8 replicas, the predefined control variate and Holm's correction.
* **gk_temperature** (finding): the Green-Kubo prefactors used the target temperature 1, not the replica temperature (1/T for eta, 1/T^2 for lambda): second order in the replica mean (mean T ~ 1), but it adds replica scatter (up to ~6 % for lambda at T = 1.03); Stage 3 uses the replica temperature.
* **bulk_viscosity** (unresolved (preliminary values kept)): bulk viscosity relative errors 0.06-0.33; the plateau cuts are mostly shorter than the chemical relaxation time, so the slow chemical part is only partly contained; the values are preliminary and kept in results/stage2/summary.json.
* **bulk_correlation_time_D4** (not understood): the bulk-stress correlation time (integral to the first zero / C(0)) is 0.007-0.011 for the D4 models against 10-830 for D2/D3; plausibly C(0) is dominated by fast vibrations of the deep-well bonds (the shear time also falls from ~12 (D2) to ~3.8 (D4)); not tested.
* **lag_grid** (corrected (2026-12-26, after the data)): stable-bond lag grid in collision times (see 'Changes of the Stage-2 methodology').

## Why meeting 20 tau_chem with separate pilots is inefficient

The 20-relaxation-time requirement was meant to let each pilot's composition relax, so that its time averages are unbiased and its errors estimable from the run itself. Two facts make separate pilots of that length a poor use of the computer:

1. **It is not needed for unbiased estimates.** Every pilot starts from its own Stage-1 MC state, an equilibrium sample of the same Hamiltonian at T = 1 with the composition included (Stage 1 validated it). The replica ensemble is canonical from the start and stays so under NVE, so replica means are unbiased at any run length, and the scatter of independent replicas contains the slow chemical fluctuations. What a long run buys is precision, and precision is bought as cheaply by more replicas and by control variates (the replica temperature, whose canonical mean is exactly 1).
2. **It costs as much as the production itself.** The chemical relaxation time is 12-28 times the database estimate. Reaching 20 tau_chem in the 4 existing pilots of each state would cost **7,323 core-hours** more, and the slowest pilot would need 34 days of wall time; the original production plan (50 tau_chem x 5 replicas) would then add **28,574 core-hours**. The pilots would have become the production runs, paid for twice.

| model | tau_chem | run per replica | run/tau_chem | 20 tau_chem | extra core-h (4 pilots) | wall days per pilot | production 50 tau x 5 (core-h) |
|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 2,123 | 42,000 | 19.8 | 42,461 | 1 | 1 | 226 |
| D2_dW7 | 3,495 | 52,000 | 14.9 | 69,894 | 31 | 1 | 372 |
| D2_dW8 | 6,740 | 68,259 | 10.1 | 134,792 | 114 | 2 | 720 |
| D2_dW9 | 16,758 | 103,674 | 6.2 | 335,151 | 394 | 6 | 1,783 |
| D3_dW6.5 | 4,925 | 42,000 | 8.5 | 98,502 | 97 | 2 | 529 |
| D3_dW7 | 8,349 | 62,865 | 7.5 | 166,971 | 181 | 3 | 908 |
| D3_dW8 | 15,218 | 36,000 | 2.4 | 304,354 | 462 | 5 | 1,639 |
| D3_dW9 | 42,136 | 159,776 | 3.8 | 842,715 | 1,186 | 15 | 4,575 |
| D4_dW6.5 | 10,304 | 61,835 | 6.0 | 206,087 | 256 | 4 | 1,145 |
| D4_dW7 | 17,509 | 71,078 | 4.1 | 350,181 | 496 | 6 | 1,945 |
| D4_dW8 | 39,759 | 113,827 | 2.9 | 795,170 | 1,204 | 15 | 4,391 |
| D4_dW9 | 93,064 | 229,989 | 2.5 | 1,861,289 | 2,900 | 34 | 10,341 |

Stage 3 continues these pilots instead of discarding them (plan: `pipeline/results/stage3/plan.md`).

## Post-hoc analysis: MD composition at the replica temperatures

Not a change of the gate (the evaluation above stands). Each replica's ln K_md is adjusted to T = 1 with a coefficient common to all runs, dlnK/dT = -4.99 +- 1.00 (62 dof; families: D2 -4.41 +- 1.60, D3 -4.91 +- 1.86, D4 -6.28 +- 1.89); ybar - b (Tbar - 1) is unbiased for any b because the canonical mean of the replica temperature is 1. MD/MC - 1 with 95 % intervals (dof replicas - 1); p of the raw difference and Holm over all states (n.s.: not significant after the correction). The raw column is the replica-mean ratio; the gate evaluation above uses its own estimator, hence +0.178 there against +0.176 here for D3_dW7.

| model | N | replicas | T range | MD/MC - 1 raw | p raw | Holm | MD/MC - 1 at T = 1 | within 5 % |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 1000 | 4 | 0.957-1.027 | -0.000 [-0.274, +0.273] | 0.996 | n.s. | -0.023 [-0.090, +0.044] | not shown |
| D2_dW7 | 1000 | 4 | 0.980-1.032 | -0.051 [-0.363, +0.261] | 0.649 | n.s. | -0.036 [-0.335, +0.263] | not shown |
| D2_dW7 | 2000 | 4 | 0.989-1.021 | -0.047 [-0.234, +0.140] | 0.495 | n.s. | -0.034 [-0.169, +0.100] | not shown |
| D2_dW7 | 4096 | 4 | 0.982-1.013 | -0.051 [-0.287, +0.185] | 0.550 | n.s. | -0.055 [-0.191, +0.082] | not shown |
| D2_dW7 | 8000 | 4 | 0.990-1.011 | -0.055 [-0.260, +0.151] | 0.471 | n.s. | -0.048 [-0.191, +0.094] | not shown |
| D2_dW8 | 1000 | 4 | 0.970-1.033 | -0.115 [-0.468, +0.239] | 0.403 | n.s. | -0.122 [-0.407, +0.163] | not shown |
| D2_dW9 | 1000 | 4 | 0.963-1.014 | -0.231 [-0.480, +0.019] | 0.082 | n.s. | -0.260 [-0.561, +0.041] | not shown |
| D3_dW6.5 | 1000 | 4 | 0.981-1.017 | +0.015 [-0.079, +0.110] | 0.636 | n.s. | +0.032 [-0.104, +0.168] | not shown |
| D3_dW7 | 1000 | 4 | 0.973-1.007 | +0.176 [+0.057, +0.296] different | 0.014 | n.s. | +0.096 [-0.076, +0.268] | not shown |
| D3_dW7 | 2000 | 4 | 0.993-1.032 | -0.018 [-0.365, +0.329] | 0.881 | n.s. | +0.022 [-0.214, +0.258] | not shown |
| D3_dW7 | 4096 | 4 | 0.991-1.009 | -0.053 [-0.155, +0.049] | 0.208 | n.s. | -0.048 [-0.153, +0.058] | not shown |
| D3_dW7 | 8000 | 4 | 0.980-1.011 | -0.008 [-0.339, +0.323] | 0.944 | n.s. | -0.020 [-0.257, +0.217] | not shown |
| D3_dW8 | 1000 | 4 | 0.958-1.028 | -0.176 [-0.444, +0.093] | 0.155 | n.s. | -0.161 [-0.448, +0.126] | not shown |
| D3_dW9 | 1000 | 4 | 0.987-1.009 | -0.086 [-0.412, +0.240] | 0.481 | n.s. | -0.075 [-0.350, +0.200] | not shown |
| D4_dW6.5 | 1000 | 4 | 0.994-1.009 | +0.010 [-0.163, +0.183] | 0.869 | n.s. | +0.033 [-0.169, +0.235] | not shown |
| D4_dW7 | 1000 | 4 | 0.981-1.002 | +0.060 [-0.204, +0.324] | 0.511 | n.s. | +0.010 [-0.267, +0.287] | not shown |
| D4_dW7 | 2000 | 4 | 0.985-1.014 | +0.000 [-0.069, +0.069] | 0.993 | n.s. | +0.008 [-0.081, +0.098] | not shown |
| D4_dW7 | 4096 | 4 | 0.999-1.025 | -0.172 [-0.463, +0.118] | 0.184 | n.s. | -0.138 [-0.365, +0.090] | not shown |
| D4_dW7 | 8000 | 4 | 0.982-1.004 | +0.078 [-0.152, +0.308] | 0.341 | n.s. | +0.059 [-0.084, +0.201] | not shown |
| D4_dW8 | 1000 | 4 | 1.000-1.009 | +0.034 [-0.160, +0.227] | 0.613 | n.s. | +0.052 [-0.111, +0.216] | not shown |
| D4_dW9 | 1000 | 4 | 0.969-1.031 | -0.015 [-0.403, +0.373] | 0.913 | n.s. | -0.022 [-0.276, +0.233] | not shown |
