# Green-Kubo cutoff check: interpretation (2027-01-02)

Input: `gkcheck.json` from `./full.sh gkcheck-s3` on DelftBlue (commit
610b4c5; the 9 finished N = 1000 states with barriers 6.5, 7, 8; no
Einstein-Helfand part). The tables are in `gkcheck.md` (re-rendered with
`gk_check.py --from-json`, which adds the grouped tables; the numbers are the
cluster's). Read-only: no run, criterion, gate or estimator was changed.

## Findings

1. **The D2_dW6.5 flag is not one replica.** Removing any single replica
   leaves z = 2.1-3.4 for the change at 10 t_cut; 5 of the 8 replicas rise by
   6-17 %. The rise starts beyond 2 t_cut (-0.1 % at 2 t_cut, +3.8 % at 5,
   +7.3 % at 10).

2. **eta keeps rising slowly beyond the plateau cutoff in every family.**
   Change of the running integral, inverse-variance mean over the 9 states:
   +0.9 +- 0.7 % at 5 t_cut, +3.3 +- 1.4 % at 10 t_cut, +4.6 +- 1.9 % at
   20 t_cut, where all 9 changes are positive. (The multiples are not
   independent tests; the 9 states are.) So the frozen plateau rule probably
   underestimates eta by a few per cent in general. That matters for the
   absolute eta and for the comparison with theory. It does not bias the
   barrier comparison unless the missing part depends on the barrier.

3. **The missing part appears larger at barrier 6.5.** At 10 t_cut:
   +7.2 +- 2.1 % at 6.5 and +0.2 +- 1.9 % at 7 and 8 (z = 2.4). At common
   cutoffs, I(6.5) / mean(I(7), I(8)) - 1 pooled over the families is
   +1.3 +- 0.7 % at t = 100, about 0 at t = 200-300, and +5.3 +- 2.2 % at
   750, +6.3 +- 2.8 % at 1000, +8.9 +- 3.7 % at 2000 (z = 2.3-2.4).
   **Caveat:** the grouping by barrier was chosen after seeing the interim
   summary, so the nominal z overstates the evidence.

4. **Within a family the eta barrier comparison depends on the cutoff.**
   - D2: at barrier 6.5, eta is 4-6 % below barriers 7 and 8 for cutoffs
     100-500. This is the "eta 7 vs 6.5 +6 %" of the interim report. It is
     not an artefact of the state-specific cutoffs, but at cutoffs of 750 and
     more it turns into 0 to +4 % (+- 4 %).
   - D3 and D4: eta at barrier 6.5 is above 7 and 8 by about 2 % at short
     cutoffs and by about 6-10 % at long ones.

   The barrier verdicts for eta at the frozen cutoff (D2 "inconclusive", D3
   "equivalent", D4 "different") should therefore not be read as results yet.

5. **Precision at long cutoffs is much worse.** The relative standard error
   of eta is 0.6-1.8 % at the state's cutoff, 1.4-2.9 % at t = 300 and
   2.9-5.4 % at t = 1000. To reach the same precision at t = 1000 would need
   about 5-10 times the present data for eta.

6. **lambda:** no general tail (the mean change over all states is -1.7 +-
   1.9 % at 10 t_cut; only 3 of 9 changes are positive at 10 and 20 t_cut).
   Barrier 6.5 is higher at 5 t_cut (z = 2.6), but this fades at 10 and
   20 t_cut. There is no consistent pattern at common cutoffs across
   families. Nothing here calls the lambda estimator into question at the
   present precision.

## What this means

* The cutoff question is real for eta, not a single outlier. The primary
  research question, the barrier effect at constant equilibrium, is affected
  for eta. The evidence so far points to an extra slow eta contribution of
  about 5-7 % at barrier 6.5 (z about 2.4, partly post hoc) that the
  plateau rule cuts off. If it holds, it is a genuine barrier effect on eta
  that the frozen estimator partly hides. It is not established.
* A mechanism is not identified. A scalar chemical relaxation does not
  couple to the traceless stress (see `results/dilute_check/report.md`, Part
  B). A candidate is stress carried by short-lived bonded pairs, which form
  4.5 times more often at barrier 6.5 than at 8; this is a hypothesis.
* D, lambda and the kinetics are not affected by this finding.

## Predictions recorded before the barrier-9 data (to test, not to tune)

Written on 2027-01-02, before any barrier-9 state has finished. If the extra
slow eta contribution grows with the rate of bond formation:

* P1: at 10 t_cut, the eta tail change at barrier 9 is not larger than at
  barriers 7 and 8: the barrier-9 mean over the three families is at most
  +3 %.
* P2: with the phase-1 data complete (all replicas, barrier 9 included),
  I(6.5) / mean(I(7), I(8), I(9)) - 1 at t = 1000, pooled over the
  families, is still positive.

If either fails, the barrier-6.5 pattern is more likely chance or a general
cutoff bias.

Operational form, fixed on 2027-01-02 before any barrier-9 data and the Helfand
results, and evaluated by `gk_check.barrier9_predictions` exactly as written:

* P1: "averaged" is the inverse-variance mean of the three relative changes
  at 10 t_cut, the headline statistic above; the plain mean is shown too.
  P1 holds if the point estimate is at most +3 %.
* P2: the pooled inverse-variance ratio at t = 1000. P2 holds if the point
  estimate is positive; its z is shown. It is marked provisional until every
  state of the three families has all its replicas.

## Einstein-Helfand analysis (option C): plan fixed before its results

Approved 2027-01-02 for the D2 family now and for all 12 models once phase 1
is complete, with the same code (`./full.sh helfand-s3`). The frozen
Green-Kubo estimator stays the primary phase-1 estimator. Helfand uses the
same trajectories, so agreement is a check of the numerics, not independent
statistical confirmation.

* Estimators, per replica, then replica mean +- SE, and paired differences
  from the frozen value:
  - Green-Kubo: frozen (t_cut), and fixed cutoffs 300 and 1000.
  - Helfand slopes of the mean-square integrated stress, over the windows
    [t_cut, 3 t_cut], [3 t_cut, 10 t_cut], [100, 300], [300, 1000] and
    [1000, 3000], as far as 0.1 t_run. Each is computed raw and with the
    sample mean removed (bridge-corrected).
  - The classical Helfand coefficient MSD/2t at t = 1000 and 3000.
* Numerics: the Green-Kubo running integral against the Helfand local slope
  at the same lags (multiple-tau correlator against the exact integrals).
* Offsets: the sample means of the off-diagonal stresses against their
  expected spread 2 int C / t_run (chi^2), the diagonal ratio, and first
  half against second half. Mean-removed and raw slopes are compared.
* Drift and integrity:
  - energy drift over the run;
  - the storage grid;
  - the increments of G against the stored instantaneous stress, where a
    restart artefact shows as an outlier above 30 robust SD.
* Sampling: SE from replicas against SE from 4 blocks per replica, and
  second half against first half of every replica.

Validated on synthetic stress with a known viscosity, an injected offset and
an injected restart jump (`tests/test_helfand.py`), and on the local
nonreactive two-site runs. There, Green-Kubo and the Helfand local slope
agree to within 0.05-1.2 %, and the mean-square curves and checks behave as
expected.

## Options (not applied; for the phase-1 review)

* A (recommended, no approval needed): keep the frozen estimator as the
  primary one. Report the barrier comparison of eta also at common cutoffs
  (t = 300 and 1000) as a pre-specified secondary analysis.
* B: make a long common cutoff, or the Einstein-Helfand estimate, the
  primary eta estimator. This changes the frozen criteria and needs
  explicit approval. It costs about 5-10 times the present eta data for the
  same precision, which weighs on the choice of the phase-2 target.
* C (approved 2027-01-02, see the plan above): the Einstein-Helfand analysis,
  D2 family now, all 12 models after phase 1.
