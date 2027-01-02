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

## Einstein-Helfand results, D2 family (2027-01-02)

Input: `results/stage3/gkcheck_helfand/` (cluster job 2562546, commit
dc0a550; D2_dW6.5, D2_dW7, D2_dW8, 8 replicas each). The frozen Green-Kubo
estimator remains the primary phase-1 estimator. Helfand and Green-Kubo use
the same trajectories, so the agreement below is a check of the numerics,
**not** independent statistical confirmation.

### Numerics

The Green-Kubo running integral (multiple-tau correlator) and the Helfand
local slope (exact stored integrals) agree:

* At t_cut, GK is higher by +0.25 +- 0.04, +0.10 +- 0.12 and
  +0.28 +- 0.06 %. This is a small systematic of the correlator. It has the
  same sign and size in all three states, so it cancels in the barrier
  comparison, and it is far below the 1.5 % target.
* At 300-3000 the two agree within 0.1-1.3 %, inside the noise.

So the tail seen in Green-Kubo is not an artefact of the correlator. The
Helfand window slopes reproduce it: for D2_dW6.5, slope 300-1000 is
+5.2 % against the frozen value (z 1.9), and GK at 1000 is +7.9 % (z 2.7).

### Offsets, drift, integrity

* **Stress offsets: none.** The sample means of the off-diagonal stresses
  are consistent with their expected finite-run spread: chi^2 = 35.0, 24.3
  and 32.3 on 24 dof (p = 0.07, 0.44, 0.12). The diagonal ratios are 1.02,
  1.31 and 1.07. First against second half: p = 0.18, 0.50, 0.24.
  Removing each replica's mean changes the 300-1000 slope by -1.0 +- 1.2,
  -0.6 +- 0.5 and -0.2 +- 0.3 %. The tail is not caused by residual offsets.
* **Energy drift: negligible.** |dE| over the run is at most 6e-5 per
  particle (rate <= 1e-9 per particle per time unit).
* **Integrity.** The stored grid is uniform in every replica. The report
  file from the cluster says "CHECK: possible restart artefact" because the
  largest increment residual of G was 28-57 robust SD. The screening
  threshold (30) was mis-calibrated, and the flag is not a defect:
  - the residual compares the engine's integral (every current sample,
    0.005) with the trapezoid of the rows stored every 0.1, so it is
    heavy-tailed whenever the stress has short spikes (collisions, bond
    vibration) between stored rows;
  - the maximum is similar in all 24 replicas, whatever their number of
    restarts;
  - two local D2_dW6.5 runs at production dt and sampling (300 time units
    each, no restart) that store every current sample give
    |dG - trapezoid| <= 4e-9 of the increment spread, so G is exact.
    Subsampled to the production spacing 0.1 (all 20 phases, 720,000
    increments), the same uninterrupted runs give a largest residual of 67
    SD. 1,333, 218 and 60 increments lie above 10, 20 and 30 SD, where a
    Gaussian would give none. That is more extreme than the cluster runs
    (28-57), so the cluster values are what the physics gives;
  - a new Rust test (`an_md_run_stopped_and_killed_mid_production_resumes_bit_for_bit`)
    shows that wall-time stops (12+ segments) and hard kills mid-production
    reproduce every series, including G, byte for byte.

  The flag text is replaced by the tail counts and by the change of eta when
  all increments above 30 SD are replaced by the trapezoid; both appear from
  the next run on. `gkcheck_helfand/gkcheck.md` was re-rendered from the
  cluster's unchanged `gkcheck.json` with the new wording
  (`gk_check.py --from-json`).

### Sampling

* Block SEs (4 blocks per replica) agree with the replica SEs (ratio
  0.7-1.6). The second half against the first half of the runs differs by
  z <= 1.4. There is no sign of non-stationarity.
* **The tail is at the noise level, with opposite signs.** The change from
  the 100-300 to the 300-1000 Helfand window:

  | state | change |
  |---|---|
  | D2_dW6.5 | +5.2 +- 2.0 % (z +2.6) |
  | D2_dW7 | -3.1 +- 1.7 % (z -1.8) |
  | D2_dW8 | +1.1 +- 2.5 % (z +0.4) |

  That is chi^2 = 10.2 on 3 dof with normal z (p = 0.02). With 8 replicas
  the z values are Student-t with 7 dof, which makes this less significant.
  A real slow contribution cannot make the integral fall: in a dilute gas
  the stress correlation does not turn negative at long times. So the
  D2_dW7 decrease is noise of the same size as the D2_dW6.5 increase.
  Insufficient sampling at lags >= 300 is the simplest explanation: the
  replica SE there is 2-4 %, the size of the effects in question.

### D2 barrier comparison by estimator (I(barrier) / I(6.5) - 1)

| estimator | 7 vs 6.5 | 8 vs 6.5 |
|---|---|---|
| frozen GK | +5.1 +- 2.0 % | +5.9 +- 2.5 % |
| Helfand 100-300 | +5.8 +- 2.4 % | +6.0 +- 3.0 % |
| Helfand 300-1000 | -2.6 +- 3.5 % | +1.9 +- 4.5 % |
| MSD/2t at 1000 | -0.5 +- 2.9 % | +2.9 +- 3.8 % |
| GK cutoff 1000 | -8.4 +- 3.8 % | 0.0 +- 5.5 % |

The rows are the same data and not independent. All estimators up to lag
about 300 agree that eta at barriers 7 and 8 is 5-6 % above barrier 6.5.
Those reaching lag 1000 are consistent with that and also with zero; they
are too noisy to decide.

### Status

* The frozen estimator is unchanged and stays primary.
* Resolved: numerical artefacts, offsets, drift and restarts.
* Not resolved: whether the D2 barrier effect on eta survives beyond lag
  about 300. With the present data it cannot be decided. That is the input
  for the phase-1 review on longer viscosity sampling.
* Next, after phase 1 is complete: the same analysis for all 12 models and
  the barrier-9 predictions (`./full.sh helfand-s3`, no `--states`).

## Decisions of the project lead (2027-01-02, after the D2 Helfand results)

* The D2 Helfand checks are accepted. The simulation campaign and the
  frozen primary estimator are retained unchanged.
* After phase 1: the identical Helfand analysis for all 12 models, and the
  barrier-9 predictions evaluated as recorded above.
* For the phase-1 review: quantify the cost of converged viscosity at
  longer observation windows, and consider observable-specific phase-2
  extensions rather than extending every state equally.
* No conclusion that eta is barrier-dependent or barrier-independent until
  the long-time estimator sensitivity is resolved. The short-cutoff results
  are kept, with their convergence limitation stated.
* Potentials, density, time step and acceptance criteria are not modified.
  No further production is proposed before the complete phase-1 review.

Implemented:

* The Stage-3 report (`patchy/plan_text.py`, display only; the summary,
  values and verdicts are unchanged) states the eta convergence
  limitation after the transport table and in the influence tables, and
  marks each eta barrier verdict "provisional: short-cutoff eta, not
  converged at long times". The barrier table's separator row is fixed:
  it had 6 columns under a 7-column header.
* `gk_check.py` adds the cost section (`patchy/visc_cost.py`,
  `tests/test_visc_cost.py`) from the campaign's summary.json.

## Cost of converged viscosity at longer windows: interim preview (D2 only)

Preliminary numbers from the D2 Helfand output and the interim summary of
2027-01-01. The review numbers come from the same code on the complete
phase-1 data. Model:
* the relative SE at a fixed window falls as 1/sqrt(total production);
* the factors rest on 8-replica SEs (80 % upper bound about 1.8 x the time);
* about 0.43 core-hours per 1000 time units per replica.

Time factor and extra core-hours (8 replicas) to reach 1.5 % per state:

| state | eta frozen (t_cut) | GK cutoff 300 | Helfand 300-1000 | GK cutoff 1000 | Helfand 1000-3000 |
|---|---|---|---|---|---|
| D2_dW6.5 | x1.16, 23 | x3.4, 346 | x3.1, 302 | x3.6, 381 | x16.6, 2,263 |
| D2_dW7 | x1.00, 0 | x1.3, 55 | x2.7, 307 | x3.9, 525 | x23.4, 4,049 |
| D2_dW8 | x1.00, 0 | x2.1, 284 | x5.7, 1,213 | x9.9, 2,306 | x13.7, 3,291 |

D2 totals at 1.5 %, in core-hours:

| scenario | observable-specific (each state to its own need) | uniform (every state x the largest factor) |
|---|---|---|
| frozen estimators, all observables | 589 | 1,785 |
| eta from the Helfand slope 300-1000 | 2,065 | 2,732 |
| eta from the Helfand slope 1000-3000 | 9,603 | 13,142 |

At 1.27 % (80 % power of the +-5 % barrier test): 1,054, 3,113 and 13,627
core-hours observable-specific.

Rough scale for all 12 states, about 4 x D2 (not a result):

| eta window | core-hours at 1.5 % |
|---|---|
| 300-1000 | about 8,000 |
| 1000-3000 | about 40,000 |

For comparison, the approved phase-2 production is 7,634 core-hours
(upper 12,251). Serial wall time per replica is about 80-260 h for
300-1000 and 420-740 h for 1000-3000. The chain restarts across job limits;
more replicas instead would need new equilibrations.

Reading, for the review and not a decision:
* The 300-1000 window roughly doubles the approved phase-2 production.
* The 1000-3000 window is about five times it.
* An observable-specific extension (only the states and observables that
  need it, to their own length) costs 25-65 % less than a uniform one in
  these numbers.
* The window needed depends on where the integral converges. That is what
  the 12-model Helfand analysis has to show.

## After phase 1 (procedure)

1. `./full.sh helfand-s3` runs the Helfand analysis for all finished
   states with the same code and fixed windows. It also evaluates the
   barrier-9 predictions and writes the cost section from the phase-1
   summary.json.
2. The output goes to `pipeline/results/stage3/gkcheck/` and is committed.
3. The review then combines it with the phase-1 report. No production run
   is proposed before that.

## Helfand analysis, 9 finished states (interim, 2027-01-02; phase 1 incomplete)

Input: `gkcheck.json` and `gkcheck.md` from `./full.sh helfand-s3`
(cluster, 2027-01-02T11:47, commit 5283091). Scope: D2, D3 and D4 at
barriers 6.5, 7 and 8. Still unfinished: the barrier-9 states and the
N = 8000 size states. This run is not the final 12-model analysis; that
repeats after phase 1. The barrier-9 predictions are pending.

### Checks (all 9 states)

| check | result |
|---|---|
| GK against the Helfand local slope at t_cut | GK higher by +0.10 to +0.34 % in every state: a small correlator systematic of one sign, which cancels in comparisons and is far below the 1.5 % target |
| stress offsets | chi^2 p = 0.07-0.96; halves p = 0.10-0.87 |
| energy drift | <= 2e-4 per particle over the run |
| increment outliers | present in D2 (largest 40-57 SD), rarer in D3 and D4 (18-33 SD). Repairing every increment above 30 SD changes the Helfand slopes by <= 0.01 %, so the outliers are irrelevant for eta |
| second against first half | 18 tests, the largest z = 2.1 (D4_dW8); one or two near 2 is what chance gives |

### Tail beyond the short cutoff (Helfand slope 300-1000 minus 100-300)

| barrier | D2 | D3 | D4 |
|---|---|---|---|
| 6.5 | +5.2 +- 2.0 % | +2.4 +- 2.1 % | +3.1 +- 2.1 % |
| 7 | -3.1 +- 1.7 % | +0.1 +- 1.9 % | -0.1 +- 2.0 % |
| 8 | +1.1 +- 2.5 % | +0.3 +- 2.8 % | -0.1 +- 1.7 % |

* Over all 9 states: chi^2 = 13.9 on 9 dof (p = 0.13), pooled
  +0.8 +- 0.7 %. There is no significant general tail.
* Barrier 6.5: +3.6 +- 1.2 %; barriers 7 and 8: -0.6 +- 0.8 %
  (difference z about 2.9). **Caveat:** the grouping was chosen post hoc,
  on the same trajectories as the Green-Kubo observation that suggested it.
  This is a consistent re-expression of one observation, not a new test.
  The out-of-sample test is the recorded barrier-9 predictions.

### eta barrier comparison by estimator (I(barrier) / I(6.5) - 1; same data in every column)

| family, barrier | frozen GK | Helfand 100-300 | Helfand 300-1000 | MSD/2t at 1000 | Helfand 1000-3000 |
|---|---|---|---|---|---|
| D2, 7 | +5.1 +- 2.0 | +5.8 +- 2.4 | -2.6 +- 3.5 | -0.5 +- 2.9 | -2.0 +- 9.3 |
| D2, 8 | +5.9 +- 2.5 | +6.0 +- 3.0 | +1.9 +- 4.5 | +2.9 +- 3.8 | +2.8 +- 8.5 |
| D3, 7 | -2.4 +- 1.7 | -2.7 +- 2.6 | -4.9 +- 3.5 | -4.5 +- 3.0 | -13.0 +- 6.9 |
| D3, 8 | -2.2 +- 1.8 | -2.2 +- 2.9 | -4.2 +- 4.6 | -3.5 +- 3.9 | -7.7 +- 6.1 |
| D4, 7 | -4.1 +- 1.4 | -3.0 +- 2.2 | -6.0 +- 3.2 | -4.9 +- 2.6 | -9.0 +- 5.0 |
| D4, 8 | -0.6 +- 1.2 | -1.0 +- 1.6 | -4.1 +- 3.4 | -3.0 +- 2.8 | -8.5 +- 6.1 |

(All values in %.)

Reading, with no conclusion on barrier dependence (project lead's
instruction):
* **The answer depends on the window.** In D3 and D4 the barriers 7 and 8
  fall further below 6.5 as the window lengthens. In D2 the short-window
  excess of 7 and 8 disappears at long windows.
* **The uncertainties grow too.** They rise from 1-3 % at short windows to
  3-5 % (300-1000) and 5-9 % (1000-3000). None of the long-window
  differences is decisive.
* This is the long-time estimator sensitivity that has to be resolved
  before any statement on the barrier dependence of eta.

### Cost preview from the 9 states (for the review; nothing proposed)

Same code as the final run (`patchy/visc_cost.py`), from this
gkcheck.json and the interim summary of 2027-01-01. Computed in a scratch
copy; the cluster files are unchanged.

Extra core-hours to reach the target in the 9 states:

| scenario | 1.5 %, own need | 1.5 %, all equally | 1.27 %, own need | 1.27 %, all equally |
|---|---|---|---|---|
| frozen estimators, all observables | 2,367 | 6,301 | 3,995 | 9,609 |
| + eta from the Helfand slope 300-1000 | 6,165 | 12,125 | 9,442 | 17,731 |
| + eta from the Helfand slope 1000-3000 | 24,955 | 46,399 | 35,629 | 65,543 |

* With the frozen estimators, lambda (2-3 % now) drives 7 of the 9 states.
* With eta at 300-1000, eta drives 6 of them; at 1000-3000 it drives all 9.
* Extending only what each state needs costs about half of a uniform
  extension in every scenario.
* Scaled to 12 states (x 12/9, not a result): about 8,000 core-hours for
  300-1000 and 33,000 for 1000-3000, both at 1.5 % and extending only what
  each state needs. The approved phase-2 production is 7,634 core-hours
  (upper 12,251).
