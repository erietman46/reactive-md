# Task 12 results: reaction kinetics at fixed equilibrium

**Status: not yet run.** The tables between the `auto` markers are written
by `collect.py --update-results`.

## Runs

Per family member (model, rho*) and per NO2 temperature, the mean +-
standard error over the replicas: f_d, the committed events (summed over
the replicas), k_d, k_a, the mean dimer lifetime and monomer wait, tau_r,
and the shortest run in units of tau_r.

<!-- auto:kinetics:begin -->
(pending: `python3 collect.py $RUNS_ROOT/task12-kinetics --update-results --plots`)
<!-- auto:kinetics:end -->

## Matched-equilibrium families

Within a family the f_d spread must stay small (matched equilibrium)
while tau_r spans a large ratio (independent kinetics).

<!-- auto:families:begin -->
(pending)
<!-- auto:families:end -->

## NO2: Arrhenius extrapolation

ln k_d against 1/T over the temperature series, extrapolated to 300 K (the NO2 series now spans 298.15-500 K).

<!-- auto:arrhenius:begin -->
(pending)
<!-- auto:arrhenius:end -->

## Choices to document

- R_c, and the committed-event cut-offs (R_c and 1.2 R_c);
- the production length (>= 20 tau_r) and the replicas;
- the C_f integration cut-off (`cluster_relaxation.integration_cutoff_fs`).

## Conclusions

(to be written: how far tau_r is tunable at fixed f_d; the NO2 lifetime
at 300 K)
