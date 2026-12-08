# Task 9 results: AVBMC Monte Carlo, NVT MD and NVE MD

**Status: not yet run.** The table between the `auto` markers is written
by `collect.py --update-results`.

Every method must give the same means as the AVBMC Monte Carlo within
the errors (|z_U|, |z_fd| <~ 2; NVT MD with the SVR thermostat samples the
same canonical distribution, NVE the microcanonical one at the energy
of its start). The efficiency is the effective sample size of U per CPU
hour, with the integrated autocorrelation times (Sokal window) of U and
of the dimer fraction in samples (every 10 cycles in Monte Carlo, every
20 fs in MD). Acceptance alone is not the measure.

<!-- auto:sampling:begin -->
(pending: `python3 collect.py $RUNS_ROOT/task09-sampling --update-results`)
<!-- auto:sampling:end -->

## Validation of the methods (unit and end-to-end tests)

| check | test | result |
|---|---|---|
| AVBMC and the local moves sample the exact two-molecule distance distribution (NO2 and a weak toy bond) | src/moves/molecule_mc/tests.rs `two_molecules_sample_the_exact_distance_distribution` | passes |
| AVBMC and the local moves alone agree on the dimer fraction (toy D = 5, B = 1 at T* = 1) | `avbmc_and_the_local_moves_alone_agree_on_a_weak_bond` | passes |
| AVBMC keeps an ideal gas uniform | `avbmc_keeps_an_ideal_gas_uniform` | passes |
| the running energy of every move stays the full recomputation | `the_running_energy_stays_the_full_recomputation` | passes |
| NVE conserves the energy; NVT holds the temperature (rigid rods) | tests/e2e/molecules.rs | passes |

## Conclusions

(to be written: the agreement of the methods, how much faster AVBMC
equilibrates the composition than the local moves and MD, per model)
