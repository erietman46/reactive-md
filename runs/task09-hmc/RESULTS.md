# Task 9 results: the constrained hybrid Monte Carlo

**Status: not yet run.** The table between the `auto` markers is written
by `collect.py --update-results`.

Every method must give the same means as the local-move Monte Carlo
within the errors (|z_U|, |z_fd| <~ 2; NVT MD with a thermostat samples
the same canonical distribution). The efficiency is the effective sample
size of U per CPU hour, with the integrated autocorrelation times (Sokal
window) of U and of the dimer fraction in samples (every 10 cycles; every
cycle for hmconly). Acceptance alone is not the measure.

<!-- auto:hmc:begin -->
(pending: `python3 collect.py $RUNS_ROOT/task09-hmc --update-results`)
<!-- auto:hmc:end -->

## Validation of the move (unit tests)

| check | test | result |
|---|---|---|
| reversibility: reversed velocities retrace a RATTLE trajectory | src/md/rattle.rs `reversed_velocities_retrace_the_trajectory` | passes |
| velocities Boltzmann on the constrained degrees of freedom, zero momentum | src/moves/molecule_mc/tests.rs `hybrid_velocities_are_boltzmann_on_the_constrained_degrees_of_freedom` | passes |
| exact rollback on rejection | `a_rejected_hybrid_trial_puts_the_store_back_and_leaves_no_velocity` | passes |
| running energy and cell lists exact after hybrid trials | `hybrid_trials_keep_the_running_energy_and_the_cells_exact` | passes |
| the step cap at the thermal turn | `the_hybrid_step_stops_at_the_thermal_turn` | passes |
| sampling against the exact two-molecule distribution (hybrid alone; with AVBMC) | `hybrid_moves_alone_sample_the_exact_distance_distribution`, `hybrid_and_avbmc_sample_the_exact_distance_distribution` (ignored: `cargo test --release -- --ignored`) | passes |

## Conclusions

(to be written: fixed against random length, the tuned time steps and
acceptance, whether the hybrid move speeds up the sampling of the
composition together with AVBMC)
