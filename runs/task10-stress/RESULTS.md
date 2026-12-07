# Task 10 results: the complete stress tensor

**Status: implemented and unit-tested; the campaign is not yet run.** The
tables between the `auto` markers are written by `collect.py
--update-results`.

## Implementation checks (passing)

| check | where | result |
|---|---|---|
| kinetic, core, patch, constraint terms recorded separately | `Sampling.StressTensor`, table `stress_tensor` | implemented |
| virials = minus the affine strain derivatives of the energy (unconstrained: rods scaled; rigid: rods fixed) | `the_virials_are_minus_the_strain_derivatives_of_the_energy` | passes |
| bead forces = minus the gradient of the energy | `the_bead_forces_are_minus_the_gradient_of_the_energy` | passes |
| site and molecular pressures equal at every sample (NVE and NVT) | `the_site_pressure_is_the_molecular_one_at_every_sample_of_nve_and_nvt` | passes |
| the time-step multipliers are O(dt) off the stored state (why the continuous one is used) | `the_multipliers_of_the_time_step_are_order_dt_off_the_stored_state` | passes |
| trace identity and symmetry of the written table | e2e `rigid_molecules_write_the_stress_tensor_by_term_and_the_conservation_checks` | passes |
| kernel and force pass against an independent NumPy reference (energies, forces, LJ/anchor/molecular virials) | tests/kick_anchored_reference.rs | passes (1e-14 relative) |

## Fluids: identities and isotropy

Expected: trace deviation and asymmetry at rounding (1e-13), the
off-diagonal means within their errors (|z| <~ 2 to 3), the normal
components equal within errors, the site pressure equal to the molecular
one.

<!-- auto:fluid:begin -->
(pending: `python3 collect.py $RUNS_ROOT/task10-stress --update-results`)
<!-- auto:fluid:end -->

## The terms

<!-- auto:terms:begin -->
(pending)
<!-- auto:terms:end -->

## Ideal-gas limit

Non-interacting rods: P_mol V / (k_B T_trans) = N - 1 (the total momentum
is removed once).

<!-- auto:ideal:begin -->
(pending)
<!-- auto:ideal:end -->

## Lennard-Jones benchmark

The pressure of the point-particle engine by MD and by MC must agree.

<!-- auto:lj:begin -->
(pending)
<!-- auto:lj:end -->

## Conclusions

(to be written)
