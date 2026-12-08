# Task 13 results: diffusion, thermal conductivity and viscosity

**Status: not yet run.** The tables between the `auto` markers are written
by `collect.py --update-results`.

## Fit windows

<!-- auto:windows:begin -->
(pending)
<!-- auto:windows:end -->

## All points

Mean +- standard error over the replicas. D Einstein and D VACF must
agree; `Onsager / D` must vanish (momentum conservation).

<!-- auto:transport:begin -->
(pending: `python3 collect.py $RUNS_ROOT/task13-transport --update-results --plots`)
<!-- auto:transport:end -->

## Transport against tau_r at matched equilibrium

Reduced units: tau_r* = tau_r / tau, D* = D sqrt(m/epsilon) / sigma,
eta* = eta sigma^2 / sqrt(m epsilon), lambda* = lambda sigma^2 sqrt(m/epsilon) / k_B.

<!-- auto:family:begin -->
(pending)
<!-- auto:family:end -->

## Monomer and dimer diffusion

State-gated (stable states); biased towards long-lived members beyond
the lifetime.

<!-- auto:species:begin -->
(pending)
<!-- auto:species:end -->

## Finite size

<!-- auto:size:begin -->
(pending)
<!-- auto:size:end -->

## The toy table: transport over D and B

Every toy of the selection at T* = 1 (`make_inputs.py ... --series toys
--toys all`, campaign task13-toys), reduced units as above. At fixed D the
equilibrium (K, f_d) is the same for every B: the columns of a fixed D
show the effect of the reaction time alone.

<!-- auto:toys:begin -->
(pending: `python3 collect.py $RUNS_ROOT/task13-toys --update-results --plots`)
<!-- auto:toys:end -->

## Conclusions

(to be written: eta, D, lambda against T, rho, f_d and tau_r; whether
the reaction time changes the transport at fixed equilibrium)
