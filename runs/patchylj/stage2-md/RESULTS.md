# Stage 2: MD of the two-site monomers (Tasks 2.3-2.5)

Molecular dynamics of the K5 family with the two-site (LINCS) monomers,
from the Stage 1 Monte Carlo states: `make_inputs.py`, `collect.py`
([../README.md](../README.md)). The unit checks of Task 2.3 are Rust tests
(`src/md/integrator/two_site_tests.rs`, `src/potentials/patchy_lj/tests.rs`,
`src/md/patchy_forces/tests.rs`).

## Task 2.3: NVE validation of production-size boxes

1024 monomers at $\rho^* = 0.025$, 20 ps of NVE after 20 ps of SVR, the
rotor and LINCS, both core tails. A second-order integrator has RMS /
RMS(dt/2) = 4.

<!-- auto:nve:begin -->
<!-- auto:nve:end -->

The periodic dilute gas ($\rho^* = 0.005$, 0.4 fs, LINCS):

<!-- auto:nve-dilute:begin -->
<!-- auto:nve-dilute:end -->

## Task 2.4: MD against MC

NVT MD (SVR on the translation and the rotations apart, LINCS, 0.4 fs) from
the Stage 1 states against the Stage 1 Monte Carlo of the same point.

<!-- auto:compare:begin -->
<!-- auto:compare:end -->

## Task 2.5: kinetics and transport pilots

NVE after 100 ps of SVR, every sampler (runs/lib/reacting.py for the
definitions: the reactive events drop the transient crossings shorter than
100 ps).

<!-- auto:kinetics:begin -->
<!-- auto:kinetics:end -->

<!-- auto:transport-pilot:begin -->
<!-- auto:transport-pilot:end -->
