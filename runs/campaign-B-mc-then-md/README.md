# Campaign B: Monte Carlo, then MD (placeholder)

Not implemented yet. The plan: equilibrate the NO2 anchor model with
molecular Monte Carlo (aggregation-volume-bias moves, AVBMC, which form
and break dimers directly instead of waiting for them in MD) to its
equilibrium state, about 97% dimers at 300 K, then hand the final state
(`output.h5`, `RestartFile`) over to molecular dynamics.

This is the decisive test of the time step: campaign A starts from
mostly monomers, so it says little about the stability of bonded
dimers. Campaign B runs NVE from the equilibrated, dimer-rich state with
the same sweep as campaign A:

- time steps 0.25, 0.5, 1.0 and 2.0 fs;
- NVE (and NVT for reference), 8 replicas each, >= 500 ps per NVE run;
- 256 and 2048 molecules, rho* = 0.4, 300 K;
- the same cluster sampling (`DimerCutoff` 0.70 sigma, `MonomerCutoff`
  0.88 sigma) and the same `collect.py` summary: the energy drift, the
  Allen-Tildesley ratio, the dimer fraction, the bond length, the events
  and the lifetimes.

The Monte Carlo side is being developed on the branches `anchor-mc` and
`anchor-mc-run`. This directory gets its inputs, job scripts and
expected results once those are merged.
