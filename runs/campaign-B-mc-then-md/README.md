# Campaign B: Monte Carlo, then MD (placeholder)

Not implemented yet. The plan: equilibrate the NO2 anchor model with
molecular Monte Carlo (aggregation-volume-bias moves, AVBMC, which form
and break dimers directly instead of waiting for them in MD) to its
equilibrium state, about 97% dimers at 300 K, then hand the final state
(`output.h5` as `RestartFile`) over to molecular dynamics.

This is the decisive test of the time step for the fluid: task 7's
dense fluid starts from an MD-prepared state with far fewer dimers, so
it says less about the stability of bonded dimers in a fluid. Campaign B
runs NVE from the equilibrated, dimer-rich state with the time-step
sweep of task 7 (dt* = 0.005, 0.0025, 0.001, 0.0005, 0.00025, 0.000125,
0.0000625; same physical duration per step) and the task 7 metrics and
tolerances (`../task07-nve-validation/analyse.py`), at 256 and 2048
molecules, rho* = 0.4, 300 K.

The Monte Carlo side is being developed on the branches `anchor-mc` and
`anchor-mc-run`. This directory gets its inputs, job scripts and
expected results once those are merged.
