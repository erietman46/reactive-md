# Task 12: reaction kinetics at fixed equilibrium

The question: can the kinetics (tau_r) of the 2 NO2 = N2O4 model be changed
at a fixed equilibrium (T, rho, f_d)? The toy model generator answers it by
construction: at a fixed T* and dimer class D its records share nearly the
same K_n (the dimer well and its entropy) while the barrier class B (the
height of the PMF barrier between the bonded and the free state, in k_BT)
varies. A family is

    T*, D fixed;  B = 1.5, 3, 5, 7  ->  f_d (nearly) fixed, tau_r variable.

Default families: `T=1,D=4:1.5,3,5,7` and `T=1,D=2:3.5,5,7` (the B values a
generator record exists for; `-rec` names are the recommended record of a
class), each at rho* = 0.1 and 0.4, 3 replicas. NO2 itself is too slow at
300 K (its bond is some 25 k_BT deep: no dissociation in any affordable
run), so it runs as a temperature series 450-700 K at rho* = 0.1 for an
Arrhenius extrapolation of k_d.

## Observables

The `clusters` sampler with the bond indicator h_ij = 1[R_ij < R_c],
R_c = R_h of the model (0.73 sigma for NO2):

| quantity | table | meaning |
|---|---|---|
| f_d | clusters | mean dimer fraction 2 N_D / N |
| committed events | cluster_events | association (a pair enters R < R_c and was apart, R > 1.2 R_c) and dissociation (the reverse); rapid recrossings of R_c do not count |
| k_d, k_a | cluster_events | dissociations per dimer per ps; associations per pair of free monomers per (A^3/ps), also in L/mol/s |
| lifetimes, waits | cluster_events, cluster_waiting_times | mean committed dimer lifetime and monomer waiting time; their distributions and survival functions |
| C_f(t), tau_r | cluster_fraction_correlation, cluster_relaxation | normalised autocorrelation of the dimer fraction, tau_r = int_0^inf C_f dt, whether it decayed and the production length over tau_r |
| C_hb(t) | cluster_lifetime | intermittent and continuous bond correlation (the hard indicator) |

A run is long enough when it spans at least 20 tau_r (column `runs < 20
tau_r` of the results); otherwise rerun with a larger `--ns`.

## Run

```bash
cd runs/task12-kinetics
python3 make_inputs.py states
../submit.sh $RUNS_ROOT/task12-states
# when it has finished:
python3 make_inputs.py md            # --ns 5 (default), --families, --densities, --no-no2
../submit.sh $RUNS_ROOT/task12-kinetics
python3 collect.py $RUNS_ROOT/task12-kinetics --update-results --plots
```

Every run: an AVBMC Monte Carlo start state with the equilibrium
composition, 100 ps SVR (NVT), then NVE (5 ns by default) with the
clusters sampler every 10 fs. The production time step is the one of
`config.sh` (task 7). About 30 core-hours per ns for all 57 runs.

## Check without the cluster

```bash
T=/tmp/$USER-t12; MC=../../target/release/mc
python3 make_inputs.py states --test --root $T --replicas 1 && ../run_local.sh $MC 4 $T/task12-states
python3 make_inputs.py md --test --root $T --replicas 1 && ../run_local.sh $MC 4 $T/task12-kinetics
python3 collect.py $T/task12-kinetics
```

The tiny runs have no events; they only check the pipeline.
