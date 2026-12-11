# Task 13: diffusion, thermal conductivity and viscosity

The transport coefficients of the reactive fluid as functions of T, rho,
f_d and the reaction time tau_r, from NVE trajectories after SVR (NVT)
equilibration. One trajectory gives all of them:

| coefficient | sampler | estimator |
|---|---|---|
| self-diffusion D | `Diffusion` | Einstein: D = slope / 6 of the order-n MSD of the unwrapped centres of mass (rigid rods: the COM; any other point adds a bounded wobble only) |
| D (check) | `VelocityAutocorrelation` | Green-Kubo: plateau of 1/3 int <v(0).v(t)> dt of the COM velocities |
| shear viscosity eta | `Viscosity` | Einstein-Helfand slope of the molecular pressure tensor (five shear components); task 11 is the detailed Green-Kubo study |
| thermal conductivity lambda | `ThermalConductivity` | Einstein-Helfand slope of the time integral of the molecular heat current (equivalent to Green-Kubo of J_q) |
| monomer and dimer D | `Clusters.Diffusion` | stable-state gated MSD of monomers and of dimer centres of mass |
| f_d, tau_r | `Clusters.FractionCorrelation` | dimer fraction and int C_f dt |

## Onsager coefficients

The fluid is one component (NO2 units; a dimer is two bonded units, not a
second species): the only mass Onsager coefficient is the COM
displacement of the whole system, which is zero while the momentum is
conserved (column `Onsager / D` is the check), and there is no coupling
between mass and heat transport (the heat current of a single component
needs no partial enthalpies). The reactive contribution to lambda (the
reaction enthalpy carried by diffusing monomers and dimers) is part of
the measured molecular heat current; it shows as the dependence of
lambda on tau_r at fixed f_d. The monomer and dimer D are state-gated
estimates: a dimer that dissociates leaves the average, so they are
biased towards long-lived members once the lag exceeds the lifetime
(task 12) and are reported for interpretation only.

## Production strategy

- start states from AVBMC Monte Carlo (the equilibrium composition at
  once; MD from a random start needs nanoseconds to form the NO2 bonds);
- 100 ps SVR at the target T, then NVE at the time step of `config.sh`
  (task 7), 2 ns per replica (`--ns`), 3 replicas;
- the run must cover the diffusive regime (MSD / 6t flat, plots) and >= 20
  tau_r (task 12) for an equilibrated composition;
- the finite-size correction of D (series `size`, N = 256, 512, 1024):
  Yeh-Hummer, D_inf = D + 2.837297 k_B T / (6 pi eta L), against the
  extrapolation of D in 1/L; eta and lambda need no correction at these
  sizes within their errors (check).

## Series

| series | runs |
|---|---|
| family | the toys D = 4, B = 3, 5, 7, 10 (T* = 1, the same K) at rho* = 0.1 and 0.4: eta*, D*, lambda* against tau_r at matched f_d |
| density | NO2 (298.15 K) and the toy D = 4, B = 3 (T* = 1) at rho* = 0.1, 0.2, 0.4, 0.6 |
| temperature | NO2 at 350, 400, 500 K and the toy D = 4, B = 3 at T/T* = 0.8, 1.25, rho* = 0.4 |
| size | NO2 and the toy D = 4, B = 3 at rho* = 0.4 with N = 512, 1024 |
| toys (with `--toys`) | the transport map of the toy table: every toy of the selection (`all`, `D=4`, `B=3`, `D=4,B=3`) at T* = 1, `--toy-densities` (0.4), `--toy-replicas` (2); campaign task13-toys |

## Run

```bash
cd runs/kickanchored/task13-transport
# the pilot: N = 128, one replica, 0.2 ns (an hour or two in all)
python3 make_inputs.py states --pilot && ../../submit.sh $RUNS_ROOT/task13-states-pilot
python3 make_inputs.py md --pilot && ../../submit.sh $RUNS_ROOT/task13-transport-pilot
python3 collect.py $RUNS_ROOT/task13-transport-pilot --plots --update-results
# the campaign
python3 make_inputs.py states
../../submit.sh $RUNS_ROOT/task13-states
# when it has finished:
python3 make_inputs.py md            # --ns 2 (default), --family "D=4:3,5,7,10", --replicas
../../submit.sh $RUNS_ROOT/task13-transport
python3 collect.py $RUNS_ROOT/task13-transport --plots
# look at plots/diffusion.png, then with fitted windows:
python3 collect.py $RUNS_ROOT/task13-transport --msd 20000 200000 --vacf 5000 20000 \
    --helfand 2000 20000 --heat 2000 20000 --update-results --plots
```

About 90 core-hours (the 1024-molecule runs are the longest, some 4-5 h
each).

### The toy table

```bash
# pilot of a row of the table first, then all 171 with B >= 2 (about 315 core-hours)
python3 make_inputs.py states --series toys --toys D=4 --pilot && ../../submit.sh $RUNS_ROOT/task13-states-pilot
python3 make_inputs.py md --series toys --toys D=4 --pilot && ../../submit.sh $RUNS_ROOT/task13-toys-pilot
python3 make_inputs.py states --series toys --toys all && ../../submit.sh $RUNS_ROOT/task13-states
python3 make_inputs.py md --series toys --toys all && ../../submit.sh $RUNS_ROOT/task13-toys
python3 collect.py $RUNS_ROOT/task13-toys --update-results --plots   # plots/toys_rho0.4.png
```

## Check without the cluster

```bash
T=/tmp/$USER-t13; MC=../../../target/release/mc
python3 make_inputs.py states --test --root $T --replicas 1 && ../../run_local.sh $MC 4 $T/task13-states
python3 make_inputs.py md --test --root $T --replicas 1 && ../../run_local.sh $MC 4 $T/task13-transport
python3 collect.py $T/task13-transport --msd 50 500 --vacf 20 100 --helfand 20 200 --heat 20 200 --species 20 200
```

The tiny runs are far too short for meaningful numbers; they only check
the pipeline.
