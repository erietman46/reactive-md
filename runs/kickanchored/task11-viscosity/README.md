# Task 11: the pressure and the shear viscosity

p(t) = tr P(t) / 3, p = <p(t)>, and the shear viscosity by Green-Kubo

    eta = V / (k_B T) int_0^inf <dP_ab(0) dP_ab(t)> dt,   ab = xy, xz, yz,

from the full site pressure tensor (kinetic + core + patch + constraint,
the `stress_tensor` table of task 10), each component on its own and then
averaged, with the traceless normal differences as a check. The
Einstein-Helfand form of the same integral is sampled on the fly from the
molecular tensor (`Sampling.Viscosity`, every 2 fs) as an independent
estimator. Reduced units: p* = p sigma^3 / epsilon, eta* = eta sigma^2 /
sqrt(m epsilon) (sigma = 3.727 A, epsilon/k_B = 262.17 K, m = 46.0055 u;
the molecular density rho* = N sigma^3 / V counts the NO2 units, a dimer
being two).

| series | runs |
|---|---|
| lj | argon at T* = 0.722, rho* = 0.8442, N = 500, 2 ns NVE at 5 fs, 3 replicas: eta* against 3.24 |
| main | each model at rho* = 0.2, 0.4, 0.6, N = 256: 100 ps SVR, 2 ns NVE, 5 replicas |
| size | rho* = 0.4 with N = 512 and 1024 |
| timestep | rho* = 0.4 at half the production step |
| short | rho* = 0.4, 50 ps with the tensor every step (the short-time constraint and rotational part) |

Every rod run starts from an AVBMC Monte Carlo state with the equilibrated
composition (stage `states`), then SVR (NVT) equilibration, then NVE
without thermostat.

## Run

```bash
cd runs/kickanchored/task11-viscosity
# pilot: the main series with N = 128, one replica, 200 ps; and the short series
python3 make_inputs.py states --pilot && ../../submit.sh $RUNS_ROOT/task11-states-pilot
python3 make_inputs.py md --pilot && ../../submit.sh $RUNS_ROOT/task11-viscosity-pilot
python3 collect.py $RUNS_ROOT/task11-viscosity-pilot --update-results
# the campaign
python3 make_inputs.py states
../../submit.sh $RUNS_ROOT/task11-states
# when it has finished:
python3 make_inputs.py md
../../submit.sh $RUNS_ROOT/task11-viscosity
python3 collect.py $RUNS_ROOT/task11-viscosity --update-results --plots
```

Look at the running integrals (`--plots`, plots/green_kubo.png) before
trusting the default windows (Green-Kubo plateau 2-6 ps, Helfand slope
2-20 ps) and pass better ones with `--window` and `--helfand`. About 40
core-hours for the default models; a stress table of a main run is some
200 MB.

## Check without the cluster

```bash
T=/tmp/$USER-t11; MC=../../../target/release/mc
python3 make_inputs.py states --test --root $T && ../../run_local.sh $MC 4 $T/task11-states
python3 make_inputs.py md --test --root $T && ../../run_local.sh $MC 4 $T/task11-viscosity
python3 collect.py $T/task11-viscosity --window 20 60 --helfand 10 100
```
