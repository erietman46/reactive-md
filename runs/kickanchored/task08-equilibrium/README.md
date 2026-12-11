# Task 8: chemical equilibrium and trimer formation

Checks the equilibrium of the KickAnchored models against the dilute
two-body mapping (the controlled-barrier model description, the toy generator) and at finite
density, with the cluster populations and the trimer check.

| series | method | points |
|---|---|---|
| dilute | NVT MC, AVBMC | NO2: N = 100, rho* = 0.001, T = 298.15, 350, 400, 450, 500 K, 1e8 moves after 1e7 (Table 3 of the description; LJ truncated and shifted); toys: N = 200, rho* = 0.01, T = (0.8 ... 1.25) T* |
| density | NVT MC (AVBMC) and MD (SVR 500 ps, NVE 2 ns) | rho* = 0.05, 0.1, 0.2, 0.4, 0.6 at the model temperature, N = 256 |
| md-from-mc | NVE MD from the MC states of `density` | as density |
| rc | NVT MC | NO2 at 298.15 K with R_c = 0.78, 0.82, 0.86, 0.90 sigma (the model: 0.86) |
| toy-table (on request) | NVT MC, AVBMC | every toy of `--toys` (default all 171 with B >= 2) at T* = 1, N = 200, rho* = 0.01: K_n against the generator's K |

Three seeds per point (`--replicas`). Every run samples the clusters
with the patch contacts (chemical / outer / apart bonds) and keeps
snapshots of the first 20 clusters of 3 or more. MD from a random start
dimerises slowly (the NO2 bond barrier): compare the `md` column with
`md-from-mc`, which starts from the equilibrated composition.

## Run

```bash
cd runs/kickanchored/task08-equilibrium
# the pilot first (N <= 128, a tenth of the length, one seed: minutes to an hour)
python3 make_inputs.py --pilot && ../../submit.sh $RUNS_ROOT/task08-equilibrium-pilot
python3 collect.py $RUNS_ROOT/task08-equilibrium-pilot --update-results   # writes the *-pilot blocks
# then the campaign
python3 make_inputs.py                         # default models: no2 toy:D=4,B=3
../../submit.sh $RUNS_ROOT/task08-equilibrium
# when it has finished:
python3 make_inputs.py --series md-from-mc
../../submit.sh $RUNS_ROOT/task08-md-from-mc
python3 collect.py $RUNS_ROOT/task08-equilibrium --update-results --plots
# all 171 toys with B >= 2 against the generator (or --toys D=4 / B=3 / D=4,B=3 ...)
python3 make_inputs.py --series toy-table --toys all
```

The MD runs take the time step of `config.sh` (set it from task 7 first).
About 15 core-hours for the default models.

## Check without the cluster

```bash
T=/tmp/$USER-t08; MC=../../../target/release/mc
python3 make_inputs.py --test --root $T && ../../run_local.sh $MC 4 $T/task08-equilibrium
python3 make_inputs.py --test --root $T --series md-from-mc && ../../run_local.sh $MC 4 $T/task08-md-from-mc
python3 collect.py $T/task08-equilibrium      # numbers meaningless
```
