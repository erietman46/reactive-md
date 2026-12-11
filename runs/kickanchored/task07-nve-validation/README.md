# Task 7: NVE simulations and conservation checks

The first molecular-dynamics validation of the KickAnchored rods:
microcanonical runs without thermostat, barostat or momentum removal
(the momentum is removed once, when the start state is made), at the
trial time steps dt* = dt/tau = 0.005, 0.0025, 0.001, 0.0005, 0.00025
and a further halving 0.000125 (tau = sigma sqrt(m/epsilon) = 1712.2 fs:
8.56 ... 0.214 fs), for the NO2 baseline and three toys spanning the table (D = 4, B = 3,
the reference toy; D = 10, B = 10, the stiffest wall and barrier
curvature; D = 1, B = 10, the stiffest angular well; B = 1 is left out of
every campaign).

| system | what | duration | expected |
|---|---|---|---|
| free | two rods beyond the cut-off, rotating only | 20 ps | constant kinetic energy, fixed rod length |
| pair | an isolated interacting pair, 1.2 sigma apart | 20 ps | E, P and L conserved |
| dimer | a bound dimer at the on-axis minimum of U_axis | 20 ps | stable vibration and rotation |
| encounter | facing monomers approaching at 3 kT | 20 ps | potential and kinetic energy exchanged |
| small | 64 rods, rho* = 0.4, periodic | 100 ps | stable constraints, no momentum drift |
| dense | 256 rods, rho* = 0.6 | 100 ps | long-time energy stability, convergence |

The fluids start from states equilibrated with SVR (NVT) at 0.25 fs for
100 ps (stage `prepare`); the two-molecule systems from hand-built
extended XYZ files (`runs/lib/states.py`). Every run writes the energies
(`samples`) and the `conservation` table (momentum, angular momentum,
rod residuals) on a common time grid.

**Expect blow-ups** at the large steps, above all for the toys: their
bonds are stiff and orientationally locked (a toy's on-axis minimum lies
at r_b ~ 0.05 sigma, where the cancelling Lennard-Jones terms are huge),
so the toy dimers fail at 1.7 fs and pass at 0.86 fs in a short check. A
failed run (status `failed`, "the integration blew up") is a result.

## Run

```bash
cd runs/kickanchored/task07-nve-validation
# pilot: N <= 128, a tenth of every run (the drift order and the costs)
python3 make_inputs.py prepare --pilot && ../../submit.sh $RUNS_ROOT/task07-prepare-pilot
python3 make_inputs.py sweep --pilot && ../../submit.sh $RUNS_ROOT/task07-sweep-pilot
python3 collect.py $RUNS_ROOT/task07-sweep-pilot
# the campaign
python3 make_inputs.py prepare
../../submit.sh $RUNS_ROOT/task07-prepare
```

When it has finished (`squeue --me`):

```bash
python3 make_inputs.py sweep
../../submit.sh $RUNS_ROOT/task07-sweep
```

Then:

```bash
python3 collect.py $RUNS_ROOT/task07-sweep --update-results --plots
```

Set `NO2_TIME_STEP_FS` and `TOY_TIME_STEP_FS` in `runs/config.sh` from
the justified steps (RESULTS.md) before generating tasks 8-13. Other
models: `--models no2 toy:D=4,B=3 ...`; a pilot first: `--pilot`; other steps: `--dt-star`.
About 1 core-hour for the default set (5 models x 6 steps x 6 systems =
180 runs, 10 prepare runs).

## Check without the cluster

```bash
T=/tmp/$USER-t07; MC=../../../target/release/mc
python3 make_inputs.py prepare --test --root $T && ../../run_local.sh $MC 4 $T/task07-prepare
python3 make_inputs.py sweep --test --root $T && ../../run_local.sh $MC 4 $T/task07-sweep
python3 collect.py $T/task07-sweep        # numbers meaningless
```
