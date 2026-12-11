# Task 9: the sampling methods (AVBMC Monte Carlo, NVT MD, NVE MD)

The three simulation methods of the rods must sample the same canonical
distribution; this campaign checks it and measures how fast each one
samples, per model and density (N = 256, 3 seeds):

| method | what |
|---|---|
| local | NVT Monte Carlo: translations, axis rotations, reorientations (no AVBMC) |
| avbmc | local + the AVBMC in/out moves in the bonded region R < R_c (the reference) |
| nvtmd | NVT molecular dynamics (SVR, 100 fs) from the final state of `avbmc` |
| nvemd | the same start, 50 ps SVR equilibration, then NVE (the production mode of the transport runs) |

The AVBMC moves make and break the bonds directly; the local moves and
MD must cross the barrier, which for NO2 and the toys with a high B is
slow. MD gives the physical time (rates, diffusion, Green-Kubo); Monte
Carlo time is not physical and serves equilibrium only (and the start
states of the MD campaigns, `common.write_states`).

The hybrid MC/MD move of the earlier version of the code is removed.

## Run

```bash
cd runs/kickanchored/task09-sampling
# pilot: N = 128, one seed, a tenth as long
python3 make_inputs.py --pilot && ../../submit.sh $RUNS_ROOT/task09-sampling-pilot
python3 make_inputs.py md --pilot && ../../submit.sh $RUNS_ROOT/task09-sampling-md-pilot
python3 collect.py $RUNS_ROOT/task09-sampling-pilot --update-results
# the campaign
python3 make_inputs.py
../../submit.sh $RUNS_ROOT/task09-sampling
# when it has finished:
python3 make_inputs.py md
../../submit.sh $RUNS_ROOT/task09-sampling-md
python3 collect.py $RUNS_ROOT/task09-sampling --update-results
```

About 8 core-hours for the default models (set the MD time step in
config.sh from task 7 first).

## Check without the cluster

```bash
T=/tmp/$USER-t09; MC=../../../target/release/mc
python3 make_inputs.py --test --root $T && ../../run_local.sh $MC 4 $T/task09-sampling
python3 make_inputs.py md --test --root $T && ../../run_local.sh $MC 4 $T/task09-sampling-md
python3 collect.py $T/task09-sampling
```
