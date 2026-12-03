# Liquid N2O4: transport at the measured densities

The NO2 anchor model as the saturated liquid at 262, 270, 278, 286 and
294 K, each at its measured density (Larrain and Bonilla 1974,
rho = 2.12231 - 0.0023077 T g/cm^3: rho* = 1.03 down to 0.98), against
the measured viscosity and thermal conductivity of the same liquid
(`experiment.py`). The runs are task 11's (`../task11-viscosity`):
AVBMC Monte Carlo for the start, 20 ps of SVR, then NVE with the
Einstein-Helfand viscosity and thermal conductivity, the diffusion and
the clusters.

Two steps: the test first, then the sweep.

```sh
cd ~/reactive_wf_test/runs/task14-liquid-transport
./submit.sh check     # 5 temperatures x 2 replicas x 1 ns, about 6 core-hours
python3 check.py /scratch/$USER/no2-runs/task14-liquid-check
# set LENGTHS['production']['production_ps'] in make_inputs.py from its answer
./submit.sh full      # 5 x 4 replicas x 5 ns (the guess), about 45 core-hours
python3 collect.py /scratch/$USER/no2-runs/task14-liquid
```

`check.py` answers the two open questions:

1. **Liquid or solid.** These densities lie about where the
   Lennard-Jones fluid freezes. A liquid's MSD keeps growing linearly;
   a solid's levels off under a fraction of sigma^2. Flags `SOLID?` per
   run. A frozen temperature is moved warmer or dropped.
2. **How long the runs must be.** From the scatter of eta and lambda
   between the replicas: the length per replica for a 5% error bar with
   4 replicas (`--target`, `--replicas`). Two replicas give only a
   factor-of-two guide.

`collect.py` prints per temperature the model's eta, lambda, D, the
dimer fraction (the liquid is almost all N2O4), T and the drift, next to
the measured eta and lambda.

Cost: 256 molecules at rho* 1 run about half as fast as at rho* 0.4
(`../md/time_limit.py`): some 25 min per ns of a transport run.

Checking the inputs without the cluster:

```sh
python3 make_inputs.py /tmp/$USER-t14 --test
../run_local.sh "$MC" 4 /tmp/$USER-t14/mc ../tasks_mc.txt
../run_local.sh "$MC" 4 /tmp/$USER-t14/md ../tasks_md.txt
python3 check.py /tmp/$USER-t14; python3 collect.py /tmp/$USER-t14   # numbers meaningless
```
