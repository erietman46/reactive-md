# Campaign B: Monte Carlo, then MD (the time-step control)

The decisive test of the production time step in the dimer-rich fluid.
Task 7's fluids start from MD-prepared states with few dimers; here the
NO2 anchor model is first brought to its chemical equilibrium (about 97%
of the molecules in dimers at rho* 0.4 and 300 K) by AVBMC Monte Carlo,
which makes and breaks bonds directly, and the final state (`output.h5`,
the MC -> MD restart: velocities drawn at `ExternalTemperature`) starts
two MD runs that differ only in the step.

```sh
cd ~/reactive_wf_test/runs/campaign-B-mc-then-md
./submit.sh              # about 6 core-hours
squeue --me
python3 collect.py /scratch/$USER/no2-runs/campaign-B
gnuplot -e "root='/scratch/$USER/no2-runs/campaign-B'; n=256" plot_energy.gp
```

| series | what |
|--------|------|
| `mc/N<n>_r<k>` | AVBMC Monte Carlo of n molecules (1.1e5 cycles), its own seed |
| `N<n>/mainA_r<k>` | from `mc/N<n>_r<k>`: SVR (100 fs) for 10 ps, then 300 tau (0.51 ns) of NVE at the production step, dt* = 1.25e-4 = 0.21402559 fs |
| `N<n>/control_r<k>` | the same start and seed at half the step, dt* = 6.25e-5 = 0.10701279 fs |

n = 256 (4 replicas) and 2048 (2 replicas); both steps come from
`../config.sh`. The clusters sampler of `../md/template.json` (bonds and
stable dimers below 0.70 sigma, stable monomers beyond 0.88 sigma, the
top of the barrier of the NO2 radial PMF at 298.15 K; lifetimes, the
dimer-fraction relaxation and the state-gated diffusion) runs every
100 fs; 100 trajectory frames give the bond residual.

`collect.py` prints per size and series the mean +- standard error over
the replicas of the integration checks (e_E, drift, momentum,
constraint) and of the clusters (T, P, dimer fraction, bond length,
events, lifetimes, relaxation time), writes `runs.csv`, `summary.csv`
and `energy/`, and then the time-step control (`control.csv`):
`control` against `mainA` for every observable, z = difference /
combined standard error. The production step passes when every |z| <=
2 and the drift of `mainA` stays within task 7's tolerance (1e-4
epsilon per tau and molecule).

Cost: 256 molecules about 5 + 10 min per MD pair member, 2048 about 0.7
+ 1.4 h; the Monte Carlo 2-15 min. About 6 core-hours in all.

## Checking the inputs without the cluster

```sh
python3 make_inputs.py /tmp/$USER-B --test
for s in mc N256 N2048; do
    ../run_local.sh "$MC" 4 /tmp/$USER-B/$s ../tasks_$s.txt
done
python3 collect.py /tmp/$USER-B         # numbers meaningless
```
