# Roadmap task 11: viscosity and the transport of NO2

Equilibrium molecular dynamics of the NO2 anchor model (no NEMD): the
shear viscosity from the Einstein-Helfand moments of the molecular
pressure tensor (`Sampling.Viscosity`), and in the same runs the
transport samplers of task 13: the thermal conductivity
(`ThermalConductivity`), the centre-of-mass self-diffusion (`Diffusion`)
and its Green-Kubo check (`VelocityAutocorrelation`). `make_inputs.py`
holds every setting at its top; its docstring defines the series.

```sh
cd ~/reactive_wf_test/runs/task11-viscosity
./submit.sh pilot        # rho* 0.4 only, about 2 core-hours: look at it first
squeue --me
python3 collect.py /scratch/$USER/no2-runs/task11-viscosity-pilot
./submit.sh full         # the campaign, about 31 core-hours
python3 collect.py /scratch/$USER/no2-runs/task11-viscosity
```

## The runs

256 rigid NO2 at 300 K (T* = 1.14) and rho* = 0.2, 0.4 and 0.6, 8
replicas each, with the sites and the production step of `../config.sh`
(PatchMass 2.913844 amu, CorePatchDistance 1.211275 A, dt = 0.21402559
fs). MD from a random start dimerises only over nanoseconds (task 8),
so every run starts from the final state of its own AVBMC Monte Carlo
run (`mc/`, 1.1e5 cycles; the MC -> MD restart draws the velocities at
300 K), is thermostatted (SVR, 100 fs) for 20 ps and then runs 5 ns of
NVE: the transport coefficients need unperturbed dynamics. NVE is
enough here: task 7 found a drift of 3e-6 epsilon per tau and molecule
at this step, some 2e-3 kT per ns; `collect.py` reports the drift of
every run (`drift_kT_per_ns`) and its mean temperature, to check it.

The samplers: the Helfand moments and the VACF every 2 fs (the stress
and heat-current correlations decay within some 100 fs to 1 ps), order-n
lags up to 1e5 samples (0.2 ns), the MSD every 10 fs, the VACF to 10 ps,
and the clusters (the dimer fraction) every 100 fs.

The argon sanity point (`argon/`, 4 replicas): Lennard-Jones argon at
T* = 0.722, rho* = 0.8442 (500 atoms, 5 fs, 2 ns of NVE after SVR; the
examples `emd-*-argon.json`), the same samplers, against eta* = 3.24
(Ferrario, Ciccotti, Holian and Ryckaert, Phys. Rev. A 44, 6936 (1991))
and lambda* = 7.1 (Evans, Phys. Rev. A 34, 1449 (1986); cited from
memory, not checked against the paper). The ignored e2e test of the
same point (256 atoms, 10 fs, 1 ns) gave lambda* = 6.19, within its 25%
band; the cut-off at 8.5 A (2.5 sigma) and the small box both lower it.

## The phase-separation check

rho* = 0.4 at T* = 1.14 lies inside the vapour-liquid coexistence
region of the full Lennard-Jones fluid (T_c* about 1.31). Our model cuts
the core-core Lennard-Jones at 2.5 sigma with a shifted force, which
lowers T_c* well below that, while the dimerisation changes the fluid
again: it may or may not separate, and the transport of a separating box
means nothing. `phase-mc/` and `phase/` therefore run 2048 molecules (a
box of 17 sigma) at each density: AVBMC Monte Carlo, then 1 ns (580
tau) of NVT MD with 100 trajectory frames. The radial samplers do not
take rigid molecules, so `collect.py` reads the frames: the structure
factor at the smallest wave vectors, S(k_min), early and late, and the
local densities in cells of about 2 sigma. A homogeneous fluid keeps
S(k_min) of order 1 (larger near a critical point, but steady); a
separating one grows it towards a good fraction of N. `collect.py`
flags S(k_min) above 10 or growing by half: then look at the frames
(`phase/rho0.4/traject.xyz`, wrapped positions) before using any
transport number of that state.

## collect.py

Per run: eta from the slope of `einstein_mPa_s_fs` over 1-20 ps
(`--window LO HI` in ps), lambda likewise, D from the MSD slope and
from the VACF integral, the dimer fraction, T and the energy drift; per
state the mean and standard error over the replicas (`task11.csv`; per
run `task11_runs.csv`), and the argon point in reduced units against
the references. Check the linear regime on the running values
(`viscosity_mPa_s` against `time_fs`) before trusting a window: the
slope must not depend on it.

## Cost

From the measured rates (`../md/time_limit.py`): a transport step costs
1.3 times a plain one, and rho* 0.6 about 1.35 times rho* 0.4.

| series | runs | per run | core-hours |
|--------|------|---------|------------|
| `mc` | 24 | 1-3 min | 0.7 |
| `md` | 24 | 0.7-1.4 h | 25 |
| `phase-mc` + `phase` | 3 + 3 | 0.1 + 1.3 h | 4.3 |
| `argon` | 4 | 7 min | 0.5 |
| all | | | about 31 (pilot: about 2) |

## Checking the inputs without the cluster

```sh
python3 make_inputs.py /tmp/$USER-t11 --test
for s in mc phase-mc argon md phase; do
    ../run_local.sh "$MC" 4 /tmp/$USER-t11/$s ../tasks_$s.txt
done
python3 collect.py /tmp/$USER-t11      # numbers meaningless
```
