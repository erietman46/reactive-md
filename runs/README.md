# Production runs on DelftBlue

Job scripts for the TU Delft cluster DelftBlue (Slurm), organised by the
tasks of the roadmap. The binary `mc` is serial: one run uses one core
(no threads, no MPI), so every campaign is a Slurm job array of
single-core tasks, which Slurm packs 48 to a Phase 1 node.

```
runs/
├── config.sh                 account, partition, paths, site masses, production step: edit here
├── setup.sh, build.slurm     install Rust, build the binary on a compute node
├── md/                       the NO2 input template (+ masses, template.py) and the array job
├── task07-nve-validation/    task 7: NVE validation, the time-step sweep (ready)
├── task08-nvt-clusters/      task 8: equilibrium and clusters in NVT (ready; needs task 7's step)
├── task11-viscosity/         task 11: viscosity (placeholder)
├── campaign-B-mc-then-md/    Monte Carlo equilibration, then MD (placeholder)
├── collect.py                task 8: replicas -> one summary table
└── plot_energy.gp            task 8: energy error against time
```

Not checked against the DelftBlue documentation (it was not reachable
when these scripts were written): the partition names (`compute-p1`,
48 cores; `compute-p2`, 64 cores) and the module names in step 4. Check
them with `sinfo -s` and `module spider numpy`.

## 1. Clone and build (once)

On a login node (`ssh <netid>@login.delftblue.tudelft.nl`):

```sh
cd ~
git clone <repository URL> reactive_wf_test
cd reactive_wf_test
git checkout delftblue-runs
cd runs
nano config.sh       # set ACCOUNT (research-<faculty>-<department>); see the comment there
./setup.sh
```

`setup.sh` installs Rust with rustup into `~/.cargo` and `~/.rustup` if
`cargo` is missing (minimal profile, well under 1 GB of the home quota),
downloads the crates on the login node (the compute nodes have no
internet), then submits `build.slurm` and waits for it: the release build
runs on a node of `PARTITION` with `RUSTFLAGS="-C target-cpu=native"`.
It prints the binary path, `/scratch/$USER/no2-runs/bin/mc`. The build
directory is on scratch too. The binary runs only on the partition it
was built on: after changing `PARTITION`, or after `git pull`, run
`setup.sh` again.

## 2. Task 7: NVE validation

Site masses: `PATCH_MASS_AMU` in `config.sh` (the core takes the rest
of the 46.0055 amu). The default is the task 5 (roadmap 6.1) value,
2.913844 amu on the patch and 43.091656 amu on the core (I = 4.004 amu
A^2, I* = 0.006266; derivation in the README section "Site masses and
inertia" on branch `anchor-md-clusters`). It stays a variable: a toy
model with a = 0.2 sigma keeps the same I* with 8.947 amu, and an empty
value gives the code's own default, half the mass on each site. The
stable time step depends on it, so tasks 7 and 8 must use the same
value. Every generator reads it through `md/template.py`; the inputs
record it as `Sites.PatchMass`.

```sh
cd ~/reactive_wf_test/runs/task07-nve-validation
./submit.sh prepare      # the start states of the two fluids, under a minute each
squeue --me              # wait until they are done
./submit.sh sweep        # 42 runs, the longest about 7 minutes
squeue --me
python3 analyse.py /scratch/$USER/no2-runs/task07-nve-validation
gnuplot -e "root='/scratch/$USER/no2-runs/task07-nve-validation'" plot.gp
```

The tests of the roadmap's Table 3, all NO2 (`md/template.json`: our
model and cut-off, `ShiftedForce` at 2.5 sigma; the masses of
`PATCH_MASS_AMU`), at 300 K, without any thermostat:

| test | set-up | runs for |
|------|--------|----------|
| `free` | two molecules 5 sigma apart, out of range of each other, drifting and spinning (rotational energy kT and 2kT) | 2 tau |
| `pair` | two molecules 1.3 sigma apart, axes perpendicular, patches turned away, a slow orbit: the Lennard-Jones branch with torques | 2 tau |
| `dimer` | patches bonded head to head at the minimum of the bonded well, a bond vibration (kT/2) and the dimer spinning (kT) | 2 tau |
| `encounter` | head-on, patches facing, 2 sigma apart, each moving in at sqrt(3kT/m): through the bonded well and out again | 2 tau |
| `small` | N = 64 at rho* = 0.4: the smallest box at this density that holds twice the cut-off | 10 tau |
| `dense` | N = 256 at rho* = 0.8: long-time stability | 100 tau |

`make_inputs.py` writes them (all set-ups and lengths at its top). The
two-molecule start states are written there as extended XYZ files; the
fluids start from the final state of an NVT run (`prepare`: SVR at 300 K,
50 ps at 0.5 fs from a random start). This NVT step comes before every
NVE run of a fluid: with a light patch, energy moves only slowly between
rotation and translation, so a fluid started from random velocities
would still be redistributing its energy during the NVE test. The
fluids keep the total momentum as that
run left it (zero to round-off: the velocities are drawn with zero
momentum once and the SVR rescaling keeps it). Every step of a test
starts from the same `start.xyz`, runs the same physical time and
samples at the same times (every 0.005 tau, the largest step).

Time steps, dt* = dt / tau with tau = sigma sqrt(m / epsilon) = 1.7122 ps:
the roadmap's trial sweep 0.005, 0.0025, 0.001, 0.0005, 0.00025, and two
halvings below it, 0.000125 and 0.0000625, added because the encounter
failed the energy tolerance at every trial step in a first local run
(made with half the mass on each site, before task 5). A step that blows up is a
result: the run's own guard ends it (status `failed`, the time reached
in the table) and the other runs carry on.

Metrics (`analyse.py`, per run; reduced units sigma, epsilon, m, tau,
v0 = sigma / tau): e_E(t) = (E(t) - E(0)) / (N epsilon) with its maximum
and RMS (normalised by N epsilon, not E(0), because E(0) of the
two-molecule tests can be close to zero); the drift, the least-squares
slope of e_E(t); the change of the total momentum and, for the
two-molecule tests, of the angular momentum about the centre of mass;
the position and velocity constraint residuals; the observed order p of
max |e_E| between consecutive steps. Per test it reports the largest
step that passes, with every smaller step passing too.

Our pass tolerances:

| metric | tolerance | why |
|--------|-----------|-----|
| max \|e_E\| | 1e-3 | a thousandth of epsilon per molecule, under 0.1% of kT and 4 orders below the bond depth (27 epsilon) |
| \|drift\| | 1e-4 per tau | at most 0.1 epsilon (0.09 kT) per molecule over a 1000-tau (1.7 ns) production |
| momentum | 1e-10 N m v0 | the pair forces cancel exactly; only round-off (1e-15) may remain, so anything near 1e-10 is a bug |
| angular momentum | 1e-10 N m sigma v0 | the same for the isolated two-molecule tests (central site-site forces) |
| position residual | 1e-10 (relative to a) | RATTLE solves the bond in closed form: round-off level, 1e-15 |
| velocity residual | 1e-10 a v0 | as above, for the velocity constraint |

Set `PRODUCTION_TIME_STEP_FS` in `config.sh` from the DelftBlue result:
the largest step that passes `small` and `dense` (the fluids; an
isolated encounter puts its whole error on two molecules, while in a
fluid it is shared by N). It is a placeholder, 0.5 fs, until then.

## 3. Task 8: equilibrium and clusters (NVT)

After setting `PRODUCTION_TIME_STEP_FS` in `config.sh`:

```sh
cd ~/reactive_wf_test/runs/task08-nvt-clusters
./submit.sh
squeue --me
```

256 and 2048 molecules at rho* = 0.4 and 300 K, 8 replicas each (each
its own seed): 51 ps (30 tau) of SVR equilibration at 0.5 fs from a
random start, then 2.05 ns (1200 tau) of NVT production (SVR, time
constant 100 fs) at the production step, with the cluster sampler
(`md/template.json`):

- `BondCutoff` = `DimerCutoff` = 2.6089 A = 0.70 sigma: the model's bond
  criterion R_c (roadmap, Table 1).
- `MonomerCutoff` = 3.2798 A = 0.88 sigma: past the top of the barrier
  of the converged NO2 radial PMF at 298.15 K
  (`fits/quintic-fit/results/no2_pmf_quintic_n1e8_298K.dat` on branch
  `fit7-optimization`, column 4 = W/kT): its well is at 0.65 sigma
  (-11.9 kT), its barrier a broad plateau from about 0.69 to 0.875 sigma
  with the top (4.37 kT) at 0.875 sigma. A bond that stretches into the
  plateau and comes back is no event.

Cost at the placeholder 0.5 fs (4.1 million steps; about 8000 steps per
second for 256 molecules, 700 for 2048 on a 2.1 GHz Xeon): 10 minutes
per run of 256, 1.7 hours per run of 2048, about 15 core-hours in all;
a smaller step costs proportionally more. `submit.sh` sets the time
limit from the step (2.5 times the estimate); the account is charged
for the time used.

```sh
module load 2024r1 python py-numpy      # or any Python 3 with numpy
cd ~/reactive_wf_test/runs
python3 collect.py /scratch/$USER/no2-runs/task08-nvt-clusters
gnuplot -e "root='/scratch/$USER/no2-runs/task08-nvt-clusters'; n=256; dt='0.5'" plot_energy.gp
```

`collect.py` prints per size the mean +- standard error over the
replicas of the integration checks (e_E, drift, the Allen-Tildesley
ratio, momentum, constraint) and of the clusters (T, P, dimer fraction,
bond length from the bond-length histogram, association events, the
dimer lifetime, the relaxation time of the dimer fraction), and writes
`runs.csv`, `summary.csv` and `energy/`. Its docstring defines every
column.

What to expect: the runs start from monomers, and the model dimerises
slowly in MD. In a local test (256 molecules, NVT, 1 fs) the dimer
fraction went from 6% in the first 100 ps to 70% after 1.5 ns and was
still rising; the event rate fell from about 1.3 to 0.2 associations
per ps as the monomers ran out (several hundred to a thousand per
2-ns run of 256, about 8 times as many for 2048). The dimer fraction
and the energies therefore drift through the production: compare runs
of the same protocol, not with an equilibrium value. Equilibrium comes
from campaign B.

## 4. Task 11 and campaign B

Placeholders: see `task11-viscosity/README.md` and
`campaign-B-mc-then-md/README.md`.

## Checking inputs without the cluster

Every generator takes `--test` (runs of a few hundred steps; seconds
each, fine on a login node), e.g.

```sh
cd runs/task08-nvt-clusters
python3 make_inputs.py 0.5 /tmp/$USER-t8 --test
for d in /tmp/$USER-t8/N*/*/; do (cd "$d" && "$MC" input.json > stdout.txt) || echo "FAILED: $d"; done
python3 ../collect.py /tmp/$USER-t8      # numbers meaningless, runs too short
```

with `MC=/scratch/$USER/no2-runs/bin/mc` (or `../../target/release/mc`).
For task 7 the same with `make_inputs.py prepare DIR --test`, the two
runs in `DIR/prepare/*/`, then `make_inputs.py sweep DIR --test` and the
runs listed in `DIR/tasks.txt` (100 of each test's largest steps; a few
end `failed` at dt* = 0.005 and 0.0025: blow-ups, a result, not a bad
input).
