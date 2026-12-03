# Roadmap task 7: NVE validation

Site masses: `PATCH_MASS_AMU` in `../config.sh` (the core takes the
rest of the 46.0055 amu): the task 5 (roadmap 6.1) value, 2.913844 amu
on the patch and 43.091656 amu on the core (I = 4.004 amu A^2, I* =
0.006266; `docs/molecules.md`, "Site masses and inertia"). A toy model
with a = 0.2 sigma keeps the same I* with 8.947 amu
(`TOY_PATCH_MASS_AMU`). The stable time step depends on the masses, so
every campaign uses these; every generator reads them through
`../md/template.py`, and the inputs record them as `Sites.PatchMass`.

```sh
cd ~/reactive_wf_test/runs/task07-nve-validation
./submit.sh prepare      # the start states of the two fluids, under a minute each
squeue --me              # wait until they are done
./submit.sh sweep        # 42 runs, the longest about 7 minutes; under 1 core-hour in all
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
| `dimer` | patches bonded, facing inwards, at the minimum of the model's bonded energy (below), a bond vibration (kT/2) and the dimer spinning (kT) | 2 tau |
| `encounter` | head-on, patches facing, 2 sigma apart, each moving in at sqrt(3kT/m): through the bonded well and out again | 2 tau |
| `small` | N = 64 at rho* = 0.4: the smallest box at this density that holds twice the cut-off | 10 tau |
| `dense` | N = 256 at rho* = 0.8: long-time stability | 100 tau |

The bound start of `dimer` comes from the model's own bond geometry
(`bond_geometry` in `make_inputs.py`): the patch distance s as small as
the cores' distance R allows (s = max(0, R - 2a); the bonded size grows
and the depth falls with s), and R at the minimum of the energy on that
line. For NO2 (2a = 0.65 sigma) the dimer is collinear, R = 0.6584 sigma,
s = 0.0084 sigma; for the toys (2a = 0.4 sigma) it is a symmetric V with
the patches on top of each other, R = 2^(1/6) k0, s = 0.

`make_inputs.py` writes them (all set-ups and lengths at its top). The
two-molecule start states are written there as extended XYZ files; the
fluids start from the final state of an NVT run (`prepare`: SVR at 300 K,
50 ps from a random start, at the production step
`PRODUCTION_TIME_STEP_FS` of `../config.sh`; the local sweep below was
made with a 0.5 fs preparation). This NVT step comes before every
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

## The result, and the production step

The local sweep (NO2, the task 5 masses, after the NVT preparation),
largest passing step per test (all smaller steps passing too):

| test | largest passing dt* | max \|e_E\| there | drift there (per tau) | observed order | unstable (blow-up) |
|------|---------------------|-------------------|-----------------------|----------------|--------------------|
| `free` | 0.005 | 0 | 0 | - (no interaction) | none |
| `pair` | 0.005 | 1.1e-4 | 5.7e-7 | 2.0 | none |
| `dimer` | 0.00025 | 3.4e-4 | 5.1e-6 | 2.0 - 2.1 | 0.005, 0.0025 |
| `encounter` | 0.0000625 | 6.1e-4 | 3.8e-6 | 1.8 - 2.2 | 0.005, 0.0025 |
| `small` | 0.000125 | 7.1e-4 | 3.7e-6 | 1.0 - 3.3 | 0.005, 0.0025 |
| `dense` | 0.0000625 | 2.8e-4 | -1.2e-6 | 1.8 - 2.2 | 0.005, 0.0025, 0.001 |

Momentum, angular momentum and both constraint residuals stayed at
round-off (at most 1e-13) in every run, the blow-ups included: the
energy error alone decides.

The production step of every NO2 campaign is dt* = 1.25e-4 = 0.21402559 fs
(`PRODUCTION_TIME_STEP_FS` in `../config.sh`). At that step the small box passes, and the dense
box drifts by 3.1e-6 epsilon per tau and molecule, 30 times below our
drift tolerance of 1e-4 (3e-3 epsilon per molecule over a 1000-tau
production);
only the dense box's largest excursion, max |e_E| = 1.22e-3, is just
above our 1e-3 limit (a bounded fluctuation, not a drift). The isolated
encounter needs dt* = 6.25e-5, but there the whole error of one bond
formation sits on two molecules, while in a fluid it is shared. The
cost of halving the step everywhere is twice the campaign, so instead
campaign B runs a control at dt* = 6.25e-5 = 0.10701279 fs
(`CONTROL_TIME_STEP_FS`), the step that passes every test, and
checks that the observables do not depend on the step
(`../campaign-B-mc-then-md/`).

## Toy models

The roadmap repeats task 7 for representative toy models: five rows of
`fits/quintic-fit/toy_models.tsv` (branch `fit7-optimization`), chosen
by `md/select_toys.py` and recorded with their parameters in
`md/toy_models.json`. Several rows share each target; the script takes
the row whose reached (D, B) lies closest to the target (deviations
within 1e-6 of the best count as equal) and, among equals, the first in
the file:

| model | switching | D_target, B_target | table line (header = 1) | source | rows with this target |
|-------|-----------|--------------------|-------------------------|--------|-----------------------|
| `ind_D1_B10` | independent | 1, 10 | 11 | independent-lower | 15 |
| `ind_D4_B10` | independent | 4, 10 | 4154 | extended-upper | 12 |
| `ind_D7_B10` | independent | 7, 10 | 9649 | extended-upper | 15 |
| `ind_D4_B20` | independent | 4, 20 | 5858 | extended-upper | 112 |
| `sh_D4_B15` | shared | 4, 15 | 11883 | extended-shared | 9 |

(For `ind_D4_B10` the `original` row 4153 reaches D = 4.000033, 8e-6
off; row 4154 reaches it to 1e-12.)

Units (`md/template.py`, `load_model`): the table is in reduced units;
a toy keeps sigma = 3.727 A, epsilon / k_B = 262.17 K and m = 46.0055 u
of NO2, so tau = 1712.2047 fs is the same; BondedSize = k0 sigma,
BondDepth = delta epsilon, the four switch bounds times sigma; a =
0.2 sigma = 0.7454 A; PatchMass 8.947 amu (`TOY_PATCH_MASS_AMU` in
`config.sh`; core 37.0585 amu, I = 4.004 amu A^2, I* = 0.006266, as
NO2); T* = 1, T = 262.17 K, for the start velocities and the NVT
preparation. The same cut-off (`ShiftedForce` at 2.5 sigma), tests,
time steps, metrics and tolerances as NO2; the fluids (rho* = 0.4 and
0.8) again equilibrated in NVT first.

```sh
cd ~/reactive_wf_test/runs/task07-nve-validation
./submit.sh toys         # 10 preparations, then 210 sweep runs once they completed
                         # (one model, the pilot: ./submit.sh toys ind_D4_B10)
squeue --me
for m in ind_D1_B10 ind_D4_B10 ind_D7_B10 ind_D4_B20 sh_D4_B15; do
    python3 analyse.py /scratch/$USER/no2-runs/task07-nve-validation/toys/$m
done
```

About 2 core-hours for all five (each model as NO2: the dense box
dominates). The sweep's fluids restart from the preparations' final
states by path (`make_inputs.py sweep --linked`), so one command submits
both; a sweep array waits for every preparation (`afterok`).

Local smoke test, one model only, `ind_D4_B10`, largest passing step
per test:

| test | largest passing dt* | max \|e_E\| there | drift there (per tau) | observed order | unstable (blow-up) |
|------|---------------------|-------------------|-----------------------|----------------|--------------------|
| `free` | 0.005 | 0 | 0 | - | none |
| `pair` | 0.005 | 1.3e-4 | -6.0e-6 | 2.0 | none |
| `dimer` | 0.001 | 6.6e-4 | 1.2e-5 | 2.0 | none |
| `encounter` | 0.000125 | 4.2e-4 | 2.6e-6 | 2.0 | 0.005 |
| `small` | 0.0025 | 3.8e-4 | -1.3e-6 | 1.6 - 2.7 | 0.005 |
| `dense` | 0.001 | 6.5e-4 | -8.8e-7 | 1.5 - 2.4 | 0.005, 0.0025 (at 60 tau) |

Momentum, angular momentum and the constraint residuals again stayed at
round-off (at most 8e-14). The shallower bonded well of this toy
(delta = 8.9 epsilon, against 27 for NO2) allows larger steps than NO2
in every bonded test; the isolated encounter is again the strictest.


## Checking the inputs without the cluster

```sh
python3 make_inputs.py prepare /tmp/$USER-t7 --test
../run_local.sh "$MC" 4 /tmp/$USER-t7/prepare
python3 make_inputs.py sweep /tmp/$USER-t7 --test
../run_local.sh "$MC" 4 /tmp/$USER-t7
python3 analyse.py /tmp/$USER-t7     # numbers meaningless
```

(a toy: `--model ind_D4_B10` on both `make_inputs.py`). Each test runs
100 of its largest steps; a few end `failed` at dt* = 0.005 and 0.0025:
blow-ups, a result, not a bad input.
