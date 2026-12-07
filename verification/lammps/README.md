# Cross-check against LAMMPS

> **Status (KickAnchored).** The scripts and results below were made for
> the retired core + patch model (`Anchor` potential, `CorePatchDistance`,
> `PatchMass`), whose Lennard-Jones limit LAMMPS runs with stock styles.
> The rods of the KickAnchored model carry their Lennard-Jones centre and
> anchor as massless virtual sites between two beads of m/2, which stock
> LAMMPS styles do not offer; `rust_state/` is updated to the rods (bead
> forces, LJ/anchor/constraint virials), `common.py`, `h5_to_data.py` and
> `run_lammps.py` are not. The independent check of the KickAnchored
> kernel and force pass is `reference/kick_anchored_reference.py` with
> `tests/kick_anchored_reference.rs` (agreement to 1e-14).

`mc` and LAMMPS run the same rigid two-site NO2 molecules from the same
state, and the numbers are compared. The model is the Lennard-Jones
limit of the anchor potential (`BondedSize = Sigma`, `BondDepth =
Epsilon`), the one limit LAMMPS can run with stock styles:
shifted-force LJ between the cores (sigma 3.727 A, epsilon/kB 262.17 K,
cut-off 2.5 sigma = 9.3175 A) and no intermolecular force on the
patches. The core-patch distance 1.211275 A is held by RATTLE in both
codes (core 43.091656 u, patch 2.913844 u).

| | `mc` | LAMMPS |
|---|---|---|
| sites | core + patch, `Sites` of the component | atom types 1 (core) and 2 (patch), `atom_style bond` |
| intermolecular | `Anchor`, `Tail: ShiftedForce` | `pair_style lj/smooth/linear 9.3175`, epsilon 0 for every pair with a patch |
| intramolecular | none | `special_bonds lj 0 0 0` |
| rigid bond | RATTLE | `bond_style zero` + `fix rattle 1e-12 100 0 b 1` |
| units | A, fs, u, K | `units real`; 1 K = 0.00198720426 kcal/mol (common.py) |

## Files

| file | what it does |
|---|---|
| `run_all.sh` | the whole check: builds, the `mc` runs, the LAMMPS runs and both comparisons, in `work/` |
| `equilibrate.json` | `mc` input: 256 molecules at rho* = 0.4 (L = 32.118312 A), 10 ps NVT at 300 K; the start of both checks |
| `nve.json` | `mc` input: 10000 NVE steps of 0.21402559 fs from that state, every step sampled |
| `h5_to_data.py` | converter: the `final_state` of an `output.h5` to a LAMMPS data file (positions with images, velocities, 17 digits) |
| `rust_state/` | a small binary on the `mc` library: one force pass on that `final_state`, printing energy, site forces, virials and pressures as JSON |
| `run_lammps.py` | LAMMPS through its Python module: `single` (check 1) and `nve` (check 2) |
| `compare.py` | the tables below |
| `common.py` | units, the model read from the `mc` input, the `final_state` reader |

```sh
pip install lammps mpich h5py numpy     # LAMMPS 2025.7.22 (PyPI wheel), MPICH 5.0.2
sh run_all.sh                           # about 30 min on 4 cores; RANKS=8 by default
```

The `mc` restart file (`output.h5`, `final_state/box1`: cores with
images, bond vectors, site velocities) is the common source: `mc nve.json`
restarts from it and `h5_to_data.py` writes it for LAMMPS. LAMMPS reads
the positions back to 1.4e-16.

## Results

Branch `anchor-verification` (9f0a7e9); the same numbers on
`integration` are in the last section. Relative difference: the
largest absolute difference over the largest magnitude of the `mc`
values.

### Check 1: one configuration (256 molecules, rho* = 0.4, 297 K)

| quantity | max relative difference |
|---|---|
| potential energy | 6.4e-16 |
| core forces, all 768 components (patch forces: 0 in both) | 9.3e-15 |
| pair (site) virial, each of the 6 components | <= 1.8e-14 |
| molecular virial W_mol, 9 components | 1.5e-14 |
| molecular pressure P_mol, 9 components | 4.4e-15 |
| constraint virial W_con: `mc` formula evaluated on the LAMMPS state | 5.5e-16 |
| constraint virial W_con: `fix rattle`, dt = 1 / 0.1 / 0.01 fs | 6.4e-5 / 6.7e-6 / 6.9e-7 |
| W_con of `fix rattle`, extrapolated to dt -> 0 | 6.4e-8 |
| site pressure P_site, 6 components (W_con extrapolated) | 4.7e-8 |
| trace identity W_mol = W_site + W_con + 2 K_rot, `mc` numbers | 1.1e-15 |
| the same, LAMMPS numbers | 4.3e-8 |
| temperature degrees of freedom | 1277 = 5N - 3 in both |

Energy, forces, the pair virial and the molecular virial and pressure
agree to rounding. The constraint virial is the one quantity that
differs, and by a convention, not an error:

- `mc` reports the constraint virial of the continuous dynamics, from
  the multipliers that keep `d.(v_p - v_c) = 0` at the sampled instant
  (`-sum_i lambda_i d_i (x) d_i`). The same formula on LAMMPS's
  positions, velocities and forces gives `mc`'s number to 5.5e-16.
- LAMMPS tallies the virial of the SHAKE position step, whose
  multipliers bring the bond to its length one time step later. They
  differ from the continuous ones by O(dt): the difference falls by 10
  per decade of dt down to 0.01 fs; below that the rounding of SHAKE's
  quadratic (~ eps / dt^2) takes over. The two finest clean steps
  extrapolate (Richardson) to 6.4e-8 of `mc`'s value.

So LAMMPS's `thermo press` with `fix rattle` is `mc`'s P_site (site
kinetic tensor + site virial + constraint virial) up to that O(dt)
term: 4.6e-5 at dt = 1 fs, 5e-7 at 0.01 fs. LAMMPS has no molecular
pressure; P_mol here is built from LAMMPS's pair virial and forces,
`W_mol = W_pair + sum_i e_i (x) F_i` (e_i: the COM seen from the core,
F_i: the force on molecule i) with the COM kinetic tensor.

### Check 2: 10000 NVE steps of 0.21402559 fs (2.14 ps)

Early-time agreement, relative difference LAMMPS - `mc` (P_mol every 10
steps, positions every 10 steps):

| step | potential energy | kinetic energy | P_mol | P_site | core positions, max abs (A) |
|---|---|---|---|---|---|
| 1 | 2.6e-15 | 0 | - | 4.8e-6 | - |
| 10 | 3.0e-15 | 1.5e-16 | 7.5e-14 | 3.9e-6 | 1.1e-14 |
| 100 | 1.7e-15 | 7.8e-15 | 5.6e-13 | 6.0e-6 | 7.1e-14 |
| 1000 | 2.8e-14 | 2.9e-14 | 9.1e-14 | 3.6e-6 | 3.0e-12 |
| 5000 | 8.3e-14 | 1.2e-13 | 8.6e-13 | 3.2e-5 | 2.7e-11 |
| 10000 | 1.5e-12 | 1.1e-12 | 1.7e-11 | 2.9e-5 | 1.6e-10 |

The two trajectories stay together to 1.6e-10 A over all 10000 steps:
both integrators do the same velocity-Verlet + RATTLE arithmetic, so the
rounding differences grow only slowly. P_site differs by the O(dt) of
the SHAKE virial above (~1e-5 at this step), the same at every step.

Energy conservation, total energy per molecule (K):

| code | std | drift per ns | max - min |
|---|---|---|---|
| `mc` | 1.908e-5 | -1.001e-3 | 1.074e-4 |
| LAMMPS | 1.908e-5 | -1.001e-3 | 1.074e-4 |

Means over the run (10 blocks, standard error):

| quantity | `mc` | LAMMPS | difference / error |
|---|---|---|---|
| temperature (5N - 3 = 1277 dof), K | 302.296 +/- 0.89 | 302.296 +/- 0.89 | 0.00 |
| potential energy per molecule, K | -546.758 +/- 2.2 | -546.758 +/- 2.2 | 0.00 |
| molecular pressure P_mol, Pa | 1.86951e7 +/- 2.1e6 | 1.86951e7 +/- 2.1e6 | 0.00 |
| site pressure P_site, Pa | 1.86979e7 +/- 2.1e6 | 1.86978e7 +/- 2.1e6 | 0.00 |
| COM MSD, lags 0 to 1.07 ps | | | 1.2e-13 relative |

Degrees of freedom: LAMMPS's `compute temp` takes out one per
constraint (`fix rattle`) and 3 for the COM (`extra/dof` 3): 3 * 512 -
256 - 3 = 1277 at every step, `mc`'s 5N - 3. Its `boltz` (0.0019872067)
is not the Kelvin of the equations of motion (common.py), so the LAMMPS
temperature is taken as 2 KE / (1277 kB), KE from LAMMPS.

In `mc` P_site = P_mol at every step (the trace identity, mean
difference -4e-9 Pa); in LAMMPS the SHAKE virial makes them differ by
-133 +/- 300 Pa (7e-6 of P).

A COM self-diffusion coefficient over 2 ps is not converged (barely
past the ballistic regime), and with trajectories this close it can
only agree: the MSD curves agree to 1.2e-13.

## LAMMPS on one MPI rank

`run_lammps.py` must run on at least two ranks along every axis (8
ranks, a 2 x 2 x 2 grid; `run_all.sh` does). On one rank `fix rattle`
breaks the velocity constraint: after 500 steps the largest
`d.(v_p - v_c)` is 4.5e-5 A^2/fs on 1 rank, 1.1e-16 on 8. The cause is in
LAMMPS (2025.7.22): `FixShake::pre_neighbor` lists a molecule once per
owned atom whose partner's closest image is a ghost, so a molecule
across a periodic boundary whose two atoms the same rank owns is listed
twice; `FixRattle::vrattle2` then looks both atoms up with `atom->map`,
which returns the owned atoms, and corrects their velocities twice.
With two ranks along every axis no rank owns both atoms of such a
molecule. A LAMMPS issue, not one of `mc`. (The SHAKE position step
uses the closest images and is fine: the constraint virial of check 1
is the same on 1 and 8 ranks.)

On 4 cores the 8 ranks are oversubscribed and every MPI reduction is
slow; the molecular sums (chunk computes) are therefore taken every 10
steps only.

## Not checked

Only the Lennard-Jones limit: LAMMPS has no anchor potential (the
switched size and depth of the patch-patch distance). Heat flux is left
out: LAMMPS's `compute heat/flux` is wrong for constrained molecules.

## On `integration`

`origin/integration` at b7286dc (which contains `anchor-verification`)
and again at 34b412c, with the same scripts: `mc` equilibrates to the
same state bit for bit (the same LAMMPS data file), and `check1.md` and
`check2.md` come out identical to the tables above, every digit.
