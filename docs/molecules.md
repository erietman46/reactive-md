# Rigid molecules

The reacting rods of this code: rigid two-bead rods with the `PatchyLJ`
pair potential (a Lennard-Jones core with one switched bonding patch
per rod; 2 M <-> D, at the size, energy and mass scales of NO2), run by
molecular dynamics or by Monte Carlo. The input keys are in the
[input reference](input-reference.md) (`Sites`, the `PatchyLJ`
potential, the moves `Rotation`, `Reorientation` and `AVBMC`, and the
samplers); this page explains what they do. A table of 190 toy models
(well depth $D$, barrier $B$) is built in, and
`scripts/patchylj_model.py` writes the inputs of any of them
([below](#models-the-toys)).

The three simulation methods are NVT Monte Carlo with AVBMC, NVT
molecular dynamics (SVR thermostat) and NVE molecular dynamics (after an
SVR equilibration); they sample the same distribution.

Contents:

- [The rod](#the-rod)
- [The PatchyLJ potential](#the-patchylj-potential)
- [Models: the toys](#models-the-toys)
- [Molecular dynamics](#molecular-dynamics)
- [The stress tensor](#the-stress-tensor)
- [Monte Carlo](#monte-carlo)
- [Restarts](#restarts)
- [Clusters](#clusters)
- [The heat current of rigid molecules](#the-heat-current-of-rigid-molecules)

## The rod

A component with `Sites` is a rigid rod of two beads, $A_i$ and $B_i$,
each of mass $m/2$, at the fixed distance $|A_i - B_i| = 2\ell$
(`Sites.HalfLength` $= \ell$), with the orientation $\hat{\mathbf e}_i =
(\mathbf A_i - \mathbf B_i)/2\ell$. The centre $\mathbf c_i =
\tfrac12(\mathbf A_i + \mathbf B_i)$ is the centre of mass and the
Lennard-Jones centre of the pair potential. The potential acts through
generalized forces: a force $\mathbf F$ on the centre and a force
$\mathbf t$ on the orientation ($-\partial U/\partial\hat{\mathbf e}$),
spread onto the beads as $\mathbf f_{A,B} = \mathbf F/2 \pm \mathbf
t/2\ell$. Both beads move by Newton's law; the bond is a holonomic
constraint solved by RATTLE (closed form, one square root per rod and
step). There is no rotational equation of motion: the rotations are the
relative motion of the beads. The kinetic energy counts $5N - 3$
degrees of freedom; the SVR thermostat of NVT acts on all of them.

The moment of inertia is $I = m\ell^2$. The half length only changes the
dynamics: the configurational distribution, and so every equilibrium
property, does not depend on it (one fixed-length constraint per rod
has a constant metric determinant). The toys take $\ell =
0.25\,\sigma = 0.93175$ A.

**Equilibrate long.** Only the patch term turns the rods, so rotation
and translation can exchange energy slowly. A thermostat acts on the
total kinetic energy; equilibrate with NVT for at least 100 ps before
NVE, and check the `temperature_trans_K` and `temperature_rot_K`
columns of the samples.

## The PatchyLJ potential

For a pair with centre separation $\mathbf R = \mathbf c_j - \mathbf
c_i$, $r = |\mathbf R|$, $\hat{\mathbf R} = \mathbf R / r$ and the patch
cosines $c_i = \mathbf e_i\cdot\hat{\mathbf R}$, $c_j = -\mathbf
e_j\cdot\hat{\mathbf R}$ (the patch of a rod is its end $A$: two rods
face when $\mathbf e_i$ points to $j$ and $\mathbf e_j$ to $i$),

$$
U = U_0(r) + g(c_i)\,g(c_j)\,B(r)\,[U_b(r) - U_0(r)],
$$

- $U_0$: Lennard-Jones ($\sigma$, $\epsilon$), with the `Tail`
  treatment at the cut-off (on $U_0$ only);
- $U_b$: the bond Lennard-Jones, $\sigma_b = r_b/2^{1/6}$ and
  $\epsilon_b$: its minimum $-\epsilon_b$ at $r_b$;
- $B(r) = 1 - S((r - r_b)/w_b)$: the bond inside $r_b$, none beyond
  $r_b + w_b$;
- $g(c) = S((c - c_\text{out})/(c_\text{in} - c_\text{out}))$, $c_\text{out}
  = \cos(\theta_\max + \Delta\theta)$, $c_\text{in} =
  \cos(\max(0, \theta_\max - \Delta\theta))$;
- $S(x) = x^3(10 - 15x + 6x^2)$ on $[0, 1]$ (smootherstep, $C^2$).

Facing patches inside $r_b$ feel $U_b$ alone; the pair energy depends
on $r$, $c_i$ and $c_j$ only. The forces are the generalized forces of
the centre and the orientations ($\mathbf e = \mathbf D/2\ell$):
$\mathbf F_i = U_r\hat{\mathbf R} + U_{c_i}(\mathbf e_i - c_i
\hat{\mathbf R})/r + U_{c_j}(-\mathbf e_j - c_j\hat{\mathbf R})/r$ on
the centre, $-\partial U/\partial\mathbf e$ on the orientation, spread
onto the beads ($\mathbf F/2 \pm \mathbf t/2\ell$). The site virial
is that of the beads; the molecular one that of the centres. The heat
current takes the orientation power $\mathbf t\cdot\dot{\mathbf e}$.

| Input key | Symbol | toy D = 4, B = 3 (reduced) | input units |
|-----------|--------|---------------|-------------------|
| `Sigma`, `Epsilon` | $\sigma$, $\epsilon$ | 1, 1 | 3.727 A, 262.17 K |
| `BondEpsilon` | $\epsilon_b$ | 25.4469 | K |
| `BondDistance` | $r_b$ | 0.85 | A |
| `BondWidth` | $w_b$ | 0.1521 | A |
| `PatchAngle` | $\theta_\max$ | 25 | degrees |
| `PatchWidth` | $\Delta\theta$ | 8 | degrees |
| `BondCutoff` | $R_c$ | 0.9475 ($r_\text{top}$) | A (default: $r_\text{top}$ of the model, else $r_b + w_b$) |
| `Cutoff` | $r_c$ | 2.5 | A |

`"PatchModel": "D=4,B=3"` takes every parameter but `Sigma`, `Epsilon`
and `Cutoff` from the table of `models/patchy_lj/` (190 toys, $D = 1,
1.5, \dots 10$, $B = 1, \dots 10$, solved by its page
`patchy_K_barrier.html` for the association constant $K$ and the PMF
barrier $\Delta W$ at $k_BT = \epsilon$, with $\theta_\max = 25°$,
$\Delta\theta = 8°$, $r_b = 0.85\sigma$); any parameter given as well
overrides the table, and without `PatchModel` the bond parameters are
required. The bond criterion of the toys is $R < R_c = r_\text{top}$,
the PMF barrier top ($0.885 \dots 0.997\sigma$): set it as `BondCutoff`
of `Clusters` and `BondedRadius` of `AVBMC`. `PatchContacts` classes a
bond by its bond weight $\phi = g_i g_j B$: chemical ($\phi \ge 1/2$),
outer ($0 < \phi < 1/2$) or apart. Examples:
[examples/md-nvt-nve-patchylj-toy.json](../examples/md-nvt-nve-patchylj-toy.json),
[examples/mc-nvt-patchylj-toy.json](../examples/mc-nvt-patchylj-toy.json).

```json
"ForceField": {
  "Potential": "PatchyLJ", "Tail": "ShiftedForce", "PatchModel": "D=4,B=3",
  "Parameters": { "Sigma": 3.727, "Epsilon": 262.17, "Cutoff": 9.3175 }
}
```

The bond criterion is $R < R_c$; the patch site $\mathbf c + (r_b/2)\,
\hat{\mathbf e}$ (`patch` of the stress tensor, the patch contacts) is
where two facing patches meet at $r_b$.

The kernel (`src/potentials/patchy_lj.rs`) is tested against finite
differences of the energy (forces, torques, the virials of the force
pass), for energy conservation in NVE, the heat-current identity, the
Monte Carlo energy (against the exact orientational average) and the
$K$ of the table.

## Models: the toys

`models/patchy_lj/` holds the table of 190 toys and the page that
solved it. `scripts/patchylj_model.py` (Python 3, standard library
only) lists and shows the toys and writes the inputs of the three
methods:

```bash
python3 scripts/patchylj_model.py list --D 4
python3 scripts/patchylj_model.py show patchy:D=4,B=3
# NVT (SVR) equilibration -> NVE production
python3 scripts/patchylj_model.py input patchy:D=4,B=3 nve.json --method md \
    --rho 0.4 --n 256 --nvt-ps 100 --nve-ps 100
# NVT molecular dynamics
python3 scripts/patchylj_model.py input patchy:D=4,B=3 nvt.json --method nvt-md
# NVT Monte Carlo with AVBMC
python3 scripts/patchylj_model.py input patchy:D=4,B=3 mc.json --method mc
# any of them as a pilot: small box, short run
python3 scripts/patchylj_model.py input patchy:D=4,B=3 pilot.json --method md --pilot
```

A model is `patchy:D=4,B=3` (or `D=4,B=3`, `patchy-D4-B3`) or a model
file written by `save`. Every model has $\sigma$ = 3.727 A, $\epsilon/k_B$
= 262.17 K and $m$ = 46.0055 amu (the NO2 scales). The toys are
designed at $T^* = 1$ (262.17 K), where $D$ sets the association
constant and $B$ the barrier of the PMF in $k_BT^*$. Take the time step
from task 7 ([runs/patchylj](../runs/patchylj/README.md)).

`scripts/pair_integrals.py` (needs numpy) computes the two-body
quantities of a model without a simulation. The pair energy depends on
$r$, $c_i$ and $c_j$ only, and the cosines of independent, uniformly
oriented rods are independent and uniform, so the orientational average
at each $r$ is exact (Gauss-Legendre over the patch switch). It gives:
- the dilute association constant $K$, and $B_2$ with its bonded /
  nonbonded split;
- the association energy and the dissociation enthalpy;
- the depth and barrier of the PMF;

for the tail treatments of the runs.

```bash
python3 scripts/pair_integrals.py show patchy:D=4,B=3
python3 scripts/pair_integrals.py table --toys D=2 D=4 D=6 --csv toys.csv
python3 scripts/pair_integrals.py check      # the 190 toys against the table K
```

`check` agrees with the table to $|\Delta\ln K| \le 2\times10^{-4}$
with the plain core; the shifted-force tail of the runs lowers $K$ by
about 8 %. The $K$ of the table is large ($1.7\times10^7\,\sigma^3$ at
$D = 4$), so the dimer fraction is close to 1 at the densities of stage 1
([runs/patchylj](../runs/patchylj/README.md)).

## Molecular dynamics

The force pass runs over a half Verlet list of the centres with the
radius `Cutoff` + skin (`NeighborList.Skin`, default 2 A): the
potential is zero beyond the centre cut-off, and the orientations need
no image, so nothing is added for the patches; the
list is rebuilt once the drift of the centres may have reached half the
skin. A fresh run places the centres at least $0.9\,\sigma$ apart with
uniform orientations.

Two pressures: the molecular one (`pressure_Pa`), $P V = 2K_\text{trans}/3 +
\operatorname{tr} W_\text{mol}/3$ with the COM kinetic energy and the virial
of the COMs (the bonds fixed), and the site one (`site_pressure_Pa`),
$P V = 2K/3 + (\operatorname{tr} W_\text{site} + \operatorname{tr}
W_\text{constraint})/3$ with the bead kinetic energy and the virials of the
bead forces and of the constraint forces. Their tensors differ by the
time derivative of $\sum_i m_\text{red}\, \mathbf D_i \otimes \mathbf
u_i$ ($\mathbf D = \mathbf A - \mathbf B$, $\mathbf u$ its rate,
$m_\text{red} = m/4$), so they have the same mean and the same
Green-Kubo integral. Their traces are equal at every instant when the
constraint virial is that of the stored positions and velocities: the
site pressure takes the multiplier of the continuous dynamics,
$\lambda|\mathbf D|^2 = m_\text{red}|\mathbf u|^2 + \mathbf D\cdot(\mathbf
f_A - \mathbf f_B)/2$ (not the RATTLE multipliers of the step, which are
$O(\Delta t)$ off), so the two scalar pressures agree to rounding at
every sample, after the thermostat too. The molecular pressure is the
one to use.

The `samples` and `averages` tables add the translational ($3N - 3$)
and the rotational ($2N$) temperature; every energy and the virial are
per molecule. The trajectory and the final coordinates hold the beads:
first the $N$ beads $B$ (named after the component), then the $N$ beads
$A$ (`X`), each wrapped into the box.

The transport samplers follow the molecules. `Sampling.Viscosity`
correlates the molecular pressure tensor (the smoother of the two, with
no constraint forces in it; the same viscosity). `Sampling.Diffusion`
follows the unwrapped centres, `Sampling.VelocityAutocorrelation` their
velocities, and `Sampling.ThermalConductivity` the molecular heat
current ([below](#the-heat-current-of-rigid-molecules)).
`Sampling.StressTensor` writes the full stress tensor by term
([below](#the-stress-tensor)).

## The stress tensor

`Sampling.StressTensor` (molecular dynamics of rods only) writes, every
`Frequency` cycles of each stage, the full $3\times3$ tensors of the
contributions to the pressure tensor, in Pa, to
`stress_tensor.<stage>.csv`: a `time_fs` column, then
`<term>_<ab>_Pa` for every term and the nine components `xx` ... `zz`.
Each term is a tensor over the volume:

| Term | Tensor |
|------|--------|
| `kinetic` | $\sum_\text{beads} m_b\,\mathbf v\otimes\mathbf v$ |
| `kinetic_com` | $\sum_i m\,\mathbf V_i\otimes\mathbf V_i$ (the centres of mass) |
| `core` | $W_\text{LJ} = -\sum_{i<j} \mathbf R_{ij}\otimes\mathbf f_c$, the Lennard-Jones forces on the centres |
| `patch` | $W_\text{patch} = -\sum_{i<j} \mathbf s_{ij}\otimes\mathbf f_p$, the patch term on the patch sites |
| `constraint` | $W_\text{constraint}$, the RATTLE forces with the continuous multipliers |
| `molecular_virial` | $W_\text{mol} = \sum_i \mathbf R_i\otimes\mathbf F_i$ of the COMs |

The site (atomic) pressure tensor is `kinetic + core + patch +
constraint`, the molecular one `kinetic_com + molecular_virial`; their
traces agree at every sample, and their off-diagonal parts have the
same Green-Kubo integral. `runs/lib/analysis.py` integrates the
autocorrelation of the `xy`, `xz` and `yz` components (and of the
traceless normal differences) for the shear viscosity.

## Monte Carlo

NVT Monte Carlo of rigid molecules (`SimulationType` `MonteCarlo`,
[examples/mc-nvt-patchylj-toy.json](../examples/mc-nvt-patchylj-toy.json))
runs the `Translation`, `Rotation`, `Reorientation` and `AVBMC`
moves of its box, a cycle being $N$ trial moves; the moves
are documented in `src/moves/molecule_mc/mod.rs`. A toy bond is some
25 $\epsilon$ deep and narrow in orientation, so the local moves rarely
make or break one: the AVBMC moves do, moving a molecule into the bonded
region of a target (the centre within `BondedRadius`, default the bond
criterion of the potential, $r_\text{top}$ for a toy; the direction and
the orientation biased towards facing patches) or out of it. The
acceptance of an AVBMC move is low; give it the weight to match.

The partners of a molecule
come from a cell list of the centres (cells of at least the cut-off,
used once the 27 cells around a molecule cover at most half the box).
The `samples` and `averages` tables hold the density, the potential
energy (the running energy of the moves), the molecular virial, the
pressure $P = NkT/V + \operatorname{tr} W_\text{mol}/3V$ and the dimer
fraction: the fraction of the molecules with another centre within
`BondedRadius`; the stdout report adds the acceptance of every move.

## Restarts

A run of rigid molecules restarts from the `output.h5` of a run of rigid
molecules: it holds the centres with the rod vectors $\mathbf D = \mathbf
A - \mathbf B$, the centre-of-mass velocities and the relative
velocities $\mathbf v_A - \mathbf v_B$, which a restart reads back. A
Monte Carlo `output.h5` holds no velocities; a molecular dynamics run
restarting from it draws them at `ExternalTemperature`, so molecular
dynamics can follow a Monte Carlo equilibration.

Molecular dynamics also restarts from an extended XYZ of the beads with
velocities, laid out as the final coordinates: the `N` beads $B$ named
after the component, then the `N` beads $A$ named `X`. The rod is the
minimum image of $A$ from $B$ and must have the length $2\ell$; the
relative velocity must be perpendicular to it. The run starts without
box crossings and without thermostat energy. This is how a start state
is set by hand. Monte Carlo of rigid molecules does not take an XYZ
restart, and no run of rigid molecules takes a PDB.

## Clusters

`Sampling.Clusters` samples the molecules by their centres, in Monte
Carlo and molecular dynamics, with every table it writes for point
particles: two molecules are bonded when their centres lie closer than
`BondCutoff` (set it to the $R_c$ of the model; `Lifetime` and
`FractionCorrelation` only run in molecular dynamics). `PatchContacts`
adds the trimer check: every bond classed by its bond weight
$\phi = g_i g_j B$ and pair energy, and with `ClusterSnapshots` the geometries of the first
clusters of 3 or more. The bonds are searched in the half list of the
centres of the force pass, so `BondCutoff` (and `MonomerCutoff` when
used) must lie within the `Cutoff`; the state-gated displacements of
`Diffusion` follow the centres ([cluster-sampling.md](cluster-sampling.md)).

## The heat current of rigid molecules

`Sampling.ThermalConductivity` correlates the extensive heat current
`J` (`src/md/heat_current.rs`, which holds the full derivation). Each
molecule carries the energy $e_i = k_i + \frac12\sum_{j\ne i} U_{ij}$:
the kinetic energy of its two beads and half of each of its pair
energies (the PatchyLJ energy $U(r, c_i, c_j)$ has no site-site
split). With $\mathbf x_i$ the centre of mass (COM),
$\mathbf V_i$ its velocity and $P_{ij} = \sum_{b\in i}
\mathbf f_b^{(ij)}\cdot\mathbf v_b$ the power of the forces of pair
$ij$ on the beads of $i$, $\dot e_i = \frac12\sum_j (P_{ij} - P_{ji})$:
the constraint forces ($-\lambda\mathbf D$ on $A$, $+\lambda\mathbf D$
on $B$) do no work on their molecule, since $\mathbf D\cdot(\mathbf v_A -
\mathbf v_B) = 0$. So

$$
\mathbf J = \frac{d}{dt}\sum_i \mathbf x_i e_i = \sum_i (e_i - \bar e)\,
\mathbf V_i - \frac12 \sum_{i<j} \mathbf X_{ij}\left[\mathbf F\cdot
(\mathbf V_i + \mathbf V_j) + \mathbf t_i\cdot\dot{\mathbf e}_i -
\mathbf t_j\cdot\dot{\mathbf e}_j\right],
$$

with $\mathbf X_{ij} = \mathbf x_j - \mathbf x_i$ the minimum-image COM
separation, $\mathbf F$ the force of the pair on centre $i$ ($-\mathbf F$
on $j$) and $\mathbf t_i$, $\mathbf t_j$ the generalized forces on the
orientations, whose rates are $\dot{\mathbf e} = (\mathbf v_A - \mathbf
v_B)/2\ell$: $P_{ij} = \mathbf F\cdot\mathbf V_i + \mathbf t_i\cdot
\dot{\mathbf e}_i$, $P_{ji} = -\mathbf F\cdot\mathbf V_j + \mathbf
t_j\cdot\dot{\mathbf e}_j$. The bead powers are the translational power
$\mathbf F\cdot\mathbf V$ plus the torque term $\boldsymbol\tau\cdot
\boldsymbol\omega$ of the molecular heat flux, without an angular
velocity. One component with zero total momentum has no mass current,
$\sum_i\mathbf V_i = 0$, so the enthalpy correction vanishes and the heat
current is the energy current; $\bar e$ (the mean energy per molecule)
only makes it independent of the zero of the energy when rounding
leaves a residual momentum. A mixture (refused) would need the partial
enthalpies and the zero-mass-flux conductivity. Point particles reduce
to the standard form $\sum_i e_i\mathbf v_i + \frac12\sum_{i<j}
\mathbf r_{ij}(\mathbf f_{ij}\cdot(\mathbf v_i + \mathbf v_j))$.

The tests check the current against the textbook Lennard-Jones one and
by the energy-conservation identity: along a RATTLE trajectory of an
PatchyLJ droplet the central difference of $\sum_i \mathbf x_i e_i$ over
$\pm h$ is $\mathbf J$ to $O(h^2)$. The conductivity is $\lambda =
\frac{1}{3Vk_BT^2}\int_0^\infty\langle\mathbf J(t)\cdot \mathbf
J(0)\rangle dt$, the slope of $k_B\langle(G_a(t) - G_a(0))^2\rangle/(2Vk_BT^2)$
with $G_a$ the time integral of a component, averaged over $x, y, z$.
