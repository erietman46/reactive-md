# Rigid molecules

The NO2 model of this code: rigid two-bead rods with the
`KickAnchored` pair potential (2 NO2 <-> N2O4), run by molecular
dynamics or by Monte Carlo. The input keys are in the
[input reference](input-reference.md) (`Sites`, the `KickAnchored`
potential, the moves `Rotation`, `Reorientation`, `AVBMC` and
`HybridMC`, and the samplers); this page explains what they do. The
model and its fit are described in the model note (KickAnchored
two-bead NO2 model with a KickQuintic double well). Toy models come from
the toy model generator: `scripts/kickanchored_model.py` turns any of its
records into a `KickAnchored` input ([below](#models-from-the-toy-model-generator)).

Contents:

- [The rod](#the-rod)
- [The KickAnchored potential](#the-kickanchored-potential)
- [Models from the toy model generator](#models-from-the-toy-model-generator)
- [Molecular dynamics](#molecular-dynamics)
- [The stress tensor](#the-stress-tensor)
- [Monte Carlo](#monte-carlo)
- [Restarts](#restarts)
- [Clusters](#clusters)
- [The heat current of rigid molecules](#the-heat-current-of-rigid-molecules)

## The rod

A component with `Sites` is a rigid rod of two beads, $A_i$ and $B_i$,
each of mass $m/2$, at the fixed distance $|A_i - B_i| = 2\ell$
(`Sites.HalfLength` $= \ell$). The Lennard-Jones centre and the bond
anchor are massless virtual sites on the axis,

$$
\mathbf c_i = \tfrac12(\mathbf A_i + \mathbf B_i), \qquad
\mathbf a_i = \lambda_A \mathbf A_i + \lambda_B \mathbf B_i = \mathbf c_i
+ d\,\hat{\mathbf e}_i, \qquad \lambda_{A,B} = \tfrac12\left(1 \pm
\tfrac{d}{\ell}\right),
$$

with $\hat{\mathbf e}_i = (\mathbf A_i - \mathbf B_i)/2\ell$ and $d$ the
`AnchorOffset` of the potential ($d < \ell$). The centre is the centre of
mass. The force on a virtual site is spread onto the beads with the same
weights: $\mathbf f_A = \tfrac12\mathbf f_c + \lambda_A\mathbf f_a$,
$\mathbf f_B = \tfrac12\mathbf f_c + \lambda_B\mathbf f_a$. Both beads move
by Newton's law; the bond is a holonomic constraint solved by RATTLE
(closed form, one square root per rod and step). There is no rotational
equation of motion: the rotations are the relative motion of the beads.
The kinetic energy counts $5N - 3$ degrees of freedom; the SVR
thermostat of NVT acts on all of them.

The moment of inertia is $I = m\ell^2$. The half length only changes the
dynamics: the configurational distribution, and so every equilibrium
property, does not depend on it (one fixed-length constraint per rod
has a constant metric determinant). The NO2 model takes $\ell =
0.25\,\sigma = 0.93175$ A.

**Equilibrate long.** For $\ell = 0.25\sigma$ the rods are nearly
spheres to each other's Lennard-Jones centres, so rotation and
translation exchange energy slowly: in a fluid of NO2 at $\rho^* = 0.4$
the translational and rotational temperatures meet within a few percent
only after some 40 ps. A thermostat acts on the total kinetic energy;
equilibrate with NVT for at least 100 ps before NVE, and check the
`temperature_trans_K` and `temperature_rot_K` columns of the samples.

## The KickAnchored potential

For a pair with centre distance $R = |\mathbf c_j - \mathbf c_i|$ and
anchor distance $s = |\mathbf a_j - \mathbf a_i|$,

$$
U(R, s) = u_\text{LJ}(R) + w(s), \qquad w(s) = \begin{cases}
U_\text{axis}(s + 2d) - u_\text{LJ}(s + 2d), & s < s_c,\\
0, & s \ge s_c, \end{cases}
$$

with $s_c = 2^{1/6}\sigma - 2d$. When the anchors face each other
($s = R - 2d$) the Lennard-Jones terms cancel and $U = U_\text{axis}(R)$;
any other orientation has $s + 2d > R$ and pays a misalignment
penalty. $U_\text{axis}$ is the KickQuintic double well: an $r^{-12}$
inner wall below the bond minimum $(r_b, -\delta)$, a quintic in $r^2$ up
to the barrier node $(r_h, E_h)$, a second quintic down to the
Lennard-Jones minimum $(2^{1/6}\sigma, -\epsilon)$, and plain LJ beyond;
$U_\text{axis}$ and $w$ are $C^2$, and $w$ vanishes with zero slope at
$s_c$. The barrier energy must exceed the bound $E_h^\text{min}$ (the
quintics monotone); the input refuses a lower one.

| Input key | Symbol | NO2 (reduced) | NO2 (input units) |
|-----------|--------|---------------|-------------------|
| `Sigma` | $\sigma$ | 1 | 3.727 A |
| `Epsilon` | $\epsilon$ | 1 | 262.17 K |
| `AnchorOffset` | $d$ | 0.02858 | 0.10651766 A |
| `BondDepth` | $\delta$ | 28.1808 | 7388.160336 K |
| `BondLength` | $r_b$ | 0.64486 | 2.40339322 A |
| `BarrierLength` | $r_h$ | 0.74486 | 2.77609322 A |
| `BarrierEnergy` | $E_h$ | -0.7434 | -194.897178 K |
| `Cutoff` | $r_c$ | 2.5 | 9.3175 A |
| `Sites.HalfLength` | $\ell$ | 0.25 | 0.93175 A |

The `Cutoff` is that of the centre distance; it must lie beyond
$2^{1/6}\sigma$, so that the bond correction is whole inside it.
`Tail` treats the Lennard-Jones term at the cut-off (`ShiftedForce`,
the default, `Shifted` or `Truncated`). The bond criterion of the model
is $R < R_c = 0.73\,\sigma = 2.72071$ A (the top of the barrier of the
free energy $F(R)$), the default `BondCutoff` of `Clusters` and
`BondedRadius` of `AVBMC`. Examples:
[examples/md-nve-anchor-no2.json](../examples/md-nve-anchor-no2.json),
[examples/md-nvt-nve-kickanchored-no2-stress.json](../examples/md-nvt-nve-kickanchored-no2-stress.json).

The kernel (`src/potentials/kick_anchored.rs`) is checked against an
independent NumPy implementation written from the formulas of the
generator (`reference/kick_anchored_reference.py`,
`tests/kick_anchored_reference.rs`), to rounding.

## Models from the toy model generator

`models/generator/seeds.json` is the database of the toy model
generator (one record per seed: target $T^*$, the dimer-fraction class
$D$ and the barrier class $B$, with $d$, $\delta$, $r_b$, $r_h$, $E_h$ in
reduced units). `scripts/kickanchored_model.py` (Python 3, standard
library only) lists and shows the records and writes the inputs:

```bash
python3 scripts/kickanchored_model.py list --T 1
python3 scripts/kickanchored_model.py show seed:T=1,D=4,B=4
python3 scripts/kickanchored_model.py input seed:T=1,D=4,B=4 input.json \
    --rho 0.4 --n 256 --dt-fs 0.5 --nvt-ps 100 --nve-ps 100 --stress
```

A model is `no2`, `seed:T=..,D=..,B=..`, `seed:<record>`, a JSON export
of the generator page or `db.csv:<row>`. A toy keeps the NO2 $\sigma$,
$\epsilon$ and mass, so its temperature is $T^*\epsilon$ and its bond
criterion $R_c = r_h$. The input runs SVR NVT for the equilibration and
NVE for the production (`Ensemble` `NVE` with an
`EquilibrationThermostat`). Toys bind much more stiffly than NO2 (bond
lengths down to $0.05\sigma$): take the time step from the task 7 sweep;
0.5 fs is a start.

## Molecular dynamics

The force pass runs over a half Verlet list of the centres with the
radius `Cutoff` + skin (`NeighborList.Skin`, default 2 A): the
potential is zero beyond the centre cut-off, and the anchor displacement
is built from the same image, so nothing is added for the anchors; the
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
| `patch` | $W_\text{anchor} = -\sum_{i<j} \mathbf s_{ij}\otimes\mathbf f_a$, the bond correction on the anchors |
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
[examples/mc-nvt-anchor-no2.json](../examples/mc-nvt-anchor-no2.json))
runs the `Translation`, `Rotation`, `Reorientation`, `AVBMC` and
`HybridMC` moves of its box, a cycle being $N$ trial moves; the moves
are documented in `src/moves/molecule_mc/mod.rs`. The NO2 bond is some
25 $kT$ deep at 300 K and stiff in orientation (a misalignment at the
bond distance costs some 200 $\epsilon$), so the local moves
practically never make or break one: the AVBMC moves do, moving a
molecule into the bonded region of a target (the centre within
`BondedRadius`, default $R_c$, the direction and the orientation biased
towards facing anchors) or out of it. Even so the acceptance of an
AVBMC move of NO2 is low (of order $10^{-3}$); give it the weight to
match.

A `HybridMC` block adds the hybrid move of the whole box: bead
velocities drawn Maxwell-Boltzmann and projected onto the bond
constraints with zero total momentum, `FixedSteps` (or up to
`MaximumSteps`) RATTLE time steps of `TimeStep` fs, accepted on the
change of potential plus kinetic energy; a step whose bond constraint
has no solution rejects the trial. RATTLE is symplectic and exactly
reversible with its root choice, so the move samples the same
distribution as the others and mixes with them in any weights (the
argument is in `src/moves/molecule_mc/mod.rs`). Its time step adjusts
towards 65% acceptance in the equilibration, capped where a thermal
rotor turns 0.25 rad per step, and continues on a restart. A hybrid
trajectory follows the dynamics, so it cannot break a bond any faster
than molecular dynamics: use it with AVBMC. The trajectories are a
proposal: take no rates or transport from them, but use the
configurations to start molecular dynamics. The partners of a molecule
come from a cell list of the centres (cells of at least the cut-off,
used once the 27 cells around a molecule cover at most half the box).
The `samples` and `averages` tables hold the density, the potential
energy (the running energy of the moves), the molecular virial, the
pressure $P = NkT/V + \operatorname{tr} W_\text{mol}/3V$ and the dimer
fraction: the fraction of the molecules with another centre within
`BondedRadius`; the stdout report adds the acceptance of every move.

**`HybridMC` trajectory length.** The roadmap (task 9) runs the hybrid
move with `FixedSteps` 100, the default. A fixed length can fall on a
near-period of a fast motion (the vibration of a bonded dimer) and
bring the box back close to where it started: the chain stays correct
but mixes poorly. `MaximumSteps` draws the length uniformly from
`1..=MaximumSteps` instead; compare both when the acceptance or the
autocorrelation times look odd.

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
`BondCutoff` (default $R_c = 0.73\,\sigma = 2.72071$ A; `Lifetime` and
`FractionCorrelation` only run in molecular dynamics). `PatchContacts`
adds the trimer check: every bond classed by its anchor distance and
pair energy, and with `ClusterSnapshots` the geometries of the first
clusters of 3 or more. The bonds are searched in the half list of the
centres of the force pass, so `BondCutoff` (and `MonomerCutoff` when
used) must lie within the `Cutoff`; the state-gated displacements of
`Diffusion` follow the centres ([cluster-sampling.md](cluster-sampling.md)).

## The heat current of rigid molecules

`Sampling.ThermalConductivity` correlates the extensive heat current
`J` (`src/md/heat_current.rs`, which holds the full derivation). Each
molecule carries the energy $e_i = k_i + \frac12\sum_{j\ne i} U_{ij}$:
the kinetic energy of its two beads and half of each of its pair
energies (the energy $U(R, s)$ of the centre and the anchor distance
has no site-site split). With $\mathbf x_i$ the centre of mass (COM),
$\mathbf V_i$ its velocity and $P_{ij} = \sum_{b\in i}
\mathbf f_b^{(ij)}\cdot\mathbf v_b$ the power of the forces of pair
$ij$ on the beads of $i$, $\dot e_i = \frac12\sum_j (P_{ij} - P_{ji})$:
the constraint forces ($-\lambda\mathbf D$ on $A$, $+\lambda\mathbf D$
on $B$) do no work on their molecule, since $\mathbf D\cdot(\mathbf v_A -
\mathbf v_B) = 0$. So

$$
\mathbf J = \frac{d}{dt}\sum_i \mathbf x_i e_i = \sum_i (e_i - \bar e)\,
\mathbf V_i - \frac12 \sum_{i<j} \mathbf X_{ij}\left[\mathbf f_A\cdot
(\mathbf v_{A,i} + \mathbf v_{A,j}) + \mathbf f_B\cdot(\mathbf v_{B,i} +
\mathbf v_{B,j})\right],
$$

with $\mathbf X_{ij} = \mathbf x_j - \mathbf x_i$ the minimum-image COM
separation and $\mathbf f_A$, $\mathbf f_B$ the forces of the pair on the
beads of $i$ (their negatives act on the matching beads of $j$, by the
symmetric spreading). The bead powers are the translational power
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
NO2 droplet the central difference of $\sum_i \mathbf x_i e_i$ over
$\pm h$ is $\mathbf J$ to $O(h^2)$. The conductivity is $\lambda =
\frac{1}{3Vk_BT^2}\int_0^\infty\langle\mathbf J(t)\cdot \mathbf
J(0)\rangle dt$, the slope of $k_B\langle(G_a(t) - G_a(0))^2\rangle/(2Vk_BT^2)$
with $G_a$ the time integral of a component, averaged over $x, y, z$.
