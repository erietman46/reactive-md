# Rigid molecules

The NO2 model of this code: rigid two-site molecules with the `Anchor`
pair potential, run by molecular dynamics or by Monte Carlo. The input
keys are in the [input reference](input-reference.md) (`Sites`, the
`Anchor` potential, the moves `Rotation`, `Reorientation`, `AVBMC` and
`HybridMC`, and the samplers); this page explains what they do.

Contents:

- [The molecule](#the-molecule)
- [Site masses and inertia](#site-masses-and-inertia)
- [The Anchor potential](#the-anchor-potential)
- [Molecular dynamics](#molecular-dynamics)
- [Monte Carlo](#monte-carlo)
- [Restarts](#restarts)
- [Clusters](#clusters)
- [The heat current of rigid molecules](#the-heat-current-of-rigid-molecules)

## The molecule

A component with `Sites` is a rigid linear molecule of two massive
sites, a core at $\mathbf r$ and a patch at $\mathbf p = \mathbf r +
\mathbf d$ held at $|\mathbf d| = a$ (`CorePatchDistance`). Both sites
move by Newton's law under their site forces; the bond is a holonomic
constraint solved by RATTLE (closed form, one square root per molecule
and step). There is no rotational equation of motion: the rotations
are the relative motion of the two sites. The kinetic energy counts
$5N - 3$ degrees of freedom; the SVR thermostat of NVT acts on all of
them.

## Site masses and inertia

With $m = m_c + m_p$ the centre of mass
lies on the axis at $(m_p / m)\,a$ from the core, and the moment of
inertia about any perpendicular axis through it is $I = m_c m_p a^2 /
m \le m a^2 / 4$. The site masses only change the dynamics: the
configurational distribution, and so every equilibrium property, does
not depend on them (one fixed-length constraint per molecule has a
constant metric determinant).

The NO2 masses follow from matching the rotational speed of the axis.
The patch axis stands for the C2 axis of the bent molecule (N-O 1.197
A, O-N-O 134.3 deg), which turns about two principal axes: in plane,
$I_A = 2.105$ u A$^2$, and out of plane, $I_C = 41.039$ u A$^2$ (the
third moment, $I_B = 38.935$ u A$^2$ about C2 itself, does not turn
it). By equipartition the mean square angular speed of the axis is
$k_BT\,(1/I_A + 1/I_C)$ for NO2 and $2k_BT/I$ for a linear rotor, so
the rotor reorients as fast as NO2 when $I$ is the harmonic mean,
$I = 2 / (1/I_A + 1/I_C) = 4.004$ u A$^2$. Two sites can realise it
(the maximum at $a = 1.2113$ A is 16.87 u A$^2$): with $m = 46.0055$ u,
$m_p = \tfrac{m}{2}\bigl(1 - \sqrt{1 - 4I/(m a^2)}\bigr) = 2.913844$
u (`PatchMass`) and $m_c = 43.091656$ u. In reduced units $I^* = I /
(m\sigma^2) = 0.006266$; a toy model keeps the same $I^*$ (with $a =
0.2\,\sigma$: $m_p = 8.947$ u), so that its kinetics are not
confounded with inertia. A light patch couples rotation and
translation weakly, so the two exchange energy slowly; equilibrate
with a thermostat before NVE.

## The Anchor potential

The pair potential is the `Anchor` potential (the NO2 dimerisation
model): a Lennard-Jones interaction of the cores whose size and depth
switch from `Sigma`, `Epsilon` to `BondedSize`, `BondDepth` as the two
patches meet ($s = |\mathbf p_j - \mathbf p_i|$ below the switch
intervals), cut at the core distance `Cutoff`. Its patch distance $a$
is `Sites.CorePatchDistance`, the one source of the bond length. The
NO2 baseline in reduced units is $a = 0.325$, $k_0 = 0.5906$, $\delta
= 26.975$, the switches $[0.005397, 0.55]$ (size) and $[0.005397,
0.072561]$ (depth), $r_c = 2.5$, with $\sigma = 3.727$ A and
$\epsilon = 262.17$ K ([examples/md-nve-anchor-no2.json](../examples/md-nve-anchor-no2.json)).

## Molecular dynamics

The force pass runs over a half Verlet list of the cores with the
radius `Cutoff` + skin (`NeighborList.Skin`, default 2 A): the
potential is zero beyond the core cut-off, and the patch displacement
is built from the same core image, so no $2a$ is added; the list is
rebuilt once the drift of the cores may have reached half the skin. A
fresh run places the cores at least $0.9\,\sigma$ apart with uniform
orientations.

Two pressures: the molecular one (`pressure_Pa`), $P V = 2K_\text{trans}/3 +
\operatorname{tr} W_\text{mol}/3$ with the COM kinetic energy and the virial
of the COMs (the bonds fixed), and the site one (`site_pressure_Pa`),
$P V = 2K/3 + (\operatorname{tr} W_\text{site} + \operatorname{tr}
W_\text{constraint})/3$. Their tensors differ by the time derivative of
$\sum_i m_\text{red}\, \mathbf d_i \otimes \mathbf u_i$, so they have
the same mean and the same Green-Kubo integral. Their traces are equal
at every instant, $\operatorname{tr} W_\text{mol} = \operatorname{tr}
W_\text{site} + \operatorname{tr} W_\text{constraint} + 2K_\text{rot}$,
when the constraint virial is that of the stored positions and
velocities: the site pressure takes the multipliers of the continuous
dynamics there (not the RATTLE multipliers of the step, which are
$O(\Delta t)$ off), so the two scalar pressures agree to rounding at
every sample, after the thermostat too. The molecular pressure is the
one to use.

The `samples` and `averages` tables add the translational ($3N - 3$)
and the rotational ($2N$) temperature; every energy and the virial are
per molecule. The trajectory and the final coordinates hold the cores
(the component name), then the patches (`X`).

The transport samplers follow the molecules. `Sampling.Viscosity`
correlates the molecular pressure tensor (the smoother of the two, with
no constraint forces in it; the same viscosity). `Sampling.Diffusion`
follows the unwrapped centres of mass (built from the cores and their
image counts, as the clusters sampler builds them),
`Sampling.VelocityAutocorrelation` their velocities, and
`Sampling.ThermalConductivity` the molecular heat current
([below](#the-heat-current-of-rigid-molecules)).

## Monte Carlo

NVT Monte Carlo of rigid molecules (`SimulationType` `MonteCarlo`,
[examples/mc-nvt-anchor-no2.json](../examples/mc-nvt-anchor-no2.json))
runs the `Translation` (core and patch together), `Rotation`,
`Reorientation`, `AVBMC` and `HybridMC` moves of its box, a cycle
being $N$ trial moves; the moves are documented in
`src/moves/molecule_mc/mod.rs`. The
NO2 bond is about 23 $kT$ deep at 300 K, so the local moves practically
never make or break one: the AVBMC moves do, moving a molecule into the
bonded region of a target (the core within `BondedRadius`, the
direction and the orientation biased towards facing patches) or out of
it. A `HybridMC` block adds the hybrid move of the whole box: site
velocities drawn Maxwell-Boltzmann and projected onto the bond
constraints (mass-weighted) with zero total momentum, `FixedSteps` (or
up to `MaximumSteps`) RATTLE time steps of `TimeStep` fs, accepted on
the change of potential plus kinetic energy; a step whose bond
constraint has no solution rejects the trial. RATTLE is symplectic and
exactly reversible with its root choice, so the move samples the same
distribution as the others and mixes with them in any weights (the
argument is in `src/moves/molecule_mc/mod.rs`). A trial costs about one
force pass per time step, so its `Probability` is usually small (some
$1/(N \cdot \text{steps})$ of the others for an even cost); its time
step adjusts towards 65% acceptance in the equilibration, capped where
a thermal rotor turns 0.25 rad per step, and continues on a restart.
The trajectories are a proposal: take no rates or transport from them,
but use the configurations to start molecular dynamics. The partners
of a molecule come from a cell list of the cores
(cells of at least the cut-off, used once the 27 cells around a
molecule cover at most half the box). The `samples` and `averages`
tables hold the density, the potential energy (the running energy of
the moves), the molecular virial, the pressure $P = NkT/V +
\operatorname{tr} W_\text{mol}/3V$ and the dimer fraction: the
fraction of the molecules with another core within `BondedRadius`;
the stdout report adds the acceptance of every move. Its `output.h5`
holds the cores and the bonds without velocities, and the adjusted
steps; a molecular dynamics run restarting from it draws the
velocities at `ExternalTemperature`, so molecular dynamics can follow
a Monte Carlo equilibration.

**`HybridMC` trajectory length.** Give the hybrid move `MaximumSteps`,
so that each trial draws its length uniformly from `1..=MaximumSteps`.
A fixed length (`FixedSteps`, or the default of 100 fixed steps) can
fall on a near-period of a fast motion, such as the vibration of a
bonded dimer or the libration of the light patch, and bring the box
back close to where it started: the chain stays correct but mixes
poorly. The default stays at 100 fixed
steps so that existing inputs keep their random stream; every campaign
in `runs/` sets `MaximumSteps`.

## Restarts

A run of rigid molecules restarts from the `output.h5` of a run of rigid
molecules: it holds the cores with the bond vectors and the patch
velocities, which a restart reads back. A Monte Carlo `output.h5` holds
no velocities; a molecular dynamics run restarting from it draws them at
`ExternalTemperature`, so molecular dynamics can follow a Monte Carlo
equilibration.

Molecular dynamics also restarts from an extended XYZ of the sites with
velocities, laid out as the final coordinates: the `N` cores named after
the component, then the `N` patches named `X`. The bond is the minimum
image of the patch from its core; the run starts without box crossings
and without thermostat energy. This is how a start state is set by hand.
Monte Carlo of rigid molecules does not take an XYZ restart, and no run
of rigid molecules takes a PDB (it holds no bonds or velocities).

## Clusters

`Sampling.Clusters` samples the molecules by their cores, in Monte
Carlo and molecular dynamics, with every table it writes for point
particles: two molecules are bonded when their cores lie closer than
`BondCutoff` (the example: 2.6089 A, 0.70 sigma, with `Lifetime` and
`FractionCorrelation`, which only molecular dynamics runs).
`PatchContacts` adds the trimer check: every bond classed by its patch
distance and pair energy, and with `ClusterSnapshots` the geometries of
the first clusters of 3 or more. The bonds are searched in the half
list of the cores of the force pass, so
`BondCutoff` (and `MonomerCutoff` when used) must lie within the anchor
`Cutoff`; the state-gated displacements of `Diffusion` follow the
molecular centres of mass ([cluster-sampling.md](cluster-sampling.md)).

## The heat current of rigid molecules

`Sampling.ThermalConductivity` correlates the extensive heat current
`J` (`src/md/heat_current.rs`, which holds the full derivation). Each
molecule carries the energy $e_i = k_i + \frac12\sum_{j\ne i} U_{ij}$:
the kinetic energy of its two sites and half of each of its pair
energies (the anchor energy $U(R, s)$ of the core distance and the
patch distance has no site-site split). With $\mathbf x_i$ the centre
of mass (COM), $\mathbf V_i$ its velocity and $P_{ij} = \sum_{a\in i}
\mathbf f_a^{(ij)}\cdot\mathbf v_a$ the power of the forces of pair
$ij$ on the sites of $i$, $\dot e_i = \frac12\sum_j (P_{ij} - P_{ji})$:
the constraint forces ($+\lambda\mathbf d$ on the core, $-\lambda\mathbf
d$ on the patch) do no work on their molecule, since $\mathbf d\cdot
(\mathbf v_p - \mathbf v_c) = 0$. So

$$
\mathbf J = \frac{d}{dt}\sum_i \mathbf x_i e_i = \sum_i (e_i - \bar e)\,
\mathbf V_i - \frac12 \sum_{i<j} \mathbf X_{ij}\left[\mathbf f_c\cdot
(\mathbf v_{c,i} + \mathbf v_{c,j}) + \mathbf f_p\cdot(\mathbf v_{p,i} +
\mathbf v_{p,j})\right],
$$

with $\mathbf X_{ij} = \mathbf x_j - \mathbf x_i$ the minimum-image COM
separation and $\mathbf f_c$, $\mathbf f_p$ the forces of the pair on the
core and the patch of $i$ (their negatives act on $j$). The site powers
are the translational power $\mathbf F\cdot\mathbf V$ plus the torque
term $\boldsymbol\tau\cdot\boldsymbol\omega$ of the molecular heat flux,
without an angular velocity. Attaching the energies to the sites
instead changes $\sum \mathbf x e$ by a bounded amount, so the same
conductivity, but that site form carries the constraint forces,
$-\lambda(\mathbf d\cdot\mathbf v_c)\,\mathbf d$ per molecule, with the
stiff multiplier; the molecular form needs none. One component with
zero total momentum has no mass current, $\sum_i\mathbf V_i = 0$, so the
enthalpy correction $h\sum_i\mathbf V_i$ vanishes and the heat current
is the energy current; $\bar e$ (the mean energy per molecule) only
makes it independent of the zero of the energy when rounding leaves a
residual momentum. A mixture (refused) would need the partial
enthalpies and the zero-mass-flux conductivity. Point particles reduce
to the standard form $\sum_i e_i\mathbf v_i + \frac12\sum_{i<j}
\mathbf r_{ij}(\mathbf f_{ij}\cdot(\mathbf v_i + \mathbf v_j))$.

The tests check the current against the textbook Lennard-Jones one,
against the point one in the Lennard-Jones limit of the anchor
potential, and by the energy-conservation identity: along a RATTLE
trajectory of an NO2 droplet the central difference of $\sum_i \mathbf
x_i e_i$ over $\pm h$ is $\mathbf J$ to $O(h^2)$ (relative errors
1.1e-3, 2.8e-4, 6.9e-5 at h = 0.4, 0.2, 0.1 fs); the site form passes
the same check only with its constraint term. The conductivity is
$\lambda = \frac{1}{3Vk_BT^2}\int_0^\infty\langle\mathbf J(t)\cdot
\mathbf J(0)\rangle dt$, the slope of $k_B\langle(G_a(t) -
G_a(0))^2\rangle/(2Vk_BT^2)$ with $G_a$ the time integral of a
component, averaged over $x, y, z$.
