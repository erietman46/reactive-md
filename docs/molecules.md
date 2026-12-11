# Rigid molecules

The NO2 model of this code: rigid two-bead rods with the
`KickAnchored` pair potential (2 NO2 <-> N2O4), run by molecular
dynamics or by Monte Carlo. The same rods take a second pair potential,
`PatchyLJ` ([below](#the-patchylj-potential)): a Lennard-Jones core with
one switched bonding patch per rod, with its own table of 190 toys.
Everything on this page (MD, MC, clusters, stress, heat current,
restarts) works with either. The input keys are in the
[input reference](input-reference.md) (`Sites`, the `KickAnchored`
potential, the moves `Rotation`, `Reorientation` and `AVBMC`, and the samplers);
this page explains what they do. The model is described in the
controlled-barrier model note (KickAnchored two-bead NO2 with a
controlled-barrier axis profile); its 190 toy models (well depth $D$,
barrier $B$) are built in. `scripts/kickanchored_model.py` writes the
inputs of any of them ([below](#models-no2-the-toys-and-your-own)).

The three simulation methods are NVT Monte Carlo with AVBMC, NVT
molecular dynamics (SVR thermostat) and NVE molecular dynamics (after an
SVR equilibration); they sample the same distribution (task 9 of
[runs/](../runs/README.md) checks that).

Contents:

- [The rod](#the-rod)
- [The KickAnchored potential](#the-kickanchored-potential)
- [Models: NO2, the toys and your own](#models-no2-the-toys-and-your-own)
- [The PatchyLJ potential](#the-patchylj-potential)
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
penalty. $U_\text{axis}$, the energy along the axis of two facing rods,
has three parts:

- a core $E_0 + A[(r_0/r)^p - 1]$ for $r < 0.15\sigma$, matched to the
  first knot in value, slope and curvature;
- a $C^2$ quintic Hermite spline through 97 knots
  $r_k = (0.15 + 0.01k)\sigma$, $k = 0 \dots 96$, each with
  $(U, U', U'')$, closed at the Lennard-Jones minimum
  $r_m = 2^{1/6}\sigma$ with $(-\epsilon, 0, 72 \cdot 2^{-1/3}\epsilon/\sigma^2)$;
- plain Lennard-Jones beyond $r_m$.

So $U_\text{axis}$ and $w$ are $C^2$, and $w$ vanishes with zero slope
at $s_c$. The spline segments are stored as 64-byte coefficient blocks
indexed directly from $r$ (no search), and the force pass applies the
cut-off as a mask, without branches.

| Input key | Symbol | NO2 (reduced) | NO2 (input units) |
|-----------|--------|---------------|-------------------|
| `Sigma` | $\sigma$ | 1 | 3.727 A |
| `Epsilon` | $\epsilon$ | 1 | 262.17 K |
| `AnchorOffset` | $d$ | 0.05589 | 0.20830 A (taken from `AxisModel` when omitted) |
| `Cutoff` | $r_c$ | 2.5 | 9.3175 A |
| `Sites.HalfLength` | $\ell$ | 0.25 | 0.93175 A |

Next to `Parameters` the `ForceField` holds the profile, exactly one of

- `"AxisModel": "NO2"`: the knots of Table A1 of the model note,
  $d = 0.05589\sigma$; the axis minimum is $-29.0868\epsilon$ at
  $0.61043\sigma$;
- `"AxisModel": "D=4,B=3"`: one of the 190 toys ($D = 1, 1.5, \dots 10$,
  $B = 1, \dots 10$), $d = 10^{-4}\sigma$;
- `"AxisKnots": [[U, U', U''], ...]`: your own 97 knots in reduced units
  (`AnchorOffset` then required).

The `Cutoff` is that of the centre distance; it must lie beyond
$2^{1/6}\sigma$, so that the bond correction is whole inside it.
`Tail` treats the Lennard-Jones term at the cut-off (`ShiftedForce`,
the default, `Shifted` or `Truncated`). The bond criterion is
$R < R_c$: $0.86\,\sigma = 3.20522$ A for NO2, $0.78\,\sigma = 2.90706$ A
(the barrier top) for the toys. Set it as `BondCutoff` of `Clusters` and
`BondedRadius` of `AVBMC` (the script does). Examples:
[examples/md-nve-anchor-no2.json](../examples/md-nve-anchor-no2.json),
[examples/md-nvt-nve-kickanchored-no2-stress.json](../examples/md-nvt-nve-kickanchored-no2-stress.json).

The kernel (`src/potentials/kick_anchored.rs`) is checked against an
independent NumPy implementation of the same formulas
(`reference/kick_anchored_reference.py`,
`tests/kick_anchored_reference.rs`), to rounding, for NO2 and a toy.

## Models: NO2, the toys and your own

`models/controlled_barrier/` holds the model data: the NO2 knots
(`NO2_Uaxis_knots.csv`), the 190 toys (`toy_models_D1-10_B1-10.csv`),
their target observables (`toy_observables.json`) and the generator
page. The knots are compiled into the code. `scripts/kickanchored_model.py`
(Python 3, standard library only) lists and shows the models and writes
the inputs of the three methods:

```bash
python3 scripts/kickanchored_model.py list
python3 scripts/kickanchored_model.py show toy:D=4,B=3
# NVT (SVR) equilibration -> NVE production
python3 scripts/kickanchored_model.py input no2 nve.json --method md \
    --rho 0.4 --n 256 --dt-fs 2 --nvt-ps 100 --nve-ps 100 --stress
# NVT molecular dynamics
python3 scripts/kickanchored_model.py input toy:D=4,B=3 nvt.json --method nvt-md
# NVT Monte Carlo with AVBMC
python3 scripts/kickanchored_model.py input toy:D=4,B=3 mc.json --method mc
# any of them as a pilot: small box, short run
python3 scripts/kickanchored_model.py input no2 pilot.json --method md --pilot
```

A model is `no2`, `toy:D=4,B=3` (or `D=4,B=3`), `knots:FILE.csv` (your
own 97 knots in the format of `NO2_Uaxis_knots.csv`, with
`:d=..`, `:rc=..`, `:T=..` options; the input then carries `AxisKnots`)
or a model file written by `save`. Every model keeps the NO2 $\sigma$,
$\epsilon$ and mass. The toys are designed at $T^* = 1$ (262.17 K),
where $D$ and $B$ are the well depth and the barrier of the PMF in
$k_BT^*$; the equilibrium constant depends on $D$ only, $B$ sets the
kinetics. NO2 runs at 298.15 K by default. Changing only the axis
profile needs no rebuild with `AxisKnots`. Take the time step from the
task 7 sweep.

`scripts/pair_integrals.py` (needs numpy) computes the two-body quantities
of a model without a simulation. It averages exactly over the rod
orientations at a centre distance $R$, on a grid graded towards the
steep facing edge. It gives:
- the dilute association constant $K$, and $B_2$ with its bonded /
  nonbonded split;
- the association energy and the dissociation enthalpy;
- the depth and barrier of the PMF.

These are given for the tail treatments of the runs. It also refits a toy
to another temperature with $K$ and the barrier kept, writing a knots
file for `knots:FILE.csv`.

```bash
python3 scripts/pair_integrals.py show toy:D=4,B=3
python3 scripts/pair_integrals.py table --toys D=2 D=4 D=6 --csv toys.csv
python3 scripts/pair_integrals.py check      # the 190 toys against the generator's K (agreement 1.5e-4)
python3 scripts/pair_integrals.py rescale toy:D=4,B=3 --T-star 1.5 --match-K --match-B --out D4B3_T1.5.csv
```

There are two consequences of the potential for the campaigns:
- The shifted-force tail of the simulations lowers $K$ by about 9 %
  relative to the generator's plain LJ.
- At one $D$, $K$ is the same for every $B$, but the nonbonded $B_2$ is
  not: −3.75 σ³ at $B = 3$ and −3.26 σ³ at $B = 7$. The shelf of a low
  barrier adds attraction between molecules that are not bonded.

## The PatchyLJ potential

For a pair with centre separation $\mathbf R = \mathbf c_j - \mathbf
c_i$, $r = |\mathbf R|$, $\hat{\mathbf R} = \mathbf R / r$ and the patch
cosines $c_i = \mathbf e_i\cdot\hat{\mathbf R}$, $c_j = -\mathbf
e_j\cdot\hat{\mathbf R}$ (the patch of a rod is its end $A$: two rods
face when $\mathbf e_i$ points to $j$ and $\mathbf e_j$ to $i$, as the
KickAnchored anchors),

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

`scripts/patchylj_model.py` lists and shows the toys (`patchy:D=4,B=3`),
and every command of `scripts/kickanchored_model.py` (`show`, `save`,
`input ... --method md | nvt-md | mc`) takes them too;
`scripts/pair_integrals.py show patchy:D=4,B=3` gives $K$, $B_2$, its
bonded/nonbonded split and the PMF with the tail of the runs, and
`check --patchy` compares the 190 toys with the table ($|\Delta\ln K|
\le 2\times10^{-4}$ with the plain core; the shifted-force tail lowers
$K$ by about 8 %). The table matches $K$ to an isotropic reading of the
KickAnchored axis profile, not to the $K$ of the KickAnchored rods: a
PatchyLJ toy associates about $10^6$ times more strongly than the
KickAnchored toy of the same $D$ ([runs/patchylj](../runs/patchylj/README.md)).

The kernel (`src/potentials/patchy_lj.rs`, with `src/potentials/rod.rs`
selecting either potential) is tested against finite differences of the
energy (forces, torques, the virials of the force pass), for energy
conservation in NVE, the heat-current identity, the Monte Carlo energy
and the $K$ of the table.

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
runs the `Translation`, `Rotation`, `Reorientation` and `AVBMC`
moves of its box, a cycle being $N$ trial moves; the moves
are documented in `src/moves/molecule_mc/mod.rs`. The NO2 bond is some
25 $kT$ deep at 300 K and stiff in orientation (a misalignment at the
bond distance costs some 200 $\epsilon$), so the local moves
practically never make or break one: the AVBMC moves do, moving a
molecule into the bonded region of a target (the centre within
`BondedRadius`, default the NO2 $R_c = 0.86\sigma$; give $0.78\sigma$ for the toys; the direction and the orientation biased
towards facing anchors) or out of it. Even so the acceptance of an
AVBMC move of NO2 is low (of order $10^{-3}$); give it the weight to
match.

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
