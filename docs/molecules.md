# Patchy monomers

The reacting molecules of this code: patchy monomers, each one
Lennard-Jones sphere with one angular patch, under the `PatchyLJ` pair
potential (2 M <-> D, at the size, energy and mass scales of NO2), run by
molecular dynamics or by Monte Carlo. The input keys are in the
[input reference](input-reference.md) (`Monomer`, the `PatchyLJ`
potential, the moves `Rotation`, `Reorientation` and `AVBMC`, and the
samplers); this page explains what they do. The 16 single-bond models
of Table 2 (PMF well $w_1$, barrier $\Delta W$) are built in, and
`scripts/patchylj_model.py` writes the inputs of any of them
([below](#models-table-2)).

The three simulation methods are NVT Monte Carlo with AVBMC, NVT
molecular dynamics (SVR thermostat) and NVE molecular dynamics (after an
SVR equilibration); they sample the same distribution.

Contents:

- [The monomer](#the-monomer)
- [The PatchyLJ potential](#the-patchylj-potential)
- [Models: Table 2](#models-table-2)
- [Molecular dynamics](#molecular-dynamics)
- [The stress tensor](#the-stress-tensor)
- [Monte Carlo](#monte-carlo)
- [Restarts](#restarts)
- [Clusters](#clusters)
- [The heat current of patchy monomers](#the-heat-current-of-patchy-monomers)

## The monomer

A component with `Monomer` is a patchy monomer: one spherical bead of
mass $m$ (the component's `Mass`) with

- one centre $\mathbf c_i$, its position, its centre of mass and the
  centre of its Lennard-Jones core;
- one unit orientation vector $\mathbf n_i$, the direction of its patch;
- one angular patch: the cone around $\mathbf n_i$ in which bonding is
  possible.

The patch is no separate bead and no site: it exists only through the
angular switching function $g(\cos\theta_i)$ of the potential, with
$\theta_i$ the angle between $\mathbf n_i$ and the direction to the
partner. A pair energy depends on the centre-to-centre distance $r$ and
the two patch angles $\theta_i$, $\theta_j$ only; no distance between
displaced sites enters. A dimer is two beads, two centres and two
patches.

The configuration of a monomer is its centre and its orientation on the
unit sphere: five coordinates. It moves as a linear rotor: the centre
by Newton's law under the force on it, the orientation with the angular
velocity $\boldsymbol\omega_i \perp \mathbf n_i$ ($\dot{\mathbf n}_i =
\boldsymbol\omega_i\times\mathbf n_i$) under the torque
$\boldsymbol\tau_i = \mathbf n_i\times\mathbf t_i$, $\mathbf t_i =
-\partial U/\partial\mathbf n_i$, with the moment of inertia $I$ about
every axis perpendicular to $\mathbf n_i$. A spin about the patch axis
is no part of the model: the potential cannot turn the patch about
itself, so such a spin would be a constant of the motion that never
exchanges energy with the rest. The kinetic energy $\sum_i m|\mathbf
V_i|^2/2 + I|\boldsymbol\omega_i|^2/2$ counts $5N - 3$ degrees of
freedom; the SVR thermostat of NVT acts on all of them.

`Monomer.MomentOfInertia` sets $I$ in amu A$^2$; by default it is that of
a uniform sphere of diameter `Sigma` of the core, $I = 0.1\,m\sigma^2$
(63.905 amu A$^2$ for every model). $I$ only changes the dynamics: the
configurational distribution, and so every equilibrium property, does
not depend on it.

**The time step.** One step of $\Delta t$ is a half kick ($\mathbf V
\mathrel{+}= \tfrac{\Delta t}{2}\mathbf F/m$, $\boldsymbol\omega
\mathrel{+}= \tfrac{\Delta t}{2}\boldsymbol\tau/I$), the free flight
(the centre drifts by $\Delta t\,\mathbf V$; $\mathbf n$ turns about
$\boldsymbol\omega$ by the angle $|\boldsymbol\omega|\Delta t$,
Rodrigues' rotation, exact for the free rotor), the forces of the new
positions and a second half kick (`src/md/integrator.rs`). Each part is
the exact flow of a part of the Hamiltonian, so the step is symplectic,
time-reversible and of second order; it conserves the total momentum
exactly, the angular momentum of an isolated cluster to rounding, and
keeps $|\mathbf n| = 1$ and $\boldsymbol\omega\perp\mathbf n$ to
rounding.

**Two mass points held by LINCS.** `"Integrator": "Lincs"` in
`MolecularDynamics` integrates the same five coordinates as two point
masses $m/2$ at $\mathbf r_\pm = \mathbf c \pm \tfrac{\ell}{2}\mathbf n$,
held at the distance $\ell$ by one LINCS constraint
$|\mathbf r_+ - \mathbf r_-|^2 = \ell^2$. Their centre of mass is the
centre $\mathbf c$ of the Lennard-Jones core and the patch axis is the
site axis, so the potential, the pressure, the heat current and every
sampler are those of the rotor; the moment of inertia is $I = m\ell^2/4$
about every perpendicular axis. `Monomer.SiteDistance` sets $\ell$ (A;
then $I$ follows), or `Monomer.MomentOfInertia` sets $I$ (then $\ell =
2\sqrt{I/m}$; the default $I = 0.1\,m\sigma^2$ gives $\ell = 0.632\,\sigma
= 2.357$ A). Holding $I$ fixed across a family of models holds $\ell$.

The site forces are the gradient of the pair energy through $\mathbf c =
(\mathbf r_+ + \mathbf r_-)/2$ and $\mathbf n = (\mathbf r_+ - \mathbf
r_-)/|\mathbf r_+ - \mathbf r_-|$:
$$\mathbf F_\pm = \tfrac12\mathbf F \pm \tfrac1\ell(1 - \mathbf n\mathbf
n)\,\mathbf t,$$
with $\mathbf F = -\partial U/\partial\mathbf c$ and $\mathbf t =
-\partial U/\partial\mathbf n$; they sum to $\mathbf F$ and their torque
about the centre is $\mathbf n\times\mathbf t$. The step is velocity
Verlet of the two sites: a half kick, the drift of both sites, the LINCS
projection of the site vector $\mathbf d = \mathbf r_+ - \mathbf r_-$
onto $|\mathbf d| = \ell$ along the old bond direction with
`LincsIterations` corrections for the rotational lengthening (default 1,
exact for a single constraint: the residual $\big||\mathbf d| -
\ell\big|/\ell$ stays below $10^{-15}$; with 0 it is of order $(\Delta
t\,\omega)^2$ before the renormalization), the forces and a second half
kick with the constraint force removed from the relative velocity
(RATTLE). The centre moves exactly as in the rotor; the orientations
agree with the rotor's to $O(\Delta t^2)$. Like the rotor it is
symplectic and of second order and conserves the momentum exactly and
the angular momentum of an isolated cluster to rounding
(`src/md/integrator/two_site_tests.rs`). The default stays the rotor
(`"Integrator": "Rotor"`).

**The core-and-dummy form (A/B, the note's drawing).** The correction
of December 2026 puts the Lennard-Jones centre on one site: $A$ is the
centre (mass $m/2$), $B$ a dummy site at $|\mathbf r_B - \mathbf r_A| =
l = 1\,\sigma$ (mass $m/2$) that marks the patch, $\mathbf n =
(\mathbf r_B - \mathbf r_A)/l$ and $R = |\mathbf r_{2A} - \mathbf
r_{1A}|$. `"Monomer": { "Sites": "CoreAndDummy" }` selects it
($l$ = `Sigma` unless `SiteDistance` or `MomentOfInertia` is given, so
$I = m l^2/4 = 0.25\,m\sigma^2$). `PatchyLj::site_forces` returns the
four Cartesian forces of a pair in that form (`src/potentials/patchy_lj.rs`,
checked against finite differences in
`the_site_forces_are_the_gradients_of_the_site_energy`): with $\mathbf F
= -\partial U/\partial\mathbf c_1$ and $\mathbf t_i = -\partial
U/\partial\mathbf n_i$ of the rotor and $P_i = 1 - \mathbf n_i\mathbf
n_i$,
$$\mathbf F_{1B} = P_1\mathbf t_1/l,\quad \mathbf F_{1A} = \mathbf F -
\mathbf F_{1B},\quad \mathbf F_{2B} = P_2\mathbf t_2/l,\quad \mathbf
F_{2A} = -\mathbf F - \mathbf F_{2B},$$
the same as the Fortran `Patchforce` of the toy-model generator page
(which writes $\partial U/\partial c_i$ times the projected unit
vectors). They sum to zero and exert no net torque.

The centre of mass is $\mathbf X = (\mathbf r_A + \mathbf r_B)/2 =
\mathbf r_A + h\mathbf n$, $h = l/2$: half a $\sigma$ outside the
Lennard-Jones centre, in the patch direction. The store keeps the core
$\mathbf r_A$ (the potential, the neighbor lists and the bond criteria
refer to it) with $\mathbf n$; $\mathbf V$ and $\boldsymbol\omega$ are
the velocity of $\mathbf X$ and the angular velocity about it. Both
integrators run the rigid body on $(\mathbf X, \mathbf n)$: the force on
$\mathbf X$ is $\mathbf F$, the generalized force on $\mathbf n$ at a
fixed $\mathbf X$ is $\mathbf t - h\mathbf F$ (a turn $d\mathbf n$
moves the core by $-h\,d\mathbf n$), so the torque about the centre of
mass is $\mathbf n\times(\mathbf t - h\mathbf F)$, and the core moves
by $\mathbf V\,dt - h(\mathbf n_\text{new} - \mathbf n_\text{old})$.
With `Integrator: Lincs` this is velocity Verlet of $A$ and $B$ with the
site forces above and exact RATTLE: the test
`lincs_of_the_core_and_dummy_is_velocity_verlet_of_its_two_sites`
(`src/md/integrator/core_dummy_tests.rs`) runs both side by side and
finds them equal to $3\times10^{-13}$ after 250 steps. A collision on
the core now exerts a torque about the COM, so rotation and translation
exchange energy at every collision, not only through the patch switch.

What refers to the centres of mass: the momenta and the angular
momentum (`Sampling.Conservation`), the molecular virial $W_\text{mol} =
\sum_i \mathbf x_i\otimes\mathbf F_i = W_\text{LJ} + W_\text{patch} +
W_\text{offset}$ with $W_\text{offset} = \sum_i h\,\mathbf
n_i\otimes\mathbf F_i$ (zero on average in equilibrium, so the mean
pressure is unchanged; the instantaneous stress, and with it the
viscosity, is not), the heat current (the separation of the centres of
mass in the collisional term, the core velocity $\mathbf V -
h\dot{\mathbf n}$ in the power), and the velocity autocorrelation.
`Diffusion` follows the cores, which stay within $l/2$ of the centres of
mass: the same diffusion coefficient. The equilibrium (the Monte Carlo,
$K$, the PMF) does not depend on $h$. With the default truncated-and-shifted
core the force jumps at the cut-off; the cores move faster with the
offset (by $h\omega$, as fast as the centre of mass), and that jump sets
a floor of the energy scatter of about $3\times10^{-4}$ K per monomer
in a dense fluid (against $10^{-4}$ at 0.4 fs with `ShiftedForce`, where
it falls as $dt^2$).

The symmetric sites give the same $I$ with $\ell = l = 1\,\sigma$
(`Monomer.SiteDistance` 3.73 A) and keep the COM on the core; every
rotational period at $I = 0.25\,m\sigma^2$ is $\sqrt{2.5} = 1.58$ times
longer than at $0.1\,m\sigma^2$ (a uniform sphere, the default), which
relaxes the angular time-step limit by the same factor
([models/patchy_lj/analysis](../models/patchy_lj/analysis/README.md)).

Both schemes are limited by the same stiffness. The bond stretch is soft
enough ($k_b = 200\,\varepsilon_b/\sigma^2$, the curvature of the LJ well at $r_b$: a period of about 180 fs);
the steepest force is the patch switch, $3^\circ$ wide, which turns the
bond energy $\sim\varepsilon_b$ on and off. An isolated dimer at 262 K
whose patch angle reaches $24.4^\circ$ (inside the switch) has a largest
energy error of 23, 4.9 and 1.2 K at 0.4, 0.2 and 0.1 fs with LINCS
(27, 6.9 and 1.0 K with the rotor), against a bond energy $\varepsilon_b \approx 2400$ K.

**Equilibrate long.** Only the patch switch turns the monomers: a pair
feels a torque only within $r_0 = 2^{1/6}\sigma$ and with a patch
angle inside the switch of $g$ (24 to 30 degrees). Free
monomers, and bonded ones inside the cone where $g = 1$, turn freely, so
rotation and translation exchange energy over hundreds of picoseconds.
A thermostat acts on the total kinetic energy: while a random start
associates, its bond energy goes to the translations and the thermostat
drains the rotations with them (in the NVT test of
`src/md/patchy_forces/tests.rs` a single SVR thermostat at 450 K leaves
the rotations near 310 K after 2 ps; `SeparateRotation` brings both
parts to 450 K).
Equilibrate with NVT for several hundred ps before NVE, and check that
the `translational_temperature` and `rotational_temperature` columns of
the samples agree.

In a dilute gas the exchange is slower still: the core is isotropic, so
only the collisions with a patch angle inside the narrow switch turn the
monomers (a few in a thousand). `SeparateRotation`
in the thermostat block (`Thermostat` or `EquilibrationThermostat`)
gives the translation and the rotations a thermostat each, so both reach
`ExternalTemperature` whatever the exchange; the product of the two
canonical distributions is the canonical distribution of the whole. In
the NVE production that follows, each replica keeps the split it ended
with (a canonical fluctuation of about $(2/f)^{1/2}$, $f$ the degrees of
freedom of the part) for the exchange time, and the reaction rates follow
the translational temperature: average over replicas.
`"RescaleAtProduction": true` in `MolecularDynamics` removes that
fluctuation at the hand-over: at the end of the equilibration it scales
the translation and the rotations to exactly their equipartition energies
at `ExternalTemperature`. Without it, a replica's NVE energy is the
thermostat's last draw, 2 % of T at 1024 monomers, which a strongly
temperature-dependent equilibrium or rate (the model $w_1 = -3$,
$\Delta W = 7$: $K$ changes by 9 % per 1 % of T) turns into a large
replica scatter.

## The PatchyLJ potential

For a pair with centre separation $\mathbf R = \mathbf c_j - \mathbf
c_i$, $r = |\mathbf R|$, $\hat{\mathbf R} = \mathbf R / r$ and the patch
cosines $c_i = \cos\theta_i = \mathbf n_i\cdot\hat{\mathbf R}$, $c_j =
\cos\theta_j = -\mathbf n_j\cdot\hat{\mathbf R}$ (two monomers face
when $\mathbf n_i$ points to $j$ and $\mathbf n_j$ to $i$),

$$
U = [1 - w]\,U_0(r) + w\,U_b(r),\qquad w = g(c_i)\,g(c_j),
$$

the same as $U_0 + w\,[U_b - U_0]$ but evaluated in this weighted form
(with $1 - w = q_i + g_i q_j$, $q = 1 - g$ computed as $S(1 - t)$): the
steep core is multiplied by $1 - w$ and vanishes exactly for facing
patches; no difference of two large numbers is taken. The angular forces
still carry $U_b - U_0$, which makes the patch switch the stiffest force
of the model (below);

- $U_0$: the Lennard-Jones core ($\sigma$, $\epsilon$), with the `Tail`
  treatment at the cut-off $r_c$ (default `Shifted`: truncated and
  shifted);
- $g(c) = S((c - c_\text{out})/(c_\text{in} - c_\text{out}))$, $c_\text{out}
  = \cos(\theta_\max + \Delta\theta)$, $c_\text{in} =
  \cos(\max(0, \theta_\max - \Delta\theta))$;
- $S(x) = x^3(10 - 15x + 6x^2)$ on $[0, 1]$ (smootherstep, $C^2$);
- $U_b$: the bond, a $C^2$ double well that joins $U_0$ at $r_0 =
  2^{1/6}\sigma$, $u_0 = U_0(r_0)$:

| range | $U_b(r)$ |
|---|---|
| $r \le r_b$ | Lennard-Jones with $\sigma_b = r_b/2^{1/6}$, $\epsilon_b$: the bond, $-\epsilon_b$ at $r_b$ |
| $r_b < r \le r_h$ | $-\epsilon_b + \Delta U_1 f(x;\alpha_1)$, $x = (r - r_b)/(r_h - r_b)$, $\Delta U_1 = u_h + \epsilon_b$ |
| $r_h < r < r_0$ | $u_0 + \Delta U_2 f(z;\alpha_2)$, $z = (r_0 - r)/(r_0 - r_h)$, $\Delta U_2 = u_h - u_0$ |
| $r \ge r_0$ | $U_0$ |

with $f(x;\alpha) = S(x) + \tfrac{\alpha}{2}x^2(1 - x)^3$, whose
curvature at $x = 0$ is $\alpha$: $\alpha_1 = 72\epsilon_b (r_h -
r_b)^2/(r_b^2\Delta U_1)$ and $\alpha_2 = 72\epsilon (r_0 - r_h)^2/(r_0^2
\Delta U_2)$ match the curvatures of the two Lennard-Jones wells, so
$U_b$ is $C^2$ at $r_b$, $r_h$ and $r_0$; $f$ rises monotonically for
$\alpha < 20$, which the potential requires. $u_h$ is the bond energy at
the hump $r_h$, the energetic barrier. With `Shifted` or `Truncated`,
$u_0 = -\epsilon - U_\text{LJ}(r_c)$ is the core as cut, so $\epsilon_b$
and $u_h$ are the exact facing energies; `ShiftedForce` adds its small
linear term to $U_0$ and so to the outer branch.

Facing patches ($g_i = g_j = 1$) feel $U_b$ alone; beyond $r_0$ the
patches do nothing. A patch angle $\theta_\max + \Delta\theta = 30°$
admits at most one partner: a third monomer at the bond distance
$r_b = 0.6\sigma$ would sit inside the core of the second one ($2 r_b
\sin 30° = 0.6\sigma$ apart at most, far up the repulsive wall), so the
model has dimers and no trimers.

The force on centre $i$ is $-\partial U/\partial\mathbf c_i$, with
$\partial U/\partial\mathbf R = U_r\hat{\mathbf R} + U_{c_i}(\mathbf n_i -
c_i \hat{\mathbf R})/r + U_{c_j}(-\mathbf n_j - c_j\hat{\mathbf R})/r$
($-\mathbf F$ on $j$); the orientations take the generalized forces
$\mathbf t_i = -U_{c_i}\hat{\mathbf R}$, $\mathbf t_j = U_{c_j}\hat{\mathbf
R}$ and the torques $\mathbf n\times\mathbf t$. The virial is that of the
centres; the heat current takes the orientation power $\mathbf
t\cdot\dot{\mathbf n}$.

| Input key | Symbol | model $w_1 = -3$, $\Delta W = 7$ (reduced) | input units |
|-----------|--------|---------------|-------------------|
| `Sigma`, `Epsilon` | $\sigma$, $\epsilon$ | 1, 1 | 3.727 A, 262.17 K |
| `BondEpsilon` | $\epsilon_b$ | 9.2444 | K |
| `BondDistance` | $r_b$ | 0.6 | A |
| `BarrierDistance` | $r_h$ | 0.85 | A |
| `BarrierEnergy` | $u_h$ | -0.09 | K |
| `PatchAngle` | $\theta_\max$ | 27 | degrees |
| `PatchWidth` | $\Delta\theta$ | 3 | degrees |
| `BondCutoff` | $R_c$ | 0.8366 ($\bar r$) | A (default: $\bar r$ of the model, else $r_h$) |
| `Cutoff` | $r_c$ | 2.5 | A |

`"PatchModel": "W1=-3,DW=7"` takes every parameter but `Sigma`,
`Epsilon` and `Cutoff` from Table 2 (16 models; the next section); any
parameter given as well overrides the table, and without `PatchModel`
the bond parameters (`BondEpsilon`, `BondDistance`, `BarrierDistance`,
`BarrierEnergy`, `PatchAngle`, `PatchWidth`) are required. The bond
criterion of the models is $R < R_c = \bar r$, the PMF barrier top
($0.835 \dots 0.841\,\sigma$): set it as `BondCutoff` of `Clusters` and
`BondedRadius` of `AVBMC`. `PatchContacts` classes a contact by its bond
weight $\phi = g_i g_j$ within $r_0$: chemical ($\phi \ge 1/2$), outer
($0 < \phi < 1/2$) or apart. Examples:
[examples/md-nvt-nve-patchylj.json](../examples/md-nvt-nve-patchylj.json),
[examples/mc-nvt-patchylj.json](../examples/mc-nvt-patchylj.json).

```json
"ForceField": {
  "Potential": "PatchyLJ", "Tail": "Shifted", "PatchModel": "W1=-3,DW=7",
  "Parameters": { "Sigma": 3.727, "Epsilon": 262.17, "Cutoff": 9.3175 }
}
```

The bond criterion is $R < R_c$ of the centres; the patch contacts
report the patch angle $\max(\theta_i, \theta_j)$ of a bond.

The kernel (`src/potentials/patchy_lj.rs`, tests in
`src/potentials/patchy_lj/tests.rs`) is tested for the $C^2$ joins of
$U_b$, against finite differences of the energy (forces, torques, the
virials of the force pass; every tail), for energy conservation in NVE,
the heat-current identity, the Monte Carlo energy (against the exact
orientational average), the absence of trimers, and the PMF extrema and
$K$ of Table 2.

## Models: Table 2

`models/patchy_lj/` holds the model note ([README](../models/patchy_lj/README.md))
and Table 2 (`single_bond_models.csv`): 16 models at the geometry $r_b =
0.6\sigma$, $r_h = 0.85\sigma$, $\theta_\max = 27°$, $\Delta\theta =
3°$, solved for the PMF well $w_1 = -2, -3, -4, -10\,k_BT$ (set by
$\epsilon_b$) and the barrier $\Delta W = w(\bar r) - w(r_0) = 6.5, 7,
8, 9\,k_BT$ (set by $u_h$) at $k_BT = \epsilon$ with the `Shifted` core.
The PMF $w(r) = -k_BT\ln\langle e^{-U/k_BT}\rangle$ averages over two
independent uniform orientations: the cosines are then independent and
uniform, so the average is exact (48-point Gauss-Legendre over the
switch). $K = 2\pi\int_0^{\bar r} r^2 e^{-w/k_BT}\,dr$ is the dilute
association constant $\rho_D/\rho_M^2$, 1 to 2200 $\sigma^3$ (2.692
$\sigma^3$ for $w_1 = -3$, $\Delta W = 7$).

`scripts/patchylj_model.py` (Python 3 with numpy) lists the models,
computes their PMF and $K$, solves new ones and writes the inputs of the
three methods:

```bash
python3 scripts/patchylj_model.py list --W1 -3
python3 scripts/patchylj_model.py show patchy:W1=-3,DW=7
python3 scripts/patchylj_model.py pmf patchy:W1=-3,DW=7 --out pmf.csv
# eps_b and u_h of a new target, at any geometry
python3 scripts/patchylj_model.py solve --W1 -3 --DW 7.5 --out model.json
# NVT (SVR) equilibration -> NVE production
python3 scripts/patchylj_model.py input patchy:W1=-3,DW=7 nve.json --method md \
    --rho 0.4 --n 256 --nvt-ps 100 --nve-ps 100
# NVT molecular dynamics
python3 scripts/patchylj_model.py input patchy:W1=-3,DW=7 nvt.json --method nvt-md
# NVT Monte Carlo with AVBMC
python3 scripts/patchylj_model.py input patchy:W1=-3,DW=7 mc.json --method mc
# any of them as a pilot: small box, short run
python3 scripts/patchylj_model.py input patchy:W1=-3,DW=7 pilot.json --method md --pilot
```

A model is `patchy:W1=-3,DW=7` (or `W1=-3,DW=7`, `patchy-W3-DW7`) or a
model file written by `solve --out` or `save` (its inputs give the
parameters explicitly). Every model has $\sigma$ = 3.727 A,
$\epsilon/k_B$ = 262.17 K and $m$ = 46.0055 amu (the NO2 scales).

**The time step** is 0.4 fs ($\Delta t^* = 2.3\times10^{-4}$): the NVE
energy drift stays second order in $\Delta t$ up to 0.4 fs and not at
0.5 fs (the steep inner wall at $r_b = 0.6\sigma$ and the 6° switch set
it). `PATCHY_TIME_STEP_FS` of `runs/config.sh` and the inputs of the
script default to it.

## Molecular dynamics

The force pass runs over a half Verlet list of the centres with the
radius `Cutoff` + skin (`NeighborList.Skin`, default 2 A): the
potential is zero beyond the centre cut-off, and the orientations need
no image, so nothing is added for the patches; the
list is rebuilt once the drift of the centres may have reached half the
skin. A fresh run places the centres at least $0.9\,\sigma$ apart with
uniform orientations.

The pressure (`pressure_Pa`) is that of the centres, $P V =
2K_\text{trans}/3 + \operatorname{tr} W/3$ with the kinetic energy of the
centres and the virial $W = -\sum_{i<j}\mathbf R_{ij}\otimes\mathbf F_{ij}$
of the pair forces on the centres. There is no other pressure: a monomer
has no internal sites and no constraint.

The `samples` and `averages` tables add the translational ($3N - 3$
degrees of freedom) and the rotational ($2N$) temperature; every energy
and the virial are per monomer. The trajectory and the final
coordinates hold one line per monomer, named after the component: its
centre wrapped into the box and its orientation (`orientation:R:3`),
and in the final coordinates also its velocity (`velocities:R:3`) and
angular velocity (`angular_velocity:R:3`, rad/fs).

The transport samplers follow the molecules. `Sampling.Viscosity`
correlates the pressure tensor of the centres (its symmetric part: the
patches exert torques, so the virial is not symmetric), and its trace
for the bulk viscosity (NVE: the moment of the scalar pressure about its
mean; it collects the slow exchange of energy between the translation,
the rotation and the bonds, so it needs lags well past the chemical
relaxation time). `Sampling.Diffusion`
follows the unwrapped centres, `Sampling.VelocityAutocorrelation` their
velocities, and `Sampling.ThermalConductivity` the molecular heat
current ([below](#the-heat-current-of-patchy-monomers)).
`Sampling.StressTensor` writes the full stress tensor by term
([below](#the-stress-tensor)).

## The stress tensor

`Sampling.StressTensor` (molecular dynamics of monomers only) writes, every
`Frequency` cycles of each stage, the full $3\times3$ tensors of the
contributions to the pressure tensor, in Pa, to
`stress_tensor.<stage>.csv`: a `time_fs` column, then
`<term>_<ab>_Pa` for every term and the nine components `xx` ... `zz`.
Each term is a tensor over the volume:

| Term | Tensor |
|------|--------|
| `kinetic` | $\sum_i m\,\mathbf V_i\otimes\mathbf V_i$, the centres |
| `core` | $-\sum_{i<j} \mathbf R_{ij}\otimes\mathbf f_c$, the Lennard-Jones core $U_0$ |
| `patch` | $-\sum_{i<j} \mathbf R_{ij}\otimes\mathbf f_p$, the patch term $g_ig_jB(U_b - U_0)$ |
| `offset` | $\sum_i h\,\mathbf n_i\otimes\mathbf F_i$, the centres of mass $h\mathbf n_i$ off the cores (`Monomer.Sites = CoreAndDummy`; zero otherwise, zero on average) |
| `molecular_virial` | $W = \sum_i\mathbf x_i\otimes\mathbf F_i$ = `core` + `patch` + `offset`, about the centres of mass $\mathbf x_i$ |

The pressure tensor is `kinetic + molecular_virial`. The `kinetic` and
`core` terms are symmetric; the `patch` term is not (the patch forces
are not central: the patches exert torques). `runs/lib/analysis.py` integrates the
autocorrelation of the `xy`, `xz` and `yz` components (and of the
traceless normal differences) for the shear viscosity.

## Monte Carlo

NVT Monte Carlo of patchy monomers (`SimulationType` `MonteCarlo`,
[examples/mc-nvt-patchylj.json](../examples/mc-nvt-patchylj.json))
runs the `Translation`, `Rotation`, `Reorientation` and `AVBMC`
moves of its box, a cycle being $N$ trial moves; the moves
are documented in `src/moves/molecule_mc/mod.rs`. A bond of the models
is 8 to 16 $\epsilon$ deep, behind a barrier of 6.5 to 9 $k_BT$, and
narrow in orientation (an entropic barrier of about 6 $k_BT$ at the
30° patch), so the local moves rarely make or break one: the AVBMC moves do, moving a monomer into the bonded
region of a target (the centre within `BondedRadius`, default the bond
criterion of the potential, $\bar r$ of a model; the direction and
the orientation biased towards facing patches) or out of it. The
acceptance of an AVBMC move is low; give it the weight to match.

The partners of a monomer
come from a cell list of the centres (cells of at least the cut-off,
used once the 27 cells around a molecule cover at most half the box).
The `samples` and `averages` tables hold the density, the potential
energy (the running energy of the moves), the molecular virial, the
pressure $P = NkT/V + \operatorname{tr} W_\text{mol}/3V$ and the dimer
fraction: the fraction of the monomers with another centre within
`BondedRadius`; the stdout report adds the acceptance of every move.

## Restarts

A run of patchy monomers restarts from the `output.h5` of a run of
patchy monomers: its `final_state` holds the centres with their box
crossings, the orientations (`orientation_x`, ...), the centre
velocities and the angular velocities (`wx_rad_per_fs`, ...), which a
restart reads back. A Monte Carlo `output.h5` holds no velocities; a
molecular dynamics run restarting from it draws them at
`ExternalTemperature`, so molecular dynamics can follow a Monte Carlo
equilibration.

Molecular dynamics also restarts from an extended XYZ laid out as the
final coordinates: one line per monomer, named after the component,
with the centre, `velocities:R:3`, `orientation:R:3` (normalized when
within $10^{-3}$ of unit length, refused otherwise) and
`angular_velocity:R:3` (optional: zero without it; a part along the
orientation is dropped), the columns in any order the `Properties`
entry gives. The run starts without box crossings and without
thermostat energy. This is how a start state is set by hand
(`runs/lib/states.py`). Monte Carlo of patchy monomers does not take an
XYZ restart, and no run of patchy monomers takes a PDB.

## Clusters

`Sampling.Clusters` samples the monomers by their centres, in Monte
Carlo and molecular dynamics, with every table it writes for point
particles: two monomers are bonded when their centres lie closer than
`BondCutoff` (set it to the $R_c$ of the model; `Lifetime` and
`FractionCorrelation` only run in molecular dynamics). `PatchContacts`
adds the trimer check: every bond classed by its bond weight
$\phi = g_i g_j B$, patch angle $\max(\theta_i, \theta_j)$ and pair
energy, and with `ClusterSnapshots` the geometries of the first
clusters of 3 or more. The bonds are searched in the half list of the
centres of the force pass, so `BondCutoff` (and `MonomerCutoff` when
used) must lie within the `Cutoff`; the state-gated displacements of
`Diffusion` follow the centres ([cluster-sampling.md](cluster-sampling.md)).

## The heat current of patchy monomers

`Sampling.ThermalConductivity` correlates the extensive heat current
`J` (`src/md/heat_current.rs`, which holds the full derivation). Each
monomer carries the energy $e_i = k_i + \frac12\sum_{j\ne i} U_{ij}$:
its kinetic energy $k_i = m|\mathbf V_i|^2/2 + I|\boldsymbol\omega_i|^2/2$
and half of each of its pair energies (the PatchyLJ energy $U(r, c_i,
c_j)$ has no site-site split). With $\mathbf x_i$ the centre of mass and
$P_{ij} = \mathbf F\cdot\mathbf V_i + \mathbf t_i\cdot\dot{\mathbf n}_i$
the power of pair $ij$ on monomer $i$ (the force on its centre and the
torque on its rotation, $\boldsymbol\tau_i\cdot\boldsymbol\omega_i =
\mathbf t_i\cdot\dot{\mathbf n}_i$), $\dot e_i = \frac12\sum_j (P_{ij} -
P_{ji})$, so

$$
\mathbf J = \frac{d}{dt}\sum_i \mathbf x_i e_i = \sum_i (e_i - \bar e)\,
\mathbf V_i - \frac12 \sum_{i<j} \mathbf X_{ij}\left[\mathbf F\cdot
(\mathbf V_i + \mathbf V_j) + \mathbf t_i\cdot\dot{\mathbf n}_i -
\mathbf t_j\cdot\dot{\mathbf n}_j\right],
$$

with $\mathbf X_{ij} = \mathbf x_j - \mathbf x_i$ the minimum-image
centre separation, $\mathbf F$ the force of the pair on centre $i$
($-\mathbf F$ on $j$), $\mathbf t_i$, $\mathbf t_j$ the generalized
forces on the orientations and $\dot{\mathbf n} = \boldsymbol\omega\times
\mathbf n$: the molecular heat flux with its torque term. In the
core-and-dummy form the centre of mass is $\mathbf x_i = \mathbf c_i +
h\mathbf n_i$: $\mathbf X_{ij}$ is the separation of the centres of mass,
and the pair force does its work on the cores, so $\mathbf V_i$ in
$\mathbf F\cdot(\mathbf V_i + \mathbf V_j)$ becomes the core velocity
$\mathbf V_i - h\dot{\mathbf n}_i$ (the convective term keeps the
velocities of the centres of mass). One component
with zero total momentum has no mass current, $\sum_i\mathbf V_i = 0$, so
the enthalpy correction vanishes and the heat current is the energy
current; $\bar e$ (the mean energy per monomer) only makes it
independent of the zero of the energy when rounding leaves a residual
momentum. A mixture (refused) would need the partial enthalpies and the
zero-mass-flux conductivity. Point particles reduce to the standard form
$\sum_i e_i\mathbf v_i + \frac12\sum_{i<j} \mathbf r_{ij}(\mathbf
f_{ij}\cdot(\mathbf v_i + \mathbf v_j))$.

The tests check the current against the textbook Lennard-Jones one and
by the energy-conservation identity: along a trajectory of a PatchyLJ
droplet the central difference of $\sum_i \mathbf x_i e_i$ over $\pm h$
is $\mathbf J$ to $O(h^2)$, and without the torque term it misses. The
conductivity is $\lambda = \frac{1}{3Vk_BT^2}\int_0^\infty\langle\mathbf
J(t)\cdot \mathbf J(0)\rangle dt$, the slope of $k_B\langle(G_a(t) -
G_a(0))^2\rangle/(2Vk_BT^2)$ with $G_a$ the time integral of a component,
averaged over $x, y, z$.
