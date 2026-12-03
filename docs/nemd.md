# Reverse NEMD: viscosity and thermal conductivity

Reverse non-equilibrium molecular dynamics runs on top of NVE molecular
dynamics. It drives a flux between a source slab and a sink slab and
measures the gradient it builds. The input keys are in the
[input reference](input-reference.md#nemd); the output tables
(`nemd`, `nemd_profile`) are in [outputs.md](outputs.md).

| Method block | Measures | As in |
|--------------|----------|-------|
| `MullerPlathe` | shear viscosity (momentum exchange) | LAMMPS `fix viscosity` |
| `MullerPlatheThermal` | thermal conductivity (kinetic-energy exchange) | LAMMPS `fix thermal/conductivity` |
| `eHEX` | thermal conductivity (enhanced heat exchange) | the eHEX paper |
| `eHEX/a` | thermal conductivity (enhanced heat exchange) | LAMMPS `fix ehex` |

Examples: [nemd-viscosity.json](../examples/nemd-viscosity.json),
[nemd-viscosity-corrected.json](../examples/nemd-viscosity-corrected.json),
[nemd-viscosity-staggered.json](../examples/nemd-viscosity-staggered.json),
[nemd-tconductivity.json](../examples/nemd-tconductivity.json).

## The methods

The formulas below are written for the defaults: x is
`MomentumComponent`, z is the `GradientAxis`, and $A$ is the
cross-section across it ($A = L_x L_y$). The profile column is
`velocity_<c>_A_per_fs` of the component and the slab position is
`<axis>_A`.

### Müller-Plathe (shear viscosity)

Phys. Rev. E 59, 4894 (1999). Every `ExchangeFrequency` steps, the
particle of the source with the largest positive vx and the particle of
the sink with the most negative vx exchange x momentum as in an elastic
collision, $v' = 2 v_\text{cm} - v$ (exact for unequal masses).

$\eta = J / \lvert \partial v_x / \partial z \rvert$ with the momentum
flux $J = P / (2 A t)$, where $P$ is the momentum moved.

### Müller-Plathe thermal (thermal conductivity)

J. Chem. Phys. 106, 6082 (1997). Every `ExchangeFrequency` steps, the
particle of the sink with the largest kinetic energy and the particle of
the source with the smallest collide elastically, $v' = 2 v_\text{cm} -
v$ in all three components (for equal masses, a swap of the two
velocities). This is LAMMPS `fix thermal/conductivity` with its slabs
mirrored: the source (slab 0) turns hot, as with eHEX.

$\kappa = J / \lvert \partial T / \partial z \rvert$ with
$J = E / (2 A t)$, where $E$ is the kinetic energy moved. The slab
temperature is $2K / (3n)$, as for eHEX/a.

### The shadow energy of the swaps

Velocity Verlet does not conserve $H$ but the shadow Hamiltonian
$H_s = H + \frac{h^2}{12} Q - \frac{h^2}{24} \sum_i F_i^2 / m_i$, with
$Q = \sum_{ik} \mathbf{v}_i \cdot \nabla_i \nabla_k U \cdot \mathbf{v}_k$.
A swap keeps $H$ but changes $Q$, so it moves $H_s$, and $H$ follows.
The result is a linear energy drift in long NVE runs (LAMMPS shows the
same).

- Both Müller-Plathe methods report the summed change per particle
  (`swap_shadow_energy_change_K_per_particle`).
- `ShadowEnergyCorrection` gives the change back after every swap.
- A swap in the middle of the drift (`SwapPlacement` `Middle`) sees
  velocity Verlet as drift-kick-drift, whose shadow Hamiltonian carries
  $-\frac{h^2}{24} Q$. It moves $H_s$ the other way by half as much. So
  `Staggered` (one swap at the end, two in the middle) leaves no mean
  drift without any extra work.
- The change of $Q$ is summed over the pairs of the two swapped
  particles with the pair potential alone (a coordination penalty is
  left out), one pass over the particles per swap. `Staggered` needs no
  curvature at all.

### eHEX and eHEX/a (thermal conductivity)

Wirnsberger, Frenkel and Dellago, J. Chem. Phys. 143, 124104 (2015);
arXiv:1507.07081. Every step, the velocities of the source are scaled
about their centre of mass to add $\mathrm{d}Q = \dot{Q}\, \mathrm{d}t$
($\dot{Q}$ = `HeatRate`), and those of the sink to remove it:
$v \to v_\text{cm} + \xi (v - v_\text{cm})$,
$\xi^2 = 1 + \mathrm{d}Q / K_\text{rel}$ (Eqs. 2-3). Then the position
correction $r \leftarrow r - \mathrm{d}t^3\, \varepsilon$ (Eq. 20)
removes the energy drift of plain HEX.

$\kappa = J / \lvert \partial T / \partial z \rvert$ with
$J = \dot{Q} / (2 A)$. The versions differ in when the heat is added and
in the slab temperature:

| | paper eHEX (Eq. 19) | paper eHEX/a | LAMMPS `fix ehex` | ours `eHEX` | ours `eHEX/a` |
|---|---|---|---|---|---|
| heat before the integration (19a) | $\mathrm{d}Q/2$ | none | none | $\mathrm{d}Q/2$ | none |
| heat after the integration (19f) | $\mathrm{d}Q/2$ | $\mathrm{d}Q$ | $\mathrm{d}Q$ (`end_of_step`) | $\mathrm{d}Q/2$ | $\mathrm{d}Q$ |
| position correction (19g, full rate) | yes | yes | yes (`hex` keyword: off) | yes | yes |
| kinetic energy the rescale scales | $K_\text{rel}$ | $K_\text{rel}$ | $K_\text{rel}$ (`Kr`) | $K_\text{rel}$ | $K_\text{rel}$ |
| slab temperature | Eq. 7: $2 K_\text{rel} / (3n - 3)$ | Eq. 7 | none: the user's `compute` (`ke/atom` averaged by `ave/chunk` gives $2K / (3n)$) | Eq. 7 | $2K / (3n)$ |
| box temperature | - | - | $3N - 3$ (`thermo temp`) | $3N - 3$ | $3N - 3$ |

Notes on the table:

- `K_rel` is the kinetic energy relative to the slab's centre of mass at
  each step (its `3n - 3` degrees of freedom); `K` is all of it.
- Every version rescales `K_rel`, LAMMPS included. The `3n - 3` of the
  paper's Eq. 7 enters only the measured profile, which `fix ehex`
  leaves to the user. `ke/atom` per particle gives the `3n` of `eHEX/a`;
  the difference is a factor `1 - 1/N`, 0.2% for N = 500.
- LAMMPS `fix ehex` states that it is eHEX/a. LAMMPS `fix heat` is HEX/a
  (the same rescale, no correction).
- Two half rescales with no integration between them are one full
  rescale. So `eHEX` follows the `eHEX/a` trajectory shifted by half a
  heat supply (a test checks this to 1e-9 A): the same heat flow, but a
  sample at the end of a step sees the source after `dQ/2` (eHEX) or
  `dQ` (eHEX/a).
- The paper finds that both conserve the energy at least 500 and 450
  times better than HEX and HEX/a (its Fig. 3).

## Steady state, temperature and gradient

The method acts in every cycle. The equilibration builds the steady
state (make `NumberOfEquilibrationCycles` long enough for the profile to
settle); the production measures.

Every method conserves the total energy (the swaps up to the
shadow-energy drift above) and the total momentum. The mean temperature
is therefore the one the production starts with: set it with
`MolecularDynamics.EquilibrationThermostat`. That thermostat holds the
lab-frame kinetic energy, flow included. With `MullerPlathe` the thermal
part, and so the production, starts colder by
$m \langle u_x^2 \rangle / (3 k_\mathrm{B})$. For argon with a linear
profile that is 0.2 K at a peak flow of 20 m/s, 1.3 K at 50 m/s and
5.3 K at 100 m/s. The thermal methods drive no flow.

The gradient is a least-squares line through each half of the box,
without the source and sink slabs and without any slab that stayed empty
all run (NaN in `nemd_profile`). The result is the mean of the two
magnitudes.

Each method samples only its own profile:

- `MullerPlathe`: vx, the mass-weighted (barycentric) velocity of a
  slab.
- The three thermal methods: T, the slab's kinetic temperature summed
  over the steps, $2 \sum K / \sum n_\text{dof}$.
  - `eHEX`: the paper's Eq. 7 (the kinetic energy relative to the slab's
    centre of mass at each step, `3n - 3` degrees of freedom), exact also
    with the total momentum fixed.
  - `eHEX/a` and `MullerPlatheThermal`: all of the kinetic energy over
    `3n`, as LAMMPS `ke/atom / (1.5 kB)` averaged by `fix ave/chunk`.
    With the total momentum fixed this is a factor `1 - 1/N` below the
    box temperature (0.2% for N = 500).

## Restarts

A restart (`RestartFile`) carries the positions and the velocities, and
so the flow or the temperature profile of the run that wrote it. With
`NumberOfEquilibrationCycles` 0 the steady state continues at once.

The flux, the profile, the logged shadow-energy change and the swap
schedule start anew with every run (`ExchangeFrequency` counts the
cycles of the run). The `Staggered` pattern starts again with a swap at
the end, in every run and in each of its two stages, so at most one swap
per stage stays unpaired. A restart never holds a state from inside a
time step: a swap in the middle of the drift ends with its step.

Tested: 240 time steps in one run, or 120 plus 120 more from its
`output.h5`, end at the same coordinates for the corrected, the
staggered and the thermal swaps, and the logged changes of the two parts
add up.

## Implementation and validation

- The Müller-Plathe exchanges and `eHEX/a` act once per time step,
  after the integrator, as LAMMPS applies `fix viscosity`,
  `fix thermal/conductivity` and `fix ehex` at the end of a step. `eHEX`
  also adds half its heat before the integrator (the paper's Eq. 19a,
  no correction there).
- With `SwapPlacement` `Middle` or `Staggered` a Müller-Plathe swap acts
  inside the step: half kick, half drift, the swap, half drift, forces,
  half kick (`nve_verlet_step_split`). Every other step keeps the fused
  kick and drift.
- The profile is sampled after the step, every `ProfileFrequency`-th.
- The eHEX position correction moves particles by O(dt^3) after the
  step's force pass; the next step's pass absorbs it (the run's last
  step gets one extra pass). An observed cycle recounts the energy of the
  corrected positions and leaves the forces alone. That recount is a
  second pair pass: with the averages every cycle (the default) eHEX took
  64-70% longer per step than Müller-Plathe in the 8000-atom LJ runs of
  `runs/NEMD_10ns` on hal. Sample the averages as rarely as the output
  needs (`Sampling.Averages.Frequency`).
- eHEX needs at least two particles in the source and in the sink slab,
  checked at the start and at every exchange.
- Validation against LAMMPS 29Aug2024:
  - `MullerPlathe`, `eHEX` and `eHEX/a` against `fix viscosity` and
    `fix ehex` on the 8000-atom LJ fluid at (rho*, T*) = (0.6, 1.35) and
    (0.8442, 0.722), 10 ns and three seeds per run, the same estimator
    (`runs/NEMD_10ns` and `runs/NEMD_10ns_sampling` on hal): kappa*
    within 0.7% and eta* within 0.5% of LAMMPS, inside one standard
    deviation. `runs/NEMD` holds the first, shorter validation.
  - `MullerPlatheThermal` against `fix thermal/conductivity` on
    8000-atom Wang-Frenkel and LJ fluids (`runs/MP_drift_WF` on hal):
    kappa within 0.7% of LAMMPS, and the energy drift of the swaps of
    both exchanges within 5% of LAMMPS at the liquid and supercritical
    states.
  - `ShadowEnergyCorrection` and `Staggered` remove that drift and leave
    eta and kappa unchanged within the scatter of the seeds.
