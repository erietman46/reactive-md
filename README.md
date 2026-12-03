# mc — Monte Carlo in the NVT, NPT and Gibbs ensembles, and NVE and NVT molecular dynamics

A Rust port of the Fortran Monte Carlo code of T.J.H. Vlugt and B. Smit
(its sources were in `FORTRAN_SMIT_VLUGT/` until 9 November 2026, with
Brick-CFCMC in `FORTRAN_VLUGT_HENS/`; `git log --diff-filter=D --
FORTRAN_SMIT_VLUGT` finds the commit that removed them, and its parent
holds them), in physical units, with Lennard-Jones,
Wang-Frenkel and Morse potentials (also mixtures) and the reactive Kick
bond-barrier-dispersion potentials with a coordination penalty: cuboid
boxes, translations, volume changes, Gibbs volume changes and swaps,
and the matching averages and histograms. It also runs NVE and NVT
molecular dynamics (`SimulationType: MolecularDynamics`, `Ensemble:
NVE` or `NVT`): the velocity-Verlet integrator, one time step per
cycle (NVT: with the stochastic velocity rescaling thermostat of
Bussi, Donadio and Parrinello after every step, as LAMMPS `fix
temp/csvr`), on the
Lennard-Jones, Wang-Frenkel, Morse and Kick potentials (the Kick forces
include the coordination penalty), the initial velocities drawn from the Boltzmann distribution at
`ExternalTemperature` with the centre-of-mass drift removed (zero total
momentum, mixtures included), and the same neighbor lists as the Monte
Carlo moves. The same integrator drives the hybrid
Monte Carlo/molecular dynamics move (`HybridMC`) of every
Monte Carlo ensemble. On top of NVE it runs reverse non-equilibrium
molecular dynamics (`Nemd`): the shear viscosity by the momentum
exchange of Müller-Plathe (as LAMMPS `fix viscosity`) and the thermal
conductivity by his kinetic-energy exchange (as LAMMPS `fix
thermal/conductivity`) or by the enhanced heat exchange, as in its paper
(`eHEX`) or as LAMMPS `fix ehex` (`eHEX/a`). The swaps of Müller-Plathe
make the energy of a long NVE run drift under velocity Verlet; a
per-swap correction or a staggered placement of the swaps removes that
drift. Equilibrium
NVE and NVT runs sample the mean squared displacements of
self-diffusion and of the Onsager coefficients (pure components and
mixtures) with the multiple-window order-n algorithm of OCTP `fix
ordern` (`Sampling.Diffusion`), and the shear viscosity from the
Helfand moments of the pressure tensor with the same correlator, as
RASPA (`Sampling.Viscosity`; point particles and rigid molecules),
the velocity autocorrelation with its Green-Kubo self-diffusion
(`Sampling.VelocityAutocorrelation`), and the thermal conductivity
from the Helfand moments of the heat current
(`Sampling.ThermalConductivity`; point particles and rigid molecules,
see [heat current](#the-heat-current-of-rigid-molecules)). A
Kick run counts its monomers and
dimers by a hard cut-off, the coordination number or stable states, and
in molecular dynamics the dimer lifetime correlation functions of each
and the mean squared displacements of monomers and dimers counted only
while they stay in their state (`Sampling.KickStates`, [kick-dimer-sampling.md](kick-dimer-sampling.md)).
Any run counts its bonded clusters (core-core distance below a cut-off,
union-find components), the dimer fraction and the bond lengths, and in
molecular dynamics the dimer lifetimes, the association and
dissociation events and the relaxation of the dimer fraction
(`Sampling.Clusters`, [cluster-sampling.md](cluster-sampling.md)).
The continuous fractional component (CFC) moves of Brick-CFCMC, the
MuVT ensemble and the reaction ensemble are kept on the
`stale_muvt_cfcmc_reaction` branch.

Unlike the FORTRAN reference, LAMMPS and RASPA, which store
floating-point positions, this code stores every position as integers:
a 64-bit fixed-point fraction of each box edge. The periodic wrap and
the minimum image are then exact, branchless integer arithmetic, and
the positions are finer than `f64`, which keeps the energy drift
down. The scheme is MINT32
(T.-S. Lee, J. Chem. Inf. Model. 66, 4645 (2026),
[doi:10.1021/acs.jcim.5c03063](https://doi.org/10.1021/acs.jcim.5c03063)),
with 64 bits in place of its 32 ([positions](#design)).

## Usage

```sh
cargo build --release
./target/release/mc [path/to/input.json]   # default: input.json in the working directory
```

`.cargo/config.toml` builds for the CPU of the build machine
(`-C target-cpu=native`): on c109 (AMD EPYC 9754) that is 24-29% faster
in molecular dynamics and 26% in Monte Carlo than the plain x86-64
build, but the binary runs only on CPUs with the same instruction sets.
For a cluster of mixed nodes, `scripts/build-portable.sh [dir]` builds
the whole binary once per x86-64 level - `mc-x86-64` (any x86-64 CPU),
`mc-x86-64-v3` (AVX2) and `mc-x86-64-v4` (AVX-512) - and the launcher
`mc`, which runs the widest one the CPU has (`mc --print-level` names
it, `MC_CPU_LEVEL=x86-64-v3 mc ...` picks one). The stdout report names
the instruction set of the binary that ran (`instruction_set`).

The input file is the only argument. `examples/` holds one input per
use case: every ensemble, potential and move, molecular dynamics with
the diffusion sampler and reverse NEMD. [examples/README.md](examples/README.md) lists them with what
each demonstrates and the results it gives.

### Stopping early and continuing (batch jobs)

A run that cannot finish closes like a completed one, with the cycles
it completed: the end-of-stage tables, the averages, `output.h5` with
its `final_state`, the final coordinates and the stdout report.

- **Interrupted**: SIGTERM (a batch scheduler at its time limit,
  `kill`), SIGINT (Ctrl-C), SIGUSR1 (an early warning, e.g. SLURM
  `--signal=USR1@120`) or SIGHUP (the terminal or the ssh session of the
  run closed) stops the run after the cycle in progress; the
  final state is the state of the last cycle. A second signal exits at
  once, without the outputs.
- **Failed**: an illegal state stops a cycle (a blown-up MD time step, a
  volume move below twice the cut-off, a non-finite energy, any other
  error). The boxes go back to the restart point kept in memory - the
  last trajectory cycle (every `Trajectory.Frequency`-th cycle of each
  stage), or without a trajectory the last observed cycle (see below) -
  and the run closes with that state; the cycles since are lost to the
  final state, not to the tables.

The run looks at its state only at the *observed* cycles: a samples row,
a sampler due, a stdout line (every `PrintFrequency` cycles), a
trajectory frame and the end of a stage. Only there it computes the
output energies and the coordination virial and runs the blow-up check
of molecular dynamics, so their cost follows the output frequencies
rather than the cycles. The averages are due every cycle by default
(`Sampling.Averages.Frequency` 1), which makes every cycle observed; a
larger frequency (as LAMMPS computes its thermo output every `thermo`
steps) leaves the cycles between unobserved.

The status is the `Status` section that ends the stdout report and the
root attributes of `output.h5` (`running` while the run writes it); the
exit code is 0 (completed), 1 (failed) or 2 (interrupted). To continue,
restart from a copy of the final state (`cp output.h5 restart.h5`,
then `"RestartFile": "restart.h5"`; the new run writes `output.h5`
anew, so the run refuses to restart from that file itself)
with the cycles still to run. The random stream, the move steps the
equilibration adjusted and the energy the thermostat removed continue
from the file too, so the chained runs draw the numbers of one long run
and the conserved energy runs on without a jump.

## Input reference

One JSON object with PascalCase keys. Unknown keys are an error at every
level; enumerated values (`"NVT"`, `"csv"`, `"full-scan"`) ignore case,
`-` and `_`. Units: lengths in Angstrom, volumes in Angstrom^3,
temperatures and energies in Kelvin, pressures in Pascal, masses in
amu. The smallest input:

```json
{
  "SimulationType": "MonteCarlo",
  "Ensemble": "NVT",
  "ExternalTemperature": 87.3,
  "NumberOfCycles": 1000,
  "NumberOfEquilibrationCycles": 100,
  "Systems": [ { "BoxLengths": [23.4, 23.4, 23.4], "Translation": { "MaximumDisplacement": 0.5 } } ],
  "Components": [ { "Name": "Ar", "CreateNumberOfMolecules": 256 } ]
}
```

### The run

| Key | Default | Meaning |
|-----|---------|---------|
| `SimulationType` | required | `MonteCarlo` or `MolecularDynamics` (every potential) |
| `Description` | none | free text, printed and recorded |
| `Ensemble` | required | `NVT`, `NPT` or `Gibbs` (MonteCarlo); `NVE` or `NVT` (MolecularDynamics; NVT runs the SVR thermostat after every time step) |
| `ExternalTemperature` | required | the temperature in Kelvin, one for all boxes |
| `NumberOfCycles` | required | the production cycles, at least 100; the equilibration cycles run before them, on top of this number; a MonteCarlo cycle is max(20, N) trial moves, a MolecularDynamics cycle one time step |
| `NumberOfEquilibrationCycles` | required | the equilibration cycles at the start of the run, sampled on their own; the step adjustment (MonteCarlo) or `EquilibrationTimeStep` (MolecularDynamics) |
| `RandomSeed` | wall clock | the seed of the random number generator; the recorded input holds the one used |
| `RandomGenerator` | `MT19937` | `MT19937` (the stream of the FORTRAN code), `MT19937_64`, `Xoshiro256++` or `PCG64`; the 64-bit generators take `RandomSeed` through their `seed_from_u64` (MT19937-64: `init_genrand64`); every generator gives one 32-bit draw per uniform number, `(x + 0.5) / 2^32` in (0, 1) |
| `TailCorrections` | `false` | Lennard-Jones truncated at the cut-off without the shift, with the analytic tail corrections of the energy and the pressure (Brick `LJ_Truncation TailCorrections`; see [tail corrections](#tail-corrections)); MonteCarlo only |
| `InitialBox1Fraction` | 0.5 | Gibbs: the share of each component that starts in box 1, rounded (e.g. most of them in a small liquid box next to a large vapour box) |
| `RestartFile` | none: built from scratch | the initial coordinates (`.xyz`, `.extxyz` or `.pdb`; `_1`/`_2` per Gibbs box) or the `output.h5` of a previous run (its `final_state`, every box in one file, of which a run with fewer boxes reads the first ones and warns, its random stream, its adjusted move steps and its thermostat energy, which the run continues: chained runs draw the numbers of one long run, the stored step of a move the run makes replaces the input's, and the conserved energy runs on; a coordinate file or an older `output.h5` starts the stream from the seed again and the steps from the input, with a warning); an extended XYZ with a `velocities:R:3` column seeds the molecular dynamics velocities (absent: drawn from the Boltzmann distribution; a centre-of-mass drift is kept and warned about on stdout); a box with 1 or fewer particles stops the run |

### Neighbor lists

The `NeighborList` block (absent: its defaults):

```json
"NeighborList": { "MaxWalkLevel": "List", "Skin": 2.0 }
```

| Key | Default | Meaning |
|-----|---------|---------|
| `MaxWalkLevel` | `List` | the fastest neighbor walk: `List`, `Grid` (only the cell grid is built) or `FullScan` (no list or grid at all) |
| `Skin` | see right | the skin of the Verlet lists in Angstrom: a list holds the pairs within the cut-off plus the skin. Molecular dynamics: default 2, a rebuild once a particle is half the skin away from its position at the last rebuild. MonteCarlo: at least `7 sqrt(3) x MaximumDisplacement` (a rebuild once a particle is three full-size moves away from its position at the last rebuild; it follows the adjusted displacement), default that minimum; a larger value widens the list and spaces the rebuilds |

### Molecular dynamics and MonteCarlo

A molecular dynamics run needs the `MolecularDynamics` block (an error
in a MonteCarlo run); a MonteCarlo run may set the `MonteCarlo` block
(an error in molecular dynamics):

```json
"MolecularDynamics": {
  "TimeStep": 2.0,
  "EquilibrationTimeStep": 1.0,
  "Thermostat": { "TimeConstant": 200.0 }
},
"MonteCarlo": { "AdjustMoveSizes": true }
```

| Key | Default | Meaning |
|-----|---------|---------|
| `TimeStep` | required | the time step in fs of the production cycles |
| `EquilibrationTimeStep` | `TimeStep` | the time step in fs of the equilibration cycles |
| `Thermostat.TimeConstant` | 100 x `TimeStep` | NVT only: the time constant `tau` in fs of the SVR thermostat after every time step, the relaxation time of the kinetic energy towards `ExternalTemperature` (an NVT run thermostats with the defaults when the block is absent) |
| `EquilibrationThermostat.TimeConstant` | 100 x `TimeStep` | NVE only: the SVR thermostat at `ExternalTemperature` after every equilibration time step, never in the production; NVE keeps the energy, so this sets the temperature the production runs at (a NEMD run needs it) |
| `AdjustMoveSizes` | `true` | MonteCarlo: scale every maximum step towards 50% acceptance during the equilibration only (2 x acceptance per window of 5000 trials, clamped to 0.5..2); the hybrid time step towards 65% (acceptance / 0.65 per window of 100 trials), capped where the lightest component at its thermal speed crosses half the shortest box edge in one step |

### The moves

A move runs when its block is present; a block of a move the ensemble
does not run is an error, and molecular dynamics runs no trial move at
all. `Probability` is a relative weight (default 1), normalized over
every move of every box. A box's moves are blocks of its `Systems`
entry; the moves between the two Gibbs boxes are blocks of the run:

```json
"Systems": [ {
  "BoxLengths": [23.4, 23.4, 23.4],
  "ExternalPressure": 1.0e5,
  "Translation": { "Probability": 1.0, "MaximumDisplacement": 0.5 },
  "Regrow": { "Probability": 0.1 },
  "HybridMC": { "Probability": 0.1, "TimeStep": 2.0, "MaximumSteps": 10 },
  "VolumeChange": { "Probability": 0.01, "MaximumChange": 500.0 }
} ],
"GibbsVolumeChange": { "Probability": 0.01, "MaximumChange": 500.0 },
"GibbsSwap": { "Probability": 0.5 }
```

| Block | Where | Move |
|-------|-------|------|
| `Translation` | system | translation, up to `MaximumDisplacement` per axis (required; positive and at most the cut-off, also when adjusted) |
| `Regrow` | system | regrow: a random particle moved to a uniformly random position anywhere in its box, accepted as a translation (no step; the unwrapped trajectory of a regrown particle jumps) |
| `HybridMC` | system | hybrid Monte Carlo/molecular dynamics: Boltzmann velocities for the whole box, then `1..=MaximumSteps` NVE time steps of `TimeStep` fs (both required; the time step adjusted towards 65% acceptance in the equilibration), accepted on the total energy; every ensemble and potential |
| `VolumeChange` | system | volume change at `ExternalPressure`, up to `MaximumChange` (required; NPT, where every box needs one; 0 to 40% of the box volume, also when adjusted; with a `RestartFile` of the box read) |
| `GibbsVolumeChange` | run | volume exchange between the boxes, up to `MaximumChange` (required; Gibbs; 0 to 40% of the smaller box volume, also when adjusted) |
| `GibbsSwap` | run | a particle moves to the other box (Gibbs; a box with 1 or fewer particles before or after a swap stops the run) |

A `Systems` entry also holds `BoxLengths` (the x, y and z edges of a
cuboid box; the shortest edge at least twice the cut-off; the volume
changes scale all three alike), `ExternalPressure` (in Pascal, default
0; only with the `VolumeChange` of its box: in Gibbs the total volume
is fixed and the boxes reach equal pressure) and `Nemd` (reverse
non-equilibrium molecular dynamics in the box, NVE, driven in the
equilibration too; see [NEMD](#nemd)).

### The components

| Key | Default | Meaning |
|-----|---------|---------|
| `Name` | required | non-empty and unique; the atom name of the coordinate files |
| `Mass` | 1 | amu |
| `CreateNumberOfMolecules` | required | particles of the initial configuration (at least 2 per box); a Gibbs run puts half of each component in each box (box 1 takes an odd one), whatever the box volumes, or the share `InitialBox1Fraction` in box 1 |
| `InitialDimerFraction` | equilibrium | Kick only: the fraction of the initial particles in dimers |
| `ForceField` | Lennard-Jones 1 K, 1 A, 2.5 A | `{ "Potential": ..., "Parameters": { ... } }`; a Kick potential also takes `"PenaltyGate"` (`Tanh`, `Smoothstep`, `CubicHinge`; default `Tanh`) and `"SwitchVariable"` (`R`, `R2`; default `R`) |
| `Sites` | none (point particles) | rigid two-site molecules: `{ "CorePatchDistance": a, "CoreMass": ..., "PatchMass": ... }` (A, amu), a core and a patch at the fixed distance `a`, the site masses adding up to `Mass` (absent: half each, or the rest of `Mass`); a single component with the `Anchor` potential in NVE or NVT molecular dynamics, without NEMD, Widom or Radial (`Diffusion` and `VelocityAutocorrelation` follow the centres of mass, `Viscosity` takes the molecular pressure tensor, `ThermalConductivity` the molecular heat current, `Clusters` samples their cores), restarting only from the `output.h5` of a run of rigid molecules (see [rigid molecules](#rigid-molecules)) |

| `Potential` | `Parameters` (* optional) |
|-------------|---------------------------|
| `LennardJones` | `Epsilon`\*, `Sigma`\*, `Cutoff`\* (1 K, 1 A, 2.5 A); shifted to zero at the cut-off, or truncated with `TailCorrections` |
| `WangFrenkel` | as `LennardJones`; `Cutoff` > `Sigma` |
| `Morse` | `Epsilon` (the depth), `BondDistance` (the minimum), `BondBeta` (1/A), `Cutoff` > `BondDistance`; $\epsilon \left(e^{-2\beta (r - r_\text{min})} - 2 e^{-\beta (r - r_\text{min})}\right)$, shifted to zero at the cut-off; mixtures take the geometric mean of the depths, the arithmetic means of `BondDistance` and `BondBeta` |
| `KickMorse` | `BondDistance`, `BondDepth`, `BondBeta` (1/A), `BarrierSigma`, `BarrierHeight`, `BarrierCurvature`\* (K/A^2), `Epsilon`, `Sigma`, `Cutoff`, `CoordinationStrength`, `SwitchCutoff`, `SwitchWidth`, `PenaltyWidth` |
| `KickWF` | as `KickMorse`, with `BondCutoffRatio` (cut-off / sigma of the bond well) in place of `BondBeta` |
| `KickQuintic` | as `KickMorse`, without `BondBeta` and `BarrierCurvature` (its curvatures follow from the energies) |
| `Anchor` | rigid molecules (`Sites`) only: `Sigma`, `Epsilon`, `BondedSize` ($k_0$), `BondDepth` ($\delta$), `SizeSwitchLower`, `SizeSwitchUpper`, `DepthSwitchLower`, `DepthSwitchUpper`, `Cutoff` > 2 `CorePatchDistance` + max(`SizeSwitchUpper`, `DepthSwitchUpper`); the patch distance $a$ is `Sites.CorePatchDistance`; the ForceField key `"Tail"`: `ShiftedForce` (default), `Shifted` or `Truncated` |

#### Tail corrections

With `TailCorrections` every Lennard-Jones pair is cut at its cut-off
without the shift, and each box adds the pairs beyond it as a uniform
fluid (Brick `energy_correction.f`):

```math
\begin{aligned}
U_\text{tail} &= \sum_{ij} \frac{N_i N_j}{V}\, 2\pi \int_{r_c}^{\infty} r^2\, U_{ij}(r)\, \mathrm{d}r
  = \sum_{ij} \frac{N_i N_j}{V}\, 2\pi \left[\frac{a}{9 r_c^9} - \frac{b}{3 r_c^3}\right] \\
W_\text{tail} &= \sum_{ij} \frac{N_i N_j}{V}\, 2\pi \int_{r_c}^{\infty} r^2 \left(-r\, \frac{\mathrm{d}U_{ij}}{\mathrm{d}r}\right) \mathrm{d}r
  = \sum_{ij} \frac{N_i N_j}{V}\, 2\pi \left[\frac{4a}{3 r_c^9} - \frac{2b}{r_c^3}\right]
\end{aligned}
```

with $a = 4\epsilon\sigma^{12}$ and $b = 4\epsilon\sigma^6$ per species pair; the
pressure gets $W_\text{tail}/(3V)$. The tails are part of the running energy
and virial (and the full-scan check): every move that changes a volume
or a count adds the change of the tails to its energy change - the
volume changes, the Gibbs swaps and the Widom insertions.

Brick's liquid methane,
[examples/npt-methane.json](examples/npt-methane.json)
(`NPT_Ensemble/Example_1_Methane`, 15 seeds each, this code at
`c117107`), gives 298.3(4) kg/m^3 and `U/N` -590.3(8) K against
Brick's 297.8(5) and -589.7(9) K (mean and standard error over the
seeds).

Mixtures combine with the Lorentz-Berthelot rules (the cut-off of an
unlike pair is the mean of the two, so cut-offs of `k Sigma` combine to
`k Sigma_ij`) and need one potential type. The Kick potentials ("Potential 1" of the pair potential explorer)
join a bond well (minimum `-BondDepth` at `BondDistance`) and a
Wang-Frenkel dispersion well (`Epsilon`, `Sigma`, `Cutoff`) through a
barrier (`BarrierHeight` at `BarrierSigma`) with C² quintic segments,
plus a coordination penalty that allows one bond per particle. The bond
well is Morse (`KickMorse`) or Wang-Frenkel (`KickWF`), joined by quintic
Hermite segments in `r` whose barrier curvature `BarrierCurvature`
defaults to the middle of the range that keeps both segments monotonic;
or (`KickQuintic`) a core $-\epsilon_b + A \left((r_b/r)^6 - 1\right)^2$ ($\epsilon_b$ = `BondDepth`,
$r_b$ = `BondDistance`) joined by quintics in $r^2$ whose curvatures follow from the energies,
which needs no square root. Every pair part combines with every
penalty:

```math
n_i = \sum_{j \neq i} s(r_{ij}), \qquad
s(r) = 1 - S(t), \qquad
S(y) = y^3 \left(10 - 15 y + 6 y^2\right), \qquad
t \text{ clamped to } [0, 1]
```

```math
t = \begin{cases}
  \dfrac{r - r_s}{w} + 1 & \texttt{SwitchVariable} = \texttt{R} \\[2ex]
  \dfrac{r^2 - r_\text{in}^2}{r_s^2 - r_\text{in}^2}, \quad r_\text{in} = r_s - w & \texttt{SwitchVariable} = \texttt{R2} \text{ (no square root)}
\end{cases}
```

```math
E_c = \lambda \sum_i \left[P(n_i) - P(0)\right], \qquad x = n - 1
```

```math
P(n) = \begin{cases}
  \tfrac{1}{2}\, x^2 \left(1 + \tanh(x/\delta)\right) & \texttt{PenaltyGate} = \texttt{Tanh} \\[1ex]
  x^2\, S(y), \quad y = x/\delta \text{ clamped to } [0, 1] & \texttt{Smoothstep}\text{: 0 up to } n = 1,\ x^2 \text{ from } n = 1 + \delta \\[1ex]
  \dfrac{\max(x, 0)^3}{\max(x, 0) + \delta} & \texttt{CubicHinge}\text{: 0 up to } n = 1
\end{cases}
```

with $r_s$ = `SwitchCutoff`, $w$ = `SwitchWidth`, $\lambda$ =
`CoordinationStrength` and $\delta$ = `PenaltyWidth`: $s = 1$ below
$r_s - w$ and $s = 0$ beyond $r_s$.

Only what cannot be built is refused (the extrema out of order, a
cut-off not beyond `Sigma`, a `SwitchCutoff` beyond `Cutoff`,
non-positive sizes). A potential with extra
extrema, a barrier below a well, a curvature that bends a segment back
or a bond the switch does not count fully is legal: the run starts and
prints a `Warning Kick !!!` per issue (the positions of the extra
extrema included), and it is up to the user to stop it. A Kick run is
single component; its initial configuration places separated monomers and
dimers (the ideal monomer-dimer equilibrium, or `InitialDimerFraction`).
[kick-coordination.md](kick-coordination.md) explains how the Monte
Carlo moves update the coordination numbers and the penalty energy.

#### Rigid molecules

A component with `Sites` is a rigid linear molecule of two massive
sites, a core at $\mathbf r$ and a patch at $\mathbf p = \mathbf r +
\mathbf d$ held at $|\mathbf d| = a$ (`CorePatchDistance`). Both sites
move by Newton's law under their site forces; the bond is a holonomic
constraint solved by RATTLE (closed form, one square root per molecule
and step). There is no rotational equation of motion: the rotations
are the relative motion of the two sites. The kinetic energy counts
$5N - 3$ degrees of freedom; the SVR thermostat of NVT acts on all of
them.

**Site masses and inertia.** With $m = m_c + m_p$ the centre of mass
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

The pair potential is the `Anchor` potential (the NO2 dimerisation
model): a Lennard-Jones interaction of the cores whose size and depth
switch from `Sigma`, `Epsilon` to `BondedSize`, `BondDepth` as the two
patches meet ($s = |\mathbf p_j - \mathbf p_i|$ below the switch
intervals), cut at the core distance `Cutoff`. Its patch distance $a$
is `Sites.CorePatchDistance`, the one source of the bond length. The
NO2 baseline in reduced units is $a = 0.325$, $k_0 = 0.5906$, $\delta
= 26.975$, the switches $[0.005397, 0.55]$ (size) and $[0.005397,
0.072561]$ (depth), $r_c = 2.5$, with $\sigma = 3.727$ A and
$\epsilon = 262.17$ K ([examples/md-nve-anchor-no2.json](examples/md-nve-anchor-no2.json)).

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
the same mean and the same Green-Kubo integral; the site pressure takes
the RATTLE multipliers of the end of the step and scatters about the
molecular one by $O(\Delta t)$. The molecular pressure is the one to
use; `Sampling.Viscosity` correlates its tensor (the smoother of the
two, with no constraint forces in it; the same viscosity).
`Sampling.Diffusion` follows the unwrapped centres of mass (built from
the cores and their image counts, as the clusters sampler builds
them), `Sampling.VelocityAutocorrelation` their velocities. The `samples` and `averages` tables add the translational ($3N -
3$) and the rotational ($2N$) temperature; every energy and the virial
are per molecule. The trajectory and the final coordinates hold the
cores (the component name), then the patches (`X`); `output.h5` holds
the cores with the bond vectors and the patch velocities, which a
restart reads back.

`Sampling.Clusters` samples the molecules by their cores, with every
table it writes for point particles: two molecules are bonded when
their cores lie closer than `BondCutoff` (the example: 2.6089 A, 0.70
sigma, with `Lifetime` and `FractionCorrelation`). The bonds are
searched in the half list of the cores of the force pass, so
`BondCutoff` (and `MonomerCutoff` when used) must lie within the anchor
`Cutoff`; the state-gated displacements of `Diffusion` follow the
molecular centres of mass ([cluster-sampling.md](cluster-sampling.md)).

#### The heat current of rigid molecules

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

### NEMD

`"Nemd": { "NumberOfSlabs": 20, "MullerPlathe": { "ExchangeFrequency": 20 } }`
(or `"MullerPlatheThermal": { "ExchangeFrequency": 20 }`, `"eHEX": {
"HeatRate": 0.5 }` or `"eHEX/a": { "HeatRate": 0.5 }` in place of the
`MullerPlathe` block)
in a `Systems` entry cuts that box into slabs along `GradientAxis` (z
by default), slab 0 the source and slab `NumberOfSlabs / 2` the sink,
and drives a flux between them through both halves of the (periodic)
box. Exactly one method block:

| Key | Default | Meaning |
|-----|---------|---------|
| `NumberOfSlabs` | 20 | even, at least 6 |
| `GradientAxis` | `z` | the axis the slabs cut and the gradient runs along: `x`, `y` or `z`; the longest box edge |
| `ProfileFrequency` | 1 | time steps between two samples of the profile (`Nevery` of LAMMPS `fix ave/chunk`), at most `NumberOfCycles` |
| `MullerPlathe.ExchangeFrequency` | required | the shear viscosity: time steps between two momentum exchanges, at most `NumberOfCycles` |
| `MullerPlathe.MomentumComponent` | `x` | the momentum component exchanged: `x`, `y` or `z`, not the `GradientAxis` |
| `MullerPlathe.ShadowEnergyCorrection` | `false` | give back the shadow-energy change of every swap (the velocities relative to each slab's flow scaled by one factor): no energy drift under velocity Verlet; off, the method of Müller-Plathe and LAMMPS `fix viscosity` |
| `MullerPlathe.SwapPlacement` | `End` | where in the time step the swap acts: `End` (after it, as Müller-Plathe and LAMMPS), `Middle` (in the middle of the drift: the drift reversed and halved) or `Staggered` (one swap in three at the end, two in the middle: no mean drift) |
| `MullerPlatheThermal.ExchangeFrequency` | required | the thermal conductivity by Müller-Plathe: time steps between two kinetic-energy exchanges, at most `NumberOfCycles` |
| `MullerPlatheThermal.ShadowEnergyCorrection` | `false` | as for `MullerPlathe`; off, the method of LAMMPS `fix thermal/conductivity` |
| `MullerPlatheThermal.SwapPlacement` | `End` | as for `MullerPlathe` |
| `eHEX.HeatRate` | required | the thermal conductivity, eHEX as in the paper: the heat added to the source and removed from the sink, in K/fs (energies in Kelvin; 1 K/fs = 1.380649e-8 W) |
| `eHEX/a.HeatRate` | required | the same with eHEX/a, as LAMMPS `fix ehex` |

- **Müller-Plathe** (Phys. Rev. E 59, 4894, 1999): every
  `ExchangeFrequency` steps the particle of the source with the largest
  positive vx and the particle of the sink with the most negative vx
  exchange x momentum as an elastic collision, $v' = 2 v_\text{cm} - v$ (exact
  for unequal masses). $\eta = J / \lvert \partial v_x / \partial z \rvert$ with the momentum flux
  $J = P / (2 A t)$ ($P$ the momentum moved, $A = L_x L_y$). Written for the
  defaults: x is `MomentumComponent` and z the `GradientAxis`, A the
  cross-section across it; the profile column is `velocity_<c>_A_per_fs`
  of the component and the slab position `<axis>_A`.
- **Müller-Plathe thermal** (J. Chem. Phys. 106, 6082, 1997): every
  `ExchangeFrequency` steps the particle of the sink with the largest
  kinetic energy and the particle of the source with the smallest collide
  elastically, $v' = 2 v_\text{cm} - v$ in all three components (a swap of the
  two velocities for equal masses), as LAMMPS `fix thermal/conductivity`
  with its slabs mirrored: the source (slab 0) turns hot as with eHEX.
  $\kappa = J / \lvert \partial T / \partial z \rvert$ with $J = E / (2 A t)$ ($E$ the kinetic energy
  moved); the slab temperature $2K / (3n)$, as eHEX/a.
- **The shadow energy of the swaps.** Velocity Verlet conserves
  $H_s = H + \frac{h^2}{12} Q - \frac{h^2}{24} \sum_i F_i^2 / m_i$ with
  $Q = \sum_{ik} \mathbf{v}_i \cdot \nabla_i \nabla_k U \cdot \mathbf{v}_k$, not $H$. A swap keeps $H$ but changes $Q$, so it moves $H_s$ and
  $H$ follows: a linear energy drift of long NVE runs (LAMMPS alike).
  Both Müller-Plathe methods report the summed change per particle
  (`swap_shadow_energy_change_K_per_particle`); `ShadowEnergyCorrection`
  gives it back after every swap. A swap in the middle of the drift
  (`SwapPlacement`) sees velocity Verlet as drift-kick-drift, whose
  shadow Hamiltonian carries $-\frac{h^2}{24} Q$: it moves $H_s$ the other way by
  half as much, so `Staggered` (one swap at the end, two in the middle)
  leaves no mean drift without any extra work. The change of $Q$ is
  summed over the pairs of the two swapped particles with the pair
  potential alone (a coordination penalty is left out), one pass over
  the particles per swap; `Staggered` needs no curvature at all.
- **eHEX and eHEX/a** (Wirnsberger, Frenkel and Dellago, J. Chem.
  Phys. 143, 124104, 2015; arXiv:1507.07081): every step the velocities
  of the source are scaled about their centre of mass to add
  $\mathrm{d}Q = \dot{Q}\, \mathrm{d}t$ ($\dot{Q}$ = `HeatRate`), those of the sink to remove it
  ($v \to v_\text{cm} + \xi (v - v_\text{cm})$, $\xi^2 = 1 + \mathrm{d}Q / K_\text{rel}$, Eqs. 2-3), followed by the position
  correction $r \leftarrow r - \mathrm{d}t^3\, \varepsilon$ (Eq. 20) that removes the energy drift of
  plain HEX. $\kappa = J / \lvert \partial T / \partial z \rvert$ with $J = \dot{Q} / (2 A)$. The two
  versions differ in when the heat is added and in the slab
  temperature:

  | | paper eHEX (Eq. 19) | paper eHEX/a | LAMMPS `fix ehex` | ours `eHEX` | ours `eHEX/a` |
  |---|---|---|---|---|---|
  | heat before the integration (19a) | $\mathrm{d}Q/2$ | none | none | $\mathrm{d}Q/2$ | none |
  | heat after the integration (19f) | $\mathrm{d}Q/2$ | $\mathrm{d}Q$ | $\mathrm{d}Q$ (`end_of_step`) | $\mathrm{d}Q/2$ | $\mathrm{d}Q$ |
  | position correction (19g, full rate) | yes | yes | yes (`hex` keyword: off) | yes | yes |
  | kinetic energy the rescale scales | $K_\text{rel}$ | $K_\text{rel}$ | $K_\text{rel}$ (`Kr`) | $K_\text{rel}$ | $K_\text{rel}$ |
  | slab temperature | Eq. 7: $2 K_\text{rel} / (3n - 3)$ | Eq. 7 | none: the user's `compute` (`ke/atom` averaged by `ave/chunk` gives $2K / (3n)$) | Eq. 7 | $2K / (3n)$ |
  | box temperature | - | - | $3N - 3$ (`thermo temp`) | $3N - 3$ | $3N - 3$ |

  `K_rel` is the kinetic energy relative to the slab's centre of mass
  at each step (its `3n - 3` degrees of freedom), `K` all of it. Every
  version rescales `K_rel`, LAMMPS included; the `3n - 3` of the paper's
  Eq. 7 enters only the measured profile, which `fix ehex` leaves to the
  user (`ke/atom` per particle is the `3n` of `eHEX/a`; the difference
  is a factor `1 - 1/N`, 0.2% for N = 500). LAMMPS `fix ehex` states that it is
  eHEX/a; LAMMPS `fix heat` is HEX/a (the same rescale, no correction).
  Two half rescales with no integration between them are one full
  rescale, so `eHEX` follows the `eHEX/a` trajectory shifted by half a
  heat supply (a test checks this to 1e-9 A): the same heat flow, a
  sample at the end of a step sees the source after `dQ/2` (eHEX) or
  `dQ` (eHEX/a). The paper finds both conserve the energy (at least
  500 and 450 times better than HEX and HEX/a, its Fig. 3).

The method acts in every cycle: the equilibration builds the steady
state (`NumberOfEquilibrationCycles` long enough for the profile to
settle), the production measures. Every method keeps the total energy
(the swaps up to the drift of the shadow energy above) and the total
momentum, so the mean temperature is the one the production starts
with: set it with `MolecularDynamics.EquilibrationThermostat`. That
thermostat holds the lab-frame kinetic energy, flow included, so with
`MullerPlathe` the thermal part, and the production, starts colder by
$m \langle u_x^2 \rangle / (3 k_\mathrm{B})$ (argon with a linear profile: 0.2 K at a peak flow
of 20 m/s, 1.3 K at 50 m/s, 5.3 K at 100 m/s); the thermal methods drive
no flow. The
gradient is a least-squares line through each half of the box without
the source and sink slabs (and without a slab that stayed empty all run,
NaN in `nemd_profile`), the mean of the two magnitudes. Each method
samples only its own profile. `MullerPlathe`: vx, the mass-weighted
(barycentric) velocity of a slab. The three thermal methods: T, the
slab's kinetic temperature summed over the steps, $2 \sum K / \sum n_\text{dof}$ -
with `eHEX` the
paper's Eq. 7 (the kinetic energy relative to the slab's centre of mass
at each step, `3n - 3` degrees of freedom), exact also with the total
momentum fixed; with `eHEX/a` and `MullerPlatheThermal` all of it over
`3n`, as LAMMPS `ke/atom /
(1.5 kB)` averaged by `fix ave/chunk` (the total momentum being fixed, a
factor `1 - 1/N` below the box temperature, 0.2% for N = 500). The box must be longer along the
`GradientAxis` than along the other two edges (`BoxLengths`, or the box
of the restart file): a cubic box stops with `Error Nemd !!!` (LAMMPS
uses a gradient edge twice the others, Lz = 2 Lx = 2 Ly).

A restart (`RestartFile`) carries the positions and the velocities, so
the flow or the temperature profile of the run that wrote it: with
`NumberOfEquilibrationCycles` 0 the steady state continues at once. The
flux, the profile, the logged shadow-energy change and the swap schedule
(`ExchangeFrequency` counts the cycles of the run) start anew with every
run, and the `Staggered` pattern starts again with a swap at the end, in
every run and in each of its two stages: at most one swap per stage
stays unpaired. A restart never holds a state from inside a time step
(a swap in the middle of the drift ends with its step). Tested: 240 time
steps in one run, or 120 and 120 more from its `output.h5`, end at the
same coordinates for the corrected, the staggered and the thermal swaps,
and the logged changes of the two parts add up.

### The outputs

The `Output` block (absent: its defaults, no samples tables and no
trajectory). A table or the trajectory is written when its block is
present; `{}` takes the defaults:

```json
"Output": {
  "Format": "Both",
  "PrintFrequency": 10000,
  "FinalCoordinateFile": "coordnew.xyz",
  "EquilibrationSamples": { "Frequency": 1 },
  "ProductionSamples": { "Frequency": 1 },
  "Trajectory": { "Frequency": 1, "File": "traject.xyz", "Unwrapped": true }
}
```

| Key | Default | Output |
|-----|---------|--------|
| `Format` | `Both` | `CSV` (the CSV and movie files), `HDF5` (`output.h5`) or `Both` |
| `PrintFrequency` | 10000 | stdout: the block averages of density, energy and pressure (Gibbs: and particles per box), one line per N cycles of each stage after the line of its cycle 0 |
| `FinalCoordinateFile` | `coordnew.xyz` | the final coordinates, named like `RestartFile` (molecular dynamics: an extended XYZ adds the `velocities:R:3` column a restart reads back; a PDB cannot). A PDB has fixed columns: component names of at most 4 characters (longer ones stop the run at the start), the element left blank for names of 3 or 4, and coordinates from -999.999 to 9999.999 A (an unwrapped trajectory that drifts beyond stops the run with its final state: use `.xyz` or `Unwrapped` false) |
| `EquilibrationSamples.Frequency` | off, 1 | `samples.equilibration`: one row every N equilibration cycles, from cycle 0 (the initial state) |
| `ProductionSamples.Frequency` | off, 1 | `samples.production`: one row every N production cycles, from cycle 0 (the state the equilibration left) |
| `Trajectory.Frequency`, `File`, `Unwrapped` | off, 1, `traject.xyz`, `true` | the movie file (per box with `_1`/`_2` in Gibbs; unwrapped positions, position + L x image) and the `trajectory` group of each stage in `output.h5`; every N cycles of each stage |

The `Sampling` block: a sampler runs when its block is present (`{}`
takes its defaults); the averages always run:

```json
"Sampling": {
  "Averages": { "Frequency": 1 },
  "Widom": { "Frequency": 1 },
  "Radial": { "Frequency": 1 },
  "RadialLong": { "Frequency": 1 },
  "DensityHistogram": { "Frequency": 1 },
  "Diffusion": { "Frequency": 1, "OrderNBlocks": 10, "OrderNBlockElements": 10 },
  "Viscosity": { "Frequency": 1, "OrderNBlocks": 10, "OrderNBlockElements": 10 },
  "KickStates": { "Frequency": 1, "Methods": ["Hard", "Coordination", "StableStates"], "Lifetime": false, "Diffusion": false, "Correlator": "OrderN" },
  "Clusters": { "Frequency": 1, "BondCutoff": 2.6089, "MaxClusterSize": 4, "Lifetime": false, "Diffusion": false, "FractionCorrelation": false, "Correlator": "OrderN" }
}
```

| Block | Default | Output |
|-------|---------|--------|
| `Averages` | always, 1 | `averages`: energy, virial, pressure, density, volume, particles per box |
| `Widom` | off, 1 | `widom`: the chemical potential per component with the weights of Brick-CFCMC (an insertion weighs $e^{-\beta \Delta U}$, every sample 1), $\mu = \mu_\text{ideal} + \mu_\text{excess}$, $\mu_\text{ideal} = kT \ln \langle N/V \rangle$ and $\mu_\text{excess} = -kT \ln \langle e^{-\beta \Delta U} \rangle$ (zero for an ideal gas); this split is a convention: the textbook form (Frenkel and Smit) $\mu = -kT \ln \langle \frac{V}{N+1} e^{-\beta \Delta U} \rangle$ averages the volume and the weight together and differs by about $kT/N$ per box (from $N$ against $N+1$, and in NPT and Gibbs also from the fluctuating volume and particle number), so the two agree within the error bar for hundreds of particles but may differ by a few 0.01 kT in a vapour box of about 50; a box that never holds the component has $\mu_\text{ideal} = \mu = -\infty$; every component needs a particle in the run; MonteCarlo or NVT molecular dynamics only (an NVE or NEMD run sits at its own temperature, not at `ExternalTemperature`) |
| `Radial` | off, 1 | `radial`: g(r) of box 1 up to the largest cut-off |
| `RadialLong` | off, 1 | `radial_long`: g(r) of box 1 up to half the box (fixed boxes: NVT, NVE) |
| `DensityHistogram` | off, 1 | `density_histogram` of every box (NPT, Gibbs) |
| `Diffusion` | off, 1 | `diffusion`: the order-n mean squared displacements of self-diffusion and the Onsager coefficients of box 1 (molecular dynamics without `Nemd`, whose flow or temperature gradient the displacements would hold); one sample every N time steps, the shortest lag; `OrderNBlocks` and `OrderNBlockElements` (10, 10; at least 2 elements): lags from 1 to `OrderNBlockElements^OrderNBlocks` samples, with `OrderNBlocks x OrderNBlockElements` stored positions per particle |
| `VelocityAutocorrelation` | off, 1 | `velocity_autocorrelation`: the velocity autocorrelation of box 1 per component and its running Green-Kubo integral `D(t) = 1/3 int_0^t C dt'` (molecular dynamics without `Nemd`; rigid molecules: the centre-of-mass velocities), the independent check of the Einstein slope of `Diffusion`; one sample every N time steps, the shortest lag and the step of the integral; `MaxLag` (1000) samples, an origin every `OriginInterval` (10) samples |
| `Viscosity` | off, 1 | `viscosity`: the shear viscosity of box 1 from the Einstein-Helfand relation, the order-n mean squared Helfand moments (time integrals) of the five shear stresses `Pxy, Pxz, Pyz, (Pxx - Pyy) / 2, (Pyy - Pzz) / 2` (molecular dynamics without `Nemd` and without a Kick potential, whose coordination penalty has no virial tensor; rigid molecules take the molecular pressure tensor); one sample every N time steps, the shortest lag and the step of the trapezoidal time integral, so keep it well below the decay of the stress correlation (some 100 fs in a simple liquid); `OrderNBlocks` and `OrderNBlockElements` as for `Diffusion`. Every sample of point particles takes a pass over the pairs for the pressure tensor |
| `ThermalConductivity` | off, 1 | `thermal_conductivity`: the thermal conductivity of box 1 from the order-n mean squared Helfand moments of the three components of the heat current (molecular dynamics of one component without `Nemd` and without a Kick potential; rigid molecules take the molecular heat current, see [heat current](#the-heat-current-of-rigid-molecules)); sampling as `Viscosity` (the heat current decorrelates within some 100 fs to 1 ps in a liquid); every sample takes a pass over the pairs; prefer NVE production, the thermostat acts on the energy |
| `KickStates` | off, 1 | `kick_states`: the monomers and dimers of every box of a Kick run, by each of `Methods` (default all): `Hard` (one neighbor within `BondCutoff`, default the barrier top `r_h`, which has only this particle), `Coordination` (dimers `sum_i min(n_i, 1) / 2`) and `StableStates` (stable dimers below `DimerCutoff`, default `SwitchCutoff - SwitchWidth`, with no other neighbor within `MonomerCutoff`, default `SwitchCutoff`; stable monomers with none; the rest unassigned); every cut-off within `SwitchCutoff` (the classification walks the coordination list on the sample steps). `Lifetime` (molecular dynamics, off): `kick_lifetime` of box 1; `Diffusion` (molecular dynamics without `Nemd`, off; Hard and StableStates): `kick_diffusion` of box 1; `Correlator` of both `OrderN` (lags from 1 to `OrderNBlockElements^OrderNBlocks` samples, 10 and 10) or `Linear` (every lag up to `MaxLag` samples, 1000, an origin every `OriginInterval` samples, 10) |
| `Clusters` | off, 1 | `clusters`: the bonded clusters of every box, whatever the potential ([cluster-sampling.md](cluster-sampling.md)): two molecules whose cores lie closer than `BondCutoff` (2.6089 A, 0.70 sigma of NO2; within the largest pair cut-off) are bonded, the connected components are the clusters, counted by size up to `MaxClusterSize` (4, the larger ones with it); `cluster_bond_lengths`: the bond-length histogram of box 1 (`BondLengthBins`, 100). Molecular dynamics, box 1: `Lifetime` (off): `cluster_lifetime` and `cluster_events` by the hard cut-off and by stable states (`DimerCutoff`, default `BondCutoff`; `MonomerCutoff`, default 1.2 `BondCutoff`); `Diffusion` (off, not with `Nemd`): `cluster_diffusion`; `FractionCorrelation` (off): `cluster_fraction_correlation`; `Correlator` and its keys as in `KickStates` |

A run has two stages, the equilibration and the production; each counts
its cycles from 0 and writes its own files, `<name>.equilibration.csv`
and `<name>.production.csv` (the `equilibration/<name>` and
`production/<name>` groups of `output.h5`). The samplers and the NEMD
sample each stage on its own, every `Frequency`-th cycle of it. A frequency above the number of
production cycles is an error (the sampler would never sample); an
equilibration shorter than a frequency writes no equilibration table of
that sampler.

`input.schema.json` (JSON Schema, generated from the input structs)
gives editors completion and checks; `.vscode/settings.json` links it to
`input.json` and `examples/*.json`. After changing an input struct:
`cargo test write_input_schema -- --ignored`.

## Outputs

| File | Content |
|------|---------|
| `samples.<stage>.csv` | per row: `cycle`, then per box `density_box<k>_kg_per_m3` (the mass density), `potential_energy_per_particle_box<k>_K`, then (MD) `kinetic_energy_per_particle_box<k>_K`, `total_energy_per_particle_box<k>_K` and `conserved_energy_per_particle_box<k>_K`, then `virial_per_particle_box<k>_K`, `pressure_box<k>_Pa`, then (MD) `temperature_box<k>_K` (and `coordination_box<k>` for Kick) |
| `averages.<stage>.csv`, `widom.<stage>.csv` | block averages: per box a `mean` and a `std` row (`statistic`, `box`, `potential_energy_per_particle_K`, `virial_per_particle_K`, `pressure_Pa`, `density_kg_per_m3`, `volume_A3`, `particles`, then (Kick) `coordination` (the mean per particle), then (MD) `kinetic_energy_per_particle_K`, `total_energy_per_particle_K`, `conserved_energy_per_particle_K` and `temperature_K`, and `particles_<name>`; `mu_<name>_K`, `mu_excess_<name>_K`, `mu_ideal_<name>_K`) |
| `coordination.production.csv` | Kick: one row per particle at the end of the run - `box`, `particle` (1-based, the order of the final state), `coordination_running` (the running count), `coordination_full` (a full recount), `coordination_diff` (running - full) |
| `radial.<stage>.csv`, `radial_long.<stage>.csv` | `r_A` (bin centre), `g`; none when box 1 never held two particles |
| `density_histogram.<stage>.csv` | `density_kg_per_m3` (bin centre; bins of 2.5 kg/m^3 up to 5000), `probability_box<k>` |
| `kick_states.<stage>.csv` | two rows per box, `statistic` `mean` and `std`: `box`, `particles`, per method `<method>_monomers`, `<method>_dimers`, `hard_other` / `stable_unassigned` (the particles in neither state) and `<method>_dimer_fraction` (`2 dimers / particles`); methods `hard`, `coordination`, `stable` |
| `kick_lifetime.<stage>.csv` | one row per lag: `time_fs`, `correlations` (the time origins), the correlation functions of the dimers of an origin, 1 at lag 0: `hard_intermittent` (still the same Hard dimer), `hard_continuous` (the same Hard dimer at every sample in between), `coordination` (`<w(0) w(t)> / <w(0)^2>`, `w` the switch of the origin's strongest pair) and `stable_states` (not yet absorbed in another stable state); the lifetime is the integral, e.g. of a fit to decaying exponentials |
| `kick_diffusion.<stage>.csv` | one row per lag: `time_fs`, `correlations` (the time origins), per method (`hard`, `stable`) `<method>_msd_monomer_A2` (the monomers of an origin that stayed monomers throughout, `abs(dr)^2` of their unwrapped lattice points, exact), `<method>_monomers` (those contributions per origin), and `<method>_msd_dimer_A2`, `<method>_dimers` for the centres of mass of the dimers that stayed the same dimer; `D = slope / 6`; at lags beyond a state's lifetime only its long-lived members remain (the contributions show how many) |
| `clusters.<stage>.csv`, `cluster_bond_lengths.<stage>.csv`, `cluster_lifetime.<stage>.csv`, `cluster_events.<stage>.csv`, `cluster_diffusion.<stage>.csv`, `cluster_fraction_correlation.<stage>.csv` | the `Clusters` sampler: see [cluster-sampling.md](cluster-sampling.md) |
| `diffusion.<stage>.csv` | one row per lag, shortest first: `time_fs`, `correlations` (the time origins averaged over), per component `msd_<name>_A2` (`<sum over its particles of abs(dr)^2> / N_name`), per component pair `onsager_<a>_<b>_A2` (`<(sum_a dr) . (sum_b dr)> / N`); in the diffusive regime `D_name = slope / 6` and `Lambda_ab = slope / 6` (OCTP, Jamali et al. 2018/2019) |
| `viscosity.<stage>.csv` | one row per lag, shortest first: `time_fs`, `correlations`, `einstein_mPa_s_fs` (`V <(G(t) - G(0))^2> / (2 kB T)` averaged over the five shear stresses, `G` the time integral of a stress, `T` the mean temperature of the samples) and the running viscosity `viscosity_mPa_s` (`einstein_mPa_s_fs / time_fs`); the viscosity is the slope of `einstein_mPa_s_fs` in its linear regime, which `viscosity_mPa_s` approaches as `1 / t` (Dubbeldam et al., Mol. Simul. 35, 1084 (2009), as RASPA) |
| `velocity_autocorrelation.<stage>.csv` | one row per lag from 0: `time_fs`, `correlations` (the origins; lag 0: every sample), per component `vacf_<name>_A2_per_fs2` (`<v(t) . v(0)>`) and `diffusion_<name>_A2_per_fs` (the running Green-Kubo integral over 3; 1 A^2/fs = 1e-5 m^2/s), up to the first lag without a correlation |
| `thermal_conductivity.<stage>.csv` | one row per lag, shortest first: `time_fs`, `correlations`, `einstein_W_per_m_K_fs` (`kB <(G(t) - G(0))^2> / (2 V T^2)` averaged over x, y and z, `G` the time integral of the heat current, `T` the mean temperature of the samples) and the running conductivity `thermal_conductivity_W_per_m_K` (that over `time_fs`); the conductivity is the slope of `einstein_W_per_m_K_fs` in its linear regime |
| `nemd_profile.<stage>.csv` | NEMD: one row per slab - `slab`, `z_A` (centre), `particles` (mean), then the method's profile: `velocity_x_A_per_fs` (`MullerPlathe`) or `temperature_K` (`MullerPlatheThermal`, eHEX, eHEX/a) (the time steps of the stage; the equilibration's shows the steady state building) |
| `nemd.<stage>.csv` | NEMD: one row - the flux, the gradients of the two halves and `viscosity_mPa_s` or `thermal_conductivity_W_per_m_K` (the production's also in the stdout section `NEMD`); `MullerPlathe` and `MullerPlatheThermal` also `swap_shadow_energy_change_K_per_particle`, the summed shadow-energy change of the swaps (the energy drift they predict; with `ShadowEnergyCorrection` the energy given back) |
| `traject.xyz` | the movie of the whole run (every `Trajectory.Frequency`-th cycle of each stage); a Gibbs run writes one per box, `traject_1.xyz` and `traject_2.xyz`, each frame with its own box |
| `coordnew.xyz` | the final coordinates, one file per box |
| `output.h5` | the input record and the initial state, then per stage every table at full precision and the trajectory, the state at the end of the equilibration and the final state of every box (the `final_state` group a restart reads back) |

The averages and the chemical potentials are block averages (as in
RASPA3): the samples a stage completed split into 5 consecutive blocks
of nearly equal size (within one part in 20); `mean` is the average over the stage and `std` its
standard error, the standard deviation of the 5 block values over
$\sqrt{5}$ (the chemical potentials per block from that block's
insertions). The blocks form at the end from the samples taken, so a
run that stops early, by a signal or a failed cycle, still reports its
completed cycles in 5 blocks with their uncertainty.

Every column is named the same way in the CSV header, the HDF5 dataset
and the stdout report: lowercase words, the unit last (`pressure_Pa`,
`density_kg_per_m3`; lengths before times, `K_per_A2_fs`). Boxes count
from 1 (`box1`); bins and slabs from 0. The CSV values are rounded to six
decimals (scientific notation with six decimals below 1e-4 and from 1e10), so a
value such as 0.000235 keeps only three significant digits; `output.h5` holds
the exact numbers:

```text
/                         attrs: status (running, then completed, interrupted or failed),
                          status_message (the signal or the error),
                          equilibration_cycles_completed, production_cycles_completed,
                          final_state_cycle (the cycle of final_state, over the whole run)
initial_state             attrs: json (the input record), code_version
  box<k>                  a state: the boxes the run starts from
equilibration
  samples/<column>        the rows of the equilibration, from cycle 0
  averages, widom, radial, radial_long, density_histogram, diffusion, velocity_autocorrelation, viscosity, thermal_conductivity, kick_states, kick_lifetime, kick_diffusion,
  clusters, cluster_bond_lengths, cluster_lifetime, cluster_events, cluster_diffusion, cluster_fraction_correlation,
  nemd_profile, nemd
                          the end-of-stage tables, one dataset per column
  trajectory/box<k>       per frame: cycle (of the stage), box_x_A box_y_A box_z_A, particles;
                          per particle of every frame: x_A y_A z_A image_x image_y image_z species
  final_state/box<k>      a state: the boxes the equilibration ends in
production                the same for the production (plus coordination for Kick), without final_state
final_state               attrs: random_state (the generator state, JSON: the stream a restart continues)
final_state/box<k>        a state: the boxes the run ends in (what a restart reads)

a state:                  attrs: box_length_A [x, y, z], particles; per particle: name,
                          x_A y_A z_A, image_x image_y image_z, species
                          (and vx_A_per_fs vy_A_per_fs vz_A_per_fs in MD)
```

The input record holds the settings the run uses: the input with the
seed it used and the defaults it applied filled in (a switch left at
`false`, such as `TailCorrections`, stays out, as do the samplers and
outputs left off). A setting the run would not use, such as the moves or
the pressure of another ensemble, stops the run at the start, so the
record holds nothing that played no part in the run. It reproduces the
run: write the `json` attribute of `initial_state` to a file and run it.

The row tables and the movie stay open during the run behind buffers;
`output.h5` is created at the start and grows in batches, so a long run
uses bounded memory and a crash keeps everything appended before it.

Every energy of the outputs and the stdout report is per particle: the
potential energy (MonteCarlo and molecular dynamics), and in molecular
dynamics the kinetic, the total (potential plus kinetic) and the
conserved energy. The conserved energy is the total energy plus the
kinetic energy the SVR thermostat removed since the start of the run
(LAMMPS `econserve`): it is the total energy in NVE and stays put in NVT
as well, so its drift is the error of the integration in either
ensemble. An averages column per particle is the summed box total over
the summed particle count, $\langle E \rangle / \langle N \rangle$.

The stdout report has the sections:

- `Input`: the input record, as JSON;
- `Initial State`: first the instruction set the binary was built for
  (`instruction_set`: `x86-64`, `x86-64-v3`, `x86-64-v4`, or the
  architecture elsewhere), then the state;
- `Equilibration` and `Production`, each as the stage runs: the line of
  its cycle 0 (the state the stage starts from), then one line per
  `PrintFrequency` cycles and one for a last partial block - the cycle,
  counted from 0 per stage, then per box the mean density, energy per
  particle (MonteCarlo: the potential energy; MD: the total and the
  conserved energy) and pressure of the observed cycles of the block (MD:
  and the mean temperature; Gibbs: and the mean number of particles);
- `Equilibration Moves`, after the equilibration cycles: attempts,
  acceptance and maximum step of every move and how often its step was
  adjusted (MD: `Equilibration Timesteps`, the time step throughput),
  then per box the rebuilds of its pair list (`list_rebuilds_box<k>`, as
  LAMMPS reports its `Neighbor list builds`; 0 in a box under twice the
  list radius, which keeps no list);
- `NEMD`: the flux, the gradients and the transport coefficient;
- `Averages`: per box `mean +/- std` of the production averages and chemical potentials;
- `Moves`: the same as `Equilibration Moves` for the production cycles, whose
  counts start at zero (MD: `Timesteps`);
- `Final State` (MD: with the kinetic energy, the temperature and the
  total energy);
- `Energy Check`: the running energy, virial and coordination against
  full recomputations (MD: and the kinetic state);
- `Status`: `completed`, `interrupted` or `failed`, the signal or the
  error, the cycles completed per stage and the cycle of the final state.

A run that stops early reports `Stopped` when it stops, its
`Equilibration Moves` (MD: `Equilibration Timesteps`) section there when it
stops inside the equilibration,
and the sections of the stages it reached.

## Units

RASPA3 units: Angstrom, amu, Kelvin; energies in Kelvin ($E / k_\mathrm{B}$), so
the Metropolis factor is $e^{-\Delta U / T}$. Pressures are Pascal outside
and K/Å³ inside, where $PV$ is an energy.

The virial $W$ (pair plus coordination) is an energy, in Kelvin. The
pressure is the ideal gas plus the virial term, $P = NkT/V + W/(3V)$,
written in Pascal; molecular dynamics takes $T$ from the
velocities (the kinetic term $2 E_\text{kin} / (3V)$ in place of $NkT/V$).
The reported temperature of molecular dynamics is $2 E_\text{kin} / (3N - 3)$:
the total momentum is zero and conserved, which takes three degrees of
freedom. The SVR thermostat draws its kinetic energy from the
canonical distribution of the same `3N - 3` degrees of freedom; the
energy it removes is added to the potential plus kinetic energy, the
conserved energy the blow-up check holds in NVT as in NVE.

Molecular dynamics: time in fs, velocities in Angstrom/fs, forces in
Kelvin/Angstrom, the kinetic energy in Kelvin (`units::kinetic_kelvin`,
`units::acceleration`, `units::thermal_velocity` convert).

## Testing

```sh
cargo test --all-features        # everything (the pre-push hook), about 30 s
cargo test --test e2e            # the binary on JSON inputs
cargo test --test memory -- --nocapture   # allocations per move, leaks, peak memory
```

The physics checks, each against an exact or textbook result rather
than a stored number:

- *Thermodynamics of the potentials.* The virial of a box is minus
  `3V dU/dV`, a finite difference of the energy under a uniform
  rescale, for every potential, the Kick coordination penalty and an
  argon-xenon mixture (Allen and Tildesley, Sec. 2.4). The tail
  corrections of a Lennard-Jones mixture are the textbook integrals
  (Allen and Tildesley, Eqs. 2.143-2.144), also for one particle added.
- *Statistical mechanics of the sampling.* Every move samples the
  Boltzmann distribution of two particles, `P(r) ~ r^2 exp(-beta
  U(r))`. A dilute Lennard-Jones gas (T* = 2, rho* = 0.04) gives the
  energy and the compressibility of the virial expansion to second
  order in the density, with $B_2$ and $B_3$ computed from the code's own
  pair energy ($B_3$ from the bipolar-coordinate integral, checked on
  hard spheres; McQuarrie, Ch. 12). The Widom insertions there give
  $\beta \mu_\text{ex} = 2 B_2 \rho + \tfrac{3}{2} B_3 \rho^2$. The ideal-gas limits: the NPT
  volume, the Gibbs splits, Widom and $g(r) = 1$.
- *Dynamics.* Velocity Verlet conserves the energy for every potential
  with forces and a mixture, with an error second order in the time
  step (twice the step, four times the fluctuation), and reversing the
  velocities retraces the trajectory to 1e-9 A. The SVR thermostat gives
  the canonical kinetic-energy distribution. In a binary mixture the
  conserved momentum ties the Onsager coefficients, `m_A^2 L_AA = m_B^2
  L_BB = -m_A m_B L_AB` (Krishna and Wesselingh, 1997).

The unit tests sit next to the code of every module: each potential
against its textbook formula and the gradient of its energy, every
move's acceptance rule and its running energy against a full
recomputation, every sampler's table against values computed by hand,
and the neighbor lists against brute force at every walk level.
`tests/e2e/` runs the binary on JSON inputs - every ensemble and
potential, molecular dynamics and NEMD, restarts, signals, the output
switches and formats, bad input and every input of `examples/`
(shortened); a passing test removes its run folder from `target/tmp`, a
failing one keeps it. The unit tests remove every file they write. `tests/memory.rs` checks the
allocations per move and the leaks.

## Benchmarking

```sh
cargo bench --bench mc                      # every move, sampler and energy
cargo bench --bench mc -- translation       # a filter
cargo bench -- --test                       # one smoke iteration each
```

`benches/mc.rs` names every benchmark `<operation>/<potential>/<N>`:
argon at liquid density (1024, 2048 particles; 256 in a 40 A box where
the Verlet list is on) and KickMorse. The energies: `epart` (full scan
and on the walks), `epart_old_new` (the fused old and trial probe of a
translation), `etot` (full scan and on the walks), `rebuild`. The moves:
`translation_sweep`, `regrow_sweep`, `hybrid_mc` (Lennard-Jones only),
`volume_change`, `gibbs_volume_change`, `gibbs_swap`. The samplers:
`averages`, `widom`, `radial`, `radial_long`, `density_histogram`. The
molecular dynamics benchmarks `forces` (one force pass),
`nve_verlet_step` (one 1 fs step) and `nvt_svr_step` (the step and the
SVR thermostat) run Lennard-Jones, Wang-Frenkel and Morse argon and an
argon-xenon mixture. `benches/anchor.rs` times the anchor pair kernel
alone, `benches/anchor_md.rs` (`cargo bench --bench anchor_md`) one
force pass and one RATTLE step of 256 and 2048 rigid NO2 molecules at
$\rho^* = 0.4$, per element one pair of cores within the cut-off.
With `--features profiling` the binary writes `flamegraph.svg` of every
run (`cargo run --release --features profiling`).

## Lints and hooks

`cargo clippy-all` runs clippy's pedantic group on every target with
every feature. The hooks in `.cargo-husky/hooks/` are installed when the
`cargo-husky` dev-dependency builds (the first `cargo test`): pre-commit
requires `cargo fmt --check` and `cargo clippy-all -- -D warnings` and
stages nothing; pre-push runs
`cargo test --all-features`.

`cargo doc --no-deps` builds the API reference with this
README as its front page.

## Code layout

```text
src/
├── lib.rs             the crate root: the module table, the lints, this README as the cargo doc front page
├── main.rs            the binary: input.json -> simulation::run
├── simulation/        the run (mc.f): mod.rs setup and cycles, init.rs initial configuration (init.f), molecular.rs the run of rigid molecules, report.rs stdout, status.rs how a run ends (completed, interrupted, failed) and the stop requests
├── input/             input.json: mod.rs keys and validation, enums.rs enumerated values, forcefield.rs potentials, tests.rs
├── system/            the state: Ensemble, System, Particle/Component, SimulationBox; testing.rs fixtures
├── potentials/        one module per potential: parameters + precomputed kernel
├── coordination/      the coordination penalty of the Kick potentials
├── neighbors/         Verlet lists, cell grid, every pair walk (walk.rs), maintenance.rs, tests.rs
├── energy/            epart.rs one particle (epart.f), etot.rs one box (etot.f), forces.rs the forces of a box (MD)
├── md/                molecular dynamics: nve_verlet.rs the NVE velocity-Verlet integrator and its split step (a swap in the middle of the drift); nvt_svr.rs the SVR thermostat (NVT); kinetic.rs the kinetic energy, its degrees of freedom (3N - 3; rigid molecules 5N - 3), the temperature and the pressure; molecules.rs the rigid two-site molecules (core and patch); rattle.rs their constrained NVE step (RATTLE, closed-form constraint solves); anchor_forces.rs their force pass (anchor potential, half list of the cores, which the clusters sampler reuses, virials); pressure.rs their molecular and site pressures; heat_current.rs the heat current of both (the derivation for the rigid molecules)
├── moves/             one file per move (hybrid_mc.rs the hybrid MC/MD move, regrow.rs the regrow); accept.rs the Metropolis test (accept.f)
├── sampling/          the samplers of every run: averages, widom, radial (blocks: the block averages); mc/ the Monte Carlo only ones: density_histogram; emd/ equilibrium MD: order_n.rs the multiple-window order-n correlator, diffusion.rs the self-diffusion and Onsager MSDs (particles or centres of mass), vacf.rs the velocity autocorrelation, helfand.rs the Helfand moments of a current, viscosity.rs those of the shear stresses, thermal_conductivity.rs those of the heat current; clusters/ the bonded clusters of any potential: graph.rs the bond graph, union_find.rs the clusters, sites.rs what it reads (the point particles, or the cores of rigid molecules through the core list), states.rs the monomer and dimer labels, commitment.rs the committed states and events, correlator.rs order-n or linear origins, lifetime.rs the lifetime correlation functions, diffusion.rs the state-gated displacements, fraction.rs the dimer-fraction relaxation; kick/ the Kick monomers and dimers (on the clusters machinery): states.rs the classification, lifetime.rs the lifetime correlation functions; nemd/ reverse NEMD: mod.rs slabs, profile and gradient fit, muller_plathe.rs (the momentum and the kinetic-energy exchange, the shadow-energy change of a swap and its correction), ehex.rs (the heat exchange)
├── io/                coords.rs coordinate files, h5.rs the restart from output.h5, table.rs tables, output.rs the files of a run
├── random.rs          select_int (selectint.f), Ensemble::random, standard_normal (Box-Muller)
└── units.rs           units and their conversions
tests/                 e2e/ (main.rs and one module per topic), memory.rs
benches/               mc.rs
examples/              example inputs and their README
kick-coordination.md   how the Monte Carlo moves keep the Kick coordination numbers
kick-dimer-sampling.md the Kick monomer and dimer samplers (`Sampling.KickStates`)
cluster-sampling.md    the bonded clusters of any potential (`Sampling.Clusters`)
kick-potential.html    the Kick potential and its input keys, interactive (open in a browser): tune the dimerisation, KickSum and KickScaled (page only)
BUGGS.md               open scientific, statistical-mechanical and Kick implementation issues
.vscode/settings.json  input.schema.json for input.json and examples/*.json in the editor
input.schema.json      the JSON Schema of input.json (generated, see the input reference)
.cargo/config.toml     the `cargo clippy-all` alias, the native-CPU build
.cargo-husky/hooks/    the pre-commit and pre-push hooks
scripts/               build-portable.sh and mc-launcher: one binary per x86-64 level and the `mc` that picks it
```

## Design

- **State.** One `System` per box holds its particles (a store with one
  array per property: position, velocity, image, mass, species,
  coordination, force), its running energy, its forces (MD), its neighbor
  lists and the moves within it; the `Ensemble` holds the boxes, the
  components, the temperature, the RNG, whether the run is molecular
  dynamics and the moves between boxes.
- **Potentials.** Every potential is a parameter struct and a
  precomputed kernel with `virial_energy(r2)` and
  `forces_virial_energy(r2)`; the Kick kernel reuses the unshifted Morse
  or a Wang-Frenkel kernel as its bond well (KickQuintic: the `QuinticWell` kernel)
  and a Wang-Frenkel kernel as its dispersion well; a table of kernels per
  species pair (Lorentz-Berthelot) feeds the pair loops. The Kick
  coordination penalty adds its forces in a second pass over the shorter
  coordination list (`System::coordination_forces`: the counts, then the
  forces with every `P'(n)` known).
- **Molecular dynamics.** One velocity-Verlet step per cycle: the half
  kick, the drift (wrapped, the images counting the crossings), one
  force pass over the pair walk (which also refreshes the running
  energy and virial), the second half kick. The neighbor lists hold
  the pairs within the cut-off plus a skin (`NeighborList.Skin`, 2 Å) and rebuild once a
  particle is half the skin away from its position at the last rebuild
  (its net displacement). They are half lists, every pair once (the
  force pass applies it to both), built from a half stencil as LAMMPS
  `half/bin/newton`: the own cell and the forward half of the others, so
  the rebuild visits every pair once and the cells decide which of the
  two lists holds it. Monte Carlo keeps full lists. A run whose conserved
  energy drifts from its start by more than kT per particle has blown
  up (far too large a time step) and stops with `Error TimeStep !!!`;
  the check runs at the observed cycles.
- **NEMD.** The Müller-Plathe exchanges and `eHEX/a` act once per time
  step, after the integrator (as LAMMPS applies `fix viscosity`, `fix
  thermal/conductivity` and `fix ehex` at the end of a step); `eHEX`
  adds half its heat before the integrator as well (the paper's Eq. 19a,
  no correction there). With `SwapPlacement` `Middle` or `Staggered` a
  Müller-Plathe swap acts inside the step instead: half kick, half
  drift, the swap, half drift, forces, half kick
  (`nve_verlet_step_split`; every other step keeps the fused kick and
  drift). The profile is
  sampled after the step, every `ProfileFrequency`-th. The eHEX position
  correction moves particles by O(dt^3) after the step's force pass,
  which the next step's pass absorbs (the run's last step gets one
  extra pass); an observed cycle recounts the energy of the corrected
  positions, the forces left alone. That recount is a second pair pass:
  with the averages every cycle (the default) eHEX took 64-70% longer
  per step than Müller-Plathe in the 8000-atom LJ runs of
  `runs/NEMD_10ns` on hal, so sample them as rarely as the output needs
  (`Sampling.Averages.Frequency`). eHEX needs at least two particles
  in the source and the sink slab, checked at the start and at every
  exchange. `MullerPlathe`, `eHEX` and `eHEX/a` were validated against
  LAMMPS 29Aug2024 (`fix viscosity`, `fix ehex`) on the 8000-atom LJ
  fluid at (rho*,
  T*) = (0.6, 1.35) and (0.8442, 0.722), 10 ns and three seeds per run,
  the same estimator (`runs/NEMD_10ns` and `runs/NEMD_10ns_sampling` on
  hal): kappa* within 0.7% and eta* within 0.5% of LAMMPS, inside one
  standard deviation; `runs/NEMD` holds the first, shorter validation.
  `MullerPlatheThermal` was validated against LAMMPS `fix
  thermal/conductivity` on 8000-atom Wang-Frenkel and LJ fluids
  (`runs/MP_drift_WF` on hal): kappa within 0.7% of LAMMPS, and the
  energy drift of the swaps of both exchanges within 5% of LAMMPS at the
  liquid and supercritical states. `ShadowEnergyCorrection` and
  `Staggered` remove that drift and leave eta and kappa unchanged within
  the scatter of the seeds.
- **Hybrid move.** Fresh Boltzmann velocities every trial make the
  proposal symmetric, so the rule is plain Metropolis on the total
  energy, $e^{-\beta (H_\text{new} - H_\text{old})}$. RASPA3's `hybridmc.cpp` uses
  $e^{-\beta \lvert H_\text{new} - H_\text{old} \rvert}$ instead, which is biased: it rejects
  energy-lowering trajectories as if they raised the energy (a pair
  distribution off by 10-20 sigma at large time steps, against
  1.5 sigma with this rule).
- **Neighbor walks.** Every computation over the neighbors of a
  position or over all pairs is a kernel handed to the walks of
  `src/neighbors/walk.rs`: the Verlet list, the cell-grid stencil or the
  full scan, whichever is valid and pays (capped by `NeighborList.MaxWalkLevel`). The
  lists are derived state: a skin keeps them valid across trial moves,
  accepted moves and volume changes spend its budget, Gibbs swaps
  update the grid in O(1), and a list whose sphere covers too
  much of the box is not built. The start and end energy checks use the
  full scan.
- **Positions.** A position is stored as a 64-bit fixed-point fraction
  of each box edge (2^64 lattice points per edge, finer than `f64`), so
  it always lies in the primary box: a time step wraps by the overflow
  of the integer addition, and every distance between two particles (or
  a particle and a probe) takes the minimum image as their wrapping
  difference read as signed, both without a branch (as
  MINT32, T.-S. Lee, J. Chem. Inf. Model. 66, 4645 (2026),
  [doi:10.1021/acs.jcim.5c03063](https://doi.org/10.1021/acs.jcim.5c03063),
  with 32 bits on GPUs); 32 bits were not measurably faster here. A
  volume move keeps the fractions, so the positions scale with the box
  exactly. Every particle counts its box crossings (`image`), so
  the unwrapped trajectory is exact.
- **Random numbers.** MT19937 (the default `RandomGenerator`) replaces
  the FORTRAN generators with the same draw order (and the ten initial
  draws of `ran_uniform.f`), so a seed reproduces a run. Each uniform
  number is one 32-bit draw, $(x + 0.5) / 2^{32}$ (`genrand_real3`), in
  $(0, 1)$: never 0 or 1, and $2^{-33}$ above the FORTRAN `genrand_real2`.
  `output.h5` keeps the generator state with its final state (the
  Mersenne Twisters the outputs they have ahead, which `recover`
  rebuilds them from), and a restart from it continues the stream.
- **Sampling.** Once per cycle - max(20, N) trial moves (RASPA), not
  after every move (`mc.f`), or one MD time step.

## TODO

- SIMD for the pair loops (the full scans and the list gather).
- Parallel sampling (radial, Widom) with rayon: random numbers drawn
  serially first, fixed-order reductions, so runs stay reproducible.
- Bonded molecules: bond partners and a rotation move for them.
- Three-body force fields, analytic and tabulated.
- Partial radial distribution functions per species pair of a mixture.
- The NPT barostat of molecular dynamics.
- NEMD: the mass-weighted heat exchange of molecules (needs the bonded
  molecules above), and block error bars of the transport coefficients.
