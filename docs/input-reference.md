# Input reference

The input is one JSON file, the only argument of `mc`. This page lists
every key. For the files a run writes, see [outputs.md](outputs.md).

Contents:

- [Rules and units](#rules-and-units)
- [Smallest input](#smallest-input)
- [The run](#the-run)
- [Neighbor lists](#neighbor-lists)
- [Molecular dynamics and Monte Carlo blocks](#molecular-dynamics-and-monte-carlo-blocks)
- [Moves](#moves)
- [Systems (boxes)](#systems-boxes)
- [Components and potentials](#components-and-potentials)
- [Tail corrections](#tail-corrections)
- [NEMD](#nemd)
- [Output](#output)
- [Sampling](#sampling)
- [Stages and frequencies](#stages-and-frequencies)
- [Units and conventions](#units-and-conventions)
- [Editor support: the JSON Schema](#editor-support-the-json-schema)

## Rules and units

- One JSON object with PascalCase keys.
- Unknown keys are an error at every level.
- Enumerated values (`"NVT"`, `"csv"`, `"full-scan"`) ignore case, `-`
  and `_`.
- Units: lengths in Angstrom, volumes in Angstrom^3, temperatures and
  energies in Kelvin, pressures in Pascal, masses in amu, times in fs.
  See [Units and conventions](#units-and-conventions).
- A setting the run would not use (for example the moves or the pressure
  of another ensemble) stops the run at the start.

## Smallest input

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

## The run

| Key | Default | Meaning |
|-----|---------|---------|
| `SimulationType` | required | `MonteCarlo` or `MolecularDynamics` (every potential) |
| `Description` | none | free text, printed and recorded |
| `Ensemble` | required | `NVT`, `NPT` or `Gibbs` (MonteCarlo); `NVE` or `NVT` (MolecularDynamics; NVT runs the SVR thermostat after every time step) |
| `ExternalTemperature` | required | the temperature in Kelvin, one for all boxes |
| `NumberOfCycles` | required | the production cycles, at least 100. The equilibration cycles run before them, on top of this number. A MonteCarlo cycle is max(20, N) trial moves; a MolecularDynamics cycle is one time step |
| `NumberOfEquilibrationCycles` | required | the equilibration cycles at the start of the run, sampled on their own. MonteCarlo adjusts the move steps here; MolecularDynamics uses `EquilibrationTimeStep` here |
| `RandomSeed` | wall clock | the seed of the random number generator; the recorded input holds the seed used |
| `RandomGenerator` | `MT19937` | `MT19937` (the stream of the FORTRAN code), `MT19937_64`, `Xoshiro256++` or `PCG64`. The 64-bit generators take `RandomSeed` through their `seed_from_u64` (MT19937-64: `init_genrand64`). Every generator gives one 32-bit draw per uniform number, `(x + 0.5) / 2^32` in (0, 1) |
| `TailCorrections` | `false` | MonteCarlo only: Lennard-Jones truncated at the cut-off without the shift, plus the analytic tail corrections of the energy and the pressure (Brick `LJ_Truncation TailCorrections`; see [Tail corrections](#tail-corrections)) |
| `InitialBox1Fraction` | 0.5 | Gibbs: the share of each component that starts in box 1, rounded (for example most molecules in a small liquid box next to a large vapour box) |
| `RestartFile` | none: built from scratch | the initial state; see below |

`RestartFile` takes one of two kinds of file:

- **Coordinates**: `.xyz`, `.extxyz` or `.pdb` (`_1`/`_2` per Gibbs
  box). The random stream starts from the seed again and the move steps
  from the input, with a warning. An extended XYZ with a
  `velocities:R:3` column seeds the molecular dynamics velocities.
  Without it the velocities are drawn from the Boltzmann distribution. A
  centre-of-mass drift in the file is kept, with a warning on stdout.
- **The `output.h5` of a previous run**: its `final_state`, every box in
  one file (a run with fewer boxes reads the first ones and warns). The
  run also continues its random stream, its adjusted move steps and its
  thermostat energy: chained runs draw the numbers of one long run, the
  stored step of a move replaces the step in the input, and the
  conserved energy runs on. An older `output.h5` without these behaves
  like a coordinate file, with a warning.

A box with 1 or fewer particles stops the run. See
[running.md](running.md#continuing-a-run) for how to chain runs.

## Neighbor lists

The `NeighborList` block (absent: its defaults):

```json
"NeighborList": { "MaxWalkLevel": "List", "Skin": 2.0 }
```

| Key | Default | Meaning |
|-----|---------|---------|
| `MaxWalkLevel` | `List` | the fastest neighbor walk allowed: `List`, `Grid` (only the cell grid is built) or `FullScan` (no list or grid at all) |
| `Skin` | see below | the skin of the Verlet lists in Angstrom: a list holds the pairs within the cut-off plus the skin |

The `Skin` default and rebuild rule depend on the simulation type:

- Molecular dynamics: default 2. A list is rebuilt once a particle is
  half the skin away from its position at the last rebuild.
- MonteCarlo: at least `7 sqrt(3) x MaximumDisplacement`, and the default
  is that minimum. A list is rebuilt once a particle is three full-size
  moves away from its position at the last rebuild; the rule follows the
  adjusted displacement. A larger value widens the list and spaces the
  rebuilds.

## Molecular dynamics and Monte Carlo blocks

A molecular dynamics run needs the `MolecularDynamics` block (an error
in a MonteCarlo run). A MonteCarlo run may set the `MonteCarlo` block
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
| `Thermostat.TimeConstant` | 100 x `TimeStep` | NVT only: the time constant `tau` in fs of the SVR thermostat applied after every time step, the relaxation time of the kinetic energy towards `ExternalTemperature`. An NVT run uses the defaults when the block is absent |
| `EquilibrationThermostat.TimeConstant` | 100 x `TimeStep` | NVE only: an SVR thermostat at `ExternalTemperature` after every equilibration time step, never in the production. NVE conserves the energy, so this sets the temperature of the production. A NEMD run needs it |
| `AdjustMoveSizes` | `true` | MonteCarlo, equilibration only: scale every maximum step towards 50% acceptance (factor 2 x acceptance per window of 5000 trials, clamped to 0.5..2). The hybrid time step goes towards 65% (factor acceptance / 0.65 per window of 100 trials), capped where the lightest component at its thermal speed would cross half the shortest box edge in one step |

Molecular dynamics runs one velocity-Verlet time step per cycle. In NVT
the stochastic velocity rescaling (SVR) thermostat of Bussi, Donadio and
Parrinello acts after every step, as LAMMPS `fix temp/csvr`. Unless a
restart file supplies them, the initial velocities are drawn from the
Boltzmann distribution at `ExternalTemperature` with the centre-of-mass
drift removed (zero total momentum, mixtures included). Molecular
dynamics uses the same neighbor lists as the Monte Carlo moves, and the
same integrator drives the `HybridMC` move.

## Moves

A move runs when its block is present. A block of a move the ensemble
does not run is an error. Molecular dynamics runs no trial moves.
`Probability` is a relative weight (default 1), normalized over every
move of every box. A box's moves are blocks of its `Systems` entry; the
moves between the two Gibbs boxes are blocks at the top level:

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
| `Translation` | system | translation, up to `MaximumDisplacement` per axis (required; positive and at most the cut-off, also after adjustment) |
| `Regrow` | system | a random particle moved to a uniformly random position anywhere in its box, accepted as a translation. No step size. The unwrapped trajectory of a regrown particle jumps |
| `HybridMC` | system | hybrid Monte Carlo/molecular dynamics: Boltzmann velocities for the whole box, then `1..=MaximumSteps` NVE time steps of `TimeStep` fs (both required; the time step is adjusted towards 65% acceptance in the equilibration), accepted on the total energy. Works in every ensemble and with every potential |
| `VolumeChange` | system | volume change at `ExternalPressure`, up to `MaximumChange` (required; NPT, where every box needs one; 0 to 40% of the box volume, also after adjustment; with a `RestartFile`, of the box read) |
| `GibbsVolumeChange` | top level | volume exchange between the boxes, up to `MaximumChange` (required; Gibbs; 0 to 40% of the smaller box volume, also after adjustment) |
| `GibbsSwap` | top level | a particle moves to the other box (Gibbs; a box with 1 or fewer particles before or after a swap stops the run) |

## Systems (boxes)

Besides its moves, a `Systems` entry holds:

| Key | Default | Meaning |
|-----|---------|---------|
| `BoxLengths` | required | the x, y and z edges of a cuboid box. The shortest edge must be at least twice the cut-off. Volume changes scale all three alike |
| `ExternalPressure` | 0 | in Pascal; only with the `VolumeChange` of its box. In Gibbs the total volume is fixed and the boxes reach equal pressure |
| `Nemd` | none | reverse non-equilibrium molecular dynamics in this box (NVE; also driven in the equilibration). See [NEMD](#nemd) |

## Components and potentials

| Key | Default | Meaning |
|-----|---------|---------|
| `Name` | required | non-empty and unique; the atom name in the coordinate files |
| `Mass` | 1 | amu |
| `CreateNumberOfMolecules` | required | particles of the initial configuration (at least 2 per box). A Gibbs run puts half of each component in each box (box 1 takes an odd one), whatever the box volumes, or the share `InitialBox1Fraction` in box 1 |
| `InitialDimerFraction` | equilibrium | Kick only (deprecated): the fraction of the initial particles in dimers |
| `ForceField` | Lennard-Jones 1 K, 1 A, 2.5 A | `{ "Potential": ..., "Parameters": { ... } }`. A Kick potential also takes `"PenaltyGate"` (`Tanh`, `Smoothstep`, `CubicHinge`; default `Tanh`) and `"SwitchVariable"` (`R`, `R2`; default `R`) |

| `Potential` | `Parameters` (* optional) |
|-------------|---------------------------|
| `LennardJones` | `Epsilon`\*, `Sigma`\*, `Cutoff`\* (1 K, 1 A, 2.5 A); shifted to zero at the cut-off, or truncated with `TailCorrections` |
| `WangFrenkel` | as `LennardJones`; `Cutoff` > `Sigma` |
| `Morse` | `Epsilon` (the depth), `BondDistance` (the minimum), `BondBeta` (1/A), `Cutoff` > `BondDistance`. $\epsilon \left(e^{-2\beta (r - r_\text{min})} - 2 e^{-\beta (r - r_\text{min})}\right)$, shifted to zero at the cut-off. Mixtures take the geometric mean of the depths and the arithmetic means of `BondDistance` and `BondBeta` |
| `KickMorse` (deprecated) | `BondDistance`, `BondDepth`, `BondBeta` (1/A), `BarrierSigma`, `BarrierHeight`, `BarrierCurvature`\* (K/A^2), `Epsilon`, `Sigma`, `Cutoff`, `CoordinationStrength`, `SwitchCutoff`, `SwitchWidth`, `PenaltyWidth` |
| `KickWF` (deprecated) | as `KickMorse`, with `BondCutoffRatio` (cut-off / sigma of the bond well) in place of `BondBeta` |
| `KickQuintic` (deprecated) | as `KickMorse`, without `BondBeta` and `BarrierCurvature` (its curvatures follow from the energies) |

The Kick potentials, their formulas and their checks are described in
[kick/potential.md](kick/potential.md).

**Mixtures** combine with the Lorentz-Berthelot rules and need one
potential type. The cut-off of an unlike pair is the mean of the two, so
cut-offs of `k Sigma` combine to `k Sigma_ij`.

## Tail corrections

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

with $a = 4\epsilon\sigma^{12}$ and $b = 4\epsilon\sigma^6$ per species
pair. The pressure gets $W_\text{tail}/(3V)$. The tails are part of the
running energy and virial (and of the full-scan check): every move that
changes a volume or a count adds the change of the tails to its energy
change. These are the volume changes, the Gibbs swaps and the Widom
insertions.

Validation: Brick's liquid methane,
[examples/npt-methane.json](../examples/npt-methane.json)
(`NPT_Ensemble/Example_1_Methane`, 15 seeds each, this code at
`c117107`), gives 298.3(4) kg/m^3 and `U/N` -590.3(8) K against
Brick's 297.8(5) kg/m^3 and -589.7(9) K (mean and standard error over
the seeds).

## NEMD

Reverse non-equilibrium molecular dynamics runs in a box when its
`Systems` entry has a `Nemd` block with exactly one method block:

```json
"Nemd": { "NumberOfSlabs": 20, "MullerPlathe": { "ExchangeFrequency": 20 } }
```

In place of `MullerPlathe` use `"MullerPlatheThermal": {
"ExchangeFrequency": 20 }`, `"eHEX": { "HeatRate": 0.5 }` or `"eHEX/a":
{ "HeatRate": 0.5 }`. The box is cut into slabs along `GradientAxis`.
Slab 0 is the source and slab `NumberOfSlabs / 2` the sink; a flux is
driven between them through both halves of the periodic box.

| Key | Default | Meaning |
|-----|---------|---------|
| `NumberOfSlabs` | 20 | even, at least 6 |
| `GradientAxis` | `z` | the axis the slabs cut and the gradient runs along: `x`, `y` or `z`; it must be the longest box edge |
| `ProfileFrequency` | 1 | time steps between two samples of the profile (`Nevery` of LAMMPS `fix ave/chunk`), at most `NumberOfCycles` |
| `MullerPlathe.ExchangeFrequency` | required | shear viscosity: time steps between two momentum exchanges, at most `NumberOfCycles` |
| `MullerPlathe.MomentumComponent` | `x` | the momentum component exchanged: `x`, `y` or `z`, not the `GradientAxis` |
| `MullerPlathe.ShadowEnergyCorrection` | `false` | give back the shadow-energy change of every swap (the velocities relative to each slab's flow scaled by one factor): no energy drift under velocity Verlet. Off: the method of Müller-Plathe and LAMMPS `fix viscosity` |
| `MullerPlathe.SwapPlacement` | `End` | where in the time step the swap acts: `End` (after it, as Müller-Plathe and LAMMPS), `Middle` (in the middle of the drift: the drift reversed and halved) or `Staggered` (one swap in three at the end, two in the middle: no mean drift) |
| `MullerPlatheThermal.ExchangeFrequency` | required | thermal conductivity by Müller-Plathe: time steps between two kinetic-energy exchanges, at most `NumberOfCycles` |
| `MullerPlatheThermal.ShadowEnergyCorrection` | `false` | as for `MullerPlathe`; off: the method of LAMMPS `fix thermal/conductivity` |
| `MullerPlatheThermal.SwapPlacement` | `End` | as for `MullerPlathe` |
| `eHEX.HeatRate` | required | thermal conductivity by eHEX as in the paper: the heat added to the source and removed from the sink, in K/fs (energies in Kelvin; 1 K/fs = 1.380649e-8 W) |
| `eHEX/a.HeatRate` | required | the same with eHEX/a, as LAMMPS `fix ehex` |

The box must be longer along the `GradientAxis` than along the other two
edges (`BoxLengths`, or the box of the restart file); a cubic box stops
with `Error Nemd !!!`. LAMMPS uses a gradient edge twice the others
(Lz = 2 Lx = 2 Ly).

The methods, the profiles, the gradient fit, the energy drift of the
swaps and restarts are explained in [nemd.md](nemd.md).

## Output

The `Output` block (absent: its defaults, with no samples tables and no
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
| `PrintFrequency` | 10000 | stdout: the block averages of density, energy and pressure (Gibbs: also particles per box), one line per N cycles of each stage, after the line of its cycle 0 |
| `FinalCoordinateFile` | `coordnew.xyz` | the final coordinates, in the same formats as `RestartFile`. Molecular dynamics: an extended XYZ adds the `velocities:R:3` column a restart reads back; a PDB cannot. See the PDB limits below |
| `EquilibrationSamples.Frequency` | off; 1 | `samples.equilibration`: one row every N equilibration cycles, from cycle 0 (the initial state) |
| `ProductionSamples.Frequency` | off; 1 | `samples.production`: one row every N production cycles, from cycle 0 (the state the equilibration left) |
| `Trajectory.Frequency`, `File`, `Unwrapped` | off; 1, `traject.xyz`, `true` | the movie file (one per box with `_1`/`_2` in Gibbs; unwrapped positions are position + L x image) and the `trajectory` group of each stage in `output.h5`; every N cycles of each stage |

"off; 1" means: off unless the block is present, and then the default
frequency is 1.

PDB files have fixed columns. Component names may have at most 4
characters (longer names stop the run at the start), the element is left
blank for names of 3 or 4 characters, and coordinates must lie between
-999.999 and 9999.999 A. An unwrapped trajectory that drifts beyond
that stops the run with its final state: use `.xyz`, or `Unwrapped`
false.

## Sampling

A sampler runs when its block is present (`{}` takes its defaults). The
averages always run.

```json
"Sampling": {
  "Averages": { "Frequency": 1 },
  "Widom": { "Frequency": 1 },
  "Radial": { "Frequency": 1 },
  "RadialLong": { "Frequency": 1 },
  "DensityHistogram": { "Frequency": 1 },
  "Diffusion": { "Frequency": 1, "OrderNBlocks": 10, "OrderNBlockElements": 10 },
  "KickStates": { "Frequency": 1, "Methods": ["Hard", "Coordination", "StableStates"], "Lifetime": false, "Diffusion": false, "Correlator": "OrderN" }
}
```

| Block | Default | Output |
|-------|---------|--------|
| `Averages` | always; 1 | `averages`: energy, virial, pressure, density, volume, particles per box |
| `Widom` | off; 1 | `widom`: the chemical potential per component (see below) |
| `Radial` | off; 1 | `radial`: g(r) of box 1 up to the largest cut-off |
| `RadialLong` | off; 1 | `radial_long`: g(r) of box 1 up to half the box (fixed boxes: NVT, NVE) |
| `DensityHistogram` | off; 1 | `density_histogram` of every box (NPT, Gibbs) |
| `Diffusion` | off; 1 | `diffusion`: the order-n mean squared displacements of self-diffusion and the Onsager coefficients of box 1 (see below) |
| `KickStates` (deprecated) | off; 1 | `kick_states`, `kick_lifetime`, `kick_diffusion`: the monomers and dimers of a Kick run (see below) |

The number after "off;" is the default `Frequency`: a sample every N
cycles.

**`Widom`.** The chemical potential per component uses the weights of
Brick-CFCMC: an insertion weighs $e^{-\beta \Delta U}$, every sample 1.

- $\mu = \mu_\text{ideal} + \mu_\text{excess}$, with
  $\mu_\text{ideal} = kT \ln \langle N/V \rangle$ and
  $\mu_\text{excess} = -kT \ln \langle e^{-\beta \Delta U} \rangle$
  (zero for an ideal gas).
- This split is a convention. The textbook form (Frenkel and Smit),
  $\mu = -kT \ln \langle \frac{V}{N+1} e^{-\beta \Delta U} \rangle$,
  averages the volume and the weight together. It differs by about
  $kT/N$ per box: from $N$ against $N+1$, and in NPT and Gibbs also from
  the fluctuating volume and particle number. The two agree within the
  error bar for hundreds of particles, but may differ by a few 0.01 kT
  in a vapour box of about 50 particles.
- A box that never holds the component has
  $\mu_\text{ideal} = \mu = -\infty$.
- Every component needs a particle in the run.
- MonteCarlo or NVT molecular dynamics only. An NVE or NEMD run sits at
  its own temperature, not at `ExternalTemperature`.

**`Diffusion`.** The multiple-window order-n algorithm of OCTP `fix
ordern`, for pure components and mixtures. Molecular dynamics without
`Nemd` only (the flow or the
temperature gradient of NEMD would enter the displacements). One sample
every N time steps, which is the shortest lag. `OrderNBlocks` and
`OrderNBlockElements` (10 and 10; at least 2 elements) give lags from 1
to `OrderNBlockElements^OrderNBlocks` samples, with
`OrderNBlocks x OrderNBlockElements` stored positions per particle.

**`KickStates` (deprecated).** The monomers and dimers of every box of a
Kick run, by each of `Methods` (default all):

- `Hard`: one neighbor within `BondCutoff` (default the barrier top
  `r_h`), which has only this particle.
- `Coordination`: dimers `sum_i min(n_i, 1) / 2`.
- `StableStates`: stable dimers below `DimerCutoff` (default
  `SwitchCutoff - SwitchWidth`) with no other neighbor within
  `MonomerCutoff` (default `SwitchCutoff`); stable monomers with none;
  the rest unassigned.

Every cut-off must lie within `SwitchCutoff`: the classification walks
the coordination list on the sample steps. Molecular dynamics adds, for
box 1, `Lifetime` (off): `kick_lifetime`; and `Diffusion` (off; not with
`Nemd`; Hard and StableStates): `kick_diffusion`. Both use `Correlator`:
`OrderN` (lags from 1 to `OrderNBlockElements^OrderNBlocks` samples, 10
and 10) or `Linear` (every lag up to `MaxLag` samples, 1000, with an
origin every `OriginInterval` samples, 10). Details:
[kick/dimer-sampling.md](kick/dimer-sampling.md).

## Stages and frequencies

A run has two stages, the equilibration and the production. Each counts
its cycles from 0 and writes its own files, `<name>.equilibration.csv`
and `<name>.production.csv` (the `equilibration/<name>` and
`production/<name>` groups of `output.h5`). The samplers and the NEMD
sample each stage on its own, every `Frequency`-th cycle of it.

- A frequency above the number of production cycles is an error: the
  sampler would never sample.
- An equilibration shorter than a frequency writes no equilibration
  table of that sampler.

## Units and conventions

The units are those of RASPA3: Angstrom, amu, Kelvin. Energies are in
Kelvin ($E / k_\mathrm{B}$), so the Metropolis factor is
$e^{-\Delta U / T}$. Pressures are Pascal in the input and output and
K/Å³ inside the code, where $PV$ is an energy.

The virial $W$ (pair plus coordination) is an energy, in Kelvin. The
pressure is the ideal gas plus the virial term, $P = NkT/V + W/(3V)$,
written in Pascal. Molecular dynamics takes $T$ from the velocities: the
kinetic term $2 E_\text{kin} / (3V)$ replaces $NkT/V$.

The temperature reported by molecular dynamics is
$2 E_\text{kin} / (3N - 3)$: the total momentum is zero and conserved,
which removes three degrees of freedom. The SVR thermostat draws its
kinetic energy from the canonical distribution of the same `3N - 3`
degrees of freedom. The energy it removes is added to the potential plus
kinetic energy; this conserved energy is what the blow-up check watches,
in NVT as in NVE.

Molecular dynamics uses time in fs, velocities in Angstrom/fs, forces in
Kelvin/Angstrom and the kinetic energy in Kelvin. `units::kinetic_kelvin`,
`units::acceleration` and `units::thermal_velocity` convert.

## Editor support: the JSON Schema

`input.schema.json` (JSON Schema, generated from the input structs)
gives editors completion and checks; `.vscode/settings.json` links it to
`input.json` and `examples/*.json`. After changing an input struct,
regenerate it:

```sh
cargo test write_input_schema -- --ignored
```
