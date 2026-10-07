# Input reference: `input.json` and `input.schema.json`

This page documents the JSON input of `mc`. It is **generated**:
the field tables, types, defaults and descriptions below come straight
from `input.schema.json`, which is itself generated from the input
structs in `src/input/` (with `schemars`). Nothing here is hand-copied,
so the page, the schema and the code cannot drift apart. Regenerate this
page with `python3 tools/generate_input_doc.py`, the schema with
`cargo run --features muvt -- --schema > input.schema.json` (a test
fails while that file is stale).

* [The file at a glance](#the-file-at-a-glance)
* [Top-level fields](#top-level-fields)
* [`Systems`: the simulation boxes](#systems-the-simulation-boxes)
* [`Components`: the particle species](#components-the-particle-species)
* [`ForceField`: the pair potentials](#forcefield-the-pair-potentials)
* [Coordinate files and formats](#coordinate-files-and-formats)
* [The checks the schema cannot make](#the-checks-the-schema-cannot-make)
* [Complete examples](#complete-examples)
* [Using `input.schema.json`](#using-inputschemajson)

## The file at a glance

The input is one JSON object in the RASPA3 style: `PascalCase` keys, a
`Systems` array with the simulation boxes and a `Components` array with
the particle species. It replaces the fixed-format FORTRAN `Input` file
(the mapping is documented in `src/input/mod.rs`). Its shape:

```jsonc
{
  // required
  "SimulationType": "MonteCarlo",
  "Ensemble": "NVT",                     // NVT | NPT | MuVT* | Gibbs
  "NumberOfCycles": 1000,                // production cycles, >= 100
  "NumberOfInitializationCycles": 100,   // equilibration first
  "Systems": [ /* one box; exactly two for Gibbs */ ],
  "Components": [ /* one per species, at least one */ ],

  // optional - a default exists for everything below
  "Description": "free text, never interpreted (Title/Titel too)",
  "AdjustMoveSizes": true,               // 50%-acceptance step tuning
  "SampleFrequency": 1,
  "TrajectoryFrequency": 1,
  "RandomSeed": null,                    // null = wall clock
  "OutputFormat": "Both",                // CSV | HDF5 | Both
  "MaxWalkLevel": "Auto",               // Auto | List | Grid | FullScan
  "WriteRadial": false,
  "WriteRadialLong": false,             // fixed-box ensembles only
  "InitializeFromScratch": true,
  "RestartFile": "coordold.xyz",
  "RestartFormat": null,
  "TrajectoryFile": "traject.xyz",       // null = no movie file
  "TrajectoryFormat": null,
  "FinalCoordinateFile": "coordnew.xyz",
  "FinalCoordinateFormat": null
}
```

The rules of the format:

- **Unknown keys are an error at every level** (top level, each system,
  each component, each parameter block): a typo can never silently
  disable a setting. The error message lists every accepted key.
- Values are in the RASPA3 unit system: lengths in Angstrom,
  temperature in Kelvin, pressure and fugacity in Pascal, mass in amu,
  and all energies (well depths, barriers) in Kelvin.
- Exactly the keys of the ensemble: one `Systems` entry for NVT, NPT and
  MuVT, exactly two for Gibbs; the two Gibbs boxes must agree on their
  volume-move settings.
- `*` MuVT needs the cargo feature: `cargo run --features muvt`.

## Top-level fields

> The `input.json` file.

| Field | Type / unit | Required / default |
|-------|-------------|---------|
| `SimulationType` | `"MonteCarlo"` | **required** |
| `Description` | string, or `null` | absent |
| `Ensemble` | `"NVT"` / `"NPT"` / `"MuVT"`* / `"Gibbs"` | **required** |
| `NumberOfCycles` | integer >= 0 | **required** |
| `NumberOfInitializationCycles` | integer >= 0 | **required** |
| `AdjustMoveSizes` | boolean | true |
| `SampleFrequency` | integer >= 0 | `1` |
| `TrajectoryFrequency` | integer >= 0 | `1` |
| `RandomSeed` | integer, or `null` | absent |
| `OutputFormat` | `"CSV"` / `"HDF5"` / `"Both"` | `"Both"` |
| `MaxWalkLevel` | `"Auto"` / `"List"` / `"Grid"` / `"FullScan"` | `"Auto"` |
| `WriteRadial` | boolean | false |
| `WriteRadialLong` | boolean | false |
| `InitializeFromScratch` | boolean | true |
| `RestartFile` | string | `"coordold.xyz"` |
| `RestartFormat` | `"XYZ"` / `"PDB"`, or `null` | absent - the extension decides |
| `TrajectoryFile` | string, or `null` | `"traject.xyz"` |
| `TrajectoryFormat` | `"XYZ"` / `"PDB"`, or `null` | absent - the extension decides |
| `FinalCoordinateFile` | string | `"coordnew.xyz"` |
| `FinalCoordinateFormat` | `"XYZ"` / `"PDB"`, or `null` | absent - the extension decides |
| `Systems` | array of `SystemInput` | **required** |
| `Components` | array of `ComponentInput` | **required** |

- **`SimulationType`** - The kind of simulation; only Monte Carlo.
- **`Description`** - The goal of the simulation, or the material it models - free text. Never interpreted: only printed at the top of the run report and recorded as the `description` attribute of the `input` group of `output.h5`. Absent: nothing. The spellings `Title` and `Titel` are accepted too.
- **`Ensemble`** - The statistical-mechanical ensemble: how many boxes are simulated and which trial moves run (every choice lists its own moves).
- **`NumberOfCycles`** - The length of the run in cycles: one cycle performs max(20, total particle count) trial moves and appends one row to the `results` output. At least 100 cycles; the movie trajectory gets a frame every `TrajectoryFrequency` cycles.
- **`NumberOfInitializationCycles`** - The number of equilibration cycles at the start of the run: the observables (the averages, the radial histograms, the `results` rows) start after them.
- **`AdjustMoveSizes`** - Adjust the step sizes during the initialization cycles towards 50% acceptance, like Brick-CFCMC (true, the default): every box scales the MaximumDisplacement of each component and its MaximumVolumeChange by 2 x acceptance (clamped to 0.5..2) after every window of more than 5000 trials, capped at half the box edge and 0.4 times the box volume. The production cycles run with the final steps, fixed. False keeps the input steps for the whole run (the FORTRAN mc.f behavior).
- **`SampleFrequency`** - Sample the observables (averages, radial histograms) once every N-th cycle after equilibration; 1 (the default) samples every cycle. Fewer samples run faster; consecutive configurations are correlated anyway.
- **`TrajectoryFrequency`** - Write a trajectory frame once every N-th cycle - to the movie file (`TrajectoryFile`) and, at full precision, to the `trajectory` group of `output.h5`. 1 (the default) frames every cycle; like `SampleFrequency`, a frame is only taken every N-th cycle, so fewer frames make the run faster and the files smaller.
- **`RandomSeed`** - The seed of the MT19937 random number generator: every run with the same seed repeats exactly (the seed drives the whole run - the moves, the acceptances, the initial configuration). Absent: seeded from the wall clock, so every run differs.
- **`OutputFormat`** - Which files the tabular outputs (`results`, `rho`, `radial`) are written to: CSV files, one `output.h5`, or both (the default).
- **`MaxWalkLevel`** - The fastest accelerator level the walks of the run may use: `Auto` (the default - the dynamic selection: the Verlet list, the cell grid or the full scan, whichever is valid and worth its overhead), `List` (the same selection, spelled as its cap), `Grid` (the list is never walked) or `FullScan` (the pre-acceleration behavior; no list or grid is built at all). The cap limits the dynamic selection of `crate::neighbors::walk`; a forced level of the tests stays explicit. The command line can override it (`--full-scan`, `--max-walk-level=...`).
- **`WriteRadial`** - Write the radial distribution function (the `radial` output): the histogram of the pairs of box 1 inside the largest pair cut-off. The cut-off does not depend on the box, so this is valid in every ensemble - including the ones with volume moves (NPT, Gibbs) and insertions/removals (MuVT); the table is normalized with the final box and particle count.
- **`WriteRadialLong`** - Write the long-range radial distribution function (up to half the box, the FORTRAN range) as the extra `radial_long` output next to the default `radial` table. The bins are laid out against half the box, so this needs an ensemble with a fixed box (NVT, MuVT): in NPT and Gibbs the volume moves change the range and the input is rejected. Legal together with `WriteRadial` (a warning - the long histogram already contains the cut-off range), but rarely worth the double cost.
- **`InitializeFromScratch`** - Build the initial configuration (the default): place the `CreateNumberOfMolecules` particles of each component at random positions and remove the overlaps with a short run of translation moves (a Kick potential starts from its monomers and dimers instead). When false, read the initial coordinates from `RestartFile` instead.
- **`RestartFile`** - The file the initial coordinates are read from when `InitializeFromScratch` is false; its extension (.xyz/.pdb) selects the format. Default `coordold.xyz`.
- **`RestartFormat`** - Explicit format for `RestartFile` when its extension does not determine one.
- **`TrajectoryFile`** - The movie trajectory file: one frame every `TrajectoryFrequency` cycles, all boxes side by side. Its extension (.xyz/.pdb) selects the format. Default `traject.xyz`; `null` writes no movie file at all - the timesteps still go to the `trajectory` group of `output.h5`, and the final coordinates (`FinalCoordinateFile`, the restart point) are always written.
- **`TrajectoryFormat`** - Explicit format for `TrajectoryFile` when its extension does not determine one.
- **`FinalCoordinateFile`** - The file the final coordinates are written to (one file per box in the Gibbs ensemble); its extension (.xyz/.pdb) selects the format. Default `coordnew.xyz`.
- **`FinalCoordinateFormat`** - Explicit format for `FinalCoordinateFile` when its extension does not determine one.
- **`Systems`** - The simulation boxes: one per ensemble, exactly two for Gibbs.
- **`Components`** - The molecular components: one entry per particle species; the initial configuration gets `CreateNumberOfMolecules` of each.

The enumerated top-level keys, with the description of every value:

**`SimulationType`**

- `"MonteCarlo"` - The kind of simulation; the field exists for RASPA3-style inputs, and only Monte Carlo is implemented.

**`Ensemble`**

- `"NVT"` - One box of fixed volume: particle translations only.
- `"NPT"` - One box coupled to a pressure bath: particle translations plus volume moves that drive the box towards `ExternalPressure`.
- `"MuVT"` - The grand-canonical ensemble: particle translations plus insertions and removals that drive the particle count towards the fugacity. Only with the cargo feature `muvt` (without it an input with "Ensemble": "MuVT" is rejected).
- `"Gibbs"` - Two boxes sharing a fixed total volume: particle translations in both, particle swaps between them, and volume moves that redistribute the total volume between them.

**`OutputFormat`**

- `"CSV"` - `results.csv`, `rho.csv`, `radial.csv`.
- `"HDF5"` - `output.h5`, one group per table.
- `"Both"` - Both the CSV files and `output.h5`.

**`MaxWalkLevel`**

- `"Auto"` - The dynamic level selection (the default): the list, the grid or the full scan - whichever the checks find valid and worth its overhead. The list is the maximum level.
- `"List"` - At most the Verlet-list gather - the same selection as `Auto`, spelled as the cap that allows the list.
- `"Grid"` - At most the cell-grid stencil: the list is never walked.
- `"FullScan"` - The plain full scan everywhere - no list or grid is built.

## `Systems`: the simulation boxes

> One simulation box and its coupling to the outside world.

| Field | Type / unit | Required / default |
|-------|-------------|---------|
| `Type` | `"Box"` | **required** |
| `BoxLengths` | 3 numbers (A) | **required** |
| `ExternalTemperature` | number (K) | **required** |
| `ExternalPressure` | number (Pa) | `0.0` |
| `VolumeChangeProbability` | number | `0.0` |
| `MaximumVolumeChange` | number (A^3) | `0.0` |

- **`Type`** - The type of the system; only the periodic box of this code.
- **`BoxLengths`** - The edges of the periodic box in Angstrom; the three must be equal (only cubic boxes are supported). Pair distances wrap at half the box (the minimum image); the Gibbs ensemble needs exactly two boxes, every other ensemble one.
- **`ExternalTemperature`** - The temperature of the heat bath in Kelvin. It sets the Boltzmann factor `exp(-dE / (kB T))` of the Metropolis acceptance test of every move, and all boxes must share one temperature.
- **`ExternalPressure`** - The pressure of the volume bath in Pascal. NPT: the target the volume moves drive the box towards. muVT with a single component: its fugacity. Unused by NVT (fixed volume) and Gibbs (the total volume is fixed, the boxes exchange it between themselves).
- **`VolumeChangeProbability`** - The relative weight of the volume moves against the particle translations (NPT, Gibbs); the move weights are normalized by their sum, and 0 turns the volume moves off. Both boxes of a Gibbs run must use the same value.
- **`MaximumVolumeChange`** - The maximum volume change of a trial volume move in cubic Angstrom: the trial volume is drawn uniformly within this range around the current volume (a Gibbs move redistributes it between the boxes, an NPT move draws it freely).

**`Type`**

- `"Box"` - The type of a system; like RASPA3 only a periodic box is supported.

## `Components`: the particle species

> One molecular component (one particle species): its name, how many particles the initial configuration gets, and its pair potential. A run may have several components (a mixture); all components share the move settings, and their pair potentials combine with the Lorentz-Berthelot rules.

| Field | Type / unit | Required / default |
|-------|-------------|---------|
| `Name` | string | **required** |
| `CreateNumberOfMolecules` | integer | **required** |
| `Mass` | number (amu) | `1.0` |
| `TranslationProbability` | number | `1.0` |
| `SwapProbability` | number | `0.0` |
| `MaximumDisplacement` | number (A) | **required** |
| `ForceField` | `ForceFieldInput` | the pure Lennard-Jones fluid (Epsilon 1 K, Sigma 1 A, Cutoff 2.5 A) |
| `Fugacity` | number (Pa) | absent |

- **`Name`** - The name of the species; it labels the component in the output and is the atom name of its particles in the coordinate files (a restart file is matched to the components by these names).
- **`CreateNumberOfMolecules`** - How many particles of this component the initial configuration gets (when `InitializeFromScratch` is true).
- **`Mass`** - The mass of the particles in amu; carried with the component definition, unused by the Monte Carlo moves.
- **`TranslationProbability`** - The relative weight of the translation moves against the other move types; the move weights are normalized by their sum. All components must share this value.
- **`SwapProbability`** - The relative weight of the particle swap (Gibbs) or insertion/removal (muVT) moves against the translations; 0 (the default) turns them off. All components must share this value.
- **`MaximumDisplacement`** - The maximum displacement of a trial move in Angstrom: the trial position is drawn uniformly within this range per axis around the particle. Also the skin of the Verlet neighbor list, so it must stay at or below a quarter of the smallest box edge.
- **`ForceField`** - The pair potential of the particles of this component, chosen with the `Potential` key: Lennard-Jones, Wang-Frenkel, or one of the two reactive Kick potentials (each with its own parameters). Absent: the pure Lennard-Jones fluid (epsilon = 1 K, sigma = 1 Angstrom, cut-off 2.5 Angstrom).
- **`Fugacity`** - The fugacity of this component in Pascal (muVT mixtures): the chemical potential the insertions and removals obey. A single-component muVT run uses the system's `ExternalPressure` instead.

## `ForceField`: the pair potentials

Every component carries a `ForceField` object: the potential named by
`Potential`, its parameters under `Parameters`. Each potential accepts
exactly its own parameter names - an unknown name is an error, so a
misspelled parameter never silently falls back to a default:

```json
"ForceField": {
  "Potential": "LennardJones",
  "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5 }
}
```

Omit the whole `ForceField` and the component is the pure Lennard-Jones
fluid (epsilon 1 K, sigma 1 A, cut-off 2.5 A). A mixture combines the
pair potentials with the Lorentz-Berthelot rules, but all components
must use the same potential type; the Kick potentials are single
component only. See `src/input/forcefield.rs` for the physics.


### `LennardJones`

> The 12-6 Lennard-Jones potential: a repulsive core and an attractive well, shifted so the pair energy is zero at the cut-off.

| Field | Type / unit | Required / default |
|-------|-------------|---------|
| `Epsilon` | number (K) | `1.0` |
| `Sigma` | number (A) | `1.0` |
| `Cutoff` | number (A) | `2.5` |

- **`Epsilon`** - The well depth in Kelvin: the energy scale of the pair interaction (the pair energy at contact is `-epsilon`).
- **`Sigma`** - The size parameter in Angstrom: the distance at which the pair energy crosses zero.
- **`Cutoff`** - The cut-off radius in Angstrom: pairs further apart do not interact. The Lennard-Jones energy is shifted so the pair energy is exactly zero at the cut-off; the Wang-Frenkel potential is finite-ranged by construction (and needs `Cutoff > Sigma`).

### `WangFrenkel`

> The Wang-Frenkel potential: a Lennard-Jones-shaped well scaled to be exactly zero at its cut-off (finite-ranged, no shift needed; the cut-off must be larger than `Sigma`).

| Field | Type / unit | Required / default |
|-------|-------------|---------|
| `Epsilon` | number (K) | `1.0` |
| `Sigma` | number (A) | `1.0` |
| `Cutoff` | number (A) | `2.5` |

- **`Epsilon`** - The well depth in Kelvin: the energy scale of the pair interaction (the pair energy at contact is `-epsilon`).
- **`Sigma`** - The size parameter in Angstrom: the distance at which the pair energy crosses zero.
- **`Cutoff`** - The cut-off radius in Angstrom: pairs further apart do not interact. The Lennard-Jones energy is shifted so the pair energy is exactly zero at the cut-off; the Wang-Frenkel potential is finite-ranged by construction (and needs `Cutoff > Sigma`).

### `KickMorse`

> The reactive Kick potential: a short-ranged bond well and a long-ranged dispersion well separated by an energy barrier, plus the coordination penalty that lets every particle form exactly one bond. The bond well is a Morse well (its width is set by `BondBeta`). Single component only.

| Field | Type / unit | Required / default |
|-------|-------------|---------|
| `BondDistance` | number (A) | **required** |
| `BondDepth` | number (K) | **required** |
| `BondBeta` | number (1/A) | **required** |
| `BarrierSigma` | number (A) | **required** |
| `BarrierHeight` | number (K) | **required** |
| `BarrierCurvature` | number (K/A^2) | absent |
| `Epsilon` | number (K) | **required** |
| `Sigma` | number (A) | **required** |
| `Cutoff` | number (A) | **required** |
| `CoordinationStrength` | number (K) | **required** |
| `SwitchCutoff` | number (A) | **required** |
| `SwitchWidth` | number (A) | **required** |
| `PenaltyWidth` | number (coordination numbers) | **required** |

- **`BondDistance`** - The equilibrium distance of the bond well in Angstrom (where two bonded particles sit).
- **`BondDepth`** - The depth of the bond well in Kelvin (the energy a bond gains).
- **`BondBeta`** - The Morse width parameter in 1/Angstrom: larger values make the bond well narrower.
- **`BarrierSigma`** - The position of the barrier top in Angstrom: bonded particles must cross this barrier to separate.
- **`BarrierHeight`** - The height of the barrier in Kelvin.
- **`BarrierCurvature`** - The curvature at the barrier top in K/Angstrom^2; when absent the automatic choice of the potential explorer (the middle of the range that keeps the barrier segments monotonic).
- **`Epsilon`** - The Wang-Frenkel dispersion well: depth in Kelvin.
- **`Sigma`** - The Wang-Frenkel dispersion well: size in Angstrom.
- **`Cutoff`** - The Wang-Frenkel dispersion well: cut-off in Angstrom (the cut-off of the whole potential - pairs further apart do not interact).
- **`CoordinationStrength`** - The strength of the coordination penalty in Kelvin: the energy that pushes every particle towards exactly one bond.
- **`SwitchCutoff`** - The distance in Angstrom where the coordination switch reaches zero: neighbours beyond it no longer count towards the coordination number.
- **`SwitchWidth`** - The width of the coordination switch in Angstrom: it ramps from one full neighbour at `SwitchCutoff - SwitchWidth` to none at `SwitchCutoff`.
- **`PenaltyWidth`** - The width of the coordination penalty in coordination numbers: how sharply the penalty rises as a particle approaches its second bond.

### `KickWF`

> The reactive Kick potential: a short-ranged bond well and a long-ranged dispersion well separated by an energy barrier, plus the coordination penalty that lets every particle form exactly one bond. The bond well is a Wang-Frenkel well (finite-ranged: its cut-off lies at `BondCutoffRatio` x `BondDistance`). Single component only.

| Field | Type / unit | Required / default |
|-------|-------------|---------|
| `BondDistance` | number (A) | **required** |
| `BondDepth` | number (K) | **required** |
| `BondCutoffRatio` | number (ratio) | **required** |
| `BarrierSigma` | number (A) | **required** |
| `BarrierHeight` | number (K) | **required** |
| `BarrierCurvature` | number (K/A^2) | absent |
| `Epsilon` | number (K) | **required** |
| `Sigma` | number (A) | **required** |
| `Cutoff` | number (A) | **required** |
| `CoordinationStrength` | number (K) | **required** |
| `SwitchCutoff` | number (A) | **required** |
| `SwitchWidth` | number (A) | **required** |
| `PenaltyWidth` | number (coordination numbers) | **required** |

- **`BondDistance`** - The equilibrium distance of the bond well in Angstrom (where two bonded particles sit).
- **`BondDepth`** - The depth of the bond well in Kelvin (the energy a bond gains).
- **`BondCutoffRatio`** - The cut-off ratio of the bond Wang-Frenkel well: its cut-off lies at `BondCutoffRatio * BondDistance`.
- **`BarrierSigma`** - The position of the barrier top in Angstrom: bonded particles must cross this barrier to separate.
- **`BarrierHeight`** - The height of the barrier in Kelvin.
- **`BarrierCurvature`** - The curvature at the barrier top in K/Angstrom^2; when absent the automatic choice of the potential explorer (the middle of the range that keeps the barrier segments monotonic).
- **`Epsilon`** - The Wang-Frenkel dispersion well: depth in Kelvin.
- **`Sigma`** - The Wang-Frenkel dispersion well: size in Angstrom.
- **`Cutoff`** - The Wang-Frenkel dispersion well: cut-off in Angstrom (the cut-off of the whole potential - pairs further apart do not interact).
- **`CoordinationStrength`** - The strength of the coordination penalty in Kelvin: the energy that pushes every particle towards exactly one bond.
- **`SwitchCutoff`** - The distance in Angstrom where the coordination switch reaches zero: neighbours beyond it no longer count towards the coordination number.
- **`SwitchWidth`** - The width of the coordination switch in Angstrom: it ramps from one full neighbour at `SwitchCutoff - SwitchWidth` to none at `SwitchCutoff`.
- **`PenaltyWidth`** - The width of the coordination penalty in coordination numbers: how sharply the penalty rises as a particle approaches its second bond.

## Coordinate files and formats

The three coordinate files of a run - restart input, movie trajectory,
final state - each take their format from their extension: `.xyz` is
extended XYZ (via `molio`, full precision plus the box as a `Lattice`
entry), `.pdb` is PDB (the box as the `CRYST1` record). The explicit
`RestartFormat` / `TrajectoryFormat` / `FinalCoordinateFormat` keys are
only needed when the file has no recognizable extension - the format
then also completes the file name with the matching extension. The two
must agree: `RestartFile: "start.xyz"` with `RestartFormat: "PDB"` is
rejected, with a message that says which of the two to change. A file
with an unknown extension and no explicit format is rejected as well.

| Phase | Key | Default | Notes |
|-------|-----|---------|-------|
| initial coordinates | `RestartFile` (+ `RestartFormat`) | `coordold.xyz` | read when `InitializeFromScratch` is false; the atom names are matched to the component `Name`s |
| movie trajectory | `TrajectoryFile` (+ `TrajectoryFormat`) | `traject.xyz` | `null` writes no movie file; the frames still go to the `trajectory` group of `output.h5` |
| final state | `FinalCoordinateFile` (+ `FinalCoordinateFormat`) | `coordnew.xyz` | always written, one file per box in the Gibbs ensemble |

A frame is written every `TrajectoryFrequency` cycles.

## The checks the schema cannot make

`SimulationInput::validate()` runs at startup (before the first cycle)
and enforces the cross-field rules; its messages are the `mc.f` ones.
The list, top to bottom:

| Check | Error message |
|-------|---------------|
| system count matches the ensemble (1, or exactly 2 for Gibbs) | `Error Ensemble !!! The {ensemble} ensemble needs {n} system(s), got {m}` |
| at least one component | `Error Components !!! At least one component is needed` |
| Kick potentials only with a single component | `Error ForceField !!! The KickMorse and KickWF potentials are only supported for a single component` |
| unique component names | `Error Name !!! Duplicate component Name '{name}'` |
| identical `TranslationProbability`, `SwapProbability`, `MaximumDisplacement` in all components | `Error Moves !!! ...` |
| one potential type per mixture | `Error ForceField !!! Mixing components with different potentials is not supported` |
| one `ExternalTemperature` everywhere | `Error Temperature !!! All systems must have the same ExternalTemperature` |
| cubic boxes only | `Error Box !!! Only cubic boxes are supported (BoxLengths must be equal)` |
| Gibbs boxes agree on the volume-move settings | `Error Volume !!! ...` |
| `ExternalTemperature` > 0 | `Error Temperature !!!` |
| `MaximumVolumeChange` >= 0 | `Error Deltav !!` |
| `NumberOfCycles` >= 100 | `Minimal 100 Cycles !!!` |
| `SampleFrequency`, `TrajectoryFrequency` >= 1 | `Error SampleFrequency !!!` / `Error TrajectoryFrequency !!!` |
| `WriteRadialLong` only in a fixed-box ensemble (NVT, MuVT) | `Error RadialLong !!! ...` |
| MuVT fugacity: `ExternalPressure` (single component) or each `Fugacity` > 0 | `Fugacity Too Low In Muvt Ensemble !!!` |
| `MaximumDisplacement` >= 0 | `Error Deltax !!` |
| non-empty component `Name` | `Error Name !!! ...` |
| `CreateNumberOfMolecules` >= 0 | `Error Npart !!!` |
| `MaximumDisplacement` at or below a quarter of the smallest box edge | (the Verlet-list skin; checked at run setup) |
| every force-field parameter finite and positive | `Error Epsilon/Sigma/Cutoff !!! ...` |
| Wang-Frenkel: `Cutoff` > `Sigma` | `Error Cutoff !!! The Wang-Frenkel Cutoff must be larger than Sigma` |
| Kick: `BondBeta` > 0, `BondCutoffRatio` > 1, `SwitchWidth` and `PenaltyWidth` > 0 | `Error Kick !!! ...` |
| Kick: `BondDistance` < `BarrierSigma` < the dispersion minimum | `Error Kick !!! Need BondDistance < BarrierSigma < ...` |
| Kick: the barrier above both wells (`> -BondDepth`, `> -Epsilon`) | `Error Kick !!! The BarrierHeight must lie above both wells ...` |
| Kick: `SwitchCutoff` within `Cutoff` | `Error Kick !!! The SwitchCutoff ... lies beyond the Cutoff ...` |
| Kick: a bond counts fully (`SwitchCutoff - SwitchWidth` outside `BondDistance`) | `Error Kick !!! ... a bond must count fully ...` |
| the coordinate files' formats resolvable and consistent | `Error Format !!! ...` |

## Complete examples

The `examples/` directory holds one runnable input per use case - every
one of them passes the schema and the run validation:

| File | What it shows |
|------|---------------|
| `examples/nvt.json` | argon (Lennard-Jones) in the NVT ensemble, 256 particles in a 23.4 A box at 87.3 K |
| `examples/npt.json` | the NPT ensemble: `ExternalPressure` and the volume moves |
| `examples/gibbs.json` | the Gibbs ensemble: two `Systems` entries, shared volume |
| `examples/mixture.json` | an Ar/Xe mixture: two `Components`, Lorentz-Berthelot combining |
| `examples/muvt.json` | the grand-canonical ensemble (needs `--features muvt`): `CreateNumberOfMolecules: 0`, the particles come from the insertions |
| `examples/kick-morse.json` | the reactive KickMorse potential with all 13 parameters |
| `examples/kick-wf.json` | KickWF: the same with a Wang-Frenkel bond well (`BondCutoffRatio` instead of `BondBeta`) |

```sh
./target/release/mc examples/nvt.json     # run one of them
```

The smallest input that runs is `examples/nvt.json` minus the defaults -
six required keys, everything else defaulted:

```json
{
  "SimulationType": "MonteCarlo",
  "Ensemble": "NVT",
  "NumberOfCycles": 100,
  "NumberOfInitializationCycles": 10,
  "Systems": [
    { "Type": "Box", "BoxLengths": [23.4, 23.4, 23.4], "ExternalTemperature": 87.3 }
  ],
  "Components": [
    { "Name": "Ar", "CreateNumberOfMolecules": 256, "MaximumDisplacement": 2.0 }
  ]
}
```

## Using `input.schema.json`

### What the schema is

`input.schema.json` (repository root) is a [JSON Schema](https://json-schema.org/)
(draft 2020-12) of the whole input, generated from the same Rust structs
that read the file - `SimulationInput`, `SystemInput`, `ComponentInput`
and the force-field parameter structs in `src/input/`, via
[`schemars`](https://graham.cool/schemars/). Because both the reader
and the schema come from one definition, they agree by construction:
every key the schema accepts exists, every type matches, every default
listed is the default applied, and the `deny_unknown_fields` rule of the
reader is the schema's `additionalProperties: false`.

It knows, per field:

- the **type** (number, integer, string, boolean, array) and, for the
  enumerated ones, the **accepted spellings** (`"NVT"`, `"CSV"`, ...);
- which keys are **required** and what the **default** of the rest is;
- the **description** of every field, written for humans (the same text
  as the rustdoc of the structs).

### Printing and regenerating it

```sh
cargo run --features muvt -- --schema > input.schema.json
```

Run it from the repository root after changing an input struct. The
`--features muvt` matters: only a build with the feature can list the
MuVT ensemble, so the committed schema always includes it. The test
`committed_schema_is_current` (it runs under `cargo test --features
muvt`) fails while the committed file is stale, with exactly that
command in its message - the schema cannot drift either.

`mc --schema` also prints it to stdout at any time without writing
anything:

```sh
./target/release/mc --schema        # the schema of the input, then exit
```

### Editor support (live validation and completion)

The repository wires the schema into VS Code (`.vscode/settings.json`),
so `input.json` and `examples/*.json` validate while you type:

- a misspelled or unknown key is underlined immediately
  (`additionalProperties: false`), the hover lists the accepted keys;
- missing required keys are flagged with a quick fix;
- `Ctrl+Space` completes the keys and the enum values, and the hover
  shows the full description and default of every field.

The same mapping works for any file pattern you want; add it to the
workspace or user settings:

```jsonc
{
  "json.schemas": [
    { "fileMatch": ["my-experiment.json"], "url": "./input.schema.json" }
  ]
}
```

Any other editor with JSON Schema (draft 2020-12) support can use the
same file: JetBrains IDEs (Settings > Languages & Frameworks > Schemas
and DTDs > JSON Schema Mappings), Neovim's `jsonls` (a `schemas` entry
in the LSP settings), Emacs' `lsp-mode`, or an online validator.

**Do not put `"$schema": "./input.schema.json"` inside the input file
itself.** Editors love that key, but `mc` rejects it as an unknown key
(like every key the input structs do not know) - associate the schema
through the editor settings instead, or remove the line before running.

### Validating from the command line

The same check without an editor, e.g. in a script that prepares runs:

```sh
pip install check-jsonschema
check-jsonschema --schemafile input.schema.json my_input.json
```

or with Python directly:

```python
import json
from jsonschema import Draft202012Validator

schema = json.load(open("input.schema.json"))
Draft202012Validator(schema).validate(json.load(open("my_input.json")))
```

Both report every violated rule with the JSON path of the offending
value - all of them at once, not just the first.

### What the schema checks - and what it leaves to the run

The schema is structural: keys, types, enum spellings, required fields.
The physics - cross-field rules that need more than one value - is
checked by the program itself, at startup, before the first cycle
(`SimulationInput::validate`; the messages are the FORTRAN `mc.f` ones,
`Error ... !!!`). See
[the checks the schema cannot make](#the-checks-the-schema-cannot-make).
A file that passes the schema can still be rejected by the run - the
reverse cannot happen: everything the schema rejects is also a run
error.

### From Rust

The crate exposes the same machinery, so tools can validate or complete
inputs without shelling out to the binary:

```rust
use mc::input::SimulationInput;

// The schema of input.json, as a pretty-printed JSON string.
let schema = SimulationInput::schema();

// Read and check one input: into_settings() validates first.
let input: SimulationInput = serde_json::from_str(&text)?;
let settings = input.into_settings()?;   // Err("Error ... !!! ...") on bad input
```
