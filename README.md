# mc — Monte Carlo in the NVT, NpT, muVT and Gibbs ensembles

A Rust port of an old Fortran MC code (developed by TJH Vlugt and B Smit) with
Gibbs-ensemble Monte Carlo: The original Lennard-Jones reduced units code
now supports real units Lennard-Jones or Wang-Frenkel
potentials (also mixtures) and the reactive Kick bond-barrier-dispersion
potentials with a coordination penalty, in cubic boxes, with
translation, particle swap and volume moves, and the matching ensemble
averages.

> **muVT is a cargo feature, off by default.** The grand-canonical (muVT)
> ensemble is compiled only with `--features muvt`; without it an input
> with `"Ensemble": "MuVT"` is rejected. With it, `examples/muvt.json`,
> the muVT tests and the `muvt` FORTRAN-comparison cases run:
>
> ```sh
> cargo run --release --features muvt -- examples/muvt.json
> cargo test --features muvt
> cargo bench --bench fortran_comparison --features muvt
> ```

## Usage

```sh
cargo build --release
./target/release/mc [path/to/input.json]   # default: input.json in the cwd
./target/release/mc --schema                # print the JSON schema of the input
./target/release/mc --full-scan [input.json]        # MaxWalkLevel FullScan (see below)
./target/release/mc --max-walk-level=grid [input.json]  # ... or AUTO / LIST
```

The input is a RASPA3-style JSON file; see `examples/nvt.json`,
`examples/npt.json`, `examples/muvt.json`, `examples/gibbs.json` and
`examples/mixture.json` (argon: epsilon = 119.8 K, sigma = 3.405 A,
39.948 amu), `examples/kick-morse.json` and `examples/kick-wf.json`
(the Kick potentials, below). The input reference below condenses the
format and `input.schema.json`; the full field table - every field
with its type, unit, default and description - is the rustdoc of
`src/input/mod.rs`.

The optional `Description` field holds free text - the goal of the
simulation, or the material it models. Nothing is done with it: the
run prints it as the first line of its report and records it as the
`description` attribute of the `input` group of `output.h5` (the
spellings `Title` and `Titel` are accepted too).

Unknown keys are an input error at every level - and
`input.schema.json` makes the editors catch them while typing. What
the schema knows and how it stays current is the
[input reference](#input-reference) below.

Every component's `ForceField` names its potential and gives its
parameters under `Parameters`; each potential accepts exactly its own
parameter names (anything else is an input error):

```json
"ForceField": {
  "Potential": "LennardJones",
  "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5 }
}
```

| `Potential`    | `Parameters` (* optional) |
|----------------|---------------------------|
| `LennardJones` | `Epsilon`\* (K), `Sigma`\* (A), `Cutoff`\* (A) - defaults 1 K, 1 A, 2.5 A |
| `WangFrenkel`  | as `LennardJones`; `Cutoff` > `Sigma` |
| `KickMorse`    | `BondDistance`, `BondDepth`, `BondBeta` (1/A), `BarrierSigma`, `BarrierHeight`, `BarrierCurvature`\* (K/A^2), `Epsilon`, `Sigma`, `Cutoff`, `CoordinationStrength`, `SwitchCutoff`, `SwitchWidth`, `PenaltyWidth` |
| `KickWF`       | as `KickMorse`, with `BondCutoffRatio` (r_c/sigma of the bond well) in place of `BondBeta` |

### Kick potentials (KickMorse, KickWF)

"Potential 1" of the pair potential explorer: a chemical bond well
(Morse or Wang-Frenkel, minimum `-BondDepth` at `BondDistance`), a
barrier (`BarrierHeight` at `BarrierSigma`, curvature
`BarrierCurvature`) and a Wang-Frenkel dispersion well (`Epsilon`,
`Sigma`, `Cutoff` as in the `WangFrenkel` potential: minimum `-Epsilon`
at `Cutoff sqrt(3 / (1 + 2 (Cutoff/Sigma)^2))`, zero at `Cutoff`, the
cut-off of the potential), joined by C² quintic Hermite
segments - plus a coordination penalty that allows one bond per particle
but not more:

```text
n_i = sum_j s(r_ij)              s: Hermite switch, 1 below SwitchCutoff - SwitchWidth, 0 beyond SwitchCutoff
E_c = CoordinationStrength sum_i [P(n_i) - P(0)],   P(n) = (n-1)^2 (1 + tanh((n-1)/PenaltyWidth))/2
```

- Energies in Kelvin (the explorer's kJ/mol x 120.2722), distances in A.
- Only `BarrierCurvature` is optional: it defaults to the explorer's
  automatic choice, the middle of the range that keeps both segments
  monotonic. The four penalty settings (`SwitchCutoff`, `SwitchWidth`,
  `PenaltyWidth`, `CoordinationStrength`) have no defaults.
- A bond counts fully: `SwitchCutoff - SwitchWidth` must not lie inside
  `BondDistance` (`s(r_b) = 1`), and `SwitchCutoff` not beyond `Cutoff`.
- The initial configuration (`InitializeFromScratch`) is built from
  monomers and dimers: each box gets the dimer fraction `x` of the ideal
  equilibrium `2M <-> D` at its density `rho` and the temperature,
  `K rho (1 - x)^2 = x` (`rho_D = K rho_M^2 / 2`) with `K = int_0^BarrierSigma 4 pi r^2
  exp(-u(r)/T) dr`. Dimers (at `BondDistance`, random orientation) and
  monomers are placed as units with no particle of another unit within
  the switch, so no overlap removal changes that ratio.
- `InitialDimerFraction` (component, optional, Kick only) sets `x`
  directly instead, the same in every box: e.g. `0.6667` starts with one
  dimer per monomer. It is rejected for any other potential.
- Single component only; all ensembles. The coordination numbers are
  kept like the energy: a full count at the start (`Initial Coord.`),
  running updates by every move (each particle stores its committed
  count and the trial count of the move in progress), and a full count of
  the final state that checks the running values (`Coordination Diff`,
  `Coord. Max Diff`). The moves and the per-cycle virial find the pairs
  within the switch through a second Verlet list with `SwitchCutoff` as
  its cut-off, maintained with the pair list (same drift counters and
  skin policy), so only the start and end counts are O(N^2). Each list
  switches itself off where it cannot pay: with a long `Cutoff` the pair
  list is often off while the short coordination list is still on. The penalty energy is part of the energy, its
  virial part of the pressure, and `results` gets the mean coordination
  number per cycle (`coordination`, `coordination_box1`/`_box2`).

A run writes:

| File            | Content                                              | Units                |
|-----------------|------------------------------------------------------|----------------------|
| `results.csv`   | per cycle: density, energy per particle, pressure     | A^-3, K, Pa          |
| `rho.csv`       | density histogram (NpT and Gibbs)                    | A^-3                 |
| `radial.csv`    | radial distribution function g(r) to the cut-off (optional `WriteRadial`, any ensemble) | r in A, g dimensionless |
| `radial_long.csv` | full-range g(r) to half the box (optional `WriteRadialLong`, fixed-box ensembles only) | r in A, g dimensionless |
| `output.h5`     | the tables above at full precision as HDF5 groups, plus the `input` group (the reproduction record of the run) and the `trajectory` group (the timesteps, see below) | as above, `unit` attributes |
| `traject.xyz`   | movie trajectory (XYZ or PDB, via molio); one frame every `TrajectoryFrequency` cycles, `TrajectoryFile: null` writes none | A                    |
| `coordnew*.xyz` | final coordinates, one file per box                  | A                    |

The CSV tables are rounded for reading (six decimals, scientific
notation for the extreme magnitudes); `output.h5` holds the exact
`f64`s - it is the full-truth output. The movie trajectory takes a
frame every `TrajectoryFrequency` cycles (default 1, like
`SampleFrequency`); with `TrajectoryFile: null` no movie file is
written at all, and `output.h5` then still holds the trajectory in
its `trajectory` group: per box (`box_1`, `box_2` for Gibbs) one
subgroup per saved timestep (`cycle_NNNNNN`) with the box size (the
cubic `Lattice`/`CRYST1` geometry) as the attribute `box_length_A`
and the particles as the flat `positions_A` dataset (`x, y, z` per
particle, unscaled) plus the `species` dataset - the same
timesteps the movie file would show, at full precision. The final
coordinates (the restart point) are written in every configuration.

The stdout report of a run is sectioned, every section under a
`====` header: `<ENSEMBLE> Ensemble`, `Input`, `Initial
Configuration`, `Initial State`, `Averages`, `Run Statistics` and
`Final State`. All per-box outputs are real tables: a header row
(`Quantity`, `Unit`, one `Box n` column per system, `Description`),
a rule, then one vertically aligned row per quantity - every box its
own column, the values right-aligned in one width per table. A
single-box run prints only the `Box 1` column and nothing about
box 2. The values print with six decimals (integral counts plain,
extreme magnitudes in scientific notation); the exact numbers live
in `output.h5` (the CSV tables are rounded the same way). The `Input` section prints every setting of the
input file: the cycle counts, the temperature, pressure and box
lengths, the move probabilities (raw as given and normalized as they
run), the sampling frequency, the RNG seed the run actually uses (a
wall-clock seed is printed like an input `RandomSeed`), the coordinate
files and their formats, and every component with its mass, creation
count, fugacity and its full force field (the potential and every
parameter under its input name). The `Initial State` section summarizes
the state the cycle loop starts from, per box: box lengths, particle
counts (total, per box and per species), densities, energies, virials
and (Kick) the mean coordination. The `Averages` section lists the
ensemble averages (`<E> [K]`, `<P> [Pa]`, ...) the same way. The `Run
Statistics` section prints the success rate of every move the ensemble
actually runs - `translation success [%]`, plus `swap success [%]`
(Gibbs, counted in the donor box), `insertion success [%]` /
`removal success [%]` (muVT) and `volume success [%]` (NpT and Gibbs;
the joint Gibbs exchange counts in both boxes); a move type the
ensemble does not run gets no row - together with the wall-clock
throughput: the attempted and accepted trial moves per box, atom
moves/s, Matom moves/s, cycles/hour and the wall time of the cycle
loop. The `Final State` section is the end-of-run energy check: the
final geometry and the running bookkeeping against the full
recomputation, per box (`Energy Diff [%]`, ...).

The `input` group of `output.h5` is the exact reproduction record of
the run: the scalar settings as attributes of the group (under their
input names with the unit, e.g. `temperature_K`, `random_seed`), one
subgroup per component (`component_1`, ...) holding its name, mass,
creation count, fugacity and full force field (the potential and every
parameter as attributes, e.g. `Epsilon_K`), and the `initial_state`
subgroup with one subgroup per box (`initial_state/box_1`, ...) holding
the box length and the `positions_A` (flat `x, y, z` per particle) and
`species` datasets of the configuration the cycle loop started from,
plus the code version. With the same code, the record reproduces the
run bit for bit: rebuild the input JSON from the attributes, restart
from `initial_state` (or, from scratch, let the recorded seed regenerate
the same initial configuration). In Python:
`h5py.File("output.h5")["input"].attrs["random_seed"]`,
`h5py.File("output.h5")["input/initial_state/box_1/positions_A"][:]`.

The tables `results`, `rho` and `radial` are written as `.csv` files
and/or as groups of `output.h5`, chosen with the optional input field
`"OutputFormat"`: `"CSV"`, `"HDF5"` or `"Both"` (the default; lowercase
is accepted too). Both radial tables are opt-in input options:
`"WriteRadial": true` histograms the pairs of box 1 up to the largest
pair cut-off - valid in every ensemble (the cut-off does not depend on
the box, also under volume moves and insertions/removals) and gathered
from the Verlet neighbor list / cell grid (see `src/neighbors/`);
`"WriteRadialLong": true` adds the full-range `radial_long` table, the
FORTRAN range up to half the box over all pairs - only the fixed-box
ensembles (NVT, MuVT) pass validation, and enabling both is legal but
warned about (the long histogram already contains the cut-off range).
Both formats use the same column names, with the unit
as a suffix - one header row per `.csv` file, one 1-D dataset per column
in the group of the same name in `output.h5` (written by the pure-Rust
`hdf5-pure` crate, no HDF5 C library needed). Gibbs runs get
`_box1`/`_box2` before the unit (`pressure_box1_Pa`).

| Table     | Columns                                                        |
|-----------|----------------------------------------------------------------|
| `results` | `cycle`, `rho_A^-3`, `energy_per_particle_K`, `pressure_Pa` (+ `coordination` for a Kick potential) |
| `rho`     | `rho_A^-3` (bin centre), `p` or `p_box1`/`p_box2` (probability per bin) |
| `radial`  | `r_A` (bin centre), `g(r)` (dimensionless)                     |
| `radial_long` | `r_A` (bin centre), `g(r)` (dimensionless)                 |

In `output.h5` every dataset with a unit also carries it as the `unit`
attribute. In Python: `pandas.read_csv("results.csv")["pressure_Pa"]`,
or `h5py.File("output.h5")["results/pressure_Pa"][:]`.

## Input reference

The input is one JSON object in the RASPA3 style: `PascalCase` keys, a
`Systems` array with the simulation boxes and a `Components` array with
the particle species. It replaces the fixed-format FORTRAN `Input` file
(the mapping is documented in `src/input/mod.rs`, where every field
also carries its rustdoc: type, unit, default, description). The
smallest input that runs - six required keys, everything else
defaulted:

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

The rules of the format:

- **Unknown keys are an error at every level** (top level, each
  system, each component, each parameter block): a typo can never
  silently disable a setting. The error message lists every accepted
  key.
- Values are in the RASPA3 unit system: lengths in Angstrom,
  temperature in Kelvin, pressure and fugacity in Pascal, mass in
  amu, and all energies (well depths, barriers) in Kelvin.
- Exactly the keys of the ensemble: one `Systems` entry for NVT, NPT
  and MuVT (MuVT needs the cargo feature: `cargo run --features muvt`),
  exactly two for Gibbs, which must agree on their volume-move
  settings.
- The three coordinate files - restart input, movie trajectory, final
  state - each take their format from the extension (`.xyz` is
  extended XYZ, `.pdb` is PDB); the explicit `RestartFormat` /
  `TrajectoryFormat` / `FinalCoordinateFormat` keys are only needed
  for names without a recognizable extension, and
  `TrajectoryFile: null` writes no movie file.
- `examples/` holds one runnable input per use case: the four
  ensembles, an Ar/Xe mixture, and the two Kick potentials.

The physics - cross-field rules that need more than one value - is
checked by the program itself, at startup before the first cycle
(`SimulationInput::validate`; the messages are the FORTRAN `mc.f`
ones, `Error ... !!!`): the system count matches the ensemble,
component names are unique, one potential type per mixture, cubic
boxes only, positive temperatures and fugacities, the Kick ordering
(`BondDistance` < `BarrierSigma` < the dispersion minimum, the
barrier above both wells), the file formats resolvable and consistent,
and so on. A file that passes the schema can still be rejected by the
run; the reverse cannot happen - everything the schema rejects is also
a run error.

### `input.schema.json`

`input.schema.json` (repository root) is a
[JSON Schema](https://json-schema.org/) (draft 2020-12) of the whole
input, generated from the same Rust structs that read the file -
`SimulationInput`, `SystemInput`, `ComponentInput` and the
force-field parameter structs in `src/input/` - via
[`schemars`](https://graham.cool/schemars/). Reader and schema come
from one definition, so they agree by construction: every key the
schema accepts exists, every type matches, every listed default is the
default applied, and the reader's `deny_unknown_fields` is the
schema's `additionalProperties: false`.

Per field it knows:

- the **type** (number, integer, string, boolean, array) and, for the
  enumerated ones, the **accepted spellings** (`"NVT"`, `"CSV"`, ...);
- which keys are **required** and the **default** of the rest;
- the **description** of every field, written for humans (the same
  text as the rustdoc of the structs).

That makes the schema a live input checker rather than just
documentation:

- **Printing and regenerating.** `mc --schema` prints it to stdout at
  any time without writing anything. After changing an input struct,
  regenerate the committed file - the test
  `committed_schema_is_current` (under `cargo test --features muvt`)
  fails while it is stale, with exactly this command in its message:

  ```sh
  cargo run --features muvt -- --schema > input.schema.json
  ```

  The `--features muvt` matters: only a build with the feature can
  list the MuVT ensemble, so the committed schema always includes it.
- **Editor support.** The repository wires the schema into VS Code
  (`.vscode/settings.json`) for `input.json` and `examples/*.json`:
  a misspelled or unknown key is underlined immediately, missing
  required keys are flagged with a quick fix, `Ctrl+Space` completes
  the keys and enum values, and the hover shows the description and
  default of every field. Any editor with JSON Schema (draft 2020-12)
  support can use the same file: JetBrains IDEs (JSON Schema
  Mappings), Neovim's `jsonls`, Emacs' `lsp-mode`. Do not put
  `"$schema": "./input.schema.json"` inside the input file itself:
  editors love that key, but `mc` rejects it as an unknown key -
  associate the schema through the editor settings instead.
- **Structural vs. run checks.** The schema is structural: keys,
  types, enum spellings, required fields. Everything that needs more
  than one value (the checks above) is `SimulationInput::validate`'s
  job at run time.
- **From Rust.** The crate exposes the same machinery, so tools can
  validate or complete inputs without shelling out to the binary:

  ```rust
  use mc::input::SimulationInput;

  # fn main() -> Result<(), Box<dyn std::error::Error>> {
  # // The doctest reads one of the shipped example inputs.
  # let text = std::fs::read_to_string(
  #     "examples/fortran-comparison/nvt/input.json",
  # )?;
  // The schema of input.json, as a pretty-printed JSON string.
  let schema = SimulationInput::schema();

  // Read and check one input: into_settings() validates first.
  let input: SimulationInput = serde_json::from_str(&text)?;
  let settings = input.into_settings()?;   // Err("Error ... !!! ...") on bad input
  # let _ = (schema, settings);
  # Ok(())
  # }
  ```

## Units

The RASPA3 unit system (see `src/units.rs`): length in Angstrom, time in
picosecond, mass in amu, charge in elementary charges, temperature in
Kelvin. Energies (and virials and chemical potentials) are expressed in
Kelvin through the Boltzmann constant, so the Metropolis factor is
`exp(-U[K] / T[K])`. Pressure is input and output in Pascal and
internally `Kelvin/Angstrom^3`, so `P * V` is directly an energy in
Kelvin. The FORTRAN code works in reduced LJ units; `units::ReducedUnits`
converts between the two for output comparisons (see
`tests/fortran_units.rs`).

## Documentation (local, like crates.io / docs.rs)

The rustdoc of the crate is the full reference: every module header,
every function, the module index of `src/lib.rs` - and the crate's
landing page also carries this README (with its input reference
section), like the front page of a published crate. Build it once,
serve it with any static file server, and read it in a browser:

```sh
cargo doc --features muvt --no-deps    # --no-deps: only this crate
python3 -m http.server 8000 -d target/doc
```

The landing page (`http://localhost:8000/mc/`; the root redirects there)
holds, in order: the crate docs with the module table, this README
(usage, the input reference, outputs, units, testing, benchmarking) - and the sidebar lists the modules and the full API with a
search box. The `--features muvt` includes the muVT docs (without it
they are absent, like the feature itself). `target/doc/index.html` is a
hand-written redirect to `mc/`; `cargo clean` removes it (recreate it
or navigate to `/mc/`). The doc build is warning-clean; rustdoc's
broken-link lints guard the links of the embedded pages too.

How to reach the server depends on where it runs:

**Direct (a Linux desktop, or a native terminal on the machine that
built the docs):** the commands above are everything; open
`http://localhost:8000` in the local browser.

**WSL (the docs build inside Windows' Linux subsystem):** run the
server inside WSL, open `http://localhost:8000` in the *Windows*
browser - WSL 2 forwards its localhost to Windows automatically, no
setup needed. If that does not work (an old WSL, or the
`localhostForwarding` setting disabled in `.wslconfig`), use the WSL IP
instead: `wsl hostname -I` prints it (from inside WSL: `hostname -I`),
and `http://<that-ip>:8000` reaches the server (the Python server binds
all interfaces by default). Windows-side firewall: the first request
may pop up the "allow access" dialog - allow it on private networks.

**SSH (the docs build on a remote machine - a workstation, a cluster
login node):** the server must run there, next to `target/doc`, and the
port must be tunneled home. One terminal:

```sh
ssh -L 8000:localhost:8000 <user>@<remote>
# once logged in, on the remote:
cd /path/to/mc && python3 -m http.server 8000 -d target/doc
```

then open `http://localhost:8000` on the *local* machine: the `-L`
tunnel forwards local port 8000 to port 8000 on the remote's
`localhost`, so nothing is exposed to the network in between - the
docs stay between the two machines, like the SSH session itself. Add
`-N` to the ssh line to open a tunnel-only session (no shell), and keep
it open while browsing. `ssh -L` works from Windows too (PowerShell,
PuTTY: Connection > SSH > Tunnels: Source port 8000, Destination
`localhost:8000`, then open `http://localhost:8000` in the browser).

## Testing

```sh
cargo test                                        # everything
cargo test --test e2e -- --nocapture              # end-to-end per ensemble, with wall-clock times
cargo test --test fortran_units -- --nocapture    # reduced-unit comparison with the FORTRAN outputs
```

The suite is: unit tests per module (including the Verlet-list tests
of `src/neighbors/` and the ignored tuning experiments that re-measure
its defaults - `skin_tuning_experiment` for the skin width,
`list_fraction_tuning_experiment` and
`stencil_fraction_tuning_experiment` for the two size fractions, run
with `cargo test --release --lib -- --ignored --nocapture`), e2e runs
of the binary for every ensemble at 256 particles and NVT at 1024
(with timing), the FORTRAN-unit comparisons, the performance report,
and the memory checks below. Optionally, the flag --test-threads=N, with N
a number of cores, will run the test suite in parallelized.

## Benchmarking

```sh
cargo bench                                       # criterion statistics + the FORTRAN comparison
cargo bench --bench mc                            # only the criterion statistics of the hot functions
cargo bench -- --test                            # one smoke iteration of each benchmark
cargo bench --bench fortran_comparison            # only the FORTRAN-vs-Rust comparison
cargo bench --bench fortran_comparison -- 5      # 5 runs per case (default 3)
cargo bench --bench fortran_comparison --features profiling # + one flamegraph per case
cargo test --test performance -- --nocapture     # timing report as a test (debug profile)
```

Benchmarked functions (`benches/mc.rs`, argon at liquid density, at
256, 1024 and 2048 particles): `System::epart` with
`WalkMode::FullScan` (the O(N) full scan) and with `WalkMode::Auto`
(the Verlet-list gather of the translation moves, `src/neighbors/`),
`verlet-rebuild` (one full list rebuild), `System::etot` (O(N^2),
the inner loop of the volume moves), an
N-trial translation sweep, Gibbs sweeps (2x128 and 2x512 particles)
and `RadialSampler::sample`. The timing test prints us/call and
Mpair-evals/s; its assertions only guard against catastrophic
regressions. Note that at 256 particles (and in the reduced-unit
comparison cases) the neighbor list disables itself by its
volume-fraction cutoff, so its benches there measure the full-scan
fallback.

### FORTRAN comparison (`benches/fortran_comparison.rs`)

A wall-clock comparison against the FORTRAN reference code over the
four ensembles, one directory per ensemble in
`examples/fortran-comparison/` (`nvt`, `npt`, `muvt`, `gibbs`). Each
case is the same "Verlium" test fluid - a single Lennard-Jones
component (`epsilon` = 100 K, `sigma` = 3 A, cut-off `Rcut` =
2.5 sigma) - with **512 particles per box** at the reduced density
`rho*` = 0.5 (a 30.24 A box), the reduced temperature `T*` = 1.5, and
a maximum displacement of 0.05 sigma. That displacement is small
against the cut-off, so the Verlet list stays on for the whole run
(its sphere covers ~12% of the box, far below the 40% self-off
threshold): these cases measure the accelerator, not its fallback.
The run length is 1250 cycles (250 equilibration + 1000 production),
the step sizes fixed like the FORTRAN code (`AdjustMoveSizes: false`)
and `MaxWalkLevel: Auto` in the input file - the bench overrides the
level on the command line.

Each case is timed at four settings, and the bench tabulates them:

| column | what runs |
|---|---|
| `fortran` | the reference `mc.f` (`gfortran -O3`): plain full scans |
| `FullScan` | the port with `--max-walk-level=fullscan`: the same plain scans, no list or grid built - the apples-to-apples kernel comparison |
| `Grid` | the port with `--max-walk-level=grid`: the cell-grid stencil serves the probes and the whole-box energies |
| `List` | the port with `--max-walk-level=list`: the Verlet-list gather - the full acceleration, what the input's `Auto` selects |

The table prints the mean wall time per cell plus the ratios
`Grid/Scan`, `List/Scan` (what the grid and the list buy over the
plain scan of the same binary) and `List/FORTRAN` (where the
accelerated port stands against the reference).

Each directory holds a single `input.json` (RASPA3 unit system), the
one file to edit: the bench generates the fixed-format FORTRAN
`Input` from it for every run, converted to the reduced Lennard-Jones
units of the FORTRAN code (epsilon and sigma of the component are the
units). Inputs the FORTRAN code cannot run - more than one component,
a non-Lennard-Jones potential, a cut-off other than 2.5 sigma, a
restart instead of a start from scratch, tuned step sizes, or a list
sphere above the self-off fraction (the cases are built for the
accelerated regime) - stop the bench with a message. The generated
`Input` files stay in the printed run directory. Both codes are
compiled with optimizations: the FORTRAN sources with `gfortran -O3`
before every run, the Rust binary by `cargo bench` itself (the bench
profile, passed to the bench as `CARGO_BIN_EXE_mc`). Without
`gfortran` the bench skips itself with a message instead of failing.
Every run happens in a fresh temporary directory, so neither
program's output files collide. A case filter keeps single-case runs
tractable: `cargo bench --bench fortran_comparison -- 3 nvt` (the
muVT case needs `--features muvt`). With `--features profiling` the
first `List` run of each case is also profiled, and its flamegraph is
stored as `flamegraph.svg` next to the case's `input.json` (see
Profiling); without the feature the bench prints a skip note and its
timings stay profiler-free.

Reference result (1 run per cell, laptop on battery): the port's
plain `FullScan` runs at the FORTRAN wall clock on the fixed-box
ensembles (nvt 8.7 vs 8.4 s) and somewhat above it where the O(N^2)
whole-box energies dominate (npt 12.9 vs 10.2 s), so the kernels are
on par - and the acceleration does the rest. The grid stencil cuts a
run to 0.56-0.71x of the full scan, the Verlet list to 0.34-0.56x:

```text
case     fortran   FullScan   Grid    List    Grid/Scan  List/Scan  List/FORTRAN
nvt        8.38 s    8.67 s  5.67 s  3.68 s      0.65x      0.42x        0.44x
npt       10.23 s   12.94 s  9.18 s  4.40 s      0.71x      0.34x        0.43x
muvt       5.48 s    7.03 s  4.27 s  3.93 s      0.61x      0.56x        0.72x
gibbs     30.67 s   29.06 s 16.19 s 15.70 s      0.56x      0.54x        0.51x
```

The accelerated port is 1.4-2.3x faster than the `-O3` FORTRAN
reference. The list gains the most where probes dominate (npt: every
volume trial's whole-box energy through the list), the least on muVT
(its insertion probes test arbitrary positions and walk the grid
either way) and Gibbs (the volume exchange is O(N^2) on both boxes,
and the grid tier serves much of it).

## Lints

`cargo clippy-all` (the `.cargo/config.toml` alias expands it to
`clippy --all-targets --all-features`, so the invocation lints all
targets with all features, also in the pre-commit hook and in CI)
runs the pedantic group, minus the lints `Cargo.toml` allows with a
reason (`[lints.clippy]`: the `as` casts, exact float comparisons,
verbatim reference literals, physics names). Adding
`-- -W clippy::pedantic` on the command line overrides that list.

## Git commit rules

The rules live in `.cargo-husky/hooks/` (versioned scripts) and are
installed automatically: the `cargo-husky` dev-dependency (its
`user-hooks` mode) copies them into `.git/hooks` on every
`cargo build`, so every developer gets them after pulling. Edit the
scripts there, not the copies in `.git/hooks`.

| Hook | Runs | Rule |
|------|------|------|
| pre-commit | `cargo fmt && git add -u`, then `cargo clippy-all -- -D warnings` | the code is auto-formatted and re-staged, and clippy must pass; otherwise the commit is rejected |
| pre-push | `cargo test` | the test suite must pass before a push |

The `.cargo/config.toml` alias makes every clippy run - including the
hook's - lint all targets (tests, benches) with all features (muvt,
profiling), and `-D warnings` turns the pedantic warnings of the Lints
section into errors, rejecting the commit. On failure the hook prints
`cargo clippy-all` for you to run and solve the issues manually (no
`--fix` is suggested).

## Profiling

```sh
cargo bench --bench flamegraph                   # release profile: writes target/flamegraph.svg
cargo bench --profile dev --bench flamegraph     # the debug-profile variant
cargo run --release --features profiling         # a run writes flamegraph.svg in the cwd
cargo bench --bench fortran_comparison --features profiling # one flamegraph per comparison case
cargo test --features profiling --test e2e -- --nocapture           # e2e flamegraph (debug)
cargo test --release --features profiling --test e2e -- --nocapture  # e2e flamegraph (release)
```

Where each flamegraph goes:

| Command | Flamegraph file |
|---------|-----------------|
| `cargo bench --bench flamegraph` (either profile) | `target/flamegraph.svg` in the repository (fixed path, also with `CARGO_TARGET_DIR` set) |
| `cargo run --features profiling` | `flamegraph.svg` in the directory the run starts in |
| `cargo bench --bench fortran_comparison --features profiling` | `examples/fortran-comparison/<case>/flamegraph.svg`, the first Rust run of each case |
| `cargo test --features profiling --test e2e` | `/tmp/mc_e2e_flamegraph/flamegraph.svg` (the system temp dir) |

The FORTRAN comparison bench writes its flamegraphs only with the
`profiling` feature, which builds the compared Rust binary with the
profiler - every Rust run then carries the sampling overhead, so for
honest timings run the bench without the feature. Without it the bench
profiles nothing and prints how to enable it. The stored
`flamegraph.svg` next to each `input.json` is gitignored
(`flamegraph.svg` in `.gitignore`), like the runs' other output files.

(Note: `cargo bench --test e2e` runs nothing - it puts the test harness
into bench mode, in which every `#[test]` is reported as ignored and
only legacy `#[bench]` items would run. Use `cargo test --release` for
release-profile test runs.)

The flamegraph bench runs the hot loops in-process under the pprof
sampling profiler (~1 kHz) and writes an SVG ready for a browser; as a
bench it builds with the release profile by default (line tables are
enabled in Cargo.toml so the profiler can resolve function names), and
it is a dedicated bench binary so only the simulation shows up in the
profile. With the `profiling` feature the binary itself is profiled.

## Memory checks

```sh
cargo test --test memory -- --nocapture
```

`tests/memory.rs` installs a counting global allocator and verifies
that the translation hot loop does not allocate at all, that the
volume moves only allocate their position snapshot (~1 allocation per
move), and that ensembles return every byte when dropped (leak check
after each phase). It also reports the peak memory of a 256-particle
simulation.

## Performance TODO

From the flamegraph of the benchmarking workload
(`cargo bench --bench flamegraph`, ~625 profiler samples, release
profile; the workload follows the driver at its natural ratio). The
compute time splits as:

```text
epart  ~75%  (49% via the translation moves, 26% via the Widom
              insertions of sample_mu)
radial ~20%  (RadialSampler::sample, O(N^2) pair histogram)
etot    ~3%  (the inner loop of the volume moves)
```

and inside `epart` the release profile shows the visible hot kernel to
be `ForceField::energy_virial` -> `LennardJones::cutoff_energy` ->
`f64::powi`: the per-pair recomputation of the cut-off shift
(`powi(6)` and `powi(3)` per pair). The Lorentz-Berthelot
`ForceField::combine` is inlined into the `epart` loop in release (no
separate frame) but still executes per pair - in the debug profile,
where the frames are visible, it accounts for ~25% of the whole run
(its `sqrt` alone ~9%), plus the OO loop bookkeeping
(enumerate/Option/Vec indexing, ~10%).

Improvements, prioritized by ease and risk of implementation, expected
gain, and the system size from which they start to matter (each step
its own commit, proven with a `cargo bench` before/after; stop when
the curve flattens):

| # | Improvement | Effort / risk | Expected gain | Matters from |
|---|--------------|---------------|---------------|--------------|
| ~~1~~ | ~~Precompute the pair force field~~ | ~~small / low~~ | ~~30-40% of `epart` - the release hot kernel~~ | ~~every system size~~ |
| ~~2~~ | ~~Sampling-frequency knob (radial, Widom)~~ | ~~trivial / none - a statistics trade-off~~ | ~~up to ~15-20% (the sampling block is ~46% in release)~~ | ~~every size~~ |
| ~~3~~ | ~~Cell-accelerated Verlet list~~ | ~~medium / medium~~ | ~~2x overall at N = 256, 4-6x at N >= 1000~~ | ~~N ~ 256, growing with N~~ |
| 4 | Per-system positions + SIMD | medium-high / high | ~2-3x on the pair math; the full scans are ~23% | release profile, N >= 256, largest at big N |
| 5 | rayon parallelism | medium / medium | ~3-5x on the sampling side | N >= 1000-2000 only |

Items 1, 2 and 3 are **done** (struck through; kept as the record of what was measured):

1. ~~*Precomputed species pair-potential table*~~ (see the design decisions
   below): `PairPotential::table(components)` builds the
   Lorentz-Berthelot parameters of every species pair once, together
   with the derived constants (`rcutsq`, the LJ shift `ecut`, the WF
   `alpha`, `sigma^2`); the pair loops reduce to plain arithmetic. It
   now also carries the mixed-species parameters, so the mixture
   support below costs nothing extra. Measured effect on the e2e runs
   (debug profile, 256 particles, 1000 cycles): NVT 3.19 -> 2.72 s,
   NpT 5.97 -> 5.49 s, muVT 3.25 -> 2.76 s, Gibbs 4.07 -> 3.69 s
   (FORTRAN -O3 reference: 2.27/4.55/2.20/3.05 s).
2. ~~*`SampleFrequency` input field*~~ (default 1 = every cycle, so the
   statistics are unchanged unless asked for): sample the observables
   every N-th cycle after equilibration - the statistics-vs-time lever
   for the sampling block, at zero code risk.

The item-by-item notes - items 1 to 3 are done (struck through),
items 4 and 5 remain open:

The earlier "inline the pair kernels" item is retired: the release
flamegraph shows the compiler already inlines the pair kernels into the
`epart` loop (they have no frames of their own) - the remaining per-pair
cost is real work, and removing it is exactly item 1.

1. ~~**Precompute the pair force field**~~ - *implemented* (see above): the
   species pair-potential table. The pair loops now read their
   parameters from it, so this item only remains as the record of the
   measured gains. For mixtures the table has one entry per species
   pair, filled with the Lorentz-Berthelot rules.
2. ~~**A sampling-frequency knob**~~ - *implemented* (see above): the
   `SampleFrequency` input field. The radial histogram needed *all*
   pairs up to half the box - the Verlet list (item 3) could not help
   it, so this knob was its only lever. Since the default `radial`
   range shrank to the cut-off (with the optional `WriteRadialLong`
   keeping the full range), the histogram runs on the neighbor list /
   cell grid like the energy probes, and this knob trades statistics
   on top.
3. ~~**Cell-accelerated Verlet list**~~ - *implemented* (`src/neighbors/`, the
   design record below; the measured numbers replace the original
   ~3x/2x/4-6x estimates): the pair probes no longer scan all N
   particles but gather over the precomputed neighbors of the probed
   particle. What was built, in the flat-and-packed spirit of the code:
   - the list lives on the `System` (`system.verlet`, a
     `VerletList`) as two flat arrays in a CSR layout, not
     per-particle `Vec`s: `neighbors: Vec<u32>` (neighbor indices, in
     cell-sorted order so the `epart` gather stays cache-friendly) and
     `offsets: Vec<u32>` (start of each particle's neighbors - the
     per-particle counter);
   - a per-particle `displacement_since_rebuild: Vec<f64>` accumulates
     |delta r| of accepted moves (one `f64` add per acceptance); its
     running maximum (`displacement_max`) is the rebuild trigger;
   - rebuilds use a flat cell grid (a doubly linked chain per cell,
     cells of half the list radius so a `5x5x5` stencil covers the
     list sphere with ~2.5x less candidate scanning than the classic
     cells-of-the-radius layout) plus a reusable SoA position scratch,
     so every distance check of the rebuild reads sequentially - a
     *pure* cell list would lose at this scale, the cells are only the
     rebuild engine (and the fallback probe engine, below);
   - invalidation: insertions and removals (muVT, Gibbs swaps) reorder
     the packed array, so they dirty the index-based list - but *not*
     the grid, which they update in O(1) (a doubly linked cell chain:
     an insertion pushes onto its cell, a removal relinks around the
     hole and relabels the moved particle). Measured, this matters:
     rebuilding per accepted swap made the swap-heavy ensembles
     *slower* than the full scan (gibbs 38.5 s vs 12 s FORTRAN); with
     the live grid a dirty list only means its probes fall back to
     the grid until the drift counters trigger the next (rare)
     rebuild - gibbs dropped to 5.4 s. An accepted volume move no
     longer invalidates: a uniform rescale preserves the list
     membership (every pair distance scales by `df`, the cell
     assignment is invariant), so the move folds its rescale into
     the drift budget - the net volume scale times the list radius
     bounds the closest a non-list pair can have been pulled, and
     the volume-move `etot` gathers over the list
     (`System::etot(scale, WalkMode::Auto)`, falling back to the grid
     gather and then the full scan where the budget cannot cover the
     rescale; the
     earlier wholesale invalidation measured 42.9% of a
     Gibbs-verlet run in the two O(N^2) `etot` calls, now ~2.8x
     faster end-to-end on that input); a rejected volume move
     restores the exact positions and invalidates nothing;
   - Widom and swap insertions probe arbitrary positions through the
     same cell grid (`epart` with `WalkMode::Auto`), which degenerates
     to the full scan where the grid is too coarse to help.
   Two corrections to the proposal came out of the implementation:
   - the exact skin bound is `rlist = rcut + 2*threshold +
     sqrt(3)*MaximumDisplacement` (a trial draws `[-delta, delta]` per
     axis, so its norm reaches `sqrt(3)*delta` - the bare
     `rcut + 2*MaximumDisplacement` under-counts it); the threshold
     defaults to `VerletList::DEFAULT_SKIN_MOVES` = 3 full-size moves
     (`3*sqrt(3)*delta`), measured by the ignored
     `skin_tuning_experiment` test on the benchmark sweeps;
   - where the skin sphere holds more than `MAX_LIST_FRACTION` = 35%
     of the box volume, the list *disables itself* and the probes fall
     back to the full scan: with half the box in the sphere (the
     small-box cap, and the reduced-unit comparison cases whose
     `delta = 0.5 sigma` displacements dwarf their `rcut = 2.5 sigma`)
     the measured sweeps are ~30% *slower* than the plain full scan,
     so the fallback is a net win there.
   Measured (release, criterion, liquid argon at the density of
   `examples/nvt.json`; the pre-list baseline first, then with the
   list; the "after" numbers re-measured on battery, the baseline on
   mains - treat the ratios as ~1.3x pessimistic): one 1024-particle
   translation sweep 11.18 -> ~12 ms, 2048 particles 34.5 -> ~25 ms
   (1.4x); a single `epart` probe is 5-10x faster through the list
   (5.5 -> 1.1 us at 1024, 10.9 -> 1.1 us at 2048); a full rebuild
   costs ~8.5/22 ms and happens every few thousand moves; at 256
   particles the list is disabled by the cutoff and the sweep matches
   the full scan (the per-move policy check). The swap-heavy
   ensembles are where the live cell grid pays, not the drift
   rebuilds: before the O(1) insertion/removal updates, a
   2048-particle Gibbs run in the Verlet regime took 38.5 s
   (rebuilding the list per accepted swap, *slower* than the full
   scan); with the live grid it takes 5.4 s - 2.4x faster than the
   FORTRAN reference (see the FORTRAN comparison above). The
   memory test's "hot loop allocates nothing" claim holds with the
   list active: the rebuild reuses its buffers after a warm-up.
   The remaining `epart` cost is now the AoS gather over `Particle`s -
   exactly item 4 (per-system SoA positions + SIMD).
4. **Per-system position array + SIMD** (~2-3x on the remaining pair
   math in the release profile, plus the O(N^2) scans): two different
   loops want different things.
   - The full scans (`etot`, `RadialSampler::sample`, ~23% of the time
     in release)
     benefit most from dense contiguous positions: a
     `Vec<[f64; 3]>` packs ~4x more particles per cache line than the
     current `Vec<Particle>` stride, and these branch-light loops
     autovectorize.
   - After step 3, `epart` becomes an indexed *gather* over the
     neighbor list - there the layout matters less than the spatial
     order of the indices (step 3), and the win is explicit SIMD
     (`std::simd`) over the gathered lanes with a cut-off mask (process
     4-8 pairs per instruction, minimum image and the Lennard-Jones
     terms restructured into mask-friendly form).
   - Design rule: the neighbor list is *derived* state (rebuildable,
     no second source of truth) - an acceptable OO break. Positions are
     *primary* state: do not duplicate them (a `Particle.position`
     next to a `System.positions` is two sources of truth and a
     silent-physics-bug farm). If positions move to the system, make
     `System.positions` the single source of truth and reduce
     `Particle` to name/mass/force-field accessed by index - a
     deliberate departure from the "particle owns everything" design,
     to be documented as such.
   Steps 1, 3 and 4 compound to an estimated 5-8x at N = 256 (item 2
   trades statistics, not code speed); after that, radial and the
   output I/O become the next ceiling.
5. **Parallelism with rayon** - *only critical above ~1000-2000
   particles*; below that it is net negative. rayon's per-task
   overhead is on the order of microseconds - more than a whole
   256-particle `epart` costs in the release profile - and the serial
   optimizations 1-4 shrink the per-call costs further, pushing the
   crossover out. The code shape cooperates: `epart` and `etot` are
   `&self` (pure read-only folds over plain `Send + Sync` data). Two
   rules keep it correct and reproducible:
   - the Markov chain itself stays serial - every trial move reads the
     configuration the previous accepted move produced; only the work
     *inside* one energy evaluation is parallelized, never across
     moves;
   - reproducibility: parallel paths never draw from the shared MT19937
     (draw all random numbers serially first - e.g. all Widom
     coordinates - then evaluate in parallel), and reductions use a
     *fixed* index-range chunking with the partial sums combined in
     index order, so the results are bit-identical regardless of
     scheduling or thread count. (Adaptive work-stealing sums in
     non-deterministic order, and a last-ulp energy difference can
     flip a marginal acceptance and silently diverge the trajectory.)
   What parallelizes, in implementation order, behind a `parallel`
   cargo feature (default off, so the default build stays
   dependency-free and bit-deterministic):
   - `RadialSampler::sample` (14% of the time): an all-pairs read-only
     fold with no random numbers - trivial and hazard-free;
   - the Widom insertions of `sample_mu` (28%): independent probes of
     the same frozen configuration, with pre-drawn positions;
   - the two `etot` calls of a Gibbs volume move: `rayon::join` (~7%);
   - the pair loops inside `epart`/`etot` at large N: fixed-chunk
     folds.
   Expected ~3-5x on the sampling side at N >= 1000 on a typical
   8-core machine; the move chain itself stays 1x, so the overall
   speedup saturates around 2-3x.

The percentages are from the release profile of the bench workload;
use `cargo bench --profile dev --bench flamegraph` for the debug
variant, and `cargo bench` for the per-function release statistics.

## Feature TODO

Features to add to the simulation itself (each item its own commit
with its own tests, in the flat-and-packed spirit of the code; the
done items are struck through and kept as the record):

| # | Feature | What it adds | Builds on |
|---|---------|--------------|----------|
| 1 | Bonded molecules | a per-particle `f64` coordination counter, a `bonded` flag, the bond-partner index, and a rotation move for bonded partners | the coordination bookkeeping of the Kick potentials |
| 2 | Three-body force fields | an analytic `U3(r_ij, r_ik, theta)` (Stillinger-Weber style) and a tabulated variant | the pair Verlet list, whose fallbacks keep the triple loops honest |
| ~~3~~ | ~~Independent before/after energy check~~ | ~~the plain O(N^2) `etot` at the start and end of a run vs the incrementally updated bookkeeping~~ | ~~the list-independent audit of every pair-loop optimization~~ |
| 4 | Mixture support in the `radial.csv` output | the partial distribution functions `g_ii(r)`, `g_ij(r)`, ... per species pair | the mixture support and the radial samplers |
| ~~5~~ | ~~Verlet size-list settings tuning~~ | ~~benchmarking `MAX_LIST_FRACTION` / `MAX_STENCIL_FRACTION`, the report for the maintainer~~ | ~~the ignored tuning experiments of `src/neighbors/tests.rs`~~ |

The item-by-item notes - items 3 and 5 are done (struck through),
items 1, 2 and 4 remain open:

1. **Bonded molecules** (for force fields with a natural bonding
   direction, where a pair minimum forms a *bond*):
   - a per-particle *coordination counter* as a `f64`: with a
     naturally bonding force field the coordination is a continuous
     quantity (the sum of the bond weights of the pairs inside the
     bonding shell), not an integer count - hence float, not int;
   - a `bonded: bool` per particle (`coordination == 1`: exactly one
     bond formed);
   - `bonded_particles: usize` - the index of the bond partner,
     maintained under the packed particle array's swap-remove
     reordering (like the Verlet list: the positions stay the ground
     truth, the bond bookkeeping is derived state);
   - a **rotation move** for bonded molecules: displace the bonded
     partner of a molecule on a sphere/cone of the bond length around
     its partner, with the same Metropolis acceptance as the
     translation move - the plain translation move samples a
     bonded partner's orientation poorly once the bond holds it near
     its partner.
2. **Three-body force fields** (the step towards water and other
   orientation-dependent systems):
   - a *mathematical* implementation: an analytic three-body term
     `U3(r_ij, r_ik, theta_ijk)` (Stillinger-Weber style) evaluated
     per triple inside a three-body cut-off;
   - a *tabulated* implementation: the same term pre-tabulated over
     `(r_ij, r_ik, theta)` with an interpolation, the way expensive
     three-body kernels are handled in production codes.
   The pair Verlet list already enumerates the partners a triple
   lives in: one probed particle, two neighbors of its list, one
   extra angle term - and the list's fallback paths keep the
   triple loops honest wherever the list is disabled.
3. ~~**Independent before/after energy check**: at the start and at
   the end of a run, recompute the total energy with the plain
   O(N^2) loop (`etot`, explicitly *without* the Verlet-list
   optimization) and report it against the incrementally updated
   bookkeeping - a list-independent audit that every optimization
   of the pair loops (items 1-4 of the performance TODO, and the
   three-body kernels) must reproduce bit-for-bit within its
   rounding.~~
4. **Mixture support in the `radial.csv` output**: the radial
   distribution function of a mixture per species pair - the
   partial distribution functions `g_ii(r)`, `g_ij(r)`, `g_jj(r)`,
   ... as one column per (species, species) combination next to
   the `r[A]` column; a single component keeps the current
   unlabelled two-column format.
5. ~~**Benchmark or Test Verlet size list settings**: Add testing or benchmarking
   such that `pub const MAX_LIST_FRACTION` and `const MAX_STENCIL_FRACTION` are 
   tested and adjusted for optimal performance. After the test/benchmark, report
   the output and make the code maintainer update the constants in the main code base.~~

Items 3 and 5 are **done** (struck through; kept as the record of
what was measured):

3. ~~*Independent before/after energy check*~~ - *implemented*: the
   driver recomputes the total energy with the plain O(N^2) `etot`
   (never the list variants) at both ends of a run. At the start,
   `System::reset_energy()` (`src/simulation/mod.rs`, printing
   `Initial Energy`/`Initial Virial` per box) sets the running
   bookkeeping from the full scan - for a Kick potential together
   with a full coordination count, whose penalty energy is part of
   the running energy. At the end, `report::energy_check` recomputes
   the full-scan energy, virial and (Kick) coordination and prints
   them against the incrementally updated values (`Energy Diff (%)`,
   `Virial Diff (%)`, `Coordination Diff (%)`, `Coord. Max Diff`).
   This is the list-independent audit that every optimization of the
   pair loops (items 1-4 of the performance TODO, and the future
   three-body kernels) must reproduce.

5. ~~*Verlet size-list settings tuning*~~ - *implemented*: the two size
   constants are per-list tunables - `VerletList::max_list_fraction`
   (default `MAX_LIST_FRACTION` = 0.35) and
   `VerletList::max_stencil_fraction` (default `MAX_STENCIL_FRACTION`
   = 0.5, now `pub`) - so a tuning run sweeps them without
   recompiling; the compiled constants stay the defaults and the
   recommendation. Two ignored experiments in `src/neighbors/tests.rs` (run
   with `cargo test --release --lib -- --ignored --nocapture`, like
   `skin_tuning_experiment`) measure the break-even each constant
   guards, on the equilibrated benchmark workload (liquid argon,
   `delta = 0.5`) with the candidate forced on and off across
   geometries; their printed tables are the report for the maintainer,
   who updates the constants.

   - `list_fraction_tuning_experiment` - the translation sweep with
     the list forced on (`max_list_fraction = 1`) vs off (`0` = the
     full scan), across skin widths whose list sphere spans 4-52% of
     the box, at 256, 1024 and 2048 particles. Measured (one WSL run,
     single-timing noise ~10%): the list pays below ~35% sphere
     coverage (0.43-0.74x the full scan at 1024/2048) and loses at
     the 52% small-box cap (1.05-1.39x; at 256 particles it loses at
     every skin, 1.1-1.7x). No measured winning point above 35%:
     `MAX_LIST_FRACTION = 0.35` sits exactly at the last measured
     win - keep it.
   - `stencil_fraction_tuning_experiment` - the list rebuild and a
     batch of insertion probes (`epart` with `WalkMode::Auto`) with the cell stencil
     forced on (`max_stencil_fraction = 1`) vs off (`0` = the
     contiguous fill / the full scan), across stencil coverages of
     17-100% of the box at 1024 and 2048 particles. Measured: the
     chain stencil wins at every reachable coverage (0.28-0.94x the
     contiguous rebuild fill, 0.40-0.92x the full-scan probe,
     clearest at 2048 particles and low coverage); coverages above
     100% are unreachable (the `stencil <= nc` wrap guard disables
     the stencil there anyway - those rows measure noise). The
     current 0.5 forgoes the stencil at the default skin's 57.9%
     coverage at 2048 particles, where the stencil still wins
     (0.83x rebuild, 0.72x probes): raising `MAX_STENCIL_FRACTION`
     to ~0.9 is the candidate adjustment for the maintainer's own
     hardware.
## Code layout

```text
src/
├── lib.rs               the module index
├── main.rs              the binary: reads input.json, calls simulation::run
│                        (`--schema`: prints the input's JSON schema)
├── simulation/          the driver                          (FORTRAN mc.f)
│   ├── mod.rs           run(): setup and the cycle loop
│   ├── init.rs          initial configuration              (FORTRAN init.f)
│   └── report.rs        settings header, trajectory frames, CSV/HDF5
│                        tables, final coordinates, end-of-run energy check
├── input/               RASPA3-style JSON input and validation
│   ├── mod.rs           SimulationInput, validate(), Settings
│   ├── ensemble.rs      SimulationType, EnsembleKind
│   ├── forcefield.rs    ForceFieldInput → ForceField
│   └── output_format.rs OutputFormat (CSV / HDF5 / Both)
├── system/              the simulation state, one type per file
│   ├── mod.rs           System: one box with its packed Vec<Particle>
│   ├── particle.rs      Particle, Component (the particle template)
│   ├── simulation_box.rs  SimulationBox, the minimum-image distance/distance2
│   ├── ensemble.rs      Ensemble: the systems, components, beta, RNG
│   └── testing.rs       test fixtures shared by the whole crate
├── potentials/          the pair potentials, one module per potential
│   ├── mod.rs           ForceField (dispatch, Lorentz-Berthelot combining)
│   │                    and the precomputed PairPotential kernel
│   ├── lennardjones.rs  12-6 Lennard-Jones (shifted at the cut-off, as mc.f)
│   ├── wangfrenkel.rs   Wang-Frenkel (mu = nu = 1)
│   └── kick.rs          Kick bond-barrier-dispersion pair potential
├── coordination/        the coordination penalty of the Kick potentials:
│                        full counts, trial/commit/restore (through the
│                        coordination list), its virial
├── energy/              the energies, one function each with the WalkMode flag
│   ├── epart.rs         one particle: epart over the shared walk
│   │                    (list/grid/full scan)        (FORTRAN epart.f)
│   └── etot.rs          whole box: etot over the shared walk,
│                        reset_energy                (FORTRAN etot.f)
├── neighbors/           the Verlet lists and cell grids: the pair list and,
│                        for Kick, the coordination list (switch cut-off)
│   ├── mod.rs           VerletList and the policy constants
│   ├── maintenance.rs   skin policy, rebuild, note_* bookkeeping of both lists
│   ├── walk.rs          the shared pair walks: WalkMode (Auto/FullScan/Grid/
│   │                    List), the dynamic level check, for_each_candidate
│   │                    and for_each_candidate_pair over list/grid/full scan
│   └── tests.rs         list tests and the ignored tuning experiments
├── moves/               the trial moves: one file per move, each with its
│   │                    acceptance rule (#[inline] fn) and tests, including
│   │                    a statistical detailed-balance test
│   ├── mod.rs           module index and shared test helpers
│   ├── accept.rs        Metropolis acceptance test         (FORTRAN accept.f)
│   ├── translation.rs  translation move                   (FORTRAN move.f)
│   ├── volume_npt.rs    NpT volume change                  (FORTRAN volume_npt.f)
│   ├── volume_gibbs.rs  Gibbs volume exchange              (FORTRAN volume_gibbs.f)
│   ├── swap_gibbs.rs    Gibbs particle swap                (FORTRAN swap_gibbs.f)
│   └── swap_muvt.rs     muVT insertion/removal, only with the cargo
│                        feature muvt               (FORTRAN swap_add.f, swap_rem.f)
├── sampling/
│   ├── averages.rs      ensemble averages, Widom mu        (FORTRAN sample.f)
│   ├── radial.rs        radial distribution function       (FORTRAN sample_radial.f, cut-off range, list/grid-accelerated)
│   └── radial_long.rs   full-range radial distribution function (sample_radial.f, half the box, optional WriteRadialLong)
├── io/
│   ├── coords.rs        coordinate I/O via molio (extended XYZ and PDB)
│   └── table.rs         named-column tables: the CSV and HDF5 (output.h5) writers
├── random.rs            selectint and Ensemble::random     (FORTRAN selectint.f)
└── units.rs             the unit system and ReducedUnits (FORTRAN comparison)
benches/mc.rs              criterion benchmarks of the hot functions
benches/flamegraph.rs      the in-process flamegraph of the hot loops
benches/fortran_comparison.rs  wall-clock FORTRAN-vs-Rust comparison
benches/common/mod.rs      argon builders shared by the benches and tests/
tests/                     e2e, performance, memory, fortran_units
examples/                  example inputs for every ensemble (argon), Kick (NO2-like)
examples/fortran-comparison/  matched FORTRAN/Rust inputs of the comparison
FORTRAN_SMIT_VLUGT/         the reference FORTRAN code (Source/) and a run (Run/)
input.schema.json          JSON schema of input.json, generated (`mc --schema`)
.vscode/settings.json      links the schema to input.json and examples/*.json
```

## Design decisions

- **Object-oriented state.** The FORTRAN common block `/Mycomms/` (flat
  `Rx`/`Ry`/`Rz`/`Ibox` arrays indexed by box) became
  `Ensemble { systems, components, beta, rng }`, one `System` per
  simulation box holding a single `SimulationBox` and its particles in
  one contiguous packed `Vec<Particle>`. Less vectorizable than flat
  arrays, but easier to maintain; the hot loops are verified to be
  allocation-free.
- **Per-particle force fields.** Every particle carries its own
  `ForceField`: the 12-6 Lennard-Jones potential (shifted at the
  cut-off, exactly as in `mc.f`), the Wang-Frenkel potential (Wang et
  al., PCCP 22, 10624 (2020); mu = nu = 1 as in LAMMPS' `wf/cut` and
  HOOMD-blue), or a Kick potential (boxed, so it does not enlarge the
  particles of other runs). Pairs combine with the Lorentz-Berthelot
  rules.
- **Mixtures.** Multiple components are supported: each `Components`
  entry brings its own force field, mass and creation count, and pairs
  combine with the Lorentz-Berthelot rules through a precomputed
  per-species-pair table (`PairPotential::table`, one entry per species
  pair with the derived constants `rcutsq`/`ecut`/`alpha`/`sigma^2`).
  The moves stay global (shared `TranslationProbability`,
  `SwapProbability`, `MaximumDisplacement`), the muVT fugacity is per
  species, the swap moves pick the particle uniformly over the box and
  their acceptance uses the box totals `N` (detailed balance; checked by
  ideal-gas mixture tests), and the Widom chemical potential is sampled per
  species (`<Mu>[Ar] (Widom)`, ...; a single component keeps the
  unlabelled `<Mu> (Widom)` format). The atom names in the coordinate
  files identify the species, so a restart maps every particle back to
  its force field. A muVT mixture needs a `Fugacity` per component; a
  single component may keep using the system's `ExternalPressure`.
- **Verlet neighbor list, one shared walk.** The pair probes of the
  moves run through a per-system Verlet list (`src/neighbors/`): a
  CSR layout of neighbor indices plus a cell grid, all derived state -
  the particle positions stay the single source of truth, the list is
  rebuildable and never a second source of truth. Every "neighbors of
  one particle" or "all pairs" computation runs over the one shared
  walk of `src/neighbors/walk.rs` - the energies (`epart`, `etot`),
  the radial histograms and the coordination counts each are one
  local function that states its kernel and a `WalkMode`: `Auto`
  (the dynamic check picks the list, the grid or the full scan -
  with the rescale bound of the volume moves for the whole-box
  walks) or a level forced (`FullScan` the exact audit path,
  `Grid`/`List` for the tests, which assert the level's
  preconditions). The dynamic selection itself is capped by the
  `MaxWalkLevel` input (`Auto`/`List`/`Grid`/`FullScan`, default
  `Auto` = the dynamic selection; `List` spells its cap; the command
  line can override it):
  `FullScan` runs the plain scans everywhere - the pre-acceleration
  behavior, down to not building a list at all - which makes A/B
  measurements of the acceleration and debugging of a suspected list
  problem a one-flag affair. A skin around the cut-off keeps
  the list valid across trial displacements, per-particle displacement
  counters trigger the rebuilds, and where the skin sphere would hold
  more than a set fraction of the box the list disables itself and
  the probes fall back to the plain full scan (measured to be faster
  there) - see the performance TODO, item 3. The total energies of the
  volume moves run through the list as well
  (`System::etot(scale, WalkMode::Auto)`): a uniform rescale scales every pair
  distance but preserves the list membership, so the gather is exact
  while `scale * (volume_scale * radius - 2 * displacement_max) >=
  rcut` - accepted volume moves fold their rescale into the drift
  budget (`note_volume_accepted`: the net volume scale and the
  rescaled displacement counters) instead of invalidating, a dirty
  index-list falls back to the same gather over the live cell grid,
  and everything else falls back to the plain full scan. The driver's
  start and end-of-run audits keep the plain O(N^2) `etot` - the
  exact, list-independent check.
- **Random-number stream.** MT19937 via the `rand_mt` crate replaces the
  FORTRAN generators; the draw order of every move is preserved, so the
  port reproduces the FORTRAN trajectories for the same seed (a mixture
  draws its species selection only when there is more than one). Like
  `ran_uniform.f`, which draws and prints ten random numbers when the
  RNG starts, the port draws them too - silently, without the print -
  so the stream matches the FORTRAN one draw for draw. Runs are
  seeded from the wall clock (like the FORTRAN `System_Clock`), or
  reproducibly with the optional `RandomSeed` input field.
- **Sampling ratio.** The observables are sampled once per cycle of
  `Max(20, Npart)` trial moves (the RASPA convention); `mc.f` samples
  after every single trial move, which over-counts rejected
  configurations. Sampling draws no random numbers, so the sampled
  configurations are unchanged. The optional `SampleFrequency` input
  field (default 1) samples every N-th cycle after equilibration - the
  statistics-vs-time trade-off (see the performance TODO). The
  trajectory has the same knob: `TrajectoryFrequency` (default 1, in
  cycles) frames every N-th cycle, into the movie file and into the
  `trajectory` group of `output.h5`.
- **Adaptive step sizes.** With `"AdjustMoveSizes": true` (the
  default) the initialization cycles tune the step sizes towards 50%
  acceptance, as Brick-CFCMC's `update_deltas.f` does
  (`src/moves/update_deltas.rs`): every box counts its translations per
  species and its volume moves in windows, and once a window holds more
  than 5000 trials its step is scaled by `2 x acceptance`, clamped to
  `[0.5, 2]`, and the window restarts. The maximum displacement is
  capped at half the box edge, the maximum volume change at 0.4 times
  the box volume; the Gibbs volume move draws with box 1's step. The
  production cycles run with the final steps, fixed (detailed balance),
  and `Run Statistics` prints them (`max displacement[<species>]`,
  `max volume change`). A species or box with at most 5000 trials over
  the initialization cycles keeps its input step. The largest
  displacement of a box sets the skin of its Verlet lists. `false`
  keeps the input steps for the whole run - the behavior of `mc.f`,
  which the FORTRAN-comparison inputs require.
- **Units.** RASPA3 physical units everywhere (Angstrom, Kelvin, Pascal,
  amu) instead of reduced LJ units; `units::ReducedUnits` converts
  between the two for comparisons with the FORTRAN outputs, and every
  output value carries its unit.
- **Dynamic particle count.** The particles live in one contiguous heap
  `Vec<Particle>` per system: it grows geometrically (appends are
  amortized O(1)) and the buffer stays contiguous, so the cache
  behavior is that of a fixed-size array - without the FORTRAN
  `Parameter (Maxpart = 512)` limit. muVT boxes grow without an
  artificial cap; `Vec::reserve` can pre-allocate headroom for
  insertion-heavy runs.
- **Testing beyond correctness.** The suite also guards performance
  (criterion statistics, a debug-profile timing report with loose
  bounds), produces a flamegraph of the compute time, and checks
  allocations and leaks with a counting global allocator.
