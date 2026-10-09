//! JSON input in the style of RASPA3 (iRASPA/RASPA3): PascalCase keys, a
//! `Systems` array with per-system settings (box, temperature, pressure,
//! volume moves) and a `Components` array with per-component creation
//! counts and move probabilities. Deserialization is done with serde.
//!
//! The JSON input replaces the fixed-format FORTRAN `Input` file:
//!
//! | FORTRAN field | JSON field                | Location    |
//! |--------------|---------------------------|-------------|
//! | Iensemble    | Ensemble (NVT/NPT/Gibbs; MuVT with the `muvt` feature) | top level |
//! | Ncycle       | NumberOfCycles            | top level   |
//! | Ninit        | NumberOfInitializationCycles | top level |
//! | Linit        | InitializeFromScratch     | top level   |
//! | Npart        | CreateNumberOfMolecules   | component   |
//! | Temp         | ExternalTemperature       | system      |
//! | Box(1/2)     | BoxLengths (cubic)        | system      |
//! | Pdisp        | TranslationProbability    | component   |
//! | Pswap        | SwapProbability           | component   |
//! | Pvol         | VolumeChangeProbability   | system      |
//! | Deltax       | MaximumDisplacement       | component   |
//! | Deltav       | MaximumVolumeChange       | system      |
//! | Press/Fuga   | ExternalPressure          | system      |
//! | —            | Fugacity (per component, | component   |
//! |              |  muVT mixtures)           |             |
//! | —            | AdjustMoveSizes (optional, default true; MaximumDisplacement/MaximumVolumeChange towards 50% acceptance during the initialization cycles, as Brick-CFCMC) | top level |
//! | —            | SampleFrequency (optional) | top level  |
//! | —            | Description (optional: the goal or material of the run; printed and recorded, never interpreted) | top level |
//! | —            | RandomSeed (optional)     | top level   |
//! | —            | OutputFormat (CSV/HDF5/Both, default Both) | top level |
//! | —            | MaxWalkLevel (Auto/List/Grid/FullScan, default Auto) | top level |
//! | —            | WriteRadial (optional, default false; the `radial` table, any ensemble) | top level |
//! | —            | WriteRadialLong (optional, default false; the extra full-range `radial_long` table, fixed-box ensembles only) | top level |
//! | —            | RestartFile (.xyz/.pdb)  | top level   |
//! | —            | TrajectoryFile (.xyz/.pdb, or null: no movie file) | top level |
//! | —            | TrajectoryFrequency (optional, default 1) | top level |
//! | —            | FinalCoordinateFile (.xyz/.pdb) | top level |
//!
//! All values are in the RASPA3 unit system (see `crate::units`): lengths
//! (BoxLengths, MaximumDisplacement, cut-off, sigma) in Angstrom, volume
//! changes in cubic Angstrom, temperature in Kelvin, pressure and
//! fugacity in Pascal, epsilon in Kelvin, mass in amu.
//!
//! `input.schema.json` (repository root) is the JSON schema of this
//! format, generated from these structs (the `write_input_schema` test, with the `muvt`
//! feature so MuVT is listed); editors use it to check `input.json` and
//! complete its keys while typing.

//!
//! Files: `ensemble.rs` (SimulationType, EnsembleKind), `forcefield.rs`
//! (ForceFieldInput), `output_format.rs` (OutputFormat) and this file
//! (the input file itself, its validation and the derived [`Settings`]).

mod ensemble;
mod forcefield;
mod output_format;
mod walk_level;

pub use ensemble::{EnsembleKind, SimulationType};
pub use forcefield::{ForceFieldInput, KickMorseParams, KickWfParams, PotentialParams};
pub use output_format::OutputFormat;
pub use walk_level::MaxWalkLevel;

use crate::io::coords::FileFormat;
use crate::system::Component;
use serde::Deserialize;

/// The type of a system; like RASPA3 only a periodic box is supported.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "PascalCase")]
pub enum SystemType {
    Box,
}

/// One simulation box and its coupling to the outside world.
#[derive(Deserialize, schemars::JsonSchema, Debug)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct SystemInput {
    /// The type of the system; only the periodic box of this code.
    #[serde(rename = "Type")]
    pub system_type: SystemType,
    /// The edges of the periodic box in Angstrom; the three must be equal
    /// (only cubic boxes are supported). Pair distances wrap at half the
    /// box (the minimum image); the Gibbs ensemble needs exactly two
    /// boxes, every other ensemble one.
    pub box_lengths: [f64; 3],
    /// The temperature of the heat bath in Kelvin. It sets the Boltzmann
    /// factor `exp(-dE / (kB T))` of the Metropolis acceptance test of
    /// every move, and all boxes must share one temperature.
    pub external_temperature: f64,
    /// The pressure of the volume bath in Pascal. NPT: the target the
    /// volume moves drive the box towards. muVT with a single component:
    /// its fugacity. Unused by NVT (fixed volume) and Gibbs (the total
    /// volume is fixed, the boxes exchange it between themselves).
    #[serde(default)]
    pub external_pressure: f64,
    /// The relative weight of the volume moves against the particle
    /// translations (NPT, Gibbs); the move weights are normalized by
    /// their sum, and 0 turns the volume moves off. Both boxes of a
    /// Gibbs run must use the same value.
    #[serde(default)]
    pub volume_change_probability: f64,
    /// The maximum volume change of a trial volume move in cubic
    /// Angstrom: the trial volume is drawn uniformly within this range
    /// around the current volume (a Gibbs move redistributes it between
    /// the boxes, an NPT move draws it freely).
    #[serde(default)]
    pub maximum_volume_change: f64,
}

/// One molecular component (one particle species): its name, how many
/// particles the initial configuration gets, and its pair potential. A
/// run may have several components (a mixture); all components share the
/// move settings, and their pair potentials combine with the
/// Lorentz-Berthelot rules.
#[derive(Deserialize, schemars::JsonSchema, Debug)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct ComponentInput {
    /// The name of the species; it labels the component in the output and
    /// is the atom name of its particles in the coordinate files (a
    /// restart file is matched to the components by these names).
    pub name: String,
    // Signed on purpose: a negative count gets its own error message
    // (`Error Npart !!!`); the settings carry it as `usize`.
    /// How many particles of this component the initial configuration
    /// gets (when `InitializeFromScratch` is true).
    pub create_number_of_molecules: i64,
    /// The mass of the particles in amu; carried with the component
    /// definition, unused by the Monte Carlo moves.
    #[serde(default = "default_mass")]
    pub mass: f64,
    /// The relative weight of the translation moves against the other
    /// move types; the move weights are normalized by their sum. All
    /// components must share this value.
    #[serde(default = "default_translation_probability")]
    pub translation_probability: f64,
    /// The relative weight of the particle swap (Gibbs) or
    /// insertion/removal (muVT) moves against the translations; 0 (the
    /// default) turns them off. All components must share this value.
    #[serde(default)]
    pub swap_probability: f64,
    /// The maximum displacement of a trial move in Angstrom: the trial
    /// position is drawn uniformly within this range per axis around the
    /// particle. Also the skin of the Verlet neighbor list, so it must
    /// stay at or below a quarter of the smallest box edge.
    pub maximum_displacement: f64,
    /// The pair potential of the particles of this component, chosen
    /// with the `Potential` key: Lennard-Jones, Wang-Frenkel, or one of
    /// the two reactive Kick potentials (each with its own parameters).
    /// Absent: the pure Lennard-Jones fluid (epsilon = 1 K, sigma = 1
    /// Angstrom, cut-off 2.5 Angstrom).
    #[serde(default)]
    pub force_field: ForceFieldInput,
    /// The fugacity of this component in Pascal (muVT mixtures): the
    /// chemical potential the insertions and removals obey. A
    /// single-component muVT run uses the system's `ExternalPressure`
    /// instead.
    #[serde(default)]
    pub fugacity: Option<f64>,
    /// Kick potentials only: the fraction of the particles bound in
    /// dimers in the initial configuration (0 to 1; 2/3 is one dimer per
    /// monomer). Absent: the ideal monomer-dimer equilibrium of each
    /// box's density and temperature.
    #[serde(default)]
    pub initial_dimer_fraction: Option<f64>,
}

fn default_mass() -> f64 {
    1.0
}

fn default_translation_probability() -> f64 {
    1.0
}

fn default_true() -> bool {
    true
}

fn default_sample_frequency() -> usize {
    1
}

fn default_restart_file() -> String {
    "coordold.xyz".to_string()
}

// The `Option` is the serde contract of the field (null = no movie
// file), even though the default is always `Some`.
#[allow(clippy::unnecessary_wraps)]
fn default_trajectory_file() -> Option<String> {
    Some("traject.xyz".to_string())
}

fn default_trajectory_frequency() -> usize {
    1
}

fn default_final_coordinate_file() -> String {
    "coordnew.xyz".to_string()
}

/// A coordinate file with its format resolved: the path (always with
/// extension) and the format to read or write it in. The three phases of a
/// run (restart input, movie trajectory, final state) each have their own
/// file, so a run can for example restart from an XYZ file and write a PDB
/// trajectory and final state.
#[derive(Debug)]
pub struct FileSpec {
    pub path: String,
    pub format: FileFormat,
}

/// Resolve the format of one coordinate file: from its extension when
/// recognizable, otherwise from the explicitly given format (which also
/// completes the file name with the matching extension). Errors on a
/// conflict between the two, and when neither determines the format.
fn resolve_file(
    file: &str,
    explicit: Option<FileFormat>,
    file_key: &str,
    format_key: &str,
) -> Result<FileSpec, String> {
    match (FileFormat::from_path(file), explicit) {
        (Some(from_extension), Some(explicit)) if from_extension != explicit => Err(format!(
            "Error Format !!! {file_key} '{file}' has extension .{} ({}) but {format_key} is set to {}: remove {format_key} or make both agree",
            from_extension.extension(),
            from_extension.name(),
            explicit.name()
        )),
        (Some(format), _) => Ok(FileSpec {
            path: file.to_string(),
            format,
        }),
        (None, Some(format)) => Ok(FileSpec {
            path: format!("{file}.{}", format.extension()),
            format,
        }),
        (None, None) => Err(format!(
            "Error Format !!! Cannot determine the format of {file_key} '{file}': give the file a .xyz or .pdb extension, or set {format_key} to XYZ or PDB"
        )),
    }
}

/// The `input.json` file.
#[derive(Deserialize, schemars::JsonSchema, Debug)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
// The on/off switches of the JSON input are plain flags by design.
#[allow(clippy::struct_excessive_bools)]
pub struct SimulationInput {
    /// The kind of simulation; only Monte Carlo.
    pub simulation_type: SimulationType,
    /// The goal of the simulation, or the material it models - free
    /// text. Never interpreted: only printed at the top of the run
    /// report and recorded as the `description` attribute of the
    /// `input` group of `output.h5`. Absent: nothing. The spellings
    /// `Title` and `Titel` are accepted too.
    #[serde(default, alias = "Title", alias = "Titel")]
    pub description: Option<String>,
    /// The statistical-mechanical ensemble: how many boxes are simulated
    /// and which trial moves run (every choice lists its own moves).
    #[serde(rename = "Ensemble")]
    pub ensemble_kind: EnsembleKind,
    /// The length of the run in cycles: one cycle performs
    /// max(20, total particle count) trial moves and appends one row to
    /// the `results` output. At least 100 cycles; the movie trajectory
    /// gets a frame every `TrajectoryFrequency` cycles.
    pub number_of_cycles: usize,
    /// The number of equilibration cycles at the start of the run: the
    /// observables (the averages, the radial histograms, the `results`
    /// rows) start after them.
    pub number_of_initialization_cycles: usize,
    /// Adjust the step sizes during the initialization cycles towards
    /// 50% acceptance, like Brick-CFCMC (true, the default): every box
    /// scales the MaximumDisplacement of each component and its
    /// MaximumVolumeChange by 2 x acceptance (clamped to 0.5..2) after
    /// every window of more than 5000 trials, capped at half the box
    /// edge and 0.4 times the box volume. The production cycles run
    /// with the final steps, fixed. False keeps the input steps for the
    /// whole run (the FORTRAN mc.f behavior).
    #[serde(default = "default_true")]
    pub adjust_move_sizes: bool,
    /// Sample the observables (averages, radial histograms) once every
    /// N-th cycle after equilibration; 1 (the default) samples every
    /// cycle. Fewer samples run faster; consecutive configurations are
    /// correlated anyway.
    #[serde(default = "default_sample_frequency")]
    pub sample_frequency: usize,
    /// Write a trajectory frame once every N-th cycle - to the movie
    /// file (`TrajectoryFile`) and, at full precision, to the
    /// `trajectory` group of `output.h5`. 1 (the default) frames every
    /// cycle; like `SampleFrequency`, a frame is only taken every
    /// N-th cycle, so fewer frames make the run faster and the files
    /// smaller.
    #[serde(default = "default_trajectory_frequency")]
    pub trajectory_frequency: usize,
    /// The seed of the MT19937 random number generator: every run with
    /// the same seed repeats exactly (the seed drives the whole run -
    /// the moves, the acceptances, the initial configuration). Absent:
    /// seeded from the wall clock, so every run differs.
    #[serde(default)]
    pub random_seed: Option<u32>,
    /// Which files the tabular outputs (`results`, `rho`, `radial`) are
    /// written to: CSV files, one `output.h5`, or both (the default).
    #[serde(default)]
    pub output_format: OutputFormat,
    /// The fastest accelerator level the walks of the run may use:
    /// `Auto` (the default - the dynamic selection: the Verlet list,
    /// the cell grid or the full scan, whichever is valid and worth
    /// its overhead), `List` (the same selection, spelled as its cap),
    /// `Grid` (the list is never walked) or `FullScan` (the
    /// pre-acceleration behavior; no list or grid is built at all).
    /// The cap limits the dynamic selection of
    /// `crate::neighbors::walk`; a forced level of the tests stays
    /// explicit.
    #[serde(default)]
    pub max_walk_level: MaxWalkLevel,
    /// Write the radial distribution function (the `radial` output):
    /// the histogram of the pairs of box 1 inside the largest pair
    /// cut-off. The cut-off does not depend on the box, so this is
    /// valid in every ensemble - including the ones with volume moves
    /// (NPT, Gibbs) and insertions/removals (MuVT); the table is
    /// normalized with the final box and particle count.
    #[serde(default)]
    pub write_radial: bool,
    /// Write the long-range radial distribution function (up to half
    /// the box, the FORTRAN range) as the extra `radial_long` output
    /// next to the default `radial` table. The bins are laid out
    /// against half the box, so this needs an ensemble with a fixed
    /// box (NVT, MuVT): in NPT and Gibbs the volume moves change the
    /// range and the input is rejected. Legal together with
    /// `WriteRadial` (a warning - the long histogram already contains
    /// the cut-off range), but rarely worth the double cost.
    #[serde(default)]
    pub write_radial_long: bool,
    /// Build the initial configuration (the default): place the
    /// `CreateNumberOfMolecules` particles of each component at random
    /// positions and remove the overlaps with a short run of
    /// translation moves (a Kick potential starts from its monomers
    /// and dimers instead). When false, read the initial coordinates
    /// from `RestartFile` instead.
    #[serde(default = "default_true")]
    pub initialize_from_scratch: bool,
    /// The file the initial coordinates are read from when
    /// `InitializeFromScratch` is false; its extension (.xyz/.pdb)
    /// selects the format. Default `coordold.xyz`.
    #[serde(default = "default_restart_file")]
    pub restart_file: String,
    /// Explicit format for `RestartFile` when its extension does not
    /// determine one.
    #[serde(default)]
    pub restart_format: Option<FileFormat>,
    /// The movie trajectory file: one frame every `TrajectoryFrequency`
    /// cycles, all boxes side by side. Its extension (.xyz/.pdb)
    /// selects the format. Default `traject.xyz`; `null` writes no
    /// movie file at all - the timesteps still go to the `trajectory`
    /// group of `output.h5`, and the final coordinates
    /// (`FinalCoordinateFile`, the restart point) are always written.
    #[serde(default = "default_trajectory_file")]
    pub trajectory_file: Option<String>,
    /// Write unwrapped positions (position + L * image) to the movie
    /// trajectory, so particles crossing the box faces move
    /// continuously; `false` writes the positions inside the box.
    /// Default `true`.
    #[serde(default = "default_true")]
    pub unwrapped_trajectory: bool,
    /// Explicit format for `TrajectoryFile` when its extension does not
    /// determine one.
    #[serde(default)]
    pub trajectory_format: Option<FileFormat>,
    /// The file the final coordinates are written to (one file per box
    /// in the Gibbs ensemble); its extension (.xyz/.pdb) selects the
    /// format. Default `coordnew.xyz`.
    #[serde(default = "default_final_coordinate_file")]
    pub final_coordinate_file: String,
    /// Explicit format for `FinalCoordinateFile` when its extension does
    /// not determine one.
    #[serde(default)]
    pub final_coordinate_format: Option<FileFormat>,
    /// The simulation boxes: one per ensemble, exactly two for Gibbs.
    pub systems: Vec<SystemInput>,
    /// The molecular components: one entry per particle species; the
    /// initial configuration gets `CreateNumberOfMolecules` of each.
    pub components: Vec<ComponentInput>,
}

impl SimulationInput {
    /// The JSON schema of `input.json`, pretty printed.
    ///
    /// # Panics
    ///
    /// Never in practice: the schema of the input structs always
    /// serializes (a bug if it does not).
    pub fn schema() -> String {
        let schema = schemars::schema_for!(SimulationInput);
        serde_json::to_string_pretty(&schema).expect("the schema serializes") + "\n"
    }

    /// Validate the input with the checks of `mc.f` plus the structural
    /// checks of the JSON format.
    ///
    /// # Errors
    ///
    /// One `Error ...` message per failed check - the same messages as
    /// `mc.f`, plus the structural ones.
    // The comparisons are exact on purpose: the input values must be
    // identical, not close. Reads top to bottom like mc.f.
    #[allow(clippy::float_cmp)]
    #[allow(clippy::too_many_lines)]
    pub fn validate(&self) -> Result<(), String> {
        if self.systems.len() != self.ensemble_kind.number_of_systems() {
            return Err(format!(
                "Error Ensemble !!! The {} ensemble needs {} system(s), got {}",
                self.ensemble_kind.name(),
                self.ensemble_kind.number_of_systems(),
                self.systems.len()
            ));
        }
        if self.components.is_empty() {
            return Err("Error Components !!! At least one component is needed".to_string());
        }

        // Mixture rules: unique names, one potential type, shared move
        // settings (the moves are global here).
        if self.components.len() > 1 && self.components.iter().any(|c| c.force_field.is_kick()) {
            return Err(
                "Error ForceField !!! The KickMorse and KickWF potentials are only supported for a single component"
                    .to_string(),
            );
        }

        for (i, comp) in self.components.iter().enumerate() {
            for other in &self.components[i + 1..] {
                if comp.name == other.name {
                    return Err(format!(
                        "Error Name !!! Duplicate component Name '{}' (names must be unique)",
                        comp.name
                    ));
                }
                if comp.translation_probability != other.translation_probability
                    || comp.swap_probability != other.swap_probability
                    || comp.maximum_displacement != other.maximum_displacement
                {
                    return Err(
                        "Error Moves !!! TranslationProbability, SwapProbability and MaximumDisplacement must be identical in all components"
                            .to_string(),
                    );
                }
                if std::mem::discriminant(&comp.force_field)
                    != std::mem::discriminant(&other.force_field)
                {
                    return Err(
                        "Error ForceField !!! Mixing components with different potentials is not supported"
                            .to_string(),
                    );
                }
            }
        }

        let temp0 = self.systems[0].external_temperature;
        for sys in &self.systems {
            if (sys.external_temperature - temp0).abs() > f64::EPSILON {
                return Err(
                    "Error Temperature !!! All systems must have the same ExternalTemperature"
                        .to_string(),
                );
            }
            if !(sys.box_lengths[0] == sys.box_lengths[1]
                && sys.box_lengths[1] == sys.box_lengths[2])
            {
                return Err(
                    "Error Box !!! Only cubic boxes are supported (BoxLengths must be equal)"
                        .to_string(),
                );
            }
        }

        // Both boxes of the Gibbs ensemble must use identical volume moves.
        if self.ensemble_kind == EnsembleKind::Gibbs {
            let s0 = &self.systems[0];
            let s1 = &self.systems[1];
            if s0.volume_change_probability != s1.volume_change_probability
                || s0.maximum_volume_change != s1.maximum_volume_change
            {
                return Err(
                    "Error Volume !!! VolumeChangeProbability and MaximumVolumeChange must be identical in both systems"
                        .to_string(),
                );
            }
        }

        let sys0 = &self.systems[0];

        if temp0 <= 0.0 {
            return Err("Error Temperature !!!".to_string());
        }
        if sys0.maximum_volume_change < 0.0 {
            return Err("Error Deltav !!".to_string());
        }
        if self.number_of_cycles < 100 {
            return Err("Minimal 100 Cycles !!!".to_string());
        }
        if self.sample_frequency < 1 {
            return Err("Error SampleFrequency !!! Must be at least 1".to_string());
        }
        if self.trajectory_frequency < 1 {
            return Err("Error TrajectoryFrequency !!! Must be at least 1".to_string());
        }
        // The long-range histogram bins cover half the box from reset
        // to write, so it needs an ensemble whose box stays fixed. The
        // cut-off-range `WriteRadial` is valid in every ensemble (the
        // cut-off does not depend on the box).
        if self.write_radial_long
            && !(self.ensemble_kind == EnsembleKind::Nvt || self.ensemble_kind.is_muvt())
        {
            return Err(format!(
                "Error RadialLong !!! WriteRadialLong needs a fixed box (NVT or MuVT), not the {} ensemble: its volume moves change the histogram range",
                self.ensemble_kind.name()
            ));
        }
        // muVT: a single component takes its fugacity from the system's
        // ExternalPressure (like the FORTRAN Fuga field), a mixture gives
        // each component its own Fugacity.
        #[cfg(feature = "muvt")]
        if self.ensemble_kind == EnsembleKind::Muvt {
            if self.components.len() == 1 {
                if sys0.external_pressure < 1.0e-100 {
                    return Err("Fugacity Too Low In Muvt Ensemble !!!".to_string());
                }
            } else {
                for comp in &self.components {
                    let fuga = comp.fugacity.unwrap_or(0.0);
                    if fuga < 1.0e-100 {
                        return Err(format!(
                            "Fugacity Too Low In Muvt Ensemble !!! Component '{}' needs a positive Fugacity (Pascal) in a mixture",
                            comp.name
                        ));
                    }
                }
            }
        }

        // Per-component checks (the move settings were checked above).
        for comp in &self.components {
            if comp.maximum_displacement < 0.0 {
                return Err("Error Deltax !!".to_string());
            }
            if comp.name.trim().is_empty() {
                return Err(
                    "Error Name !!! The component Name must not be empty (it is used as the atom name in the coordinate and trajectory files)"
                        .to_string(),
                );
            }
            // No upper bound: the particle arrays are heap-dynamic (the
            // FORTRAN code had Maxpart = 512).
            if comp.create_number_of_molecules < 0 {
                return Err("Error Npart !!!".to_string());
            }
            if let Some(x) = comp.initial_dimer_fraction {
                if !comp.force_field.is_kick() {
                    return Err(
                        "Error InitialDimerFraction !!! Only a KickMorse or KickWF component has dimers"
                            .to_string(),
                    );
                }
                if !(0.0..=1.0).contains(&x) {
                    return Err(
                        "Error InitialDimerFraction !!! It must lie between 0 and 1".to_string()
                    );
                }
            }

            comp.force_field.to_force_field()?;
        }
        Ok(())
    }

    /// Convert the validated input into the settings the driver uses.
    ///
    /// # Errors
    ///
    /// Whatever [`SimulationInput::validate`] rejects, plus the
    /// force-field errors of the conversion.
    #[allow(clippy::too_many_lines)]
    pub fn into_settings(self) -> Result<Settings, String> {
        self.validate()?;
        let sys0 = &self.systems[0];
        let first = &self.components[0];

        // mc.f: If(P.Le.0.0d0) P = 0.0d0
        let mut pdisp = first.translation_probability;
        let mut pswap = first.swap_probability;
        let mut pvol = sys0.volume_change_probability;
        if pdisp <= 0.0 {
            pdisp = 0.0;
        }
        if pswap <= 0.0 {
            pswap = 0.0;
        }
        if pvol <= 0.0 {
            pvol = 0.0;
        }

        // One particle template per component: name, mass and force
        // field. The move settings are shared (validated above).
        let components: Vec<Component> = self
            .components
            .iter()
            .map(|comp| {
                Ok(Component {
                    name: comp.name.clone(),
                    mass: comp.mass,
                    force_field: comp.force_field.to_force_field()?,
                })
            })
            .collect::<Result<_, String>>()?;
        let nparts: Vec<usize> = self
            .components
            .iter()
            .map(|comp| comp.create_number_of_molecules as usize)
            .collect();

        // muVT: a single component uses the system's ExternalPressure as
        // its fugacity; a mixture gives each component its own Fugacity.
        #[cfg(feature = "muvt")]
        let fugacities: Vec<f64> = match self.ensemble_kind {
            EnsembleKind::Muvt if self.components.len() > 1 => self
                .components
                .iter()
                .map(|comp| comp.fugacity.unwrap_or(0.0))
                .collect(),
            _ => self
                .components
                .iter()
                .map(|_| sys0.external_pressure)
                .collect(),
        };
        #[cfg(not(feature = "muvt"))]
        let fugacities: Vec<f64> = self
            .components
            .iter()
            .map(|_| sys0.external_pressure)
            .collect();

        Ok(Settings {
            description: self.description,
            ncycle: self.number_of_cycles,
            ninit: self.number_of_initialization_cycles,
            adjust_move_sizes: self.adjust_move_sizes,
            sample_frequency: self.sample_frequency,
            trajectory_frequency: self.trajectory_frequency,
            unwrapped_trajectory: self.unwrapped_trajectory,
            nparts,
            initial_dimer_fraction: first.initial_dimer_fraction,
            initialize_from_scratch: self.initialize_from_scratch,
            random_seed: self.random_seed,
            output_format: self.output_format,
            max_walk_level: self.max_walk_level,
            write_radial: self.write_radial,
            write_radial_long: self.write_radial_long,
            components,
            fugacities,
            temp: sys0.external_temperature,
            ensemble: self.ensemble_kind,
            pdisp,
            pswap,
            pvol,
            deltax: first.maximum_displacement,
            deltav: sys0.maximum_volume_change,
            press: sys0.external_pressure,
            restart: resolve_file(
                &self.restart_file,
                self.restart_format,
                "RestartFile",
                "RestartFormat",
            )?,
            trajectory: self
                .trajectory_file
                .as_deref()
                .map(|file| {
                    resolve_file(
                        file,
                        self.trajectory_format,
                        "TrajectoryFile",
                        "TrajectoryFormat",
                    )
                })
                .transpose()?,
            final_coordinates: resolve_file(
                &self.final_coordinate_file,
                self.final_coordinate_format,
                "FinalCoordinateFile",
                "FinalCoordinateFormat",
            )?,
            box1: sys0.box_lengths[0],
            box2: self
                .systems
                .get(1)
                .map_or(sys0.box_lengths[0], |s| s.box_lengths[0]),
        })
    }
}

/// The driver settings derived from the JSON input (the previous
/// fixed-format `Input` file contents).
#[derive(Debug)]
// The on/off switches of the input, carried over as plain flags.
#[allow(clippy::struct_excessive_bools)]
pub struct Settings {
    /// The goal or material of the run (the input's `Description`);
    /// printed and recorded, never interpreted.
    pub description: Option<String>,
    pub ncycle: usize,
    pub ninit: usize,
    /// Adjust the step sizes towards 50% acceptance during the
    /// initialization cycles (Brick-CFCMC's `Update_Deltas`).
    pub adjust_move_sizes: bool,
    /// Sample the observables every `sample_frequency`-th cycle after
    /// equilibration (RASPA's `SampleEveryXCycles`); 1 = every cycle.
    pub sample_frequency: usize,
    /// The number of particles created per component (from scratch).
    pub nparts: Vec<usize>,
    /// The `InitialDimerFraction` of a Kick component (`None`: the
    /// equilibrium estimate).
    pub initial_dimer_fraction: Option<f64>,
    pub initialize_from_scratch: bool,
    /// Seed of the MT19937; `None` seeds from the wall clock.
    pub random_seed: Option<u32>,
    /// The format(s) of the `results`/`rho`/`radial` outputs.
    pub output_format: OutputFormat,
    /// The fastest walk level the dynamic selection may pick (the
    /// input's `MaxWalkLevel`); `FullScan` disables the acceleration
    /// (and the list building) altogether. The driver converts it to
    /// the engine cap of every box (`MaxWalkLevel::walk_level`).
    pub max_walk_level: MaxWalkLevel,
    /// Write the radial distribution function (`radial`, the pairs of
    /// box 1 inside the largest pair cut-off); valid in every ensemble.
    pub write_radial: bool,
    /// Write the long-range radial distribution function (`radial_long`,
    /// up to half the box) next to the default cut-off-range `radial`
    /// table; only the fixed-box ensembles (NVT, MuVT) pass validation.
    pub write_radial_long: bool,
    /// The simulated components: name, mass and force field of each
    /// particle species. Pairs combine with the Lorentz-Berthelot rules.
    pub components: Vec<Component>,
    /// The fugacity of each component in Pascal (muVT). A single
    /// component falls back to the system's ExternalPressure.
    pub fugacities: Vec<f64>,
    pub temp: f64,
    pub ensemble: EnsembleKind,
    pub pdisp: f64,
    pub pswap: f64,
    pub pvol: f64,
    pub deltax: f64,
    pub deltav: f64,
    pub press: f64,
    /// File the initial coordinates are read from.
    pub restart: FileSpec,
    /// Movie trajectory file; `None` writes no movie file - the frames
    /// still go to the `trajectory` group of `output.h5`.
    pub trajectory: Option<FileSpec>,
    /// One trajectory frame (movie file and `output.h5`) every N cycles.
    pub trajectory_frequency: usize,
    /// Unwrapped positions in the movie trajectory.
    pub unwrapped_trajectory: bool,
    /// File the final coordinates are written to.
    pub final_coordinates: FileSpec,
    pub box1: f64,
    pub box2: f64,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::potentials::ForceField;

    const NVT: &str = r#"{
        "SimulationType": "MonteCarlo",
        "Ensemble": "NVT",
        "NumberOfCycles": 1000,
        "NumberOfInitializationCycles": 100,
        "InitializeFromScratch": true,
        "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7,
                "ExternalPressure": 0.0,
                "VolumeChangeProbability": 0.03,
                "MaximumVolumeChange": 40.0
            }
        ],
        "Components": [
            {
                "Name": "LJ",
                "CreateNumberOfMolecules": 256,
                "TranslationProbability": 1.0,
                "SwapProbability": 1.0,
                "MaximumDisplacement": 0.5
            }
        ]
    }"#;

    fn parse(text: &str) -> SimulationInput {
        serde_json::from_str(text).expect("valid JSON")
    }

    #[test]
    fn parse_nvt_example() {
        let input = parse(NVT);
        assert_eq!(input.simulation_type, SimulationType::MonteCarlo);
        assert_eq!(input.ensemble_kind, EnsembleKind::Nvt);
        assert_eq!(input.number_of_cycles, 1000);
        assert_eq!(input.number_of_initialization_cycles, 100);
        assert!(input.initialize_from_scratch);
        assert_eq!(input.systems.len(), 1);
        assert_eq!(input.systems[0].system_type, SystemType::Box);
        assert_eq!(input.systems[0].box_lengths, [8.0, 8.0, 8.0]);
        assert_eq!(input.systems[0].external_temperature, 0.7);
        assert_eq!(input.components.len(), 1);
        assert_eq!(input.components[0].create_number_of_molecules, 256);
        assert_eq!(input.components[0].translation_probability, 1.0);
        assert_eq!(input.components[0].maximum_displacement, 0.5);
        assert_eq!(input.systems[0].volume_change_probability, 0.03);
        assert_eq!(input.systems[0].maximum_volume_change, 40.0);
        assert_eq!(input.components[0].force_field, ForceFieldInput::default());
        input.validate().expect("valid input");
    }

    #[test]
    fn force_field_defaults_to_the_pure_lj_fluid() {
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.components[0].name, "LJ");
        assert_eq!(settings.components[0].force_field, ForceField::default());
    }

    #[test]
    fn sample_frequency_defaults_to_every_cycle() {
        // Default: sample every cycle (statistics unchanged).
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.sample_frequency, 1);
        // Explicit: every 10th cycle.
        let text = NVT.replace(
            "\"NumberOfInitializationCycles\": 100,",
            "\"NumberOfInitializationCycles\": 100,\n    \"SampleFrequency\": 10,",
        );
        let settings = parse(&text).into_settings().expect("valid input");
        assert_eq!(settings.sample_frequency, 10);
        // Below 1 is rejected.
        expect_error(
            &NVT.replace(
                "\"NumberOfInitializationCycles\": 100,",
                "\"NumberOfInitializationCycles\": 100,\n    \"SampleFrequency\": 0,",
            ),
            "Error SampleFrequency !!!",
        );
    }

    #[test]
    fn the_description_is_free_text_in_all_its_spellings() {
        // Absent: nothing - no line, no attribute.
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.description, None);
        // Each spelling parses the same free text, carried verbatim
        // (never interpreted).
        for key in ["Description", "Title", "Titel"] {
            let text = NVT.replace(
                "\"SimulationType\": \"MonteCarlo\",",
                &format!(
                    "\"SimulationType\": \"MonteCarlo\",\n    \"{key}\": \"liquid Verlium at half the critical density\","
                ),
            );
            let settings = parse(&text).into_settings().expect("valid input");
            assert_eq!(
                settings.description.as_deref(),
                Some("liquid Verlium at half the critical density"),
                "{key}"
            );
        }
    }

    #[test]
    fn random_seed_defaults_to_the_wall_clock() {
        // Without RandomSeed the run is seeded from the wall clock.
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.random_seed, None);
        // With RandomSeed the runs are reproducible.
        let text = NVT.replace(
            "\"SimulationType\": \"MonteCarlo\",",
            "\"SimulationType\": \"MonteCarlo\",\n    \"RandomSeed\": 42,",
        );
        let settings = parse(&text).into_settings().expect("valid input");
        assert_eq!(settings.random_seed, Some(42));
    }

    #[test]
    #[cfg(not(feature = "muvt"))]
    fn muvt_is_disabled() {
        // Without the cargo feature `muvt` the MuVT ensemble does not
        // exist, so the input value is rejected when the file is read.
        let text = NVT.replace("\"NVT\"", "\"MuVT\"");
        let err = serde_json::from_str::<SimulationInput>(&text).unwrap_err();
        assert!(err.to_string().contains("unknown variant `MuVT`"), "{err}");
    }

    #[test]
    fn output_format_defaults_to_both_and_accepts_either_case() {
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.output_format, OutputFormat::Both);
        for (value, expected) in [
            ("CSV", OutputFormat::Csv),
            ("csv", OutputFormat::Csv),
            ("HDF5", OutputFormat::Hdf5),
            ("hdf5", OutputFormat::Hdf5),
            ("Both", OutputFormat::Both),
        ] {
            let text = NVT.replace(
                "\"SimulationType\": \"MonteCarlo\",",
                &format!("\"SimulationType\": \"MonteCarlo\",\n    \"OutputFormat\": \"{value}\","),
            );
            let settings = parse(&text).into_settings().expect("valid input");
            assert_eq!(settings.output_format, expected, "{value}");
        }
        let bad = NVT.replace(
            "\"SimulationType\": \"MonteCarlo\",",
            "\"SimulationType\": \"MonteCarlo\",\n    \"OutputFormat\": \"NetCDF\",",
        );
        assert!(serde_json::from_str::<SimulationInput>(&bad).is_err());
    }

    #[test]
    fn max_walk_level_defaults_to_auto_and_caps_the_acceleration() {
        // Default: Auto - the dynamic check with everything allowed
        // (the cap of the engine is the list).
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.max_walk_level, MaxWalkLevel::Auto);
        assert_eq!(
            settings.max_walk_level.walk_level(),
            crate::neighbors::WalkLevel::List
        );
        // Each cap parses (in both spellings) and maps onto the engine;
        // Auto and List are the same un-capped selection.
        for (value, expected) in [
            ("Auto", MaxWalkLevel::Auto),
            ("auto", MaxWalkLevel::Auto),
            ("List", MaxWalkLevel::List),
            ("list", MaxWalkLevel::List),
            ("Grid", MaxWalkLevel::Grid),
            ("grid", MaxWalkLevel::Grid),
            ("FullScan", MaxWalkLevel::FullScan),
            ("fullscan", MaxWalkLevel::FullScan),
        ] {
            let text = NVT.replace(
                "\"SimulationType\": \"MonteCarlo\",",
                &format!("\"SimulationType\": \"MonteCarlo\",\n    \"MaxWalkLevel\": \"{value}\","),
            );
            let settings = parse(&text).into_settings().expect("valid input");
            assert_eq!(settings.max_walk_level, expected, "{value}");
        }
        // An unknown level is an input error.
        let bad = NVT.replace(
            "\"SimulationType\": \"MonteCarlo\",",
            "\"SimulationType\": \"MonteCarlo\",\n    \"MaxWalkLevel\": \"Cells\",",
        );
        assert!(serde_json::from_str::<SimulationInput>(&bad).is_err());
    }

    #[test]
    fn radial_outputs_are_off_by_default_and_opt_in() {
        // The default run writes no radial table.
        let settings = parse(NVT).into_settings().expect("valid input");
        assert!(!settings.write_radial);
        assert!(!settings.write_radial_long);
        // Each is an input option (any ensemble for WriteRadial).
        let with = |field: &str| {
            NVT.replace(
                "\"SimulationType\": \"MonteCarlo\",",
                &format!("\"SimulationType\": \"MonteCarlo\",\n    \"{field}\": true,"),
            )
        };
        let settings = parse(&with("WriteRadial"))
            .into_settings()
            .expect("valid input");
        assert!(settings.write_radial);
        let settings = parse(&with("WriteRadialLong"))
            .into_settings()
            .expect("valid input");
        assert!(settings.write_radial_long);
        // Both on at once is legal (the driver warns, then continues).
        let both = with("WriteRadial").replace(
            "\"WriteRadial\": true,",
            "\"WriteRadial\": true,\n    \"WriteRadialLong\": true,",
        );
        let settings = parse(&both).into_settings().expect("valid input");
        assert!(settings.write_radial && settings.write_radial_long);
    }

    #[test]
    fn radial_long_needs_a_fixed_box() {
        // NVT: the box is fixed, the long range is valid.
        let nvt = NVT.replace(
            "\"SimulationType\": \"MonteCarlo\",",
            "\"SimulationType\": \"MonteCarlo\",\n    \"WriteRadialLong\": true,",
        );
        parse(&nvt).into_settings().expect("NVT has a fixed box");
        // NPT: the volume moves change the box - rejected.
        expect_error(&nvt.replace("\"NVT\"", "\"NPT\""), "Error RadialLong !!!");
        // Gibbs: same, in both boxes.
        let gibbs = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "Gibbs",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "WriteRadialLong": true,
    "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7
            },
            {
                "Type": "Box",
                "BoxLengths": [9.0, 9.0, 9.0],
                "ExternalTemperature": 0.7
            }
    ],
    "Components": [
        {
            "Name": "LJ",
            "CreateNumberOfMolecules": 256,
            "MaximumDisplacement": 0.5
        }
    ]
}"#;
        expect_error(gibbs, "Error RadialLong !!!");
        // The cut-off-range WriteRadial stays valid in the volume-move
        // ensembles: the cut-off does not depend on the box.
        let npt = nvt
            .replace("\"WriteRadialLong\": true,", "\"WriteRadial\": true,")
            .replace("\"NVT\"", "\"NPT\"");
        parse(&npt)
            .into_settings()
            .expect("WriteRadial fits any ensemble");
        let gibbs_radial = gibbs.replace("\"WriteRadialLong\": true,", "\"WriteRadial\": true,");
        parse(&gibbs_radial)
            .into_settings()
            .expect("WriteRadial fits any ensemble");
    }

    #[test]
    #[cfg(feature = "muvt")]
    fn radial_long_is_valid_in_muvt() {
        // muVT keeps its box fixed, so the long range is valid there.
        // The single component takes its fugacity from the system's
        // ExternalPressure.
        let text = NVT
            .replace("\"NVT\"", "\"MuVT\"")
            .replace("\"ExternalPressure\": 0.0", "\"ExternalPressure\": 1.0e5")
            .replace(
                "\"SimulationType\": \"MonteCarlo\",",
                "\"SimulationType\": \"MonteCarlo\",\n    \"WriteRadialLong\": true,",
            );
        let settings = parse(&text).into_settings().expect("MuVT has a fixed box");
        assert!(settings.write_radial_long);
    }

    #[test]
    fn custom_force_field_is_read_from_the_input() {
        let text = NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            "\"MaximumDisplacement\": 0.5,\n                \"ForceField\": { \"Potential\": \"LennardJones\", \"Parameters\": { \"Epsilon\": 0.5, \"Sigma\": 1.2, \"Cutoff\": 3.0 } }",
        );
        let settings = parse(&text).into_settings().expect("valid input");
        assert_eq!(
            settings.components[0].force_field,
            ForceField::lennard_jones(0.5, 1.2, 3.0)
        );
    }

    /// NVT with the force field of its component replaced by `ff` (JSON).
    fn with_force_field(ff: &str) -> String {
        NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            &format!("\"MaximumDisplacement\": 0.5,\n                \"ForceField\": {ff}"),
        )
    }

    /// The Kick parameters of the explorer page's defaults (Kelvin; the
    /// dispersion minimum at 3.5 A) without the bond-well shape.
    const KICK: &str = r#""BondDistance": 1.7, "BondDepth": 12027.22, "BarrierSigma": 2.6, "BarrierHeight": 1202.722, "Epsilon": 120.2722, "Sigma": 3.031088913245535, "Cutoff": 6.06217782649107, "CoordinationStrength": 5000.0, "SwitchCutoff": 2.8, "SwitchWidth": 1.0, "PenaltyWidth": 0.05"#;

    // The cut-off of the explorer page's default Kick geometry, verbatim.
    #[allow(clippy::unreadable_literal)]
    #[test]
    fn kick_potentials_are_read_with_their_own_parameters() {
        for (potential, bond) in [
            ("KickMorse", r#""BondBeta": 2.5"#),
            ("KickWF", r#""BondCutoffRatio": 2.0"#),
        ] {
            let text = with_force_field(&format!(
                r#"{{ "Potential": "{potential}", "Parameters": {{ {KICK}, {bond} }} }}"#
            ));
            let settings = parse(&text).into_settings().expect("valid Kick input");
            let ForceField::Kick(kick) = &settings.components[0].force_field else {
                panic!("{potential} must give a Kick force field");
            };
            assert_eq!(kick.coordination.lambda, 5000.0);
            assert_eq!(
                (kick.coordination.cutoff, kick.coordination.width),
                (2.8, 1.0)
            );
            assert_eq!(kick.coordination.delta, 0.05);
            assert!((kick.dispersion.r_min() - 3.5).abs() < 1e-12);
            assert_eq!(kick.cutoff(), 6.06217782649107);
            // The optional barrier curvature takes the explorer page's choice.
            assert!(kick.barrier_curvature > 0.0);
            let expected_bond = if potential == "KickMorse" {
                crate::potentials::KickBond::Morse { beta: 2.5 }
            } else {
                crate::potentials::KickBond::WangFrenkel { cutoff_ratio: 2.0 }
            };
            assert_eq!(kick.bond, expected_bond);
        }
    }

    #[test]
    fn each_potential_accepts_only_its_own_parameters() {
        let rejected = |ff: &str, needle: &str| {
            let err = serde_json::from_str::<SimulationInput>(&with_force_field(ff)).unwrap_err();
            assert!(err.to_string().contains(needle), "{ff}: {err}");
        };
        // A misspelled Lennard-Jones parameter.
        rejected(
            r#"{ "Potential": "LennardJones", "Parameters": { "Epsilom": 1.0 } }"#,
            "unknown field `Epsilom`",
        );
        // The Morse parameter in KickWF, the Wang-Frenkel one in KickMorse.
        rejected(
            &format!(r#"{{ "Potential": "KickWF", "Parameters": {{ {KICK}, "BondBeta": 2.5 }} }}"#),
            "unknown field `BondBeta`",
        );
        rejected(
            &format!(
                r#"{{ "Potential": "KickMorse", "Parameters": {{ {KICK}, "BondCutoffRatio": 2.0 }} }}"#
            ),
            "unknown field `BondCutoffRatio`",
        );
        // An old Kick name, and a required one missing.
        rejected(
            &format!(
                r#"{{ "Potential": "KickMorse", "Parameters": {{ {KICK}, "BondBeta": 2.5, "BarrierDistance": 2.6 }} }}"#
            ),
            "unknown field `BarrierDistance`",
        );
        rejected(
            r#"{ "Potential": "KickMorse", "Parameters": { "BondDistance": 1.7, "BondBeta": 2.5 } }"#,
            "missing field",
        );
        // The old flat form is rejected: the parameters belong under Parameters.
        rejected(
            r#"{ "Potential": "LennardJones", "Epsilon": 1.0 }"#,
            r#"expected "Potential" or "Parameters""#,
        );
    }

    #[test]
    fn kick_potentials_are_single_component_only() {
        let kick = format!(
            r#"{{ "Potential": "KickMorse", "Parameters": {{ {KICK}, "BondBeta": 2.5 }} }}"#
        );
        let text = MIXTURE.replace(
            r#"{ "Potential": "LennardJones", "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5 } }"#,
            &kick,
        );
        assert_ne!(text, MIXTURE);
        expect_error(&text, "only supported for a single component");
        // An invalid geometry is an input error, not a crash.
        expect_error(
            &with_force_field(&format!(
                r#"{{ "Potential": "KickMorse", "Parameters": {{ {KICK}, "BondBeta": 2.5, "BarrierCurvature": 1.0e9 }} }}"#
            )),
            "Error Kick !!!",
        );
    }

    #[test]
    fn force_field_fields_may_be_given_partially() {
        let text = NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            "\"MaximumDisplacement\": 0.5,\n                \"ForceField\": { \"Potential\": \"LennardJones\", \"Parameters\": { \"Sigma\": 1.5 } }",
        );
        let settings = parse(&text).into_settings().expect("valid input");
        assert_eq!(
            settings.components[0].force_field,
            ForceField::lennard_jones(1.0, 1.5, 2.5)
        );
    }

    #[test]
    fn wang_frenkel_potential_is_read_from_the_input() {
        let text = NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            "\"MaximumDisplacement\": 0.5,\n                \"ForceField\": { \"Potential\": \"WangFrenkel\", \"Parameters\": { \"Epsilon\": 119.8, \"Sigma\": 3.405, \"Cutoff\": 6.0 } }",
        );
        let settings = parse(&text).into_settings().expect("valid input");
        assert_eq!(
            settings.components[0].force_field,
            ForceField::wang_frenkel(119.8, 3.405, 6.0)
        );
    }

    #[test]
    fn unknown_potential_is_rejected_at_deserialization() {
        let text = NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            "\"MaximumDisplacement\": 0.5,\n                \"ForceField\": { \"Potential\": \"Buckingham\" }",
        );
        assert!(serde_json::from_str::<SimulationInput>(&text).is_err());
    }

    #[test]
    fn wang_frenkel_cutoff_must_exceed_sigma() {
        let text = NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            "\"MaximumDisplacement\": 0.5,\n                \"ForceField\": { \"Potential\": \"WangFrenkel\", \"Parameters\": { \"Sigma\": 3.0, \"Cutoff\": 2.0 } }",
        );
        expect_error(&text, "The Wang-Frenkel Cutoff must be larger than Sigma");
    }

    #[test]
    fn non_positive_force_field_parameters_are_rejected() {
        let eps = NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            "\"MaximumDisplacement\": 0.5,\n                \"ForceField\": { \"Potential\": \"LennardJones\", \"Parameters\": { \"Epsilon\": 0.0 } }",
        );
        expect_error(&eps, "Error Epsilon !!!");
        let sig = NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            "\"MaximumDisplacement\": 0.5,\n                \"ForceField\": { \"Potential\": \"LennardJones\", \"Parameters\": { \"Sigma\": -1.0 } }",
        );
        expect_error(&sig, "Error Sigma !!!");
        let cut = NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            "\"MaximumDisplacement\": 0.5,\n                \"ForceField\": { \"Potential\": \"LennardJones\", \"Parameters\": { \"Cutoff\": 0.0 } }",
        );
        expect_error(&cut, "Error Cutoff !!!");
    }

    #[test]
    fn into_settings_maps_the_fortran_fields() {
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.ncycle, 1000);
        assert_eq!(settings.ninit, 100);
        assert_eq!(settings.nparts[0], 256);
        assert!(settings.initialize_from_scratch);
        assert_eq!(settings.components[0].name, "LJ");
        assert_eq!(settings.temp, 0.7);
        assert_eq!(settings.ensemble.id(), 1);
        assert_eq!(settings.pdisp, 1.0);
        assert_eq!(settings.pswap, 1.0);
        assert_eq!(settings.pvol, 0.03);
        assert_eq!(settings.deltax, 0.5);
        assert_eq!(settings.deltav, 40.0);
        assert_eq!(settings.press, 0.0);
        assert_eq!(settings.box1, 8.0);
        assert_eq!(settings.box2, 8.0);
    }

    #[test]
    fn gibbs_needs_two_systems_and_uses_the_second_box() {
        let text = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "Gibbs",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7
            },
            {
                "Type": "Box",
                "BoxLengths": [9.0, 9.0, 9.0],
                "ExternalTemperature": 0.7
            }
    ],
    "Components": [
        {
            "Name": "LJ",
            "CreateNumberOfMolecules": 256,
            "MaximumDisplacement": 0.5
        }
    ]
}"#;
        let settings = parse(text).into_settings().expect("valid input");
        assert_eq!(settings.ensemble, EnsembleKind::Gibbs);
        assert_eq!(settings.ensemble.id(), 4);
        assert_eq!(settings.box1, 8.0);
        assert_eq!(settings.box2, 9.0);
    }

    #[test]
    fn optional_fields_have_defaults() {
        let text = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "NVT",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7
            }
    ],
    "Components": [
        {
            "Name": "LJ",
            "CreateNumberOfMolecules": 8,
            "MaximumDisplacement": 0.5
        }
    ]
}"#;
        let settings = parse(text).into_settings().expect("valid input");
        assert!(settings.initialize_from_scratch); // default true
        assert_eq!(settings.pdisp, 1.0); // default translation probability
        assert_eq!(settings.pswap, 0.0);
        assert_eq!(settings.pvol, 0.0);
        assert_eq!(settings.deltav, 0.0);
        assert_eq!(settings.press, 0.0);
    }

    #[test]
    fn wrong_system_count_is_rejected() {
        // NVT with two systems.
        let two = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "NVT",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7
            },
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7
            }
    ],
    "Components": [
        {
            "Name": "LJ",
            "CreateNumberOfMolecules": 256,
            "MaximumDisplacement": 0.5
        }
    ]
}"#;
        expect_error(two, "The NVT ensemble needs 1 system");
        // Gibbs with a single system.
        let one = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "Gibbs",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7
            }
    ],
    "Components": [
        {
            "Name": "LJ",
            "CreateNumberOfMolecules": 256,
            "MaximumDisplacement": 0.5
        }
    ]
}"#;
        expect_error(one, "The Gibbs ensemble needs 2 system(s)");
    }

    #[test]
    fn gibbs_with_mismatched_volume_settings_is_rejected() {
        let text = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "Gibbs",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7,
                "VolumeChangeProbability": 0.03
            },
            {
                "Type": "Box",
                "BoxLengths": [9.0, 9.0, 9.0],
                "ExternalTemperature": 0.7,
                "VolumeChangeProbability": 0.5
            }
    ],
    "Components": [
        {
            "Name": "LJ",
            "CreateNumberOfMolecules": 256,
            "MaximumDisplacement": 0.5
        }
    ]
}"#;
        expect_error(text, "VolumeChangeProbability");
    }

    /// An NVT binary mixture: argon-like and xenon-like LJ components
    /// (the fugacity of a non-muVT ensemble is unused).
    const MIXTURE: &str = r#"{
        "SimulationType": "MonteCarlo",
        "Ensemble": "NVT",
        "NumberOfCycles": 100,
        "NumberOfInitializationCycles": 10,
        "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7
            }
        ],
        "Components": [
            {
                "Name": "Ar",
                "CreateNumberOfMolecules": 8,
                "MaximumDisplacement": 0.5,
                "ForceField": { "Potential": "LennardJones", "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5 } }
            },
            {
                "Name": "Xe",
                "CreateNumberOfMolecules": 1,
                "MaximumDisplacement": 0.5,
                "ForceField": { "Potential": "LennardJones", "Parameters": { "Epsilon": 229.0, "Sigma": 4.10, "Cutoff": 8.5 } }
            }
        ]
    }"#;

    #[test]
    fn mixtures_of_lennard_jones_components_are_supported() {
        let settings = parse(MIXTURE).into_settings().expect("valid mixture");
        assert_eq!(settings.components.len(), 2);
        assert_eq!(settings.components[0].name, "Ar");
        assert_eq!(settings.components[1].name, "Xe");
        assert_eq!(settings.nparts, vec![8, 1]);
        assert_eq!(
            settings.components[0].force_field,
            ForceField::lennard_jones(119.8, 3.405, 8.5)
        );
        assert_eq!(
            settings.components[1].force_field,
            ForceField::lennard_jones(229.0, 4.10, 8.5)
        );
    }

    #[test]
    #[cfg(feature = "muvt")]
    fn muvt_mixtures_need_a_fugacity_per_component() {
        let text = MIXTURE.replace("\"NVT\"", "\"MuVT\"");
        // Without Fugacity fields the mixture is rejected.
        expect_error(&text, "Fugacity Too Low In Muvt Ensemble !!!");
        // With them it validates and each component keeps its own value.
        let text = text
            .replace(
                "\"Epsilon\": 119.8, \"Sigma\": 3.405, \"Cutoff\": 8.5 } }",
                "\"Epsilon\": 119.8, \"Sigma\": 3.405, \"Cutoff\": 8.5 } },\n                \"Fugacity\": 1.0e5",
            )
            .replace(
                "\"Epsilon\": 229.0, \"Sigma\": 4.10, \"Cutoff\": 8.5 } }",
                "\"Epsilon\": 229.0, \"Sigma\": 4.10, \"Cutoff\": 8.5 } },\n                \"Fugacity\": 2.0e5",
            );
        let settings = parse(&text).into_settings().expect("valid muVT mixture");
        assert_eq!(settings.fugacities, vec![1.0e5, 2.0e5]);
    }

    #[test]
    fn mixture_rule_violations_are_rejected() {
        // Duplicate names.
        expect_error(
            &MIXTURE.replace("\"Name\": \"Xe\"", "\"Name\": \"Ar\""),
            "Duplicate component Name 'Ar'",
        );
        // The moves are global: different move settings are rejected.
        expect_error(
            &MIXTURE.replace(
                "\"CreateNumberOfMolecules\": 1,",
                "\"CreateNumberOfMolecules\": 1,\n                \"TranslationProbability\": 0.5,",
            ),
            "must be identical in all components",
        );
        // Mixing potential types is not supported (one pair kernel).
        expect_error(
            &MIXTURE.replace(
                "\"Potential\": \"LennardJones\", \"Parameters\": { \"Epsilon\": 229.0",
                "\"Potential\": \"WangFrenkel\", \"Parameters\": { \"Epsilon\": 229.0",
            ),
            "Mixing components with different potentials",
        );
    }

    #[test]
    fn non_cubic_boxes_are_rejected() {
        let text = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "NVT",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 9.0],
                "ExternalTemperature": 0.7
            }
    ],
    "Components": [
        {
            "Name": "LJ",
            "CreateNumberOfMolecules": 256,
            "MaximumDisplacement": 0.5
        }
    ]
}"#;
        expect_error(text, "cubic");
    }

    #[test]
    fn unequal_temperatures_are_rejected() {
        let text = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "Gibbs",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.7
            },
            {
                "Type": "Box",
                "BoxLengths": [8.0, 8.0, 8.0],
                "ExternalTemperature": 0.8
            }
    ],
    "Components": [
        {
            "Name": "LJ",
            "CreateNumberOfMolecules": 256,
            "MaximumDisplacement": 0.5
        }
    ]
}"#;
        expect_error(text, "same ExternalTemperature");
    }

    fn expect_error(text: &str, needle: &str) {
        let input = parse(text);
        let err = input
            .into_settings()
            .expect_err("validation must fail")
            .clone();
        assert!(err.contains(needle), "unexpected error: {err}");
    }

    #[test]
    fn mc_f_validation_messages_are_preserved() {
        expect_error(&NVT.replace("0.7", "-0.7"), "Error Temperature !!!");
        expect_error(&NVT.replace("0.5", "-0.5"), "Error Deltax !!");
        expect_error(&NVT.replace("40.0", "-40.0"), "Error Deltav !!");
        expect_error(&NVT.replace("1000,", "50,"), "Minimal 100 Cycles !!!");
        // Beyond the old FORTRAN Maxpart = 512: the particle arrays are
        // heap-dynamic, so this now validates.
        let large = NVT.replace(
            "\"CreateNumberOfMolecules\": 256",
            "\"CreateNumberOfMolecules\": 513",
        );
        parse(&large).validate().unwrap();
        expect_error(
            &NVT.replace(
                "\"CreateNumberOfMolecules\": 256",
                "\"CreateNumberOfMolecules\": -1",
            ),
            "Error Npart !!!",
        );
    }

    #[test]
    #[cfg(feature = "muvt")]
    fn muvt_needs_a_fugacity() {
        let text = NVT.replace("\"NVT\"", "\"MuVT\"").replace(
            "\"ExternalPressure\": 0.0",
            "\"ExternalPressure\": 1.0e-200",
        );
        expect_error(&text, "Fugacity Too Low In Muvt Ensemble !!!");
        let ok = parse(&text.replace("1.0e-200", "0.1"));
        let settings = ok.into_settings().expect("fugacity is high enough");
        assert_eq!(settings.ensemble.id(), 3);
        assert_eq!(settings.press, 0.1);
        // A single component takes its fugacity from ExternalPressure.
        assert_eq!(settings.fugacities, vec![0.1]);
    }

    #[test]
    fn unknown_ensemble_is_rejected_at_deserialization() {
        let text = NVT.replace("\"NVT\"", "\"NVZ\"");
        let err = serde_json::from_str::<SimulationInput>(&text);
        assert!(err.is_err());
    }

    #[test]
    fn missing_required_field_is_rejected_at_deserialization() {
        let text = r#"{
            "SimulationType": "MonteCarlo",
            "Ensemble": "NVT",
            "NumberOfCycles": 100,
            "Systems": [],
            "Components": []
        }"#;
        assert!(serde_json::from_str::<SimulationInput>(text).is_err());
    }

    #[test]
    fn empty_component_name_is_rejected() {
        let text = NVT.replace("\"Name\": \"LJ\"", "\"Name\": \"   \"");
        expect_error(&text, "Error Name !!! The component Name must not be empty");
    }

    #[test]
    fn coordinate_files_default_to_xyz() {
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.restart.path, "coordold.xyz");
        assert_eq!(settings.restart.format, FileFormat::Xyz);
        let trajectory = settings.trajectory.expect("the trajectory defaults to on");
        assert_eq!(trajectory.path, "traject.xyz");
        assert_eq!(trajectory.format, FileFormat::Xyz);
        assert_eq!(settings.final_coordinates.path, "coordnew.xyz");
        assert_eq!(settings.final_coordinates.format, FileFormat::Xyz);
    }

    #[test]
    fn trajectory_frequency_defaults_to_every_cycle_and_null_disables_the_movie_file() {
        // Default: a frame every cycle, written to the default file.
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.trajectory_frequency, 1);
        assert!(settings.trajectory.is_some());
        // Explicit: every 10th cycle.
        let text = NVT.replace(
            "\"NumberOfInitializationCycles\": 100,",
            "\"NumberOfInitializationCycles\": 100,\n    \"TrajectoryFrequency\": 10,",
        );
        let settings = parse(&text).into_settings().expect("valid input");
        assert_eq!(settings.trajectory_frequency, 10);
        // TrajectoryFile null: no movie file at all (the timesteps still
        // go to output.h5; the final coordinates are always written).
        let text = NVT.replace(
            "\"InitializeFromScratch\": true,",
            "\"InitializeFromScratch\": true,\n        \"TrajectoryFile\": null,",
        );
        let settings = parse(&text).into_settings().expect("valid input");
        assert!(settings.trajectory.is_none());
        // Below 1 is rejected.
        expect_error(
            &NVT.replace(
                "\"NumberOfInitializationCycles\": 100,",
                "\"NumberOfInitializationCycles\": 100,\n    \"TrajectoryFrequency\": 0,",
            ),
            "Error TrajectoryFrequency !!!",
        );
    }

    #[test]
    fn extensions_select_the_format_per_phase() {
        // Start from an XYZ file, write a PDB trajectory and final state.
        let text = NVT
            .replace(
                "\"InitializeFromScratch\": true,",
                "\"InitializeFromScratch\": false,\n        \"RestartFile\": \"coordold.xyz\",",
            )
            .replace(
                "\"Systems\": [",
                "\"TrajectoryFile\": \"traject.pdb\",\n        \"FinalCoordinateFile\": \"coordnew.pdb\",\n        \"Systems\": [",
            );
        let settings = parse(&text).into_settings().expect("valid input");
        assert_eq!(settings.restart.format, FileFormat::Xyz);
        let trajectory = settings.trajectory.expect("the trajectory is named");
        assert_eq!(trajectory.format, FileFormat::Pdb);
        assert_eq!(trajectory.path, "traject.pdb");
        assert_eq!(settings.final_coordinates.format, FileFormat::Pdb);
        assert_eq!(settings.final_coordinates.path, "coordnew.pdb");
    }

    #[test]
    fn explicit_format_completes_an_extensionless_file() {
        let text = NVT.replace(
            "\"InitializeFromScratch\": true,",
            "\"InitializeFromScratch\": false,\n        \"RestartFile\": \"coordold\",\n        \"RestartFormat\": \"PDB\",",
        );
        let settings = parse(&text).into_settings().expect("valid input");
        assert_eq!(settings.restart.path, "coordold.pdb");
        assert_eq!(settings.restart.format, FileFormat::Pdb);
        // The other files are unaffected.
        assert_eq!(
            settings
                .trajectory
                .expect("the trajectory defaults to on")
                .format,
            FileFormat::Xyz
        );
        assert_eq!(settings.final_coordinates.format, FileFormat::Xyz);
    }

    #[test]
    fn conflicting_extension_and_format_are_rejected() {
        let text = NVT.replace(
            "\"InitializeFromScratch\": true,",
            "\"InitializeFromScratch\": true,\n        \"TrajectoryFile\": \"traject.xyz\",\n        \"TrajectoryFormat\": \"PDB\",",
        );
        expect_error(
            &text,
            "has extension .xyz (XYZ) but TrajectoryFormat is set to PDB",
        );
    }

    #[test]
    fn unknown_extension_without_format_is_rejected() {
        let text = NVT.replace(
            "\"InitializeFromScratch\": true,",
            "\"InitializeFromScratch\": true,\n        \"FinalCoordinateFile\": \"coordnew.dcd\",",
        );
        expect_error(
            &text,
            "Cannot determine the format of FinalCoordinateFile 'coordnew.dcd'",
        );
        // The error tells the user what to do.
        expect_error(
            &text,
            ".xyz or .pdb extension, or set FinalCoordinateFormat",
        );
    }

    #[test]
    fn initial_dimer_fraction_needs_a_kick_potential() {
        let text = NVT.replace(
            "\"MaximumDisplacement\": 0.5",
            "\"MaximumDisplacement\": 0.5,\n                \"InitialDimerFraction\": 0.5",
        );
        expect_error(&text, "Only a KickMorse or KickWF component has dimers");
    }

    #[test]
    fn unknown_format_tag_is_rejected_at_deserialization() {
        let text = NVT.replace(
            "\"InitializeFromScratch\": true,",
            "\"InitializeFromScratch\": true,\n        \"TrajectoryFormat\": \"DCD\",",
        );
        assert!(serde_json::from_str::<SimulationInput>(&text).is_err());
    }

    /// The committed schema matches the structs; regenerate it with
    /// `cargo test --features muvt write_input_schema -- --ignored`.
    #[cfg(feature = "muvt")]
    #[test]
    fn committed_schema_is_current() {
        let committed = include_str!("../../input.schema.json");
        assert!(
            committed.replace("\r\n", "\n") == SimulationInput::schema(),
            "input.schema.json is stale: cargo test --features muvt write_input_schema -- --ignored"
        );
    }

    /// Regenerate `input.schema.json` from the structs (run on demand).
    #[cfg(feature = "muvt")]
    #[test]
    #[ignore = "writes input.schema.json; run on demand"]
    fn write_input_schema() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/input.schema.json");
        std::fs::write(path, SimulationInput::schema()).unwrap();
    }

    #[test]
    fn unknown_fields_are_rejected_at_every_level() {
        for (anchor, extra) in [
            ("\"Ensemble\": \"NVT\",", "\"Typo\": 1,"),
            ("\"Type\": \"Box\",", "\"Typo\": 1,"),
            ("\"Name\": \"LJ\",", "\"Typo\": 1,"),
        ] {
            let text = NVT.replace(anchor, &format!("{anchor} {extra}"));
            let err = serde_json::from_str::<SimulationInput>(&text).unwrap_err();
            assert!(err.to_string().contains("unknown field `Typo`"), "{err}");
        }
    }

    #[test]
    fn example_inputs_parse_and_validate() {
        let nvt = include_str!("../../examples/nvt.json");
        let settings = parse(nvt).into_settings().expect("nvt example");
        assert_eq!(settings.ensemble, EnsembleKind::Nvt);
        assert_eq!(settings.nparts[0], 256);
        // The examples use RASPA3 units: argon in a 23.4 A box at 87.3 K.
        assert_eq!(settings.components[0].mass, 39.948);
        assert_eq!(
            settings.components[0].force_field,
            ForceField::lennard_jones(119.8, 3.405, 8.5)
        );

        let npt = include_str!("../../examples/npt.json");
        let settings = parse(npt).into_settings().expect("npt example");
        assert_eq!(settings.ensemble, EnsembleKind::Npt);
        assert_eq!(settings.press, 1.0e5);

        #[cfg(feature = "muvt")]
        {
            let muvt = include_str!("../../examples/muvt.json");
            let settings = parse(muvt).into_settings().expect("muvt example");
            assert_eq!(settings.ensemble, EnsembleKind::Muvt);
        }

        let gibbs = include_str!("../../examples/gibbs.json");
        let settings = parse(gibbs).into_settings().expect("gibbs example");
        assert_eq!(settings.ensemble, EnsembleKind::Gibbs);
        assert_eq!(settings.box2, 23.4);
    }

    #[test]
    fn mass_defaults_to_one_amu() {
        let settings = parse(NVT).into_settings().expect("valid input");
        assert_eq!(settings.components[0].mass, 1.0);
        let text = NVT.replace(
            "\"Name\": \"LJ\"",
            "\"Name\": \"LJ\",\n                \"Mass\": 39.948",
        );
        let settings = parse(&text).into_settings().expect("valid input");
        assert_eq!(settings.components[0].mass, 39.948);
    }
}
