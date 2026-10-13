//! The JSON input `input.json`, in the style of RASPA3: PascalCase keys,
//! the run settings at the top level, a `Systems` array (one box each,
//! with the moves that act within it) and a `Components` array (one
//! particle species each). Moves between boxes (the Gibbs moves) are set
//! at the top level. Units: lengths in Angstrom, volumes in Angstrom^3,
//! temperatures and energies in Kelvin, pressures in Pascal, masses in
//! amu.
//!
//! `input.schema.json` is generated from these structs (the
//! `write_input_schema` test); editors use it to check and complete
//! `input.json`.

mod enums;
mod forcefield;

pub(crate) use enums::input_enum;
pub use enums::{EnsembleKind, FractionalType, OutputFormat, PotentialKind, SimulationType};
pub use forcefield::{ForceFieldInput, Parameters};

use crate::io::coords::FileFormat;
use crate::neighbors::WalkLevel;
use crate::potentials::ForceField;
use crate::sampling::nemd::{NemdDrive, NemdMethod};
use crate::system::Component;
use serde::{Deserialize, Serialize};

fn yes() -> bool {
    true
}

fn one() -> usize {
    1
}

fn unit_weight() -> f64 {
    1.0
}

fn ten() -> usize {
    10
}

fn twenty() -> usize {
    20
}

fn fifty() -> usize {
    50
}

fn swap_switch() -> f64 {
    0.3
}

fn change_switch() -> f64 {
    0.7
}

fn lambda_change() -> f64 {
    0.1
}

fn wang_landau_modification() -> f64 {
    0.1
}

fn wang_landau_reduction() -> f64 {
    4.0
}

fn wang_landau_flatness() -> f64 {
    0.2
}

fn neighbor_skin() -> f64 {
    crate::neighbors::MD_SKIN
}

fn print_frequency() -> usize {
    10_000
}

fn restart_file() -> String {
    "coordold.xyz".to_string()
}

fn trajectory_file() -> String {
    "traject.xyz".to_string()
}

fn final_coordinate_file() -> String {
    "coordnew.xyz".to_string()
}

/// The `input.json` file.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
// The on/off switches of the input are plain flags.
#[allow(clippy::struct_excessive_bools)]
pub struct SimulationInput {
    /// The kind of simulation: `MonteCarlo` or `MolecularDynamics`.
    pub simulation_type: SimulationType,
    /// Free text: the goal of the run or the material it models. Printed
    /// and recorded, never interpreted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    /// The ensemble: `NVT`, `NPT` or `Gibbs` (MonteCarlo), `NVE` or
    /// `NVT` (MolecularDynamics; NVT runs the SVR thermostat).
    pub ensemble: EnsembleKind,
    /// The temperature in Kelvin, one for all boxes.
    pub external_temperature: f64,
    /// The production cycles (at least 100); the equilibration cycles
    /// run before them, on top of this number. A MonteCarlo
    /// cycle is max(20, number of particles) trial moves; a
    /// MolecularDynamics cycle is one time step.
    pub number_of_cycles: usize,
    /// The equilibration cycles at the start of the run: no sampling,
    /// and the step sizes adjust when `AdjustMoveSizes` is set.
    pub number_of_equilibration_cycles: usize,
    /// The settings of a molecular dynamics run (required there, an
    /// error in a MonteCarlo run).
    #[serde(
        default,
        rename = "MolecularDynamics",
        skip_serializing_if = "Option::is_none"
    )]
    pub molecular_dynamics: Option<MolecularDynamicsInput>,
    /// The settings of a MonteCarlo run (an error in a molecular
    /// dynamics run). Absent: the defaults of [`MonteCarloInput`].
    #[serde(
        default,
        rename = "MonteCarlo",
        skip_serializing_if = "Option::is_none"
    )]
    pub monte_carlo: Option<MonteCarloInput>,
    /// The seed of the MT19937 random number generator; absent: from the
    /// wall clock. The recorded input holds the seed the run used.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub random_seed: Option<u32>,
    /// The fastest neighbor walk the run may use: `List` (the default),
    /// `Grid` or `FullScan` (no list or grid is built).
    #[serde(default)]
    pub max_walk_level: WalkLevel,
    /// Build the initial configuration (default `true`); `false` reads it
    /// from `RestartFile`.
    #[serde(default = "yes")]
    pub initialize_from_scratch: bool,
    /// Gibbs: the share of each component placed in box 1 (0 to 1,
    /// rounded), e.g. most of them in the liquid box when the vapour box
    /// is large; absent: half of them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_box1_fraction: Option<f64>,
    /// Lennard-Jones truncated at the cut-off without the shift, with
    /// the analytic tail corrections of the energy and the pressure
    /// (Brick-CFCMC `LJ_Truncation TailCorrections`). Default `false`:
    /// shifted to zero at the cut-off, no tail.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub tail_corrections: bool,
    /// The initial coordinates (`.xyz`, `.extxyz` or `.pdb`; one file per
    /// box with `_1`/`_2` appended in the Gibbs ensemble), or the
    /// `output.h5` of a previous run (its `final_state` group, every box
    /// in one file). Default `coordold.xyz`.
    #[serde(default = "restart_file")]
    pub restart_file: String,
    /// The files and the stdout report of the run. Absent: the
    /// defaults of [`OutputInput`], no samples tables, no trajectory.
    #[serde(default)]
    pub output: OutputInput,
    /// The samplers of each stage. Absent: the averages every cycle,
    /// no other sampler.
    #[serde(default)]
    pub sampling: SamplingInput,
    /// The weight of the Gibbs volume change (Gibbs only): the boxes
    /// exchange volume at fixed total volume. Default 0.
    #[serde(default)]
    pub gibbs_volume_change_probability: f64,
    /// The maximum volume change of the Gibbs volume move in Angstrom^3;
    /// 0 to 40% of the smaller box volume.
    #[serde(default)]
    pub gibbs_maximum_volume_change: f64,
    /// The weight of the Gibbs swap (Gibbs only): a particle moves from
    /// one box to the other. Default 0.
    #[serde(default)]
    pub gibbs_swap_probability: f64,
    /// The weight of the reaction move (MonteCarlo, every ensemble): one
    /// of `Reactions`, picked uniformly, runs forward or reverse in a
    /// random box - its reactants removed, its products inserted at
    /// random positions (the reaction ensemble; Polat et al., Fluid
    /// Phase Equilib. 582, 114084, 2024). Default 0.
    #[serde(default)]
    pub reaction_probability: f64,
    /// The chemical reactions of the reaction move. Every component
    /// taking part needs its `LnQ`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub reactions: Vec<ReactionInput>,
    /// The continuous fractional component (CFC) moves of Brick-CFCMC
    /// (MonteCarlo, Lennard-Jones). Absent: none.
    #[serde(default, rename = "CFC", skip_serializing_if = "Option::is_none")]
    pub cfc: Option<CfcInput>,
    /// The boxes: two for Gibbs, one otherwise.
    pub systems: Vec<SystemInput>,
    /// The particle species.
    pub components: Vec<ComponentInput>,
}

/// The settings of a molecular dynamics run.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct MolecularDynamicsInput {
    /// The time step in fs of the production cycles.
    pub time_step: f64,
    /// The time step in fs of the equilibration cycles; absent:
    /// `TimeStep`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub equilibration_time_step: Option<f64>,
    /// The neighbor-list skin in Angstrom: the list holds the pairs
    /// within the cut-off plus the skin and rebuilds once a particle is
    /// half the skin away from its position at the last rebuild.
    /// Default 2.
    #[serde(default = "neighbor_skin")]
    pub neighbor_skin: f64,
    /// The SVR thermostat of an NVT run after every time step (an error
    /// in NVE). Absent: its defaults.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermostat: Option<ThermostatInput>,
    /// The SVR thermostat at `ExternalTemperature` after every
    /// equilibration time step of an NVE run, never in the production
    /// (an error in NVT): NVE conserves the energy, so the equilibration
    /// sets the temperature the production keeps (a NEMD run needs it).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub equilibration_thermostat: Option<ThermostatInput>,
}

impl MolecularDynamicsInput {
    /// The time step in fs of the equilibration cycles.
    pub fn equilibration_dt(&self) -> f64 {
        self.equilibration_time_step.unwrap_or(self.time_step)
    }

    /// The time constant in fs of `thermostat`: its own, or 100 x
    /// `TimeStep`.
    fn tau(&self, thermostat: &ThermostatInput) -> f64 {
        thermostat.time_constant.unwrap_or(100.0 * self.time_step)
    }
}

/// The SVR thermostat (Bussi, Donadio and Parrinello).
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Default)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct ThermostatInput {
    /// The time constant `tau` in fs: the relaxation time of the
    /// kinetic energy towards `ExternalTemperature`. Absent: 100 x
    /// `TimeStep`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub time_constant: Option<f64>,
}

/// The settings of a MonteCarlo run.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct MonteCarloInput {
    /// Adjust every maximum step towards 50% acceptance during the
    /// equilibration cycles (Brick-CFCMC): after every window of more
    /// than 5000 trials the step is scaled by 2 x acceptance, clamped to
    /// 0.5..2. Default `true`.
    #[serde(default = "yes")]
    pub adjust_move_sizes: bool,
}

/// The files and the stdout report of a run. A table or a trajectory
/// is written when its block is present.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct OutputInput {
    /// The files of the tables and the trajectory: `CSV` (CSV and movie
    /// files), `HDF5` (`output.h5`) or `Both` (the default).
    #[serde(default)]
    pub format: OutputFormat,
    /// Print the running block averages of each stage to stdout (per
    /// box the density, energy and pressure; molecular dynamics: and the
    /// temperature; Gibbs: and the particles): one line per block of
    /// this many cycles of the stage. Default 10000.
    #[serde(default = "print_frequency")]
    pub print_frequency: usize,
    /// The final coordinates, named like `RestartFile`. Default
    /// `coordnew.xyz`.
    #[serde(default = "final_coordinate_file")]
    pub final_coordinate_file: String,
    /// The `samples` table of the equilibration
    /// (`samples.equilibration.csv`), one row every `Frequency`
    /// equilibration cycles from cycle 0 (the initial state).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub equilibration_samples: Option<FrequencyInput>,
    /// The `samples` table of the production (`samples.production.csv`:
    /// density, energy per particle, virial and pressure of every box),
    /// one row every `Frequency` production cycles from cycle 0 (the
    /// state the equilibration left).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub production_samples: Option<FrequencyInput>,
    /// The trajectory: the movie file and the `<stage>/trajectory`
    /// groups of `output.h5`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub trajectory: Option<TrajectoryInput>,
}

impl Default for OutputInput {
    fn default() -> OutputInput {
        OutputInput {
            format: OutputFormat::default(),
            print_frequency: print_frequency(),
            final_coordinate_file: final_coordinate_file(),
            equilibration_samples: None,
            production_samples: None,
            trajectory: None,
        }
    }
}

/// An output or a sampler that is on: every `Frequency` cycles of each
/// stage.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct FrequencyInput {
    /// Every this many cycles of each stage. Default 1.
    #[serde(default = "one")]
    pub frequency: usize,
}

impl Default for FrequencyInput {
    fn default() -> FrequencyInput {
        FrequencyInput { frequency: 1 }
    }
}

/// The samplers of each stage (`crate::sampling`). A sampler runs when
/// its block is present; `{}` takes its defaults.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Default)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct SamplingInput {
    /// The `averages` table, always sampled: every `Frequency` cycles.
    #[serde(default)]
    pub averages: FrequencyInput,
    /// The Widom chemical potential of every component (the `widom`
    /// table).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub widom: Option<FrequencyInput>,
    /// The radial distribution function of box 1 up to the largest
    /// cut-off (the `radial` table).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radial: Option<FrequencyInput>,
    /// The radial distribution function of box 1 up to half the box
    /// (the `radial_long` table); fixed boxes only (NVT, NVE).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radial_long: Option<FrequencyInput>,
    /// The density histogram of every box (the `density_histogram`
    /// table); changing boxes only (NPT, Gibbs).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density_histogram: Option<FrequencyInput>,
    /// The mean squared displacements of self-diffusion and of the
    /// Onsager coefficients of box 1 with the order-n algorithm (the
    /// `diffusion` table); molecular dynamics only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diffusion: Option<DiffusionInput>,
}

/// The order-n diffusion sampler.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct DiffusionInput {
    /// One sample every this many cycles (time steps) of each stage:
    /// the shortest lag. Default 1.
    #[serde(default = "one")]
    pub frequency: usize,
    /// The blocks of the order-n algorithm: the longest lag is
    /// `OrderNBlockElements^OrderNBlocks` samples. Default 10.
    #[serde(default = "ten")]
    pub order_n_blocks: usize,
    /// The elements of every order-n block (at least 2). Default 10.
    #[serde(default = "ten")]
    pub order_n_block_elements: usize,
}

/// The trajectory of a run.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct TrajectoryInput {
    /// One frame every this many cycles of each stage. Default 1.
    #[serde(default = "one")]
    pub frequency: usize,
    /// The movie file (`.xyz`, `.extxyz` or `.pdb`; all boxes side by
    /// side). Default `traject.xyz`.
    #[serde(default = "trajectory_file")]
    pub file: String,
    /// Unwrapped positions (position + L * image) in the movie file, so
    /// particles crossing the box faces move continuously. Default
    /// `true`.
    #[serde(default = "yes")]
    pub unwrapped: bool,
}

/// The NEMD of a run (`crate::sampling::nemd`): the box is cut into
/// `NumberOfSlabs` slabs along z, slab 0 the source and slab
/// `NumberOfSlabs / 2` the sink.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct NemdInput {
    /// `MullerPlathe` (the shear viscosity: x momentum exchanged, its
    /// gradient along z) or `eHEX` (the thermal conductivity: heat
    /// exchanged, the temperature gradient along z).
    pub method: NemdMethod,
    /// The slabs along z: even, at least 6 (each half keeps two slabs
    /// for the gradient besides the source and the sink). Default 20.
    #[serde(default = "twenty")]
    pub number_of_slabs: usize,
    /// The time steps between two momentum exchanges (MullerPlathe
    /// only, mandatory).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exchange_frequency: Option<usize>,
    /// The heat added to the source and removed from the sink per time
    /// unit in Kelvin / fs, energies in Kelvin as everywhere (eHEX only,
    /// mandatory; 1 K/fs is 1.380649e-8 W).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat_rate: Option<f64>,
}

impl NemdInput {
    /// The method with its setting (a validated input).
    pub fn drive(&self) -> NemdDrive {
        match self.method {
            NemdMethod::MullerPlathe => NemdDrive::MullerPlathe {
                exchange_frequency: self.exchange_frequency.unwrap_or(1),
            },
            NemdMethod::Ehex => NemdDrive::Ehex {
                heat_rate: self.heat_rate.unwrap_or(0.0),
            },
        }
    }

    /// Check the settings.
    fn validate(&self) -> Result<(), String> {
        if self.number_of_slabs < 6 || !self.number_of_slabs.is_multiple_of(2) {
            return Err("Error NumberOfSlabs !!! Must be even and at least 6".to_string());
        }
        match self.method {
            NemdMethod::MullerPlathe => {
                let frequency = self.exchange_frequency.ok_or_else(|| {
                    "Error ExchangeFrequency !!! MullerPlathe needs the time steps between two exchanges".to_string()
                })?;
                if frequency < 1 {
                    return Err("Error ExchangeFrequency !!! Must be at least 1".to_string());
                }
                if self.heat_rate.is_some() {
                    return Err("Error HeatRate !!! Only eHEX exchanges heat".to_string());
                }
            }
            NemdMethod::Ehex => {
                let rate = self.heat_rate.ok_or_else(|| {
                    "Error HeatRate !!! eHEX needs the heat rate in K/fs".to_string()
                })?;
                if !rate.is_finite() || rate <= 0.0 {
                    return Err("Error HeatRate !!! Must be positive".to_string());
                }
                if self.exchange_frequency.is_some() {
                    return Err(
                        "Error ExchangeFrequency !!! Only MullerPlathe exchanges momentum"
                            .to_string(),
                    );
                }
            }
        }
        Ok(())
    }
}

/// One box and the trial moves within it. The move probabilities of all
/// boxes and the Gibbs moves are relative weights, normalized by their
/// sum.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct SystemInput {
    /// The edges of the box along x, y and z in Angstrom (a cuboid).
    pub box_lengths: [f64; 3],
    /// The pressure of the volume changes in Pascal (NPT; an error in
    /// Gibbs, where the boxes reach equal pressure). Default 0.
    #[serde(default)]
    pub external_pressure: f64,
    /// The weight of the translation. Default 1.
    #[serde(default = "unit_weight")]
    pub translation_probability: f64,
    /// The maximum displacement of a translation per axis in Angstrom
    /// (MonteCarlo, required); at most the largest cut-off. Ignored by
    /// MolecularDynamics, which has no trial moves.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub maximum_displacement: Option<f64>,
    /// The weight of the regrow: a random particle moved to a uniformly
    /// random position anywhere in its box (MonteCarlo). Default 0.
    #[serde(default)]
    pub regrow_probability: f64,
    /// The weight of the hybrid Monte Carlo/molecular dynamics move
    /// (MonteCarlo, every ensemble): Boltzmann velocities for the whole
    /// box, then 1..=`HybridMCMaximumSteps` NVE time steps of
    /// `HybridMCTimeStep` fs, accepted on the total energy. Default 0.
    #[serde(default, rename = "HybridMCProbability")]
    pub hybrid_mc_probability: f64,
    /// The (initial) time step of the hybrid move in fs; required when
    /// `HybridMCProbability` is positive. `AdjustMoveSizes` adjusts it
    /// towards 65% acceptance during the equilibration cycles.
    #[serde(
        default,
        rename = "HybridMCTimeStep",
        skip_serializing_if = "Option::is_none"
    )]
    pub hybrid_mc_time_step: Option<f64>,
    /// The maximum number of time steps of the hybrid move; the move
    /// draws its length uniformly from 1..=this. Required when
    /// `HybridMCProbability` is positive.
    #[serde(
        default,
        rename = "HybridMCMaximumSteps",
        skip_serializing_if = "Option::is_none"
    )]
    pub hybrid_mc_maximum_steps: Option<usize>,
    /// The weight of the volume change (NPT). Default 0.
    #[serde(default)]
    pub volume_change_probability: f64,
    /// The maximum volume change in Angstrom^3; 0 to 40% of the box
    /// volume.
    #[serde(default)]
    pub maximum_volume_change: f64,
    /// Reverse non-equilibrium molecular dynamics in the production of
    /// this box (MolecularDynamics, NVE): the shear viscosity
    /// (Müller-Plathe) or the thermal conductivity (eHEX). Absent: none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nemd: Option<NemdInput>,
}

/// One particle species.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct ComponentInput {
    /// The name: the atom name in the coordinate files.
    pub name: String,
    /// The mass in amu. Default 1.
    #[serde(default = "unit_weight")]
    pub mass: f64,
    /// The particles of the initial configuration. With one box they all
    /// start in it; a Gibbs run splits each component over the two boxes
    /// whatever their volumes: the share `InitialBox1Fraction` (rounded)
    /// in box 1, absent half of them (box 1 takes an odd one), the rest
    /// in box 2.
    pub create_number_of_molecules: usize,
    /// Kick potentials: the fraction of the initial particles bound in
    /// dimers (0 to 1); absent: the ideal monomer-dimer equilibrium.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_dimer_fraction: Option<f64>,
    /// `ln(q / Lambda^3)` with `Lambda` in Angstrom: the logarithm of the
    /// isolated-molecule partition function without its translational
    /// part over the cubed de Broglie wavelength, at
    /// `ExternalTemperature` (the `ln[Q]` of Polat et al.; e.g. NO2
    /// `110983.613 / T + 16.403`, N2O4 `228591.177 / T + 23.218`).
    /// Needed by the components of `Reactions`; the Widom chemical
    /// potential includes `-kT LnQ`. Absent: 0.
    #[serde(default, rename = "LnQ", skip_serializing_if = "Option::is_none")]
    pub ln_q: Option<f64>,
    /// The pair potential; absent: Lennard-Jones with epsilon 1 K,
    /// sigma 1 A and cut-off 2.5 A.
    #[serde(default)]
    pub force_field: ForceFieldInput,
}

/// The CFC moves (`crate::moves::cfc`, Brick-CFCMC): fractional
/// groups whose interactions scale with a parameter lambda, biased by a
/// Wang-Landau weight function built in the equilibration. The move
/// weights join the other move weights of the run.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct CfcInput {
    /// The weight of the lambda move. Default 0.
    #[serde(default)]
    pub lambda_probability: f64,
    /// The weight of the hybrid move: the swap of a group's type below
    /// `SwapSwitch`, its identity change above `ChangeSwitch`. Default 0.
    #[serde(default)]
    pub hybrid_probability: f64,
    /// Default 0.3.
    #[serde(default = "swap_switch")]
    pub swap_switch: f64,
    /// Default 0.7.
    #[serde(default = "change_switch")]
    pub change_switch: f64,
    /// Build the weight function with the Wang-Landau scheme in the
    /// equilibration (`false`: no bias). Default `true`.
    #[serde(default = "yes")]
    pub wang_landau: bool,
    /// The initial modification of the weights per visit (Brick
    /// `Fmod`). Default 0.1.
    #[serde(default = "wang_landau_modification")]
    pub wang_landau_modification: f64,
    /// The division of the modification at every flat histogram (Brick
    /// `Fred`, at least 1). Default 4.
    #[serde(default = "wang_landau_reduction")]
    pub wang_landau_reduction: f64,
    /// A histogram is flat when its spread is below this times its mean
    /// (Brick `Flatc`, 0 to 1). Default 0.2.
    #[serde(default = "wang_landau_flatness")]
    pub wang_landau_flatness: f64,
    /// The fractional groups.
    pub fractionals: Vec<FractionalInput>,
}

/// One fractional group of the CFC moves.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct FractionalInput {
    /// `NVT` (NVT, NPT), `Gibbs` or `Reaction`.
    #[serde(rename = "Type")]
    pub kind: FractionalType,
    /// The component of an `NVT` or `Gibbs` group (one molecule).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub component: Option<String>,
    /// The reaction (1-based, of `Reactions`) of a `Reaction` group.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reaction: Option<usize>,
    /// The box it starts in (1-based). Default 1.
    #[serde(default = "one", rename = "Box")]
    pub box_: usize,
    /// The bins of lambda (at least 3): lambda_LJ is 0 in the first, 1
    /// in the last. Default 50.
    #[serde(default = "fifty")]
    pub lambda_bins: usize,
    /// The maximum change of lambda in a lambda move (0 to 1). Default
    /// 0.1.
    #[serde(default = "lambda_change")]
    pub maximum_lambda_change: f64,
}

/// One chemical reaction of the reaction move.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct ReactionInput {
    /// The stoichiometric coefficient of every component taking part,
    /// by name: reactants negative, products positive, e.g. `{ "NO2":
    /// -2, "N2O4": 1 }` for 2 NO2 <-> N2O4.
    pub stoichiometry: std::collections::BTreeMap<String, i32>,
}

/// The format of a coordinate file from its extension: `.xyz`,
/// `.extxyz` or `.pdb`; `.h5` (the `output.h5` of a previous run) only
/// for the restart file.
///
/// # Errors
///
/// `Error <key> !!! ...` for an unknown extension, or an HDF5 file
/// where no restart is read.
fn file_format(key: &str, path: &str) -> Result<FileFormat, String> {
    FileFormat::checked(path, key == "RestartFile").map_err(|e| format!("Error {key} !!! {e}"))
}

/// `Error <key> !!! Must not be negative` for the first `(key, value)`
/// that is negative or NaN.
fn non_negative(values: &[(&str, f64)]) -> Result<(), String> {
    match values.iter().find(|(_, v)| v.is_nan() || *v < 0.0) {
        Some((key, _)) => Err(format!("Error {key} !!! Must not be negative")),
        None => Ok(()),
    }
}

impl SimulationInput {
    /// Whether this is a molecular dynamics run (else MonteCarlo).
    pub fn is_md(&self) -> bool {
        self.simulation_type == SimulationType::MolecularDynamics
    }

    /// Whether the step sizes adjust in the equilibration (MonteCarlo).
    pub fn adjust_move_sizes(&self) -> bool {
        self.monte_carlo.is_none_or(|m| m.adjust_move_sizes)
    }

    /// The time constant in fs of the SVR thermostat of the production
    /// cycles (NVT molecular dynamics); `None`: no thermostat.
    pub fn production_thermostat(&self) -> Option<f64> {
        let md = self.molecular_dynamics.as_ref()?;
        (self.ensemble == EnsembleKind::Nvt).then(|| md.tau(&md.thermostat.unwrap_or_default()))
    }

    /// The time constant in fs of the SVR thermostat of the
    /// equilibration cycles (NVT, or NVE with `EquilibrationThermostat`);
    /// `None`: no thermostat.
    pub fn equilibration_thermostat(&self) -> Option<f64> {
        let md = self.molecular_dynamics.as_ref()?;
        self.production_thermostat()
            .or_else(|| md.equilibration_thermostat.map(|t| md.tau(&t)))
    }

    /// The cycles of the whole run: the equilibration, then the production.
    pub fn total_cycles(&self) -> usize {
        self.number_of_equilibration_cycles + self.number_of_cycles
    }

    /// The JSON schema of `input.json`, pretty printed.
    ///
    /// # Panics
    ///
    /// Never: the schema of these structs serializes.
    pub fn schema() -> String {
        let schema = schemars::schema_for!(SimulationInput);
        serde_json::to_string_pretty(&schema).expect("the schema serializes") + "\n"
    }

    /// Validate the input.
    ///
    /// # Errors
    ///
    /// `Error <key> !!! <reason>` for the first failed check.
    // Reads top to bottom: the run, the boxes, the components.
    #[allow(clippy::too_many_lines, clippy::float_cmp)]
    pub fn validate(&self) -> Result<(), String> {
        let kind = self.ensemble;
        let md = self.is_md();
        match (self.simulation_type, kind) {
            (SimulationType::MonteCarlo, EnsembleKind::Nve) => {
                return Err("Error Ensemble !!! MonteCarlo has no NVE ensemble".to_string());
            }
            (SimulationType::MolecularDynamics, EnsembleKind::Npt) => {
                return Err(
                    "Error Ensemble !!! Molecular dynamics has no NPT ensemble (no barostat)"
                        .to_string(),
                );
            }
            (SimulationType::MolecularDynamics, EnsembleKind::Gibbs) => {
                return Err(
                    "Error Ensemble !!! Molecular dynamics runs a single box, not the Gibbs ensemble"
                        .to_string(),
                );
            }
            _ => {}
        }
        if self.systems.len() != kind.number_of_systems() {
            return Err(format!(
                "Error Systems !!! The {kind} ensemble needs {} system(s), got {}",
                kind.number_of_systems(),
                self.systems.len()
            ));
        }
        if self.components.is_empty() {
            return Err("Error Components !!! At least one component is needed".to_string());
        }
        if self.number_of_cycles < 100 {
            return Err("Error NumberOfCycles !!! At least 100 cycles".to_string());
        }
        self.validate_dynamics()?;
        for nemd in self.systems.iter().filter_map(|s| s.nemd.as_ref()) {
            if !md {
                return Err("Error Nemd !!! Needs molecular dynamics".to_string());
            }
            if kind != EnsembleKind::Nve {
                return Err(
                    "Error Nemd !!! Needs the NVE ensemble: a thermostat in the production disturbs the imposed flux"
                        .to_string(),
                );
            }
            nemd.validate()?;
        }
        for (key, frequency) in [
            ("PrintFrequency", self.output.print_frequency),
            (
                "EquilibrationSamples.Frequency",
                self.output.equilibration_samples.map_or(1, |e| e.frequency),
            ),
            (
                "ProductionSamples.Frequency",
                self.output.production_samples.map_or(1, |e| e.frequency),
            ),
            (
                "Trajectory.Frequency",
                self.output.trajectory.as_ref().map_or(1, |t| t.frequency),
            ),
        ] {
            if frequency < 1 {
                return Err(format!("Error {key} !!! Must be at least 1"));
            }
        }
        self.validate_sampling()?;
        file_format("RestartFile", &self.restart_file)?;
        file_format("FinalCoordinateFile", &self.output.final_coordinate_file)?;
        if let Some(trajectory) = &self.output.trajectory {
            file_format("Trajectory.File", &trajectory.file)?;
        }
        non_negative(&[
            (
                "GibbsVolumeChangeProbability",
                self.gibbs_volume_change_probability,
            ),
            ("GibbsMaximumVolumeChange", self.gibbs_maximum_volume_change),
            ("GibbsSwapProbability", self.gibbs_swap_probability),
            ("ReactionProbability", self.reaction_probability),
        ])?;

        let max_cutoff = self
            .components
            .iter()
            .map(|c| c.force_field.to_force_field().map(|ff| ff.cutoff()))
            .collect::<Result<Vec<f64>, String>>()?
            .into_iter()
            .fold(0.0, f64::max);
        if self.external_temperature.is_nan() || self.external_temperature <= 0.0 {
            return Err("Error ExternalTemperature !!! Must be positive".to_string());
        }
        for sys in &self.systems {
            let volume: f64 = sys.box_lengths.iter().product();
            let shortest = sys.box_lengths.into_iter().fold(f64::INFINITY, f64::min);
            if self.initialize_from_scratch && (shortest.is_nan() || shortest < 2.0 * max_cutoff) {
                return Err(format!(
                    "Error BoxLengths !!! The shortest edge {shortest} A is smaller than twice the cut-off {max_cutoff} A"
                ));
            }
            if kind == EnsembleKind::Gibbs && sys.external_pressure != 0.0 {
                return Err("Error ExternalPressure !!! Not an input of the Gibbs ensemble: the total volume is fixed and the boxes reach equal pressure".to_string());
            }
            non_negative(&[
                ("ExternalPressure", sys.external_pressure),
                ("HybridMCProbability", sys.hybrid_mc_probability),
                ("VolumeChangeProbability", sys.volume_change_probability),
                ("MaximumVolumeChange", sys.maximum_volume_change),
            ])?;
            if !md {
                let displacement = sys.maximum_displacement.ok_or_else(|| {
                    "Error MaximumDisplacement !!! MonteCarlo needs the maximum displacement of the translations"
                        .to_string()
                })?;
                non_negative(&[
                    ("TranslationProbability", sys.translation_probability),
                    ("MaximumDisplacement", displacement),
                    ("RegrowProbability", sys.regrow_probability),
                ])?;
                if displacement > max_cutoff {
                    return Err(format!(
                        "Error MaximumDisplacement !!! At most the cut-off {max_cutoff} A"
                    ));
                }
                // The hybrid Monte Carlo/molecular dynamics move: its
                // time step and its maximum number of time steps.
                if sys.hybrid_mc_probability > 0.0 {
                    let dt = sys.hybrid_mc_time_step.ok_or_else(|| {
                        "Error HybridMCTimeStep !!! The hybrid move needs its time step in fs"
                            .to_string()
                    })?;
                    if !dt.is_finite() || dt <= 0.0 {
                        return Err("Error HybridMCTimeStep !!! Must be positive".to_string());
                    }
                    let steps = sys.hybrid_mc_maximum_steps.ok_or_else(|| {
                        "Error HybridMCMaximumSteps !!! The hybrid move needs its maximum number of time steps"
                            .to_string()
                    })?;
                    if steps == 0 {
                        return Err("Error HybridMCMaximumSteps !!! Must be at least 1".to_string());
                    }
                }
            }
            if sys.maximum_volume_change > 0.4 * volume {
                return Err(format!(
                    "Error MaximumVolumeChange !!! At most 40% of the box volume {volume} A^3"
                ));
            }
        }
        let smallest = self
            .systems
            .iter()
            .map(|s| s.box_lengths.iter().product::<f64>())
            .fold(f64::INFINITY, f64::min);
        if self.gibbs_maximum_volume_change > 0.4 * smallest {
            return Err(format!(
                "Error GibbsMaximumVolumeChange !!! At most 40% of the smaller box volume {smallest} A^3"
            ));
        }
        self.validate_reactions()?;
        if self.tail_corrections {
            if md {
                return Err("Error TailCorrections !!! MonteCarlo only (molecular dynamics needs the shifted potential)".to_string());
            }
            if self
                .components
                .iter()
                .any(|c| c.force_field.potential != PotentialKind::LennardJones)
            {
                return Err(
                    "Error TailCorrections !!! Only the LennardJones potential has them"
                        .to_string(),
                );
            }
        }
        if let Some(cfc) = &self.cfc {
            self.validate_cfc(cfc)?;
        }
        if let Some(x) = self.initial_box1_fraction {
            if kind != EnsembleKind::Gibbs {
                return Err(
                    "Error InitialBox1Fraction !!! Only the Gibbs ensemble has two boxes"
                        .to_string(),
                );
            }
            if !(0.0..=1.0).contains(&x) {
                return Err("Error InitialBox1Fraction !!! Must lie between 0 and 1".to_string());
            }
        }
        if !md && self.normalized().move_weight() <= 0.0 {
            return Err("Error Moves !!! No trial move has a positive probability".to_string());
        }

        if self.components.len() > 1 && self.components.iter().any(|c| c.force_field.is_kick()) {
            return Err(
                "Error ForceField !!! KickMorse and KickWF need a single component".to_string(),
            );
        }
        // The Kick potentials have no force kernel: no molecular
        // dynamics and no hybrid move on them.
        if self.components.iter().any(|c| c.force_field.is_kick()) {
            if md {
                return Err(
                    "Error ForceField !!! Molecular dynamics needs forces; KickMorse and KickWF have no force kernel"
                        .to_string(),
                );
            }
            if self.systems.iter().any(|s| s.hybrid_mc_probability > 0.0) {
                return Err(
                    "Error HybridMCProbability !!! The hybrid move needs forces; KickMorse and KickWF have no force kernel"
                        .to_string(),
                );
            }
        }
        for (i, comp) in self.components.iter().enumerate() {
            if comp.name.trim().is_empty() {
                return Err("Error Name !!! Must not be empty".to_string());
            }
            for other in &self.components[i + 1..] {
                if comp.name == other.name {
                    return Err(format!("Error Name !!! '{}' is used twice", comp.name));
                }
                if comp.force_field.potential != other.force_field.potential {
                    return Err(
                        "Error ForceField !!! All components need the same potential".to_string(),
                    );
                }
            }
            if comp.mass.is_nan() || comp.mass <= 0.0 {
                return Err("Error Mass !!! Must be positive".to_string());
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
                        "Error InitialDimerFraction !!! Must lie between 0 and 1".to_string()
                    );
                }
            }
        }
        Ok(())
    }

    /// Check the `MolecularDynamics` and `MonteCarlo` blocks.
    fn validate_dynamics(&self) -> Result<(), String> {
        let positive = |key: &str, x: f64| {
            if x.is_finite() && x > 0.0 {
                Ok(())
            } else {
                Err(format!("Error {key} !!! Must be positive"))
            }
        };
        if !self.is_md() {
            if self.molecular_dynamics.is_some() {
                return Err("Error MolecularDynamics !!! Only a molecular dynamics run".to_string());
            }
            return Ok(());
        }
        if self.monte_carlo.is_some() {
            return Err("Error MonteCarlo !!! Only a MonteCarlo run".to_string());
        }
        let md = self.molecular_dynamics.as_ref().ok_or_else(|| {
            "Error MolecularDynamics !!! Molecular dynamics needs its block with the TimeStep"
                .to_string()
        })?;
        positive("TimeStep", md.time_step)?;
        if let Some(dt) = md.equilibration_time_step {
            positive("EquilibrationTimeStep", dt)?;
        }
        positive("NeighborSkin", md.neighbor_skin)?;
        for (key, thermostat) in [
            ("Thermostat", md.thermostat),
            ("EquilibrationThermostat", md.equilibration_thermostat),
        ] {
            if let Some(tau) = thermostat.and_then(|t| t.time_constant) {
                positive(&format!("{key}.TimeConstant"), tau)?;
            }
        }
        if md.thermostat.is_some() && self.ensemble != EnsembleKind::Nvt {
            return Err(
                "Error Thermostat !!! Only NVT runs the thermostat (NVE: EquilibrationThermostat)"
                    .to_string(),
            );
        }
        if md.equilibration_thermostat.is_some() && self.ensemble != EnsembleKind::Nve {
            return Err(
                "Error EquilibrationThermostat !!! Needs NVE molecular dynamics (NVT runs the thermostat in every cycle)"
                    .to_string(),
            );
        }
        Ok(())
    }

    /// Check the `Sampling` block. A sampler that never samples in the
    /// production reports zeros (averages) or NaN; an equilibration
    /// shorter than a frequency just skips that sampler's equilibration
    /// table.
    fn validate_sampling(&self) -> Result<(), String> {
        let kind = self.ensemble;
        let sampling = &self.sampling;
        let production = self.number_of_cycles;
        for (key, frequency) in [
            ("Averages", Some(sampling.averages.frequency)),
            ("Widom", sampling.widom.map(|w| w.frequency)),
            ("Radial", sampling.radial.map(|w| w.frequency)),
            ("RadialLong", sampling.radial_long.map(|w| w.frequency)),
            (
                "DensityHistogram",
                sampling.density_histogram.map(|w| w.frequency),
            ),
            ("Diffusion", sampling.diffusion.map(|d| d.frequency)),
        ] {
            let Some(frequency) = frequency else {
                continue;
            };
            if frequency < 1 {
                return Err(format!("Error {key}.Frequency !!! Must be at least 1"));
            }
            if frequency > production {
                return Err(format!(
                    "Error {key}.Frequency !!! {frequency} is more than the {production} production cycles: the sampler would never sample"
                ));
            }
        }
        if let Some(diffusion) = sampling.diffusion {
            if !self.is_md() {
                return Err("Error Diffusion !!! Needs molecular dynamics".to_string());
            }
            if diffusion.order_n_blocks < 1 {
                return Err("Error Diffusion.OrderNBlocks !!! Must be at least 1".to_string());
            }
            if diffusion.order_n_block_elements < 2 {
                return Err(
                    "Error Diffusion.OrderNBlockElements !!! Must be at least 2".to_string()
                );
            }
        }
        if sampling.radial_long.is_some() && kind.has_volume_moves() {
            return Err(format!(
                "Error RadialLong !!! Needs a fixed box (NVT or NVE), not {kind}"
            ));
        }
        if sampling.density_histogram.is_some() && !kind.has_volume_moves() {
            return Err(format!(
                "Error DensityHistogram !!! Needs volume changes (NPT or Gibbs), not {kind}"
            ));
        }
        Ok(())
    }

    /// Check `Reactions`, `ReactionProbability` and `LnQ`.
    fn validate_reactions(&self) -> Result<(), String> {
        if self.reaction_probability > 0.0 && self.reactions.is_empty() {
            return Err(
                "Error Reactions !!! The reaction move needs at least one reaction".to_string(),
            );
        }
        for comp in &self.components {
            if comp.ln_q.is_some_and(|q| !q.is_finite()) {
                return Err(format!("Error LnQ !!! '{}': must be finite", comp.name));
            }
        }
        for reaction in &self.reactions {
            let nu = &reaction.stoichiometry;
            if !(nu.values().any(|&n| n < 0) && nu.values().any(|&n| n > 0)) {
                return Err("Error Stoichiometry !!! A reaction needs a reactant (negative) and a product (positive)".to_string());
            }
            for name in nu.keys() {
                let comp = self
                    .components
                    .iter()
                    .find(|c| &c.name == name)
                    .ok_or_else(|| format!("Error Stoichiometry !!! '{name}' is no component"))?;
                if comp.ln_q.is_none() {
                    return Err(format!(
                        "Error LnQ !!! '{name}' takes part in a reaction and needs its LnQ"
                    ));
                }
            }
        }
        Ok(())
    }

    /// Check the CFC block.
    fn validate_cfc(&self, cfc: &CfcInput) -> Result<(), String> {
        if self.is_md() {
            return Err("Error CFC !!! The CFC moves need MonteCarlo".to_string());
        }
        non_negative(&[
            ("LambdaProbability", cfc.lambda_probability),
            ("HybridProbability", cfc.hybrid_probability),
            ("WangLandauModification", cfc.wang_landau_modification),
        ])?;
        if !((0.0..=1.0).contains(&cfc.swap_switch)
            && (0.0..=1.0).contains(&cfc.change_switch)
            && cfc.swap_switch <= cfc.change_switch)
        {
            return Err("Error SwapSwitch !!! SwapSwitch and ChangeSwitch lie between 0 and 1, SwapSwitch not above ChangeSwitch".to_string());
        }
        if cfc.wang_landau_reduction.is_nan() || cfc.wang_landau_reduction < 1.0 {
            return Err("Error WangLandauReduction !!! At least 1".to_string());
        }
        if !(cfc.wang_landau_flatness > 0.0 && cfc.wang_landau_flatness <= 1.0) {
            return Err("Error WangLandauFlatness !!! Must lie in (0, 1]".to_string());
        }
        if cfc.fractionals.is_empty() {
            return Err("Error Fractionals !!! The CFC moves need a fractional group".to_string());
        }
        if self
            .components
            .iter()
            .any(|c| c.force_field.potential != PotentialKind::LennardJones)
        {
            return Err("Error CFC !!! Fractional molecules need the LennardJones potential (the soft core)".to_string());
        }
        if self.systems.iter().any(|s| s.hybrid_mc_probability > 0.0) {
            return Err("Error HybridMCProbability !!! The hybrid move has no forces of fractional molecules".to_string());
        }
        for f in &cfc.fractionals {
            if f.box_ < 1 || f.box_ > self.systems.len() {
                return Err(format!(
                    "Error Box !!! Box {} of a fractional group does not exist",
                    f.box_
                ));
            }
            if f.lambda_bins < 3 {
                return Err("Error LambdaBins !!! At least 3".to_string());
            }
            if !(f.maximum_lambda_change > 0.0 && f.maximum_lambda_change <= 1.0) {
                return Err("Error MaximumLambdaChange !!! Must lie in (0, 1]".to_string());
            }
            match f.kind {
                FractionalType::Nvt | FractionalType::Gibbs => {
                    let name = f.component.as_ref().ok_or_else(|| {
                        format!(
                            "Error Component !!! A {} fractional group needs its component",
                            f.kind
                        )
                    })?;
                    if !self.components.iter().any(|c| &c.name == name) {
                        return Err(format!("Error Component !!! '{name}' is no component"));
                    }
                    if f.reaction.is_some() {
                        return Err(format!(
                            "Error Reaction !!! Only a Reaction group has a reaction, not {}",
                            f.kind
                        ));
                    }
                    let gibbs = self.ensemble == EnsembleKind::Gibbs;
                    if gibbs != (f.kind == FractionalType::Gibbs) {
                        return Err(format!(
                            "Error Type !!! A {} fractional group in the {} ensemble: NVT groups for NVT and NPT, Gibbs groups for Gibbs",
                            f.kind, self.ensemble
                        ));
                    }
                }
                FractionalType::Reaction => {
                    if !f
                        .reaction
                        .is_some_and(|r| (1..=self.reactions.len()).contains(&r))
                    {
                        return Err("Error Reaction !!! A Reaction group needs the number of one of Reactions".to_string());
                    }
                    if f.component.is_some() {
                        return Err("Error Component !!! A Reaction group takes its molecules from its reaction".to_string());
                    }
                }
            }
        }
        Ok(())
    }

    /// The stoichiometric coefficients of reaction `reaction` per
    /// component (0 for the components not taking part).
    pub fn stoichiometry(&self, reaction: &ReactionInput) -> Vec<i32> {
        self.components
            .iter()
            .map(|c| reaction.stoichiometry.get(&c.name).copied().unwrap_or(0))
            .collect()
    }

    /// This input with the moves the run does not run switched off.
    fn normalized(&self) -> SimulationInput {
        let mut input = self.clone();
        let kind = input.ensemble;
        if input.is_md() {
            for sys in &mut input.systems {
                sys.translation_probability = 0.0;
                sys.regrow_probability = 0.0;
                sys.hybrid_mc_probability = 0.0;
                sys.volume_change_probability = 0.0;
            }
            input.gibbs_volume_change_probability = 0.0;
            input.gibbs_swap_probability = 0.0;
            input.reaction_probability = 0.0;
            if let Some(cfc) = &mut input.cfc {
                cfc.lambda_probability = 0.0;
                cfc.hybrid_probability = 0.0;
            }
            // The record holds the applied thermostat time constants.
            let md = input
                .molecular_dynamics
                .as_mut()
                .expect("a validated molecular dynamics input");
            if kind == EnsembleKind::Nvt {
                md.thermostat = Some(ThermostatInput {
                    time_constant: self.production_thermostat(),
                });
            }
            if let Some(t) = &mut md.equilibration_thermostat {
                t.time_constant = self.equilibration_thermostat();
            }
        } else {
            if kind != EnsembleKind::Npt {
                for sys in &mut input.systems {
                    sys.volume_change_probability = 0.0;
                }
            }
            if kind != EnsembleKind::Gibbs {
                input.gibbs_volume_change_probability = 0.0;
                input.gibbs_swap_probability = 0.0;
            }
        }
        input
    }

    /// The sum of all move probabilities.
    fn move_weight(&self) -> f64 {
        self.systems
            .iter()
            .map(|s| {
                s.translation_probability
                    + s.regrow_probability
                    + s.hybrid_mc_probability
                    + s.volume_change_probability
            })
            .sum::<f64>()
            + self.gibbs_volume_change_probability
            + self.gibbs_swap_probability
            + self.reaction_probability
            + self
                .cfc
                .as_ref()
                .map_or(0.0, |c| c.lambda_probability + c.hybrid_probability)
    }

    /// The input record of a run with the random seed `seed`: this input
    /// with every setting the run does not use dropped - the settings of
    /// a move whose (normalized) weight is zero, the switches and
    /// frequencies of the samplers that are off by default, the
    /// frequencies of the other switched-off outputs, the restart file
    /// of a run built from scratch, the file and frequency of a run
    /// without a trajectory, the trial moves and the step adjustment of
    /// a molecular dynamics run, the time steps of a MonteCarlo run. An
    /// off switch whose default is on stays (it is a setting of the
    /// run); the applied defaults stay, so the record is a valid input
    /// that reproduces the run, and a setting absent from it played no
    /// part in the run.
    ///
    /// # Panics
    ///
    /// Never: the input serializes to JSON.
    #[must_use]
    pub fn record(&self, seed: u32) -> String {
        let mut input = self.normalized();
        input.random_seed = Some(seed);
        let mut value = serde_json::to_value(&input).expect("the input serializes");
        if input.gibbs_volume_change_probability == 0.0 {
            for key in ["GibbsVolumeChangeProbability", "GibbsMaximumVolumeChange"] {
                value
                    .as_object_mut()
                    .expect("the input is an object")
                    .remove(key);
            }
        }
        if input.gibbs_swap_probability == 0.0 {
            value
                .as_object_mut()
                .expect("the input is an object")
                .remove("GibbsSwapProbability");
        }
        if input.reaction_probability == 0.0 {
            for key in ["ReactionProbability", "Reactions"] {
                value
                    .as_object_mut()
                    .expect("the input is an object")
                    .remove(key);
            }
        }
        let md = input.is_md();
        for (used, keys) in [(!input.initialize_from_scratch, &["RestartFile"][..])] {
            if !used {
                for key in keys {
                    value
                        .as_object_mut()
                        .expect("the input is an object")
                        .remove(*key);
                }
            }
        }
        let systems = value
            .get_mut("Systems")
            .and_then(serde_json::Value::as_array_mut)
            .expect("the input holds its systems");
        for (system, s) in systems.iter_mut().zip(&input.systems) {
            record_system(system, s, md);
        }
        serde_json::to_string_pretty(&value).expect("the input serializes")
    }

    /// Validate and complete the input into the settings of a run.
    ///
    /// # Errors
    ///
    /// The first error of [`SimulationInput::validate`].
    pub fn into_settings(self) -> Result<Settings, String> {
        self.validate()?;
        let mut input = self.normalized();
        let mut components = Vec::new();
        for comp in &mut input.components {
            let mut force_field = comp.force_field.to_force_field()?;
            comp.force_field = comp.force_field.completed(&force_field);
            if let ForceField::LennardJones(lj) = &mut force_field {
                lj.tail = input.tail_corrections;
            }
            components.push(Component {
                name: comp.name.clone(),
                mass: comp.mass,
                force_field,
            });
        }
        Ok(Settings { input, components })
    }
}

/// Drop the keys of the settings one system of the record does not
/// use: its off moves (`volume_change`, `hybrid_mc`), or - in
/// molecular dynamics - every move.
fn record_system(system: &mut serde_json::Value, s: &SystemInput, md: bool) {
    let remove = |system: &mut serde_json::Value, keys: &[&str]| {
        for key in keys {
            system
                .as_object_mut()
                .expect("a system is an object")
                .remove(*key);
        }
    };
    if s.volume_change_probability == 0.0 {
        remove(
            system,
            &[
                "ExternalPressure",
                "VolumeChangeProbability",
                "MaximumVolumeChange",
            ],
        );
    }
    // The hybrid move is off unless its weight is positive.
    if s.hybrid_mc_probability == 0.0 {
        remove(
            system,
            &[
                "HybridMCProbability",
                "HybridMCTimeStep",
                "HybridMCMaximumSteps",
            ],
        );
    }
    if md {
        remove(
            system,
            &[
                "TranslationProbability",
                "MaximumDisplacement",
                "RegrowProbability",
                "HybridMCProbability",
                "HybridMCTimeStep",
                "HybridMCMaximumSteps",
            ],
        );
    }
}

/// The settings of a run.
#[derive(Debug, Clone)]
pub struct Settings {
    /// The validated input: the moves its ensemble does not run switched
    /// off, every force-field parameter filled in.
    pub input: SimulationInput,
    /// The components, force fields built.
    pub components: Vec<Component>,
}

#[cfg(test)]
mod tests;
