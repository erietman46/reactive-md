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
pub use enums::{
    Axis, EnsembleKind, OutputFormat, PotentialKind, RandomGenerator, SimulationType, SwapPlacement,
};
pub use forcefield::{ForceFieldInput, Parameters};

use crate::io::coords::FileFormat;
use crate::md::SiteModel;
use crate::moves::hybrid_mc::{DEFAULT_FIXED_STEPS, TrajectoryLength};
use crate::moves::molecule_mc;
use crate::neighbors::WalkLevel;
use crate::potentials::{Anchor, ForceField, Kick};
use crate::sampling::clusters::correlator::CorrelatorKind;
use crate::sampling::clusters::states::Cutoffs;
use crate::sampling::kick::KickMethod;
use crate::sampling::nemd::NemdDrive;
use crate::system::Component;
use serde::{Deserialize, Serialize};

// serde's `skip_serializing_if` passes a reference.
#[allow(clippy::trivially_copy_pass_by_ref)]
fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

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

fn end_placement() -> SwapPlacement {
    SwapPlacement::End
}

fn x_axis() -> Axis {
    Axis::X
}

fn z_axis() -> Axis {
    Axis::Z
}

fn print_frequency() -> usize {
    10_000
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
    /// The equilibration cycles at the start of the run, sampled on
    /// their own; the step sizes adjust when `AdjustMoveSizes` is set.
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
    /// The seed of the random number generator; absent: from the wall
    /// clock. The recorded input holds the seed the run used.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub random_seed: Option<u32>,
    /// The random number generator. Default: MT19937.
    #[serde(default)]
    pub random_generator: RandomGenerator,
    /// The neighbor walks and lists of the run. Absent: its defaults.
    #[serde(default)]
    pub neighbor_list: NeighborListInput,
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
    /// in one file; a copy, as the run writes `output.h5` anew), whose
    /// random stream, adjusted move steps and thermostat energy the run
    /// continues. Absent: the run builds its initial configuration.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restart_file: Option<String>,
    /// The files and the stdout report of the run. Absent: the
    /// defaults of [`OutputInput`], no samples tables, no trajectory.
    #[serde(default)]
    pub output: OutputInput,
    /// The samplers of each stage. Absent: the averages every cycle,
    /// no other sampler.
    #[serde(default)]
    pub sampling: SamplingInput,
    /// The volume exchange between the two boxes at fixed total volume
    /// (Gibbs only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gibbs_volume_change: Option<VolumeChangeInput>,
    /// The swap of a particle from one box to the other (Gibbs only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gibbs_swap: Option<WeightInput>,
    /// The boxes: two for Gibbs, one otherwise.
    pub systems: Vec<SystemInput>,
    /// The particle species.
    pub components: Vec<ComponentInput>,
}

/// The neighbor walks and the Verlet lists of a run.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Default)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct NeighborListInput {
    /// The fastest neighbor walk the run may use: `List` (the default),
    /// `Grid` or `FullScan` (no list or grid is built).
    #[serde(default)]
    pub max_walk_level: WalkLevel,
    /// The skin of the Verlet lists in Angstrom: a list holds the pairs
    /// within the cut-off plus the skin. Molecular dynamics: absent 2,
    /// a rebuild once a particle is half the skin away from its
    /// position at the last rebuild. MonteCarlo: at least `7 sqrt(3)
    /// MaximumDisplacement` (the rebuild after three full-size moves,
    /// following the adjusted displacement), absent that minimum.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub skin: Option<f64>,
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
    /// table). MonteCarlo or NVT molecular dynamics only.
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
    /// `diffusion` table); molecular dynamics without `Nemd` only. Rigid
    /// molecules: their centres of mass.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diffusion: Option<OrderNInput>,
    /// The velocity autocorrelation of box 1 and its Green-Kubo
    /// self-diffusion coefficient (the `velocity_autocorrelation`
    /// table); molecular dynamics without `Nemd` only. Rigid molecules:
    /// their centre-of-mass velocities.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub velocity_autocorrelation: Option<VelocityAutocorrelationInput>,
    /// The shear viscosity of box 1 from the Helfand moments of the
    /// pressure tensor with the order-n algorithm (the `viscosity`
    /// table); molecular dynamics without `Nemd` and without a Kick
    /// potential only. Every sample takes a pass over the pairs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscosity: Option<OrderNInput>,
    /// The thermal conductivity of box 1 from the Helfand moments of the
    /// heat current with the order-n algorithm (the
    /// `thermal_conductivity` table); molecular dynamics of a single
    /// component without `Nemd` and without a Kick potential only. Every
    /// sample takes a pass over the pairs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermal_conductivity: Option<OrderNInput>,
    /// The monomers and dimers of a Kick potential in every box (the
    /// `kick_states` table).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kick_states: Option<KickStatesInput>,
    /// The bonded clusters of every box (the `clusters` and
    /// `cluster_bond_lengths` tables), whatever the potential.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub clusters: Option<ClustersInput>,
}

fn thousand() -> usize {
    1000
}

fn four() -> usize {
    4
}

fn hundred() -> usize {
    100
}

/// The bond cut-off of NO2 in Angstrom: 0.70 sigma of its core.
fn no2_bond_cutoff() -> f64 {
    2.6089
}

/// The default `MonomerCutoff` over the `BondCutoff`: a bond has to
/// stretch 20% past the cut-off before its molecules count as stable
/// monomers.
const MONOMER_CUTOFF_RATIO: f64 = 1.2;

/// The clusters sampler (`cluster-sampling.md`).
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
// The parts of the sampler are switched on by plain flags.
#[allow(clippy::struct_excessive_bools)]
pub struct ClustersInput {
    /// One sample every this many cycles of each stage. Default 1.
    #[serde(default = "one")]
    pub frequency: usize,
    /// Two molecules whose cores lie closer than this (Angstrom) are
    /// bonded. At most the largest pair cut-off. Default 2.6089 (0.70
    /// sigma of NO2).
    #[serde(default = "no2_bond_cutoff")]
    pub bond_cutoff: f64,
    /// The largest cluster size counted on its own; larger clusters count
    /// with it (at least 3, so that the dimers stay apart). Default 4.
    #[serde(default = "four")]
    pub max_cluster_size: usize,
    /// The bins of the bond-length histogram of box 1 over `[0,
    /// BondCutoff)`. Default 100.
    #[serde(default = "hundred")]
    pub bond_length_bins: usize,
    /// Stable states: a bond shorter than this (Angstrom) is a stable
    /// dimer. Default `BondCutoff`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dimer_cutoff: Option<f64>,
    /// Stable states: a molecule without a neighbor within this
    /// (Angstrom) is a stable monomer. Default 1.2 `BondCutoff`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub monomer_cutoff: Option<f64>,
    /// Rigid molecules: class every bond of box 1 by its patch distance
    /// and pair energy (the trimer check: the `cluster_contacts`,
    /// `cluster_chemical_bonds`, `cluster_patch_distances` and
    /// `cluster_bond_energies` tables). Default false.
    #[serde(default)]
    pub patch_contacts: bool,
    /// With `PatchContacts`: write the first this many clusters of 3 or
    /// more molecules of box 1 of each stage, with their bonds, to
    /// `cluster_snapshots.<stage>.xyz` (extended XYZ). Default 0.
    #[serde(default)]
    pub cluster_snapshots: usize,
    /// The dimer lifetime correlation functions of box 1 (the
    /// `cluster_lifetime` table), its association and dissociation
    /// events and rate constants (the `cluster_events` table) and the
    /// distributions of the dimer lifetimes and monomer waiting times
    /// (the `cluster_waiting_times` table); molecular dynamics only.
    /// Default false.
    #[serde(default)]
    pub lifetime: bool,
    /// The state-gated mean squared displacements of the monomers and
    /// dimers of box 1 (the `cluster_diffusion` table); molecular dynamics
    /// without `Nemd` only. Default false.
    #[serde(default)]
    pub diffusion: bool,
    /// The autocorrelation of the dimer fraction of box 1 and its
    /// integral, the relaxation time (the `cluster_fraction_correlation`
    /// table, summarized with the run length in `cluster_relaxation`; a
    /// warning when the run lasts under 20 relaxation times); molecular
    /// dynamics only. Default false.
    #[serde(default)]
    pub fraction_correlation: bool,
    /// The time origins and lags of the time correlations: `OrderN`
    /// (logarithmic lags) or `Linear` (every lag up to `MaxLag`).
    /// Default `OrderN`.
    #[serde(default)]
    pub correlator: CorrelatorKind,
    /// `OrderN`: the blocks; the longest lag is
    /// `OrderNBlockElements^OrderNBlocks` samples. Default 10.
    #[serde(default = "ten")]
    pub order_n_blocks: usize,
    /// `OrderN`: the elements of every block (at least 2). Default 10.
    #[serde(default = "ten")]
    pub order_n_block_elements: usize,
    /// `Linear`: the longest lag in samples. Default 1000.
    #[serde(default = "thousand")]
    pub max_lag: usize,
    /// `Linear`: a time origin every this many samples. Default 10.
    #[serde(default = "ten")]
    pub origin_interval: usize,
}

impl ClustersInput {
    /// The cut-offs, the defaults filled in.
    pub fn cutoffs(&self) -> Cutoffs {
        Cutoffs {
            bond: self.bond_cutoff,
            dimer: self.dimer_cutoff.unwrap_or(self.bond_cutoff),
            monomer: self
                .monomer_cutoff
                .unwrap_or(MONOMER_CUTOFF_RATIO * self.bond_cutoff),
        }
    }

    /// Whether the sampler correlates box 1 in time.
    pub fn time_correlations(&self) -> bool {
        self.lifetime || self.diffusion || self.fraction_correlation
    }

    /// Check the settings; `md` whether the run is molecular dynamics,
    /// `pair_cutoff` the largest pair cut-off, the reach of the pair list
    /// the bonds are searched in.
    fn validate(&self, md: bool, pair_cutoff: f64) -> Result<(), String> {
        let c = self.cutoffs();
        positive("Clusters.BondCutoff", c.bond)?;
        let mut reach = vec![("Clusters.BondCutoff", c.bond)];
        at_least("Clusters.MaxClusterSize", self.max_cluster_size, 3)?;
        at_least("Clusters.BondLengthBins", self.bond_length_bins, 1)?;
        for (key, on) in [
            ("Lifetime", self.lifetime),
            ("Diffusion", self.diffusion),
            ("FractionCorrelation", self.fraction_correlation),
        ] {
            if on && !md {
                return Err(format!(
                    "Error Clusters.{key} !!! Needs molecular dynamics: a time correlation, and Monte Carlo has no time (the cluster counts, the bond lengths and the patch contacts do sample Monte Carlo)"
                ));
            }
        }
        if self.cluster_snapshots > 0 && !self.patch_contacts {
            return Err("Error Clusters.ClusterSnapshots !!! Needs PatchContacts".to_string());
        }
        if self.time_correlations() {
            at_least("Clusters.OrderNBlocks", self.order_n_blocks, 1)?;
            at_least(
                "Clusters.OrderNBlockElements",
                self.order_n_block_elements,
                2,
            )?;
            at_least("Clusters.MaxLag", self.max_lag, 1)?;
            at_least("Clusters.OriginInterval", self.origin_interval, 1)?;
        }
        if self.lifetime || self.diffusion {
            positive("Clusters.DimerCutoff", c.dimer)?;
            if c.dimer >= c.monomer {
                return Err(format!(
                    "Error Clusters.DimerCutoff !!! {} A is not below the MonomerCutoff {} A",
                    c.dimer, c.monomer
                ));
            }
            reach.push(("Clusters.MonomerCutoff", c.monomer));
        }
        for (key, r) in reach {
            if r > pair_cutoff {
                return Err(format!(
                    "Error {key} !!! {r} A lies beyond the largest pair cut-off {pair_cutoff} A (the bonds are searched in the pair list)"
                ));
            }
        }
        Ok(())
    }
}

fn all_kick_methods() -> Vec<KickMethod> {
    KickMethod::ALL.into()
}

/// The Kick states sampler (`docs/kick/dimer-sampling.md`).
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct KickStatesInput {
    /// One sample every this many cycles of each stage. Default 1.
    #[serde(default = "one")]
    pub frequency: usize,
    /// The classifications sampled side by side. Default all three.
    #[serde(default = "all_kick_methods")]
    pub methods: Vec<KickMethod>,
    /// Hard: a pair closer than this (Angstrom) is bonded. Default the
    /// barrier top `r_h`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bond_cutoff: Option<f64>,
    /// StableStates: a bond shorter than this (Angstrom) is a stable
    /// dimer. Default `SwitchCutoff - SwitchWidth`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dimer_cutoff: Option<f64>,
    /// StableStates: a particle without a neighbor within this
    /// (Angstrom) is a stable monomer. Default `SwitchCutoff`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub monomer_cutoff: Option<f64>,
    /// The dimer lifetime correlation functions of box 1 (the
    /// `kick_lifetime` table); molecular dynamics only. Default false.
    #[serde(default)]
    pub lifetime: bool,
    /// The state-gated mean squared displacements of the monomers and
    /// dimers of box 1 by the Hard and StableStates methods (the
    /// `kick_diffusion` table); molecular dynamics without `Nemd` only.
    /// Default false.
    #[serde(default)]
    pub diffusion: bool,
    /// The time origins and lags of the time correlations: `OrderN`
    /// (logarithmic lags) or `Linear` (every lag up to `MaxLag`).
    /// Default `OrderN`.
    #[serde(default)]
    pub correlator: CorrelatorKind,
    /// `OrderN`: the blocks; the longest lag is
    /// `OrderNBlockElements^OrderNBlocks` samples. Default 10.
    #[serde(default = "ten")]
    pub order_n_blocks: usize,
    /// `OrderN`: the elements of every block (at least 2). Default 10.
    #[serde(default = "ten")]
    pub order_n_block_elements: usize,
    /// `Linear`: the longest lag in samples. Default 1000.
    #[serde(default = "thousand")]
    pub max_lag: usize,
    /// `Linear`: a time origin every this many samples. Default 10.
    #[serde(default = "ten")]
    pub origin_interval: usize,
}

impl KickStatesInput {
    /// The cut-offs on the Kick potential `kick`, the defaults filled in.
    pub fn cutoffs(&self, kick: &Kick) -> Cutoffs {
        let pen = kick.coordination;
        Cutoffs {
            bond: self.bond_cutoff.unwrap_or(kick.barrier_distance),
            dimer: self.dimer_cutoff.unwrap_or(pen.start()),
            monomer: self.monomer_cutoff.unwrap_or(pen.switch_cutoff),
        }
    }

    /// Whether the sampler correlates box 1 in time (`Lifetime` or
    /// `Diffusion`).
    pub fn time_correlations(&self) -> bool {
        self.lifetime || self.diffusion
    }

    /// Check the methods and the cut-offs on the Kick potential `kick`:
    /// every distance a method walks lies within its switch cut-off.
    fn validate(&self, kick: &Kick, md: bool) -> Result<(), String> {
        for (key, on) in [("Lifetime", self.lifetime), ("Diffusion", self.diffusion)] {
            if on && !md {
                return Err(format!(
                    "Error KickStates.{key} !!! Needs molecular dynamics"
                ));
            }
        }
        if self.diffusion && self.methods.iter().all(|&m| m == KickMethod::Coordination) {
            return Err(
                "Error KickStates.Diffusion !!! Needs the Hard or the StableStates method"
                    .to_string(),
            );
        }
        if self.time_correlations() {
            at_least("KickStates.OrderNBlocks", self.order_n_blocks, 1)?;
            at_least(
                "KickStates.OrderNBlockElements",
                self.order_n_block_elements,
                2,
            )?;
            at_least("KickStates.MaxLag", self.max_lag, 1)?;
            at_least("KickStates.OriginInterval", self.origin_interval, 1)?;
        }
        if self.methods.is_empty() {
            return Err("Error KickStates.Methods !!! At least one method".to_string());
        }
        for (i, m) in self.methods.iter().enumerate() {
            if self.methods[..i].contains(m) {
                return Err(format!("Error KickStates.Methods !!! {m} is listed twice"));
            }
        }
        let c = self.cutoffs(kick);
        let mut reach = Vec::new();
        if self.methods.contains(&KickMethod::Hard) {
            positive("KickStates.BondCutoff", c.bond)?;
            reach.push(("KickStates.BondCutoff", c.bond));
        }
        if self.methods.contains(&KickMethod::StableStates) {
            positive("KickStates.DimerCutoff", c.dimer)?;
            if c.dimer >= c.monomer {
                return Err(format!(
                    "Error KickStates.DimerCutoff !!! {} A is not below the MonomerCutoff {} A",
                    c.dimer, c.monomer
                ));
            }
            reach.push(("KickStates.MonomerCutoff", c.monomer));
        }
        let switch = kick.coordination.switch_cutoff;
        for (key, r) in reach {
            if r > switch {
                return Err(format!(
                    "Error {key} !!! {r} A lies beyond the SwitchCutoff {switch} A (the classification walks the coordination list)"
                ));
            }
        }
        Ok(())
    }
}

/// An order-n sampler of time correlations: `Diffusion`, `Viscosity`
/// or `ThermalConductivity`.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct OrderNInput {
    /// One sample every this many cycles (time steps) of each stage:
    /// the shortest lag (`Viscosity`, `ThermalConductivity`: also the
    /// step of the time integral of the pressure tensor or the heat
    /// current). Default 1.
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

/// The velocity autocorrelation sampler: linear time origins.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct VelocityAutocorrelationInput {
    /// One sample every this many cycles (time steps) of each stage:
    /// the shortest lag and the step of the time integral. Default 1.
    #[serde(default = "one")]
    pub frequency: usize,
    /// The longest lag in samples. Default 1000.
    #[serde(default = "thousand")]
    pub max_lag: usize,
    /// A time origin every this many samples. Default 10.
    #[serde(default = "ten")]
    pub origin_interval: usize,
}

/// The trajectory of a run.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct TrajectoryInput {
    /// One frame every this many cycles of each stage. Default 1.
    #[serde(default = "one")]
    pub frequency: usize,
    /// The movie file (`.xyz`, `.extxyz` or `.pdb`; one file per box
    /// with `_1`/`_2` appended in the Gibbs ensemble). Default
    /// `traject.xyz`.
    #[serde(default = "trajectory_file")]
    pub file: String,
    /// Unwrapped positions (position + L * image) in the movie file, so
    /// particles crossing the box faces move continuously. Default
    /// `true`.
    #[serde(default = "yes")]
    pub unwrapped: bool,
}

/// The NEMD of a run (`crate::sampling::nemd`): the box is cut into
/// `NumberOfSlabs` slabs along `GradientAxis`, slab 0 the source and
/// slab `NumberOfSlabs / 2` the sink; one method block, `MullerPlathe`,
/// `MullerPlatheThermal`, `eHEX` or `eHEX/a`.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct NemdInput {
    /// The slabs along the gradient axis: even, at least 6 (each half
    /// keeps two slabs for the gradient besides the source and the sink).
    /// Default 20.
    #[serde(default = "twenty")]
    pub number_of_slabs: usize,
    /// The axis the slabs cut and the gradient runs along: `x`, `y` or
    /// `z` (default), the longest edge of the box.
    #[serde(default = "z_axis")]
    pub gradient_axis: Axis,
    /// The time steps between two samples of the profile (at least 1,
    /// at most `NumberOfCycles`), as `Nevery` of LAMMPS `fix ave/chunk`.
    /// Default 1.
    #[serde(default = "one")]
    pub profile_frequency: usize,
    /// The momentum exchange of Müller-Plathe: the shear viscosity (the
    /// `MomentumComponent` of the momentum exchanged, its gradient along
    /// `GradientAxis`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub muller_plathe: Option<MullerPlatheInput>,
    /// The kinetic-energy exchange of Müller-Plathe: the thermal
    /// conductivity, as LAMMPS `fix thermal/conductivity` (slab 0 hot,
    /// slab `NumberOfSlabs/2` cold, as with eHEX).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub muller_plathe_thermal: Option<MullerPlatheThermalInput>,
    /// The enhanced heat exchange as in the paper (Wirnsberger et al.
    /// 2015, Eq. 19): the thermal conductivity, half the heat before the
    /// integration and half after, the slab temperature of its Eq. 7.
    #[serde(default, rename = "eHEX", skip_serializing_if = "Option::is_none")]
    pub ehex: Option<EhexInput>,
    /// eHEX/a, as LAMMPS `fix ehex`: the thermal conductivity, all the
    /// heat after the integration, the slab temperature `2 K / (3 n)`.
    #[serde(default, rename = "eHEX/a", skip_serializing_if = "Option::is_none")]
    pub ehex_asymmetric: Option<EhexInput>,
}

/// The Müller-Plathe momentum exchange.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct MullerPlatheInput {
    /// The time steps between two momentum exchanges (at least 1, at
    /// most `NumberOfCycles`).
    pub exchange_frequency: usize,
    /// The component of the momentum exchanged: `x` (default), `y` or
    /// `z`, across the gradient (not `Nemd.GradientAxis`).
    #[serde(default = "x_axis")]
    pub momentum_component: Axis,
    /// Give back the shadow-energy change of every swap (the velocities
    /// relative to each slab's flow scaled by one factor), which removes
    /// the energy drift the swaps leave under velocity Verlet. Default
    /// false: the method of Müller-Plathe and LAMMPS `fix viscosity`.
    #[serde(default)]
    pub shadow_energy_correction: bool,
    /// Where in the time step the swap acts: `End` (default, as
    /// Müller-Plathe and LAMMPS), `Middle` (in the middle of the drift:
    /// the drift reversed and halved) or `Staggered` (one in three at the
    /// end, two in the middle: no mean drift).
    #[serde(default = "end_placement")]
    pub swap_placement: SwapPlacement,
}

/// The Müller-Plathe kinetic-energy exchange.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct MullerPlatheThermalInput {
    /// The time steps between two exchanges (at least 1, at most
    /// `NumberOfCycles`).
    pub exchange_frequency: usize,
    /// Give back the shadow-energy change of every swap, as
    /// `MullerPlathe.ShadowEnergyCorrection`. Default false: the method
    /// of Müller-Plathe and LAMMPS `fix thermal/conductivity`.
    #[serde(default)]
    pub shadow_energy_correction: bool,
    /// Where in the time step the swap acts, as
    /// `MullerPlathe.SwapPlacement`.
    #[serde(default = "end_placement")]
    pub swap_placement: SwapPlacement,
}

/// The eHEX heat exchange.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct EhexInput {
    /// The heat added to the source and removed from the sink per time
    /// unit in Kelvin / fs, energies in Kelvin as everywhere (positive;
    /// 1 K/fs is 1.380649e-8 W).
    pub heat_rate: f64,
}

impl NemdInput {
    /// The method with its setting.
    ///
    /// # Panics
    ///
    /// Without a method block (validation rejects it).
    pub fn drive(&self) -> NemdDrive {
        match (
            self.muller_plathe,
            self.muller_plathe_thermal,
            self.ehex,
            self.ehex_asymmetric,
        ) {
            (Some(m), _, _, _) => NemdDrive::MullerPlathe {
                exchange_frequency: m.exchange_frequency,
                component: m.momentum_component.index(),
                correct: m.shadow_energy_correction,
                placement: m.swap_placement,
            },
            (None, Some(t), _, _) => NemdDrive::MullerPlatheThermal {
                exchange_frequency: t.exchange_frequency,
                correct: t.shadow_energy_correction,
                placement: t.swap_placement,
            },
            (None, None, Some(e), _) => NemdDrive::Ehex {
                heat_rate: e.heat_rate,
                symmetric: true,
            },
            (None, None, None, Some(e)) => NemdDrive::Ehex {
                heat_rate: e.heat_rate,
                symmetric: false,
            },
            (None, None, None, None) => panic!("a validated Nemd block has its method"),
        }
    }

    /// Check the settings.
    fn validate(&self, production: usize) -> Result<(), String> {
        // A frequency beyond the production would never exchange or sample
        // there: a transport coefficient of 0, or no NEMD table at all.
        let within = |key: &str, frequency: usize, what: &str| {
            at_least(key, frequency, 1)?;
            if frequency > production {
                return Err(format!(
                    "Error {key} !!! {frequency} is more than the {production} production cycles: the production would never {what}"
                ));
            }
            Ok(())
        };
        if self.number_of_slabs < 6 || !self.number_of_slabs.is_multiple_of(2) {
            return Err("Error NumberOfSlabs !!! Must be even and at least 6".to_string());
        }
        within(
            "Nemd.ProfileFrequency",
            self.profile_frequency,
            "sample the profile",
        )?;
        match (
            self.muller_plathe,
            self.muller_plathe_thermal,
            self.ehex,
            self.ehex_asymmetric,
        ) {
            (Some(m), None, None, None) => {
                within(
                    "MullerPlathe.ExchangeFrequency",
                    m.exchange_frequency,
                    "exchange",
                )?;
                if m.momentum_component == self.gradient_axis {
                    return Err(format!(
                        "Error MullerPlathe.MomentumComponent !!! Must differ from Nemd.GradientAxis ({}): the momentum is exchanged across the gradient",
                        self.gradient_axis
                    ));
                }
            }
            (None, Some(t), None, None) => within(
                "MullerPlatheThermal.ExchangeFrequency",
                t.exchange_frequency,
                "exchange",
            )?,
            (None, None, Some(e), None) => positive("eHEX.HeatRate", e.heat_rate)?,
            (None, None, None, Some(e)) => positive("eHEX/a.HeatRate", e.heat_rate)?,
            _ => {
                return Err(
                    "Error Nemd !!! Needs exactly one method block: MullerPlathe, MullerPlatheThermal, eHEX or eHEX/a"
                        .to_string(),
                );
            }
        }
        Ok(())
    }
}

/// One box and the trial moves within it. A move runs when its block
/// is present; the `Probability` of every move (all boxes and the Gibbs
/// moves) is a relative weight, normalized by their sum.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct SystemInput {
    /// The edges of the box along x, y and z in Angstrom (a cuboid).
    pub box_lengths: [f64; 3],
    /// The pressure of the volume changes in Pascal (an error without
    /// the `VolumeChange` of this box). Default 0.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub external_pressure: f64,
    /// The translation of a random particle (rigid molecule: core and
    /// patch together) by up to `MaximumDisplacement` per axis
    /// (MonteCarlo).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub translation: Option<TranslationInput>,
    /// The rotation of a random rigid molecule about a random lab axis
    /// through its centre of mass by up to `MaximumAngle` (MonteCarlo,
    /// `Sites` only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rotation: Option<RotationInput>,
    /// A random rigid molecule given a uniformly random orientation about
    /// its centre of mass (MonteCarlo, `Sites` only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reorientation: Option<WeightInput>,
    /// The aggregation-volume-bias moves of rigid molecules, which make
    /// and break a dimer bond in one step (MonteCarlo, `Sites` only).
    #[serde(default, rename = "AVBMC", skip_serializing_if = "Option::is_none")]
    pub avbmc: Option<AvbmcInput>,
    /// The regrow: a random particle moved to a uniformly random
    /// position anywhere in its box (MonteCarlo).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regrow: Option<WeightInput>,
    /// The hybrid Monte Carlo/molecular dynamics move (MonteCarlo,
    /// every ensemble; rigid molecules: NVT): Boltzmann velocities for
    /// the whole box, then `FixedSteps` (default 100) or 1..=`MaximumSteps`
    /// NVE time steps of `TimeStep` fs, accepted on the total energy.
    #[serde(default, rename = "HybridMC", skip_serializing_if = "Option::is_none")]
    pub hybrid_mc: Option<HybridMcInput>,
    /// The volume change of this box (NPT only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub volume_change: Option<VolumeChangeInput>,
    /// Reverse non-equilibrium molecular dynamics in this box
    /// (MolecularDynamics, NVE; driven in the equilibration too, which
    /// builds the steady state): the shear viscosity (`MullerPlathe`) or
    /// the thermal conductivity (`MullerPlatheThermal`, `eHEX`, `eHEX/a`).
    /// Absent: none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nemd: Option<NemdInput>,
}

impl SystemInput {
    /// The key of the first move of rigid molecules in this box, if any.
    fn molecule_move(&self) -> Option<&'static str> {
        [
            ("Rotation", self.rotation.is_some()),
            ("Reorientation", self.reorientation.is_some()),
            ("AVBMC", self.avbmc.is_some()),
        ]
        .into_iter()
        .find_map(|(key, present)| present.then_some(key))
    }
}

/// A move without a step: its weight.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct WeightInput {
    /// The relative weight. Default 1.
    #[serde(default = "unit_weight")]
    pub probability: f64,
}

/// The translation of a box.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct TranslationInput {
    /// The relative weight. Default 1.
    #[serde(default = "unit_weight")]
    pub probability: f64,
    /// The maximum displacement per axis in Angstrom: positive (with a
    /// positive `Probability`) and at most the largest cut-off.
    pub maximum_displacement: f64,
}

/// The rotation of a rigid molecule about a lab axis.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct RotationInput {
    /// The relative weight. Default 1.
    #[serde(default = "unit_weight")]
    pub probability: f64,
    /// The (initial) maximum angle in radians: positive (with a positive
    /// `Probability`) and at most pi. `AdjustMoveSizes` adjusts it by the
    /// steps of Cassandra (times 0.95 or 1.05 towards 50% acceptance)
    /// within 0.01 to pi.
    pub maximum_angle: f64,
}

/// The aggregation-volume-bias moves (AVBMC-2, Chen and Siepmann) of the
/// rigid molecules: a molecule moved into the bonded region of a random
/// target (the core within `BondedRadius` of the target's core, the
/// direction and the orientation biased towards facing patches), or out
/// of it to a uniform place in the rest of the box. The bias probability
/// of Chen and Siepmann is `InProbability / (InProbability +
/// OutProbability)`.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct AvbmcInput {
    /// The relative weight of the in-move. Default 1.
    #[serde(default = "unit_weight")]
    pub in_probability: f64,
    /// The relative weight of the out-move. Default 1.
    #[serde(default = "unit_weight")]
    pub out_probability: f64,
    /// The radius `R_in` of the bonded region in Angstrom, a core-core
    /// distance: also the bond criterion of the reported dimer fraction.
    /// Absent: 0.70 `Sigma` of the Anchor potential.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bonded_radius: Option<f64>,
    /// The concentration `kappa` of the von Mises-Fisher bias of the
    /// in-move (0: uniform directions). Absent: 100.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub concentration: Option<f64>,
}

impl AvbmcInput {
    /// The radius `R_in` in Angstrom with the anchor `potential`:
    /// `BondedRadius`, or 0.70 sigma.
    pub fn bonded_radius(&self, potential: &Anchor) -> f64 {
        self.bonded_radius
            .unwrap_or(molecule_mc::BONDED_RADIUS_SIGMA * potential.sigma())
    }

    /// The concentration `kappa`: `Concentration`, or 100.
    pub fn concentration(&self) -> f64 {
        self.concentration.unwrap_or(molecule_mc::CONCENTRATION)
    }
}

/// The hybrid Monte Carlo/molecular dynamics move of a box.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct HybridMcInput {
    /// The relative weight. Default 1.
    #[serde(default = "unit_weight")]
    pub probability: f64,
    /// The (initial) time step in fs; `AdjustMoveSizes` adjusts it
    /// towards 65% acceptance during the equilibration cycles.
    pub time_step: f64,
    /// The maximum number of time steps: the move draws its length
    /// uniformly from 1..=this (the original mode). Not with
    /// `FixedSteps`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub maximum_steps: Option<usize>,
    /// The number of time steps of every trial. Absent (and without
    /// `MaximumSteps`): 100.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fixed_steps: Option<usize>,
}

impl HybridMcInput {
    /// The trajectory length: `FixedSteps`, `MaximumSteps`, or the fixed
    /// 100 steps.
    pub fn length(&self) -> TrajectoryLength {
        match (self.fixed_steps, self.maximum_steps) {
            (Some(steps), _) => TrajectoryLength::Fixed(steps),
            (None, Some(maximum)) => TrajectoryLength::UpTo(maximum),
            (None, None) => TrajectoryLength::Fixed(DEFAULT_FIXED_STEPS),
        }
    }
}

/// A volume change (of one box, or between the two Gibbs boxes).
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct VolumeChangeInput {
    /// The relative weight. Default 1.
    #[serde(default = "unit_weight")]
    pub probability: f64,
    /// The maximum volume change in Angstrom^3; 0 to 40% of the box
    /// volume (the smaller box in Gibbs).
    pub maximum_change: f64,
}

/// One particle species.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct ComponentInput {
    /// The name: the atom name in the coordinate files and part of the
    /// table column names, so only letters, digits, `_` and `-`; at most
    /// 4 characters with a `.pdb` file (its atom-name columns).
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
    /// The pair potential; absent: Lennard-Jones with epsilon 1 K,
    /// sigma 1 A and cut-off 2.5 A.
    #[serde(default)]
    pub force_field: ForceFieldInput,
    /// Rigid two-site molecules (NVT Monte Carlo or molecular dynamics
    /// with the Anchor potential only): a core and a patch at a fixed
    /// distance, sharing `Mass`. Absent: point particles.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sites: Option<SitesInput>,
}

impl ComponentInput {
    /// The cut-off radius in Angstrom of the pair potential: of the
    /// cores of rigid molecules (`Sites`), else of the particles.
    ///
    /// # Errors
    ///
    /// The errors of [`ForceFieldInput::to_anchor`] and
    /// [`ForceFieldInput::to_force_field`].
    fn cutoff(&self) -> Result<f64, String> {
        match self.sites {
            Some(sites) => self
                .force_field
                .to_anchor(sites.core_patch_distance)
                .map(|anchor| anchor.cutoff()),
            None => self.force_field.to_force_field().map(|ff| ff.cutoff()),
        }
    }
}

/// The two sites of a rigid linear molecule: a core and a patch at the
/// fixed `CorePatchDistance`, integrated with RATTLE
/// (`crate::md::rattle`). The site masses add up to the `Mass` of the
/// component.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct SitesInput {
    /// The core-patch distance in Angstrom: also the patch distance `a`
    /// of the Anchor potential, which takes it from here.
    pub core_patch_distance: f64,
    /// The core mass in amu; absent: `Mass` less the `PatchMass`, or
    /// half the `Mass` without either (the split of the largest moment
    /// of inertia).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub core_mass: Option<f64>,
    /// The patch mass in amu; absent: `Mass` less the `CoreMass`, or
    /// half the `Mass`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patch_mass: Option<f64>,
}

impl SitesInput {
    /// The site model of a molecule of `mass` amu.
    ///
    /// # Errors
    ///
    /// `Error Sites.<key> !!! ...` for a distance or a site mass that is
    /// not positive, or site masses that do not add up to `mass`.
    pub fn site_model(&self, mass: f64) -> Result<SiteModel, String> {
        positive("Sites.CorePatchDistance", self.core_patch_distance)?;
        let (core_mass, patch_mass) = match (self.core_mass, self.patch_mass) {
            (None, None) => (0.5 * mass, 0.5 * mass),
            (Some(core), None) => (core, mass - core),
            (None, Some(patch)) => (mass - patch, patch),
            (Some(core), Some(patch)) => (core, patch),
        };
        positive("Sites.CoreMass", core_mass)?;
        positive("Sites.PatchMass", patch_mass)?;
        if (core_mass + patch_mass - mass).abs() > 1e-9 * mass {
            return Err(format!(
                "Error Sites !!! CoreMass {core_mass} + PatchMass {patch_mass} amu is not the Mass {mass} amu"
            ));
        }
        Ok(SiteModel {
            core_mass,
            patch_mass,
            bond_length: self.core_patch_distance,
        })
    }
}

/// The format of a coordinate file from its extension: `.xyz`,
/// `.extxyz` or `.pdb`; `.h5` (the `output.h5` of a previous run) only
/// with `hdf5` (the restart file).
///
/// # Errors
///
/// `Error <key> !!! ...` for an unknown extension, or an HDF5 file
/// where no restart is read.
fn file_format(key: &str, path: &str, hdf5: bool) -> Result<FileFormat, String> {
    FileFormat::checked(path, hdf5).map_err(|e| format!("Error {key} !!! {e}"))
}

/// Whether the paths `a` and `b` name one existing file.
fn same_file(a: &str, b: &str) -> bool {
    matches!(
        (std::fs::canonicalize(a), std::fs::canonicalize(b)),
        (Ok(x), Ok(y)) if x == y
    )
}

/// `Error <key> !!! Must be positive` unless `value` is a positive
/// number.
fn positive(key: &str, value: f64) -> Result<(), String> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(format!("Error {key} !!! Must be positive"))
    }
}

/// `Error <key> !!! Must be at least <min>` for a `value` below `min`.
fn at_least(key: &str, value: usize, min: usize) -> Result<(), String> {
    if value < min {
        Err(format!("Error {key} !!! Must be at least {min}"))
    } else {
        Ok(())
    }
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

    /// The `MolecularDynamics` block of a molecular dynamics run.
    ///
    /// # Panics
    ///
    /// Without the block (validation requires it in a molecular
    /// dynamics run).
    pub fn md(&self) -> &MolecularDynamicsInput {
        self.molecular_dynamics
            .as_ref()
            .expect("a molecular dynamics run has its block")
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
    // Reads top to bottom: the run, the outputs, the boxes, the
    // components.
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
        self.validate_sites()?;
        self.validate_dynamics()?;
        if let Some(skin) = self.neighbor_list.skin {
            positive("NeighborList.Skin", skin)?;
        }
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
            nemd.validate(self.number_of_cycles)?;
        }
        self.validate_output()?;
        self.validate_sampling()?;
        let max_cutoff = self
            .components
            .iter()
            .map(ComponentInput::cutoff)
            .collect::<Result<Vec<f64>, String>>()?
            .into_iter()
            .fold(0.0, f64::max);
        positive("ExternalTemperature", self.external_temperature)?;
        for sys in &self.systems {
            let shortest = sys.box_lengths.into_iter().fold(f64::INFINITY, f64::min);
            if self.restart_file.is_none() && (shortest.is_nan() || shortest < 2.0 * max_cutoff) {
                return Err(format!(
                    "Error BoxLengths !!! The shortest edge {shortest} A is smaller than twice the cut-off {max_cutoff} A"
                ));
            }
        }
        self.validate_moves(max_cutoff)?;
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
        if !md && self.move_weight() <= 0.0 {
            return Err("Error Moves !!! No trial move has a positive probability".to_string());
        }
        self.validate_components()?;
        if let Some(states) = &self.sampling.kick_states {
            let Ok(ForceField::Kick(kick)) = self.components[0].force_field.to_force_field() else {
                return Err("Error KickStates !!! Needs a Kick potential".to_string());
            };
            states.validate(&kick, md)?;
        }
        if let Some(clusters) = &self.sampling.clusters {
            clusters.validate(md, max_cutoff)?;
        }
        Ok(())
    }

    /// Check the `Output` block and the coordinate files.
    fn validate_output(&self) -> Result<(), String> {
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
            at_least(key, frequency, 1)?;
        }
        if let Some(file) = &self.restart_file {
            file_format("RestartFile", file, true)?;
            if self.output.format.hdf5() && same_file(file, crate::io::output::H5_FILE) {
                return Err(format!(
                    "Error RestartFile !!! '{file}' is the output.h5 this run writes, which it \
                     empties at the start: restart from a copy (cp {file} restart.h5)"
                ));
            }
        }
        file_format(
            "FinalCoordinateFile",
            &self.output.final_coordinate_file,
            false,
        )?;
        if let Some(trajectory) = &self.output.trajectory {
            file_format("Trajectory.File", &trajectory.file, false)?;
            if trajectory.file == self.output.final_coordinate_file {
                return Err(format!(
                    "Error Trajectory.File !!! '{}' is also the FinalCoordinateFile, \
                     whose final frame would overwrite the trajectory",
                    trajectory.file
                ));
            }
        }
        // A PDB atom name has 4 columns: a longer name shifts the rest of
        // the line, and the file no longer reads back.
        let pdb = [
            Some((
                "FinalCoordinateFile",
                self.output.final_coordinate_file.as_str(),
            )),
            self.output
                .trajectory
                .as_ref()
                .map(|t| ("Trajectory.File", t.file.as_str())),
            self.restart_file.as_deref().map(|f| ("RestartFile", f)),
        ]
        .into_iter()
        .flatten()
        .find(|(_, f)| {
            crate::io::coords::FileFormat::from_path(f) == Some(crate::io::coords::FileFormat::Pdb)
        });
        if let Some((key, file)) = pdb
            && let Some(c) = self.components.iter().find(|c| c.name.chars().count() > 4)
        {
            return Err(format!(
                "Error Name !!! '{}' has more than the 4 characters of a PDB atom name ({key} '{file}'): use .xyz, or a shorter name",
                c.name
            ));
        }
        Ok(())
    }

    /// Check the components and their force fields.
    fn validate_components(&self) -> Result<(), String> {
        let md = self.is_md();
        if self.restart_file.is_none() {
            let total: usize = self
                .components
                .iter()
                .map(|c| c.create_number_of_molecules)
                .sum();
            let in_boxes = if self.ensemble == EnsembleKind::Gibbs {
                let box1: usize = self
                    .components
                    .iter()
                    .map(|c| match self.initial_box1_fraction {
                        Some(f) => (c.create_number_of_molecules as f64 * f).round() as usize,
                        None => c.create_number_of_molecules.div_ceil(2),
                    })
                    .sum();
                vec![box1, total - box1]
            } else {
                vec![total]
            };
            if in_boxes.iter().any(|&n| n <= 1) {
                return Err(
                    "Error CreateNumberOfMolecules !!! Every box needs at least 2 particles"
                        .to_string(),
                );
            }
        }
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
        if self.components.len() > 1 && self.components.iter().any(|c| c.force_field.is_kick()) {
            return Err(
                "Error ForceField !!! The Kick potentials need a single component".to_string(),
            );
        }
        for (i, comp) in self.components.iter().enumerate() {
            if comp.name.trim().is_empty() {
                return Err("Error Name !!! Must not be empty".to_string());
            }
            if !crate::io::table::valid_name(&comp.name) {
                return Err(format!(
                    "Error Name !!! '{}' may hold only letters, digits, _ and -",
                    comp.name
                ));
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
            positive("Mass", comp.mass)?;
            if let Some(x) = comp.initial_dimer_fraction {
                if !comp.force_field.is_kick() {
                    return Err(
                        "Error InitialDimerFraction !!! Only a Kick component has dimers"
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

    /// Whether the components are rigid two-site molecules (`Sites`).
    pub fn has_sites(&self) -> bool {
        self.components.iter().any(|c| c.sites.is_some())
    }

    /// Check the `Sites` of the components: rigid molecules run NVT
    /// Monte Carlo or NVE and NVT molecular dynamics of a single component
    /// with the Anchor potential, without the parts of the run that move
    /// or count point particles only, and restart from the `output.h5` of
    /// a molecular run or, in molecular dynamics, an extended XYZ of its
    /// sites (a PDB holds no bonds or velocities). The moves of rigid
    /// molecules need them. `Sampling.Clusters` reads the cores, so it
    /// runs, its cut-offs checked as for the point particles against the
    /// cut-off of the anchor potential: the reach of the neighbor list of
    /// the cores.
    fn validate_sites(&self) -> Result<(), String> {
        if !self.has_sites() {
            if self
                .sampling
                .clusters
                .as_ref()
                .is_some_and(|c| c.patch_contacts)
            {
                return Err(
                    "Error Clusters.PatchContacts !!! Needs rigid molecules (Sites): point particles have no patches"
                        .to_string(),
                );
            }
            return match self.systems.iter().find_map(SystemInput::molecule_move) {
                Some(key) => Err(format!("Error {key} !!! Needs rigid molecules (Sites)")),
                None => Ok(()),
            };
        }
        let sampling = &self.sampling;
        let restart = self.restart_file.as_deref().filter(|file| {
            crate::io::coords::FileFormat::from_path(file)
                == Some(crate::io::coords::FileFormat::Pdb)
        });
        let xyz_restart = self.restart_file.as_deref().filter(|file| {
            !self.is_md()
                && crate::io::coords::FileFormat::from_path(file)
                    == Some(crate::io::coords::FileFormat::Xyz)
        });
        if let Some(file) = xyz_restart {
            return Err(format!(
                "Error RestartFile !!! Monte Carlo of rigid molecules restarts from an output.h5, not the extended XYZ '{file}' (molecular dynamics only)"
            ));
        }
        let unsupported = if matches!(self.ensemble, EnsembleKind::Npt | EnsembleKind::Gibbs) {
            Some(format!("the {} ensemble", self.ensemble))
        } else if self.systems.iter().any(|s| s.regrow.is_some()) {
            Some("the Regrow move".to_string())
        } else if self.systems.iter().any(|s| s.nemd.is_some()) {
            Some("Nemd".to_string())
        } else if sampling.widom.is_some() {
            Some("Widom insertions".to_string())
        } else if sampling.radial.is_some() || sampling.radial_long.is_some() {
            Some("the Radial samplers".to_string())
        } else if self.tail_corrections {
            Some("TailCorrections (the Anchor potential takes its Tail)".to_string())
        } else {
            restart.map(|file| {
                format!("a PDB RestartFile ('{file}' holds no velocities): an output.h5 or an extended XYZ")
            })
        };
        if let Some(what) = unsupported {
            return Err(format!(
                "Error Sites !!! Rigid molecules run NVT Monte Carlo or NVE and NVT molecular dynamics only, not {what}"
            ));
        }
        if self.components.len() > 1 {
            return Err("Error Sites !!! Rigid molecules need a single component".to_string());
        }
        for comp in &self.components {
            if let Some(sites) = comp.sites {
                sites.site_model(comp.mass)?;
                comp.force_field.to_anchor(sites.core_patch_distance)?;
            }
        }
        Ok(())
    }

    /// Check the `MolecularDynamics` and `MonteCarlo` blocks.
    fn validate_dynamics(&self) -> Result<(), String> {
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
            ("Viscosity", sampling.viscosity.map(|v| v.frequency)),
            (
                "ThermalConductivity",
                sampling.thermal_conductivity.map(|t| t.frequency),
            ),
            (
                "VelocityAutocorrelation",
                sampling.velocity_autocorrelation.map(|v| v.frequency),
            ),
            (
                "KickStates",
                sampling.kick_states.as_ref().map(|k| k.frequency),
            ),
            ("Clusters", sampling.clusters.as_ref().map(|c| c.frequency)),
        ] {
            let Some(frequency) = frequency else {
                continue;
            };
            at_least(&format!("{key}.Frequency"), frequency, 1)?;
            if frequency > production {
                return Err(format!(
                    "Error {key}.Frequency !!! {frequency} is more than the {production} production cycles: the sampler would never sample"
                ));
            }
        }
        if sampling.widom.is_some() && kind == EnsembleKind::Nve {
            return Err(
                "Error Widom !!! Needs a fixed temperature (MonteCarlo or NVT molecular dynamics): an NVE run, and so every NEMD run, sits at its own temperature, not at the ExternalTemperature Widom weighs with"
                    .to_string(),
            );
        }
        if self.systems.iter().any(|s| s.nemd.is_some()) {
            let why = "Not with Nemd: the displacements hold the imposed flow or span the temperature gradient, so their slope is not the diffusion coefficient of one state point";
            if sampling.diffusion.is_some() {
                return Err(format!("Error Diffusion !!! {why}"));
            }
            if sampling.velocity_autocorrelation.is_some() {
                return Err(format!("Error VelocityAutocorrelation !!! {why}"));
            }
            if sampling.kick_states.as_ref().is_some_and(|k| k.diffusion) {
                return Err(format!("Error KickStates.Diffusion !!! {why}"));
            }
            if sampling.clusters.as_ref().is_some_and(|c| c.diffusion) {
                return Err(format!("Error Clusters.Diffusion !!! {why}"));
            }
            let why = "Not with Nemd: the Einstein relation needs the equilibrium fluctuations, which the imposed flux drives away";
            if sampling.viscosity.is_some() {
                return Err(format!("Error Viscosity !!! {why}"));
            }
            if sampling.thermal_conductivity.is_some() {
                return Err(format!("Error ThermalConductivity !!! {why}"));
            }
        }
        self.validate_transport()?;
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

    /// Check the samplers of the transport coefficients (time
    /// correlations of molecular dynamics): their keys, and that the
    /// thermal conductivity has a pair heat current of one component.
    fn validate_transport(&self) -> Result<(), String> {
        let sampling = &self.sampling;
        if let Some(vacf) = sampling.velocity_autocorrelation {
            if !self.is_md() {
                return Err(
                    "Error VelocityAutocorrelation !!! Needs molecular dynamics".to_string()
                );
            }
            at_least("VelocityAutocorrelation.MaxLag", vacf.max_lag, 1)?;
            at_least(
                "VelocityAutocorrelation.OriginInterval",
                vacf.origin_interval,
                1,
            )?;
        }
        for (key, order_n) in [
            ("Diffusion", sampling.diffusion),
            ("Viscosity", sampling.viscosity),
            ("ThermalConductivity", sampling.thermal_conductivity),
        ] {
            let Some(order_n) = order_n else {
                continue;
            };
            if !self.is_md() {
                return Err(format!("Error {key} !!! Needs molecular dynamics"));
            }
            at_least(&format!("{key}.OrderNBlocks"), order_n.order_n_blocks, 1)?;
            at_least(
                &format!("{key}.OrderNBlockElements"),
                order_n.order_n_block_elements,
                2,
            )?;
        }
        if sampling.viscosity.is_some() && self.components.iter().any(|c| c.force_field.is_kick()) {
            return Err(
                "Error Viscosity !!! Not with a Kick potential: its coordination penalty has no virial tensor"
                    .to_string(),
            );
        }
        if sampling.thermal_conductivity.is_some() {
            if self.components.iter().any(|c| c.force_field.is_kick()) {
                return Err(
                    "Error ThermalConductivity !!! Not with a Kick potential: its coordination penalty is a many-body energy with no pair heat current"
                        .to_string(),
                );
            }
            if self.components.len() > 1 {
                return Err(
                    "Error ThermalConductivity !!! A single component only: the heat current of a mixture needs the partial enthalpies of its components and the conductivity at zero diffusion flux"
                        .to_string(),
                );
            }
        }
        Ok(())
    }

    /// Check the trial moves: none in molecular dynamics, each in the
    /// ensemble that runs it, with valid weights and steps.
    fn validate_moves(&self, max_cutoff: f64) -> Result<(), String> {
        let kind = self.ensemble;
        if self.is_md()
            && let Some((key, _)) = self.move_blocks().find(|(_, weight)| weight.is_some())
        {
            return Err(format!(
                "Error {key} !!! Molecular dynamics runs no trial moves"
            ));
        }
        for sys in &self.systems {
            self.validate_box_moves(sys, max_cutoff)?;
        }
        if kind != EnsembleKind::Gibbs {
            for (key, present) in [
                ("GibbsVolumeChange", self.gibbs_volume_change.is_some()),
                ("GibbsSwap", self.gibbs_swap.is_some()),
            ] {
                if present {
                    return Err(format!(
                        "Error {key} !!! Only the Gibbs ensemble, not {kind}"
                    ));
                }
            }
        }
        if let Some(v) = self.gibbs_volume_change {
            non_negative(&[
                ("GibbsVolumeChange.Probability", v.probability),
                ("GibbsVolumeChange.MaximumChange", v.maximum_change),
            ])?;
            let smallest = self
                .systems
                .iter()
                .map(|s| s.box_lengths.iter().product::<f64>())
                .fold(f64::INFINITY, f64::min);
            // A restart takes its boxes from the file: the run checks
            // the cap against them.
            if self.restart_file.is_none() && v.maximum_change > 0.4 * smallest {
                return Err(format!(
                    "Error GibbsVolumeChange.MaximumChange !!! At most 40% of the smaller box volume {smallest} A^3"
                ));
            }
        }
        if let Some(swap) = self.gibbs_swap {
            non_negative(&[("GibbsSwap.Probability", swap.probability)])?;
        }
        Ok(())
    }

    /// Check the moves within the box `sys`.
    fn validate_box_moves(&self, sys: &SystemInput, max_cutoff: f64) -> Result<(), String> {
        let kind = self.ensemble;
        let volume: f64 = sys.box_lengths.iter().product();
        if let Some(t) = sys.translation {
            non_negative(&[
                ("Translation.Probability", t.probability),
                ("Translation.MaximumDisplacement", t.maximum_displacement),
            ])?;
            // A zero step moves nothing, and the adjustment scales zero.
            if t.probability > 0.0 {
                positive("Translation.MaximumDisplacement", t.maximum_displacement)?;
            }
            if t.maximum_displacement > max_cutoff {
                return Err(format!(
                    "Error Translation.MaximumDisplacement !!! At most the cut-off {max_cutoff} A"
                ));
            }
        }
        if let Some(r) = sys.regrow {
            non_negative(&[("Regrow.Probability", r.probability)])?;
        }
        if let Some(r) = sys.rotation {
            non_negative(&[
                ("Rotation.Probability", r.probability),
                ("Rotation.MaximumAngle", r.maximum_angle),
            ])?;
            if r.probability > 0.0 {
                positive("Rotation.MaximumAngle", r.maximum_angle)?;
            }
            if r.maximum_angle > std::f64::consts::PI {
                return Err("Error Rotation.MaximumAngle !!! At most pi".to_string());
            }
        }
        if let Some(r) = sys.reorientation {
            non_negative(&[("Reorientation.Probability", r.probability)])?;
        }
        if let Some(a) = sys.avbmc {
            non_negative(&[
                ("AVBMC.InProbability", a.in_probability),
                ("AVBMC.OutProbability", a.out_probability),
                ("AVBMC.Concentration", a.concentration.unwrap_or(0.0)),
            ])?;
            if let Some(radius) = a.bonded_radius {
                positive("AVBMC.BondedRadius", radius)?;
            }
        }
        if let Some(h) = sys.hybrid_mc {
            non_negative(&[("HybridMC.Probability", h.probability)])?;
            positive("HybridMC.TimeStep", h.time_step)?;
            if h.maximum_steps.is_some() && h.fixed_steps.is_some() {
                return Err("Error HybridMC !!! MaximumSteps or FixedSteps, not both".to_string());
            }
            if let Some(maximum) = h.maximum_steps {
                at_least("HybridMC.MaximumSteps", maximum, 1)?;
            }
            if let Some(steps) = h.fixed_steps {
                at_least("HybridMC.FixedSteps", steps, 1)?;
            }
        }
        if let Some(v) = sys.volume_change {
            if kind != EnsembleKind::Npt {
                return Err(format!(
                    "Error VolumeChange !!! Only the NPT ensemble changes the volume of one box, not {kind}"
                ));
            }
            non_negative(&[
                ("VolumeChange.Probability", v.probability),
                ("VolumeChange.MaximumChange", v.maximum_change),
            ])?;
            if self.restart_file.is_none() && v.maximum_change > 0.4 * volume {
                return Err(format!(
                    "Error VolumeChange.MaximumChange !!! At most 40% of the box volume {volume} A^3"
                ));
            }
        } else if kind == EnsembleKind::Npt {
            return Err(
                "Error VolumeChange !!! The NPT ensemble needs the VolumeChange of every box"
                    .to_string(),
            );
        }
        non_negative(&[("ExternalPressure", sys.external_pressure)])?;
        if sys.external_pressure != 0.0 && sys.volume_change.is_none() {
            return Err("Error ExternalPressure !!! Needs the VolumeChange of its box".to_string());
        }
        Ok(())
    }

    /// This input with the applied thermostat time constants filled in.
    fn normalized(&self) -> SimulationInput {
        let mut input = self.clone();
        if let Some(md) = &mut input.molecular_dynamics {
            if self.ensemble == EnsembleKind::Nvt {
                md.thermostat = Some(ThermostatInput {
                    time_constant: self.production_thermostat(),
                });
            }
            if let Some(t) = &mut md.equilibration_thermostat {
                t.time_constant = self.equilibration_thermostat();
            }
        }
        input
    }

    /// The trial-move blocks with their keys and weights (`None`: the
    /// block is absent): per box, then the run-wide ones.
    fn move_blocks(&self) -> impl Iterator<Item = (&'static str, Option<f64>)> + '_ {
        self.systems
            .iter()
            .flat_map(|s| {
                [
                    ("Translation", s.translation.map(|m| m.probability)),
                    ("Rotation", s.rotation.map(|m| m.probability)),
                    ("Reorientation", s.reorientation.map(|m| m.probability)),
                    (
                        "AVBMC",
                        s.avbmc.map(|m| m.in_probability + m.out_probability),
                    ),
                    ("Regrow", s.regrow.map(|m| m.probability)),
                    ("HybridMC", s.hybrid_mc.map(|m| m.probability)),
                    ("VolumeChange", s.volume_change.map(|m| m.probability)),
                ]
            })
            .chain([
                (
                    "GibbsVolumeChange",
                    self.gibbs_volume_change.map(|m| m.probability),
                ),
                ("GibbsSwap", self.gibbs_swap.map(|m| m.probability)),
            ])
    }

    /// The sum of all move weights.
    fn move_weight(&self) -> f64 {
        self.move_blocks().filter_map(|(_, weight)| weight).sum()
    }

    /// The input record of a run with the random seed `seed`: this input
    /// with the applied defaults filled in, a valid input that
    /// reproduces the run.
    ///
    /// # Panics
    ///
    /// Never: the input serializes to JSON.
    #[must_use]
    pub fn record(&self, seed: u32) -> String {
        let mut input = self.normalized();
        input.random_seed = Some(seed);
        serde_json::to_string_pretty(&input).expect("the input serializes")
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
        let mut warnings = Vec::new();
        let mut molecules = None;
        for comp in &mut input.components {
            if let Some(sites) = comp.sites {
                let potential = comp.force_field.to_anchor(sites.core_patch_distance)?;
                // The record names the tail the run uses.
                comp.force_field.tail = Some(potential.tail());
                molecules = Some(Molecules {
                    name: comp.name.clone(),
                    sites: sites.site_model(comp.mass)?,
                    potential,
                });
                continue;
            }
            let mut force_field = comp.force_field.to_force_field()?;
            warnings.extend(ForceFieldInput::warnings(&force_field));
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
        if let Some(molecules) = &molecules {
            // The record names the AVBMC settings the run uses.
            for avbmc in input.systems.iter_mut().filter_map(|s| s.avbmc.as_mut()) {
                avbmc.bonded_radius = Some(avbmc.bonded_radius(&molecules.potential));
                avbmc.concentration = Some(avbmc.concentration());
            }
        }
        Ok(Settings {
            input,
            components,
            molecules,
            warnings,
        })
    }
}

/// The rigid molecules of a run (the component with `Sites`): their
/// name, their two sites and their pair potential.
#[derive(Debug, Clone, PartialEq)]
pub struct Molecules {
    /// The component name.
    pub name: String,
    /// The masses and the core-patch distance.
    pub sites: SiteModel,
    /// The anchor pair potential, of patch distance
    /// `sites.bond_length`.
    pub potential: Anchor,
}

/// The settings of a run.
#[derive(Debug, Clone)]
pub struct Settings {
    /// The validated input, every force-field parameter and thermostat
    /// filled in.
    pub input: SimulationInput,
    /// The components of point particles, force fields built (none in a
    /// run of rigid molecules).
    pub components: Vec<Component>,
    /// The rigid molecules (`Sites`), which run on their own path
    /// (`crate::simulation::molecular`); `None`: point particles.
    pub molecules: Option<Molecules>,
    /// The warnings of legal force fields that may not be what was meant
    /// (a Kick potential with extra extrema, ...); the run goes ahead.
    pub warnings: Vec<String>,
}

#[cfg(test)]
mod tests;
