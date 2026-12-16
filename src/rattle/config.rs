//! The run configuration (one JSON file per simulation, written by the
//! pipeline from the model database).

use serde::{Deserialize, Serialize};

use super::integrator::Thermostat;
use super::potential::ModelParams;
use super::state::Mechanics;

fn one() -> f64 {
    1.0
}
fn skin() -> f64 {
    0.3
}

/// A simulation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RunConfig {
    /// A unique deterministic identifier.
    pub id: String,
    /// The model id of the database (provenance).
    #[serde(default)]
    pub model_id: String,
    /// The potential.
    pub model: ModelParams,
    /// Masses and constraint.
    #[serde(default)]
    pub mechanics: Mechanics,
    /// Number of monomers.
    pub n: usize,
    /// Number density of monomer units.
    pub density: f64,
    /// Temperature (preparation thermostat, initial velocities, MC).
    #[serde(default = "one")]
    pub temperature: f64,
    /// Random seed.
    pub seed: u64,
    /// Time step (MD).
    #[serde(default)]
    pub dt: f64,
    /// Neighbor-list skin.
    #[serde(default = "skin")]
    pub skin: f64,
    /// The initial configuration.
    #[serde(default)]
    pub init: Init,
    /// MD stages, run in order.
    #[serde(default)]
    pub stages: Vec<Stage>,
    /// MD sampling.
    #[serde(default)]
    pub sampling: Sampling,
    /// Monte Carlo (the `mc` command).
    #[serde(default)]
    pub mc: Option<McConfig>,
    /// Checkpointing.
    #[serde(default)]
    pub checkpoint: CheckpointConfig,
}

/// The initial configuration.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
#[serde(tag = "from", rename_all = "snake_case", deny_unknown_fields)]
pub enum Init {
    /// Random non-overlapping positions on a simple cubic lattice, random orientations.
    #[default]
    Lattice,
    /// A state file (`state.json` of an MC or MD run); velocities are drawn anew
    /// unless `keep_velocities`.
    State {
        /// The file.
        path: String,
        /// Keep the velocities in the file.
        #[serde(default)]
        keep_velocities: bool,
    },
}

/// The kind of an MD stage.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum StageKind {
    /// Langevin on every site (preparation).
    Langevin {
        /// Friction rate.
        gamma: f64,
    },
    /// Constant energy.
    Nve,
}

/// An MD stage.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Stage {
    /// Its name.
    pub name: String,
    /// Its dynamics.
    pub kind: StageKind,
    /// Its duration (time).
    pub time: f64,
    /// Sample the production observables in this stage.
    #[serde(default)]
    pub sample: bool,
    /// At the start: remove the total momentum and scale the velocities to
    /// exactly the temperature.
    #[serde(default)]
    pub rescale_at_start: bool,
}

impl Stage {
    /// The thermostat of the stage.
    pub fn thermostat(&self, temperature: f64) -> Thermostat {
        match self.kind {
            StageKind::Langevin { gamma } => Thermostat::Langevin { gamma, temperature },
            StageKind::Nve => Thermostat::None,
        }
    }
}

fn d10() -> u64 {
    10
}
fn d100() -> u64 {
    100
}
fn d1000() -> u64 {
    1000
}

/// What the production stages sample, in steps.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Sampling {
    /// The thermodynamic row (energies, temperature, pressure, constraint errors).
    #[serde(default = "d100")]
    pub thermo_every: u64,
    /// The collective currents into the multiple-tau correlators.
    #[serde(default = "d10")]
    pub currents_every: u64,
    /// Every this many current samples a row of the current series is stored (0: none).
    #[serde(default = "d10")]
    pub series_every: u64,
    /// Bond counts and clusters.
    #[serde(default = "d100")]
    pub bonds_every: u64,
    /// Equilibrium bond cutoffs; `bond_cutoffs[primary]` is the bond (r_t).
    #[serde(default = "default_cutoffs")]
    pub bond_cutoffs: Vec<f64>,
    /// The primary cutoff index.
    #[serde(default)]
    pub primary: usize,
    /// Committed kinetics checks (0: off).
    #[serde(default = "d10")]
    pub kinetics_every: u64,
    /// Committed bound below.
    #[serde(default = "rin")]
    pub r_in: f64,
    /// Committed unbound above.
    #[serde(default = "rout")]
    pub r_out: f64,
    /// Structure histograms (0: off).
    #[serde(default = "d1000")]
    pub structure_every: u64,
    /// Centre-of-mass positions into the order-n MSD and velocities into the VACF (0: off).
    #[serde(default = "d1000")]
    pub diffusion_every: u64,
    /// VACF lags (in diffusion samples).
    #[serde(default = "vlags")]
    pub vacf_lags: usize,
    /// VACF origin stride (in diffusion samples).
    #[serde(default = "vstride")]
    pub vacf_stride: usize,
    /// Multiple-tau points per level.
    #[serde(default = "mtp")]
    pub multitau_p: usize,
    /// Multiple-tau averaging factor.
    #[serde(default = "mtm")]
    pub multitau_m: usize,
    /// Multiple-tau levels.
    #[serde(default = "mtl")]
    pub multitau_levels: usize,
    /// Intermittent bond correlation: lags.
    #[serde(default = "ilags")]
    pub intermittent_lags: usize,
}

fn default_cutoffs() -> Vec<f64> {
    vec![0.837, 0.75, 0.90, 1.0]
}
fn rin() -> f64 {
    0.70
}
fn rout() -> f64 {
    1.30
}
fn vlags() -> usize {
    1000
}
fn vstride() -> usize {
    20
}
fn mtp() -> usize {
    32
}
fn mtm() -> usize {
    4
}
fn mtl() -> usize {
    14
}
fn ilags() -> usize {
    2000
}

impl Default for Sampling {
    fn default() -> Self {
        serde_json::from_str("{}").expect("defaults")
    }
}

/// Monte Carlo settings (NVT, one cycle = `n` trial moves).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct McConfig {
    /// Equilibration cycles (step sizes adapt here).
    pub equilibration_cycles: u64,
    /// Production cycles.
    pub production_cycles: u64,
    /// Sample every this many cycles.
    #[serde(default = "one_u")]
    pub sample_every: u64,
    /// Structure histograms every this many cycles.
    #[serde(default = "ten_u")]
    pub structure_every: u64,
    /// Move probabilities: translation, rotation, reorientation, AVBMC.
    #[serde(default = "probs")]
    pub probabilities: [f64; 4],
    /// The AVBMC bonding region (A-A distance below).
    #[serde(default = "ravb")]
    pub r_avb: f64,
    /// Initial maximum displacement.
    #[serde(default = "dmax")]
    pub max_displacement: f64,
    /// Initial maximum rotation angle (radians).
    #[serde(default = "amax")]
    pub max_rotation: f64,
    /// Equilibrium bond cutoffs (as for MD); index `primary` is the bond.
    #[serde(default = "default_cutoffs")]
    pub bond_cutoffs: Vec<f64>,
    /// The primary cutoff index.
    #[serde(default)]
    pub primary: usize,
}

fn one_u() -> u64 {
    1
}
fn ten_u() -> u64 {
    10
}
fn probs() -> [f64; 4] {
    [0.4, 0.2, 0.1, 0.3]
}
fn ravb() -> f64 {
    1.0
}
fn dmax() -> f64 {
    0.5
}
fn amax() -> f64 {
    0.5
}

fn ckpt_steps() -> u64 {
    1_000_000
}

/// When to write checkpoints.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CheckpointConfig {
    /// Every this many steps (or MC cycles x 1000).
    #[serde(default = "ckpt_steps")]
    pub every_steps: u64,
    /// Also every this many wall seconds (0: off).
    #[serde(default)]
    pub every_seconds: f64,
    /// Stop cleanly (checkpoint, status "incomplete") after this many wall seconds (0: no limit).
    #[serde(default)]
    pub max_wall_seconds: f64,
}

impl Default for CheckpointConfig {
    fn default() -> Self {
        CheckpointConfig {
            every_steps: ckpt_steps(),
            every_seconds: 1800.0,
            max_wall_seconds: 0.0,
        }
    }
}
