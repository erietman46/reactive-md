//! The `ForceField` of a component in `input.json` and its conversion
//! to the [`ForceField`] of the simulation.
//!
//! The potential is named by `Potential`, its parameters sit under
//! `Parameters`; every potential accepts exactly its own parameter names
//! (an unknown name is an error, so a misspelled parameter never silently
//! falls back to a default):
//!
//! ```json
//! "ForceField": {
//!     "Potential": "LennardJones",
//!     "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5 }
//! }
//! ```
//!
//! | Potential      | Parameters |
//! |----------------|------------|
//! | `LennardJones` | `Epsilon`, `Sigma`, `Cutoff` (all optional: 1 K, 1 A, 2.5 A) |
//! | `WangFrenkel`  | `Epsilon`, `Sigma`, `Cutoff` (as above; `Cutoff` > `Sigma`) |
//! | `KickMorse`    | `BondDistance`, `BondDepth`, `BondBeta`, `BarrierDistance`, `BarrierHeight`, `BarrierCurvature`*, `DispersionDistance`, `DispersionDepth`, `DispersionCutoffRatio`, `CoordinationStrength`, `SwitchMidpoint`*, `SwitchWidth`*, `PenaltyWidth`* |
//! | `KickWF`       | as `KickMorse`, with `BondCutoffRatio` in place of `BondBeta` |
//!
//! `*` optional: `BarrierCurvature` and the switch (`SwitchMidpoint`,
//! `SwitchWidth`) default to the explorer page's automatic choices,
//! `PenaltyWidth` to 0.05. Units: energies in Kelvin (kJ/mol x 120.2722),
//! distances in Angstrom, `BondBeta` in 1/Angstrom, `BarrierCurvature` in
//! K/Angstrom^2. The Kick potentials are single component only.

use crate::coordination::CoordinationPenalty;
use crate::potentials::{ForceField, Kick, KickBond};
use serde::Deserialize;

/// The parameters of a Lennard-Jones or Wang-Frenkel potential. All
/// fields are optional and default to the pure Lennard-Jones fluid of the
/// FORTRAN code: epsilon = 1 K, sigma = 1 Angstrom, cut-off 2.5 Angstrom.
#[derive(Deserialize, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", default, deny_unknown_fields)]
pub struct PotentialParams {
    /// Well depth `epsilon` in Kelvin.
    pub epsilon: f64,
    /// Size parameter `sigma` in Angstrom.
    pub sigma: f64,
    /// Cut-off radius in Angstrom.
    pub cutoff: f64,
}

impl Default for PotentialParams {
    fn default() -> PotentialParams {
        PotentialParams {
            epsilon: 1.0,
            sigma: 1.0,
            cutoff: 2.5,
        }
    }
}

/// The parameters of the KickMorse potential (Morse bond well). The
/// shared fields repeat in [`KickWfParams`]: serde's `flatten` would
/// switch off `deny_unknown_fields`.
#[derive(Deserialize, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct KickMorseParams {
    pub bond_distance: f64,
    pub bond_depth: f64,
    /// The Morse `beta` in 1/Angstrom.
    pub bond_beta: f64,
    pub barrier_distance: f64,
    pub barrier_height: f64,
    #[serde(default)]
    pub barrier_curvature: Option<f64>,
    pub dispersion_distance: f64,
    pub dispersion_depth: f64,
    pub dispersion_cutoff_ratio: f64,
    /// The penalty strength `lambda_c` in Kelvin.
    pub coordination_strength: f64,
    #[serde(default)]
    pub switch_midpoint: Option<f64>,
    #[serde(default)]
    pub switch_width: Option<f64>,
    #[serde(default = "default_penalty_width")]
    pub penalty_width: f64,
}

/// The parameters of the KickWF potential (Wang-Frenkel bond well).
#[derive(Deserialize, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct KickWfParams {
    pub bond_distance: f64,
    pub bond_depth: f64,
    /// `r_c / sigma_b` of the bond Wang-Frenkel well.
    pub bond_cutoff_ratio: f64,
    pub barrier_distance: f64,
    pub barrier_height: f64,
    #[serde(default)]
    pub barrier_curvature: Option<f64>,
    pub dispersion_distance: f64,
    pub dispersion_depth: f64,
    pub dispersion_cutoff_ratio: f64,
    /// The penalty strength `lambda_c` in Kelvin.
    pub coordination_strength: f64,
    #[serde(default)]
    pub switch_midpoint: Option<f64>,
    #[serde(default)]
    pub switch_width: Option<f64>,
    #[serde(default = "default_penalty_width")]
    pub penalty_width: f64,
}

/// The parameters both Kick potentials share: barrier, dispersion well
/// and coordination penalty.
struct KickCommon {
    barrier_distance: f64,
    barrier_height: f64,
    barrier_curvature: Option<f64>,
    dispersion_distance: f64,
    dispersion_depth: f64,
    dispersion_cutoff_ratio: f64,
    coordination_strength: f64,
    switch_midpoint: Option<f64>,
    switch_width: Option<f64>,
    penalty_width: f64,
}

/// The shared parameters of a Kick parameter struct.
macro_rules! kick_common {
    ($p:expr) => {
        KickCommon {
            barrier_distance: $p.barrier_distance,
            barrier_height: $p.barrier_height,
            barrier_curvature: $p.barrier_curvature,
            dispersion_distance: $p.dispersion_distance,
            dispersion_depth: $p.dispersion_depth,
            dispersion_cutoff_ratio: $p.dispersion_cutoff_ratio,
            coordination_strength: $p.coordination_strength,
            switch_midpoint: $p.switch_midpoint,
            switch_width: $p.switch_width,
            penalty_width: $p.penalty_width,
        }
    };
}

fn default_penalty_width() -> f64 {
    0.05
}

/// The pair potential of a component, selected with the `Potential` key,
/// with its own `Parameters` (see the module docs).
#[derive(Deserialize, Debug, Clone, Copy, PartialEq)]
#[serde(tag = "Potential", content = "Parameters", deny_unknown_fields)]
pub enum ForceFieldInput {
    /// The 12-6 Lennard-Jones potential, shifted at the cut-off.
    LennardJones(PotentialParams),
    /// The Wang-Frenkel potential (finite ranged, no shift needed; the
    /// cut-off must be larger than sigma).
    WangFrenkel(PotentialParams),
    /// The Kick potential with a Morse bond well.
    KickMorse(KickMorseParams),
    /// The Kick potential with a Wang-Frenkel bond well.
    #[serde(rename = "KickWF")]
    KickWf(KickWfParams),
}

impl Default for ForceFieldInput {
    fn default() -> ForceFieldInput {
        ForceFieldInput::LennardJones(PotentialParams::default())
    }
}

impl ForceFieldInput {
    /// Whether this is one of the Kick potentials (single component only).
    pub fn is_kick(&self) -> bool {
        matches!(self, ForceFieldInput::KickMorse(_) | ForceFieldInput::KickWf(_))
    }

    /// The force field of the simulation; errors on invalid parameters.
    pub fn to_force_field(&self) -> Result<ForceField, String> {
        match *self {
            ForceFieldInput::LennardJones(p) => {
                p.check(false)?;
                Ok(ForceField::lennard_jones(p.epsilon, p.sigma, p.cutoff))
            }
            ForceFieldInput::WangFrenkel(p) => {
                p.check(true)?;
                Ok(ForceField::wang_frenkel(p.epsilon, p.sigma, p.cutoff))
            }
            ForceFieldInput::KickMorse(p) => {
                kick(KickBond::Morse { beta: p.bond_beta }, p.bond_distance, p.bond_depth, kick_common!(p))
            }
            ForceFieldInput::KickWf(p) => kick(
                KickBond::WangFrenkel {
                    cutoff_ratio: p.bond_cutoff_ratio,
                },
                p.bond_distance,
                p.bond_depth,
                kick_common!(p),
            ),
        }
    }
}

impl PotentialParams {
    fn check(&self, wang_frenkel: bool) -> Result<(), String> {
        if !(self.epsilon > 0.0) {
            return Err("Error Epsilon !!! The Epsilon must be positive".to_string());
        }
        if !(self.sigma > 0.0) {
            return Err("Error Sigma !!! The Sigma must be positive".to_string());
        }
        if !(self.cutoff > 0.0) {
            return Err("Error Cutoff !!! The Cutoff must be positive".to_string());
        }
        if wang_frenkel && !(self.cutoff > self.sigma) {
            return Err(
                "Error Cutoff !!! The Wang-Frenkel Cutoff must be larger than Sigma".to_string(),
            );
        }
        Ok(())
    }
}

/// A Kick force field from its parameters.
fn kick(bond: KickBond, bond_distance: f64, bond_depth: f64, c: KickCommon) -> Result<ForceField, String> {
    let (page_midpoint, page_width) =
        CoordinationPenalty::page_switch(bond_distance, c.barrier_distance, c.dispersion_distance);
    let penalty = CoordinationPenalty::new(
        c.coordination_strength,
        c.switch_midpoint.unwrap_or(page_midpoint),
        c.switch_width.unwrap_or(page_width),
        c.penalty_width,
    );
    if !(penalty.lambda >= 0.0) {
        return Err("Error Kick !!! CoordinationStrength must not be negative".to_string());
    }
    if !(penalty.width > 0.0 && penalty.delta > 0.0) {
        return Err("Error Kick !!! SwitchWidth and PenaltyWidth must be positive".to_string());
    }
    let kick = Kick::new(
        bond,
        bond_distance,
        bond_depth,
        c.barrier_distance,
        c.barrier_height,
        c.barrier_curvature,
        c.dispersion_distance,
        c.dispersion_depth,
        c.dispersion_cutoff_ratio,
        penalty,
    )?;
    Ok(ForceField::Kick(Box::new(kick)))
}
