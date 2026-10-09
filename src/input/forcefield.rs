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
//! | `KickMorse`    | `BondDistance`, `BondDepth`, `BondBeta`, `BarrierSigma`, `BarrierHeight`, `BarrierCurvature`*, `Epsilon`, `Sigma`, `Cutoff`, `CoordinationStrength`, `SwitchCutoff`, `SwitchWidth`, `PenaltyWidth` |
//! | `KickWF`       | as `KickMorse`, with `BondCutoffRatio` in place of `BondBeta` |
//!
//! For the Kick potentials `Epsilon`, `Sigma` and `Cutoff` are the
//! Wang-Frenkel parameters of the dispersion well (its cut-off is the
//! cut-off of the potential), `BarrierSigma` is the position of the
//! barrier top. The coordination switch runs from 1 at
//! `SwitchCutoff - SwitchWidth` (which must not lie inside `BondDistance`:
//! a bond counts fully) to 0 at `SwitchCutoff`; `PenaltyWidth` and
//! `CoordinationStrength` are `delta` and `lambda` of the penalty.
//! `*` optional: `BarrierCurvature` defaults to the explorer page's
//! automatic choice. Units: energies in Kelvin (kJ/mol x 120.2722),
//! distances in Angstrom, `BondBeta` in 1/Angstrom, `BarrierCurvature` in
//! K/Angstrom^2. The Kick potentials are single component only.

use crate::coordination::CoordinationPenalty;
use crate::potentials::{ForceField, Kick, KickBond, WangFrenkel};
use serde::Deserialize;

/// The parameters of a Lennard-Jones or Wang-Frenkel potential. All
/// fields are optional and default to the pure Lennard-Jones fluid:
/// epsilon = 1 K, sigma = 1 Angstrom, cut-off 2.5 Angstrom.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", default, deny_unknown_fields)]
pub struct PotentialParams {
    /// The well depth in Kelvin: the energy scale of the pair
    /// interaction (the pair energy at contact is `-epsilon`).
    pub epsilon: f64,
    /// The size parameter in Angstrom: the distance at which the pair
    /// energy crosses zero.
    pub sigma: f64,
    /// The cut-off radius in Angstrom: pairs further apart do not
    /// interact. The Lennard-Jones energy is shifted so the pair energy
    /// is exactly zero at the cut-off; the Wang-Frenkel potential is
    /// finite-ranged by construction (and needs `Cutoff > Sigma`).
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

/// The parameters of the KickMorse potential: the Morse bond well
/// (`BondDistance`, `BondDepth`, `BondBeta`), the barrier
/// (`BarrierSigma`, `BarrierHeight`, `BarrierCurvature`), the
/// dispersion well (`Epsilon`, `Sigma`, `Cutoff`) and the coordination
/// penalty (`CoordinationStrength`, `SwitchCutoff`, `SwitchWidth`,
/// `PenaltyWidth`).
// The fields shared with KickWfParams are repeated there on purpose:
// serde's `flatten` would switch off `deny_unknown_fields`.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct KickMorseParams {
    /// The equilibrium distance of the bond well in Angstrom (where two
    /// bonded particles sit).
    pub bond_distance: f64,
    /// The depth of the bond well in Kelvin (the energy a bond gains).
    pub bond_depth: f64,
    /// The Morse width parameter in 1/Angstrom: larger values make the
    /// bond well narrower.
    pub bond_beta: f64,
    /// The position of the barrier top in Angstrom: bonded particles
    /// must cross this barrier to separate.
    pub barrier_sigma: f64,
    /// The height of the barrier in Kelvin.
    pub barrier_height: f64,
    /// The curvature at the barrier top in K/Angstrom^2; when absent
    /// the automatic choice of the potential explorer (the middle of
    /// the range that keeps the barrier segments monotonic).
    #[serde(default)]
    pub barrier_curvature: Option<f64>,
    /// The Wang-Frenkel dispersion well: depth in Kelvin.
    pub epsilon: f64,
    /// The Wang-Frenkel dispersion well: size in Angstrom.
    pub sigma: f64,
    /// The Wang-Frenkel dispersion well: cut-off in Angstrom (the
    /// cut-off of the whole potential - pairs further apart do not
    /// interact).
    pub cutoff: f64,
    /// The strength of the coordination penalty in Kelvin: the energy
    /// that pushes every particle towards exactly one bond.
    pub coordination_strength: f64,
    /// The distance in Angstrom where the coordination switch reaches
    /// zero: neighbours beyond it no longer count towards the
    /// coordination number.
    pub switch_cutoff: f64,
    /// The width of the coordination switch in Angstrom: it ramps from
    /// one full neighbour at `SwitchCutoff - SwitchWidth` to none at
    /// `SwitchCutoff`.
    pub switch_width: f64,
    /// The width of the coordination penalty in coordination numbers:
    /// how sharply the penalty rises as a particle approaches its
    /// second bond.
    pub penalty_width: f64,
}

/// The parameters of the KickWF potential: the Wang-Frenkel bond well
/// (`BondDistance`, `BondDepth`, `BondCutoffRatio`), the barrier
/// (`BarrierSigma`, `BarrierHeight`, `BarrierCurvature`), the
/// dispersion well (`Epsilon`, `Sigma`, `Cutoff`) and the coordination
/// penalty (`CoordinationStrength`, `SwitchCutoff`, `SwitchWidth`,
/// `PenaltyWidth`).
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct KickWfParams {
    /// The equilibrium distance of the bond well in Angstrom (where two
    /// bonded particles sit).
    pub bond_distance: f64,
    /// The depth of the bond well in Kelvin (the energy a bond gains).
    pub bond_depth: f64,
    /// The cut-off ratio of the bond Wang-Frenkel well: its cut-off
    /// lies at `BondCutoffRatio * BondDistance`.
    pub bond_cutoff_ratio: f64,
    /// The position of the barrier top in Angstrom: bonded particles
    /// must cross this barrier to separate.
    pub barrier_sigma: f64,
    /// The height of the barrier in Kelvin.
    pub barrier_height: f64,
    /// The curvature at the barrier top in K/Angstrom^2; when absent
    /// the automatic choice of the potential explorer (the middle of
    /// the range that keeps the barrier segments monotonic).
    #[serde(default)]
    pub barrier_curvature: Option<f64>,
    /// The Wang-Frenkel dispersion well: depth in Kelvin.
    pub epsilon: f64,
    /// The Wang-Frenkel dispersion well: size in Angstrom.
    pub sigma: f64,
    /// The Wang-Frenkel dispersion well: cut-off in Angstrom (the
    /// cut-off of the whole potential - pairs further apart do not
    /// interact).
    pub cutoff: f64,
    /// The strength of the coordination penalty in Kelvin: the energy
    /// that pushes every particle towards exactly one bond.
    pub coordination_strength: f64,
    /// The distance in Angstrom where the coordination switch reaches
    /// zero: neighbours beyond it no longer count towards the
    /// coordination number.
    pub switch_cutoff: f64,
    /// The width of the coordination switch in Angstrom: it ramps from
    /// one full neighbour at `SwitchCutoff - SwitchWidth` to none at
    /// `SwitchCutoff`.
    pub switch_width: f64,
    /// The width of the coordination penalty in coordination numbers:
    /// how sharply the penalty rises as a particle approaches its
    /// second bond.
    pub penalty_width: f64,
}

/// The parameters both Kick potentials share: barrier, dispersion well
/// and coordination penalty.
#[derive(Clone, Copy)]
struct KickCommon {
    barrier_sigma: f64,
    barrier_height: f64,
    barrier_curvature: Option<f64>,
    epsilon: f64,
    sigma: f64,
    cutoff: f64,
    coordination_strength: f64,
    switch_cutoff: f64,
    switch_width: f64,
    penalty_width: f64,
}

/// The shared parameters of a Kick parameter struct.
macro_rules! kick_common {
    ($p:expr) => {
        KickCommon {
            barrier_sigma: $p.barrier_sigma,
            barrier_height: $p.barrier_height,
            barrier_curvature: $p.barrier_curvature,
            epsilon: $p.epsilon,
            sigma: $p.sigma,
            cutoff: $p.cutoff,
            coordination_strength: $p.coordination_strength,
            switch_cutoff: $p.switch_cutoff,
            switch_width: $p.switch_width,
            penalty_width: $p.penalty_width,
        }
    };
}

/// The pair potential of a component: the potential named by the
/// `Potential` key, with its parameters under `Parameters`. Every
/// potential accepts exactly its own parameter names - an unknown name
/// is an error, so a misspelled parameter never silently falls back to
/// a default.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq)]
#[serde(tag = "Potential", content = "Parameters", deny_unknown_fields)]
pub enum ForceFieldInput {
    /// The 12-6 Lennard-Jones potential: a repulsive core and an
    /// attractive well, shifted so the pair energy is zero at the
    /// cut-off.
    LennardJones(PotentialParams),
    /// The Wang-Frenkel potential: a Lennard-Jones-shaped well scaled
    /// to be exactly zero at its cut-off (finite-ranged, no shift
    /// needed; the cut-off must be larger than `Sigma`).
    WangFrenkel(PotentialParams),
    /// The reactive Kick potential: a short-ranged bond well and a
    /// long-ranged dispersion well separated by an energy barrier, plus
    /// the coordination penalty that lets every particle form exactly
    /// one bond. The bond well is a Morse well (its width is set by
    /// `BondBeta`). Single component only.
    KickMorse(KickMorseParams),
    /// The reactive Kick potential: a short-ranged bond well and a
    /// long-ranged dispersion well separated by an energy barrier, plus
    /// the coordination penalty that lets every particle form exactly
    /// one bond. The bond well is a Wang-Frenkel well (finite-ranged:
    /// its cut-off lies at `BondCutoffRatio` x `BondDistance`).
    /// Single component only.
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
        matches!(
            self,
            ForceFieldInput::KickMorse(_) | ForceFieldInput::KickWf(_)
        )
    }

    /// The force field of the simulation.
    ///
    /// # Errors
    ///
    /// `Error Epsilon/Sigma/Cutoff !!! ...`: a non-finite or non-positive
    /// parameter, or a Wang-Frenkel cut-off not beyond sigma.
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
            ForceFieldInput::KickMorse(p) => kick(
                KickBond::Morse { beta: p.bond_beta },
                p.bond_distance,
                p.bond_depth,
                kick_common!(p),
            ),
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
        let params = [
            ("Epsilon", self.epsilon),
            ("Sigma", self.sigma),
            ("Cutoff", self.cutoff),
        ];
        // A number first (not NaN, not infinite), then its sign.
        for (name, value) in params {
            if !value.is_finite() {
                return Err(format!(
                    "Error {name} !!! The {name} must be a finite number, not {value}"
                ));
            }
        }
        for (name, value) in params {
            if value <= 0.0 {
                return Err(format!("Error {name} !!! The {name} must be positive"));
            }
        }
        if wang_frenkel && self.cutoff <= self.sigma {
            return Err(
                "Error Cutoff !!! The Wang-Frenkel Cutoff must be larger than Sigma".to_string(),
            );
        }
        Ok(())
    }
}

/// A Kick force field from its parameters.
fn kick(
    bond: KickBond,
    bond_distance: f64,
    bond_depth: f64,
    c: KickCommon,
) -> Result<ForceField, String> {
    let penalty = CoordinationPenalty {
        lambda: c.coordination_strength,
        cutoff: c.switch_cutoff,
        width: c.switch_width,
        delta: c.penalty_width,
    };
    let kick = Kick::new(
        bond,
        bond_distance,
        bond_depth,
        c.barrier_sigma,
        c.barrier_height,
        c.barrier_curvature,
        WangFrenkel::new(c.epsilon, c.sigma, c.cutoff),
        penalty,
    )?;
    Ok(ForceField::Kick(Box::new(kick)))
}
