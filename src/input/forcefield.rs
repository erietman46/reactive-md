//! The `ForceField` of a component in `input.json`:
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
//! | `LennardJones` | `Epsilon`, `Sigma`, `Cutoff` (optional: 1 K, 1 A, 2.5 A) |
//! | `WangFrenkel`  | `Epsilon`, `Sigma`, `Cutoff` (as above; `Cutoff` > `Sigma`) |
//! | `Morse`        | `Epsilon` (the depth), `BondDistance` (the minimum), `BondBeta`, `Cutoff` (> `BondDistance`) |
//! | `KickAnchored` | `Sigma`, `Epsilon`, `Cutoff` (beyond `2^(1/6) Sigma`), `AnchorOffset` (optional with `AxisModel`); next to `Parameters` the profile: `AxisModel` or `AxisKnots` |
//! | `PatchyLJ` | `Sigma`, `Epsilon`, `Cutoff`; with `PatchModel` nothing more, else `BondEpsilon`, `BondDistance`, `BondWidth`, `PatchAngle`, `PatchWidth` (degrees); optional `BondCutoff` |
//!
//! A parameter the potential does not take is an error. Units: energies
//! in Kelvin, distances in Angstrom, `BondBeta` in 1/Angstrom.
//!
//! `KickAnchored` is the pair potential of the rigid two-bead rods
//! (`crate::potentials::kick_anchored`), and only theirs: its component
//! needs `Sites`, and `Sites` need it ([`ForceFieldInput::to_anchor`]).
//! `Sigma` and `Epsilon` are the Lennard-Jones pair of the rod centres,
//! `AnchorOffset` the distance `d` in Angstrom of the anchor from the
//! centre. The on-axis controlled-barrier double well `U_axis` is given
//! next to `Parameters`, in reduced units (scaled by `Sigma` and
//! `Epsilon`):
//!
//! - `"AxisModel": "NO2"` (Table A1 of the model description, `d =
//!   0.05589 Sigma`) or `"AxisModel": "D=4,B=3"`, one of the 190 toy
//!   models of the controlled-barrier generator (`D = 1, 1.5, ... 10`,
//!   `B = 1 ... 10`, `d = 1e-4 Sigma`); `AnchorOffset` defaults to the
//!   model's `d`;
//! - `"AxisKnots": [[U, U', U''], ...]`: the 97 knots `r_k = (0.15 +
//!   0.01 k) Sigma` of any other model (e.g. a generator export), with
//!   `AnchorOffset` (and the generator's bond criterion `R_c = 0.78
//!   Sigma`).
//!
//! The rod's half length `l` is `Sites.HalfLength` (mechanics only). The
//! optional `Tail` (`ShiftedForce`, the default, `Shifted` or
//! `Truncated`) treats the cut-off of the centre distance.
//!
//! `PatchyLJ` (`crate::potentials::patchy_lj`) is the other pair
//! potential of the rods: a Lennard-Jones core (`Sigma`, `Epsilon`,
//! `Cutoff`, `Tail`) with one patch along the rod. Its bond is given by
//! `"PatchModel": "D=4,B=3"`, one of the 190 toys of the patchy
//! controlled-barrier generator (reduced, scaled by `Sigma` and
//! `Epsilon`; the bond criterion its PMF barrier top), or by the
//! parameters `BondEpsilon` (Kelvin), `BondDistance` `r_b` and
//! `BondWidth` `w_b` (Angstrom), `PatchAngle` `theta_max` and
//! `PatchWidth` `dtheta` (degrees), with the bond criterion `BondCutoff`
//! (default `r_b + w_b`). Given parameters override those of the model.

use super::enums::PotentialKind;
use crate::potentials::{
    AXIS_KNOTS, AnchorTail, AxisProfile, ForceField, KickAnchored, KickAnchoredParams, Morse,
    PatchyLj, PatchyLjParams, PatchyModel, RodPotential, TOY_BOND_CUTOFF, WangFrenkel,
};
use serde::{Deserialize, Serialize};

/// The pair potential of a component and its parameters.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, PartialEq)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct ForceFieldInput {
    /// The pair potential.
    pub potential: PotentialKind,
    /// Its parameters (see the table of the module docs).
    #[serde(default)]
    pub parameters: Parameters,
    /// KickAnchored and PatchyLJ: the treatment of the pair at the
    /// cut-off (default `ShiftedForce`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tail: Option<AnchorTail>,
    /// KickAnchored: the tabulated on-axis profile, `NO2` or
    /// `D=<D>,B=<B>` (a toy model of the controlled-barrier generator).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis_model: Option<String>,
    /// KickAnchored: the 97 knots `[U, U', U'']` (reduced units) of
    /// another on-axis profile at `r_k = (0.15 + 0.01 k) Sigma`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis_knots: Option<Vec<[f64; 3]>>,
    /// PatchyLJ: the tabulated patchy toy model `D=<D>,B=<B>` (the patchy
    /// controlled-barrier generator).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patch_model: Option<String>,
}

impl Default for ForceFieldInput {
    /// The pure Lennard-Jones fluid of the FORTRAN code.
    fn default() -> ForceFieldInput {
        ForceFieldInput {
            potential: PotentialKind::LennardJones,
            parameters: Parameters::default(),
            tail: None,
            axis_model: None,
            axis_knots: None,
            patch_model: None,
        }
    }
}

/// The parameters of every potential; each potential takes its own
/// subset.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Default)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct Parameters {
    /// Well depth in Kelvin.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub epsilon: Option<f64>,
    /// Size in Angstrom: where the pair energy crosses zero.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sigma: Option<f64>,
    /// Cut-off radius in Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cutoff: Option<f64>,
    /// Morse: the position of the minimum in Angstrom; PatchyLJ: the bond
    /// length `r_b` in Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_distance: Option<f64>,
    /// Morse: the width in 1/Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_beta: Option<f64>,
    /// KickAnchored: the anchor offset `d` in Angstrom of the anchor from
    /// the rod centre.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub anchor_offset: Option<f64>,
    /// PatchyLJ: the bond depth `epsilon_b` in Kelvin.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_epsilon: Option<f64>,
    /// PatchyLJ: the radial switching width `w_b` of the bond in Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_width: Option<f64>,
    /// PatchyLJ: the patch half-angle `theta_max` in degrees.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub patch_angle: Option<f64>,
    /// PatchyLJ: the half-width `dtheta` of the angular switch in degrees.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub patch_width: Option<f64>,
    /// PatchyLJ: the bond criterion `R_c` in Angstrom (the default of the
    /// AVBMC bonded region).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_cutoff: Option<f64>,
}

impl Parameters {
    /// The parameters by input name.
    fn named(&self) -> [(&'static str, Option<f64>); 11] {
        [
            ("Epsilon", self.epsilon),
            ("Sigma", self.sigma),
            ("Cutoff", self.cutoff),
            ("BondDistance", self.bond_distance),
            ("BondBeta", self.bond_beta),
            ("AnchorOffset", self.anchor_offset),
            ("BondEpsilon", self.bond_epsilon),
            ("BondWidth", self.bond_width),
            ("PatchAngle", self.patch_angle),
            ("PatchWidth", self.patch_width),
            ("BondCutoff", self.bond_cutoff),
        ]
    }
}

/// `Error ForceField.<name> !!! Must be positive` for the first
/// `(name, value)` not a positive number.
fn check_positive(values: &[(&str, f64)]) -> Result<(), String> {
    values
        .iter()
        .try_for_each(|&(name, value)| super::positive(&format!("ForceField.{name}"), value))
}

/// Check a Morse potential of the input: a positive depth, minimum and
/// width, the cut-off beyond the minimum.
///
/// # Errors
///
/// `Error ForceField !!! ...` for the first failed check.
fn check_morse(morse: &Morse) -> Result<(), String> {
    check_positive(&[
        ("Epsilon", morse.epsilon),
        ("BondDistance", morse.bond_distance),
        ("BondBeta", morse.beta),
    ])?;
    if morse.cutoff <= morse.bond_distance {
        return Err(
            "Error ForceField !!! The Morse Cutoff must be larger than BondDistance".to_string(),
        );
    }
    Ok(())
}

impl ForceFieldInput {
    /// The parameter names the potential takes.
    fn accepted(&self) -> &'static [&'static str] {
        match self.potential {
            PotentialKind::LennardJones | PotentialKind::WangFrenkel => {
                &["Epsilon", "Sigma", "Cutoff"]
            }
            PotentialKind::Morse => &["Epsilon", "BondDistance", "BondBeta", "Cutoff"],
            PotentialKind::KickAnchored => &["Sigma", "Epsilon", "AnchorOffset", "Cutoff"],
            PotentialKind::PatchyLj => &[
                "Sigma",
                "Epsilon",
                "Cutoff",
                "BondEpsilon",
                "BondDistance",
                "BondWidth",
                "PatchAngle",
                "PatchWidth",
                "BondCutoff",
            ],
        }
    }

    /// Check what the input gives against what the potential takes: a
    /// `Tail` only for KickAnchored, only the parameters of the potential, each
    /// a finite number.
    fn check_given(&self) -> Result<(), String> {
        let anchored = self.potential == PotentialKind::KickAnchored;
        let patchy = self.potential == PotentialKind::PatchyLj;
        if self.tail.is_some() && !anchored && !patchy {
            return Err(format!(
                "Error ForceField !!! {} is no KickAnchored potential and does not take Tail",
                self.potential
            ));
        }
        for (name, given) in [
            ("AxisModel", self.axis_model.is_some()),
            ("AxisKnots", self.axis_knots.is_some()),
        ] {
            if given && !anchored {
                return Err(format!(
                    "Error ForceField !!! {} is no KickAnchored potential and does not take {name}",
                    self.potential
                ));
            }
        }
        if self.patch_model.is_some() && !patchy {
            return Err(format!(
                "Error ForceField !!! {} is no PatchyLJ potential and does not take PatchModel",
                self.potential
            ));
        }
        for (name, value) in self.parameters.named() {
            if value.is_some() && !self.accepted().contains(&name) {
                return Err(format!(
                    "Error ForceField !!! {} does not take the parameter {name}",
                    self.potential
                ));
            }
            if let Some(v) = value
                && !v.is_finite()
            {
                return Err(format!(
                    "Error ForceField !!! {name} must be a finite number, not {v}"
                ));
            }
        }
        Ok(())
    }

    /// The parameter `name`, given as `value`, which the potential needs.
    fn required(&self, name: &str, value: Option<f64>) -> Result<f64, String> {
        value.ok_or_else(|| {
            format!(
                "Error ForceField !!! {} needs the parameter {name}",
                self.potential
            )
        })
    }

    /// The force field, with every optional parameter filled in
    /// ([`ForceFieldInput::completed`] records the filled-in values).
    ///
    /// # Errors
    ///
    /// `Error ForceField !!! ...`: a parameter the potential does not
    /// take, a missing one, a non-finite or non-positive value, or the
    /// KickAnchored potential, which is not one of point particles
    /// ([`ForceFieldInput::to_anchor`]).
    pub fn to_force_field(&self) -> Result<ForceField, String> {
        let p = &self.parameters;
        self.check_given()?;
        let required = |name: &str, value: Option<f64>| self.required(name, value);
        match self.potential {
            PotentialKind::LennardJones | PotentialKind::WangFrenkel => {
                let (e, s, c) = (
                    p.epsilon.unwrap_or(1.0),
                    p.sigma.unwrap_or(1.0),
                    p.cutoff.unwrap_or(2.5),
                );
                check_positive(&[("Epsilon", e), ("Sigma", s), ("Cutoff", c)])?;
                if self.potential == PotentialKind::LennardJones {
                    Ok(ForceField::lennard_jones(e, s, c))
                } else {
                    WangFrenkel::check_cutoff(s, c)
                        .map_err(|e| format!("Error ForceField !!! Wang-Frenkel {e}"))?;
                    Ok(ForceField::wang_frenkel(e, s, c))
                }
            }
            PotentialKind::Morse => {
                let morse = Morse::new(
                    required("Epsilon", p.epsilon)?,
                    required("BondDistance", p.bond_distance)?,
                    required("BondBeta", p.bond_beta)?,
                    required("Cutoff", p.cutoff)?,
                );
                check_morse(&morse)?;
                Ok(ForceField::Morse(morse))
            }
            PotentialKind::KickAnchored | PotentialKind::PatchyLj => Err(format!(
                "Error ForceField !!! {} is the pair potential of rigid molecules: its component needs Sites",
                self.potential
            )),
        }
    }

    /// The pair potential of the rigid rods: KickAnchored
    /// ([`ForceFieldInput::to_anchor`]) or PatchyLJ
    /// ([`ForceFieldInput::to_patchy`]).
    ///
    /// # Errors
    ///
    /// `Error ForceField !!! ...` for a potential of point particles, and
    /// the errors of the two.
    pub fn to_rod(&self) -> Result<RodPotential, String> {
        match self.potential {
            PotentialKind::KickAnchored => self.to_anchor().map(RodPotential::from),
            PotentialKind::PatchyLj => self.to_patchy().map(RodPotential::from),
            _ => Err(format!(
                "Error ForceField !!! Rigid molecules (Sites) need the KickAnchored or PatchyLJ potential, not {}",
                self.potential
            )),
        }
    }

    /// The PatchyLJ kernel of the rigid rods. The `Tail` is
    /// `ShiftedForce` unless given.
    ///
    /// # Errors
    ///
    /// `Error ForceField !!! ...`: another potential, a parameter PatchyLJ
    /// does not take, a missing one (`Sigma`, `Epsilon`, `Cutoff`, and the
    /// bond without `PatchModel`), a non-finite value, a non-positive
    /// `Sigma` or `Epsilon`; `Error PatchyLJ !!! ...` for an unknown
    /// `PatchModel` and the checks of `PatchyLj::new`.
    pub fn to_patchy(&self) -> Result<PatchyLj, String> {
        if self.potential != PotentialKind::PatchyLj {
            return Err(format!(
                "Error ForceField !!! The PatchyLJ kernel needs the PatchyLJ potential, not {}",
                self.potential
            ));
        }
        self.check_given()?;
        let p = &self.parameters;
        let sigma = self.required("Sigma", p.sigma)?;
        let epsilon = self.required("Epsilon", p.epsilon)?;
        let cutoff = self.required("Cutoff", p.cutoff)?;
        check_positive(&[("Sigma", sigma), ("Epsilon", epsilon)])?;
        let model = self
            .patch_model
            .as_deref()
            .map(PatchyModel::named)
            .transpose()?
            .map(|m| m.params().scaled(sigma, epsilon));
        let pick = |name: &str, given: Option<f64>, of: fn(&PatchyLjParams) -> f64| {
            given
                .or_else(|| model.as_ref().map(of))
                .map_or_else(|| self.required(name, None), Ok)
        };
        let bond_distance = pick("BondDistance", p.bond_distance, |m| m.bond_distance)?;
        let bond_width = pick("BondWidth", p.bond_width, |m| m.bond_width)?;
        let bond_cutoff = p
            .bond_cutoff
            .or_else(|| model.as_ref().map(|m| m.bond_cutoff))
            .unwrap_or(bond_distance + bond_width);
        PatchyLj::new(PatchyLjParams {
            sigma,
            epsilon,
            bond_epsilon: pick("BondEpsilon", p.bond_epsilon, |m| m.bond_epsilon)?,
            bond_distance,
            bond_width,
            patch_angle: pick("PatchAngle", p.patch_angle, |m| m.patch_angle)?,
            patch_width: pick("PatchWidth", p.patch_width, |m| m.patch_width)?,
            bond_cutoff,
            cutoff,
            tail: self.tail.unwrap_or_default(),
        })
    }

    /// The KickAnchored kernel of the rigid rods. The `Tail` is
    /// `ShiftedForce` unless given.
    ///
    /// # Errors
    ///
    /// `Error ForceField !!! ...`: another potential, a parameter
    /// KickAnchored does not take, a missing one, a non-finite value, a
    /// non-positive `Sigma` or `Epsilon`; neither or both of `AxisModel`
    /// and `AxisKnots`, an unknown `AxisModel`, `AxisKnots` without 97
    /// knots or without `AnchorOffset`; `Error KickAnchored !!! ...` for
    /// the checks of `KickAnchored::new`.
    pub fn to_anchor(&self) -> Result<KickAnchored, String> {
        if self.potential != PotentialKind::KickAnchored {
            return Err(format!(
                "Error ForceField !!! Rigid molecules (Sites) need the KickAnchored potential, not {}",
                self.potential
            ));
        }
        self.check_given()?;
        let p = &self.parameters;
        let sigma = self.required("Sigma", p.sigma)?;
        let epsilon = self.required("Epsilon", p.epsilon)?;
        let cutoff = self.required("Cutoff", p.cutoff)?;
        check_positive(&[("Sigma", sigma), ("Epsilon", epsilon)])?;
        let (axis, default_offset, bond_cutoff) = match (&self.axis_model, &self.axis_knots) {
            (Some(name), None) => {
                let (axis, d, rc) = AxisProfile::named(name)?;
                (axis, Some(d * sigma), rc)
            }
            (None, Some(knots)) => {
                let knots: [[f64; 3]; AXIS_KNOTS] = knots.as_slice().try_into().map_err(|_| {
                    format!(
                        "Error ForceField !!! AxisKnots needs {AXIS_KNOTS} knots [U, U', U''] at r = (0.15 + 0.01 k) Sigma, not {}",
                        knots.len()
                    )
                })?;
                (AxisProfile { knots }, None, TOY_BOND_CUTOFF)
            }
            _ => {
                return Err(
                    "Error ForceField !!! KickAnchored needs exactly one of AxisModel (NO2 or D=<D>,B=<B>) and AxisKnots"
                        .to_string(),
                );
            }
        };
        let anchor_offset = match (p.anchor_offset, default_offset) {
            (Some(d), _) | (None, Some(d)) => d,
            (None, None) => self.required("AnchorOffset", None)?,
        };
        KickAnchored::new(KickAnchoredParams {
            sigma,
            epsilon,
            anchor_offset,
            axis,
            bond_cutoff: bond_cutoff * sigma,
            cutoff,
            tail: self.tail.unwrap_or_default(),
        })
    }

    /// This input with every optional parameter filled in from `ff` (its
    /// force field): the defaults.
    #[must_use]
    pub fn completed(&self, ff: &ForceField) -> ForceFieldInput {
        let mut done = self.clone();
        let p = &mut done.parameters;
        match ff {
            ForceField::LennardJones(lj) => {
                (p.epsilon, p.sigma, p.cutoff) =
                    (Some(lj.epsilon), Some(lj.sigma), Some(lj.cutoff));
            }
            ForceField::WangFrenkel(wf) => {
                (p.epsilon, p.sigma, p.cutoff) =
                    (Some(wf.epsilon), Some(wf.sigma), Some(wf.cutoff));
            }
            ForceField::Morse(_) => {}
        }
        done
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(json: &str) -> ForceFieldInput {
        serde_json::from_str(json).unwrap()
    }

    #[test]
    fn every_potential_is_read_with_its_own_parameters() {
        let lj = parse(r#"{ "Potential": "LennardJones", "Parameters": { "Sigma": 1.5 } }"#);
        assert_eq!(
            lj.to_force_field(),
            Ok(ForceField::lennard_jones(1.0, 1.5, 2.5))
        );
        let wf = parse(
            r#"{ "Potential": "wangfrenkel", "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 6.0 } }"#,
        );
        assert_eq!(
            wf.to_force_field(),
            Ok(ForceField::wang_frenkel(119.8, 3.405, 6.0))
        );
        let morse = parse(
            r#"{ "Potential": "Morse", "Parameters": { "Epsilon": 119.8, "BondDistance": 3.8, "BondBeta": 1.6, "Cutoff": 9.0 } }"#,
        );
        assert_eq!(
            morse.to_force_field(),
            Ok(ForceField::morse(119.8, 3.8, 1.6, 9.0))
        );
    }

    #[test]
    fn wrong_missing_and_bad_parameters_are_rejected() {
        let error = |json: &str| parse(json).to_force_field().unwrap_err();
        assert!(
            error(r#"{ "Potential": "LennardJones", "Parameters": { "AnchorOffset": 1.0 } }"#)
                .contains("does not take the parameter AnchorOffset")
        );
        assert!(
            error(r#"{ "Potential": "LennardJones", "Parameters": { "Sigma": -1.0 } }"#)
                .contains("Error ForceField.Sigma !!! Must be positive")
        );
        assert!(
            error(
                r#"{ "Potential": "WangFrenkel", "Parameters": { "Sigma": 3.0, "Cutoff": 2.0 } }"#
            )
            .contains("Cutoff must be larger than Sigma")
        );
        assert!(error(r#"{ "Potential": "Morse", "Parameters": { "Epsilon": 1.0, "BondDistance": 3.8, "BondBeta": 1.6 } }"#).contains("Morse needs the parameter Cutoff"));
        assert!(error(r#"{ "Potential": "Morse", "Parameters": { "Epsilon": 1.0, "BondDistance": 3.8, "BondBeta": 1.6, "Cutoff": 9.0, "Sigma": 3.0 } }"#).contains("Morse does not take the parameter Sigma"));
        assert!(error(r#"{ "Potential": "Morse", "Parameters": { "Epsilon": 1.0, "BondDistance": 3.8, "BondBeta": 0.0, "Cutoff": 9.0 } }"#).contains("Error ForceField.BondBeta !!! Must be positive"));
        assert!(error(r#"{ "Potential": "Morse", "Parameters": { "Epsilon": 1.0, "BondDistance": 3.8, "BondBeta": 1.6, "Cutoff": 3.0 } }"#).contains("Cutoff must be larger than BondDistance"));
        assert!(
            error(r#"{ "Potential": "LennardJones", "Tail": "Shifted" }"#)
                .contains("LennardJones is no KickAnchored potential and does not take Tail")
        );
        assert!(
            error(r#"{ "Potential": "LennardJones", "AxisModel": "NO2" }"#)
                .contains("LennardJones is no KickAnchored potential and does not take AxisModel")
        );
        // Unknown names and potentials fail when the file is read.
        assert!(
            serde_json::from_str::<ForceFieldInput>(
                r#"{ "Potential": "LennardJones", "Parameters": { "Epsilom": 1.0 } }"#
            )
            .is_err()
        );
        assert!(
            serde_json::from_str::<ForceFieldInput>(r#"{ "Potential": "Buckingham" }"#).is_err()
        );
    }

    #[test]
    fn kick_anchored_takes_a_tabulated_model_or_its_knots() {
        let anchor = |json: &str| parse(json).to_anchor();
        let no2 = anchor(
            r#"{ "Potential": "KickAnchored", "AxisModel": "NO2", "Parameters": { "Sigma": 3.727, "Epsilon": 262.17, "Cutoff": 9.3175 } }"#,
        )
        .unwrap();
        assert_eq!(no2.params().axis, AxisProfile::no2());
        assert!((no2.anchor_offset() - 0.05589 * 3.727).abs() < 1e-12);
        let toy = anchor(
            r#"{ "Potential": "KickAnchored", "AxisModel": "D=4,B=3", "Parameters": { "Sigma": 3.727, "Epsilon": 262.17, "Cutoff": 9.3175, "AnchorOffset": 0.001 } }"#,
        )
        .unwrap();
        assert_eq!(toy.params().axis, AxisProfile::toy(4.0, 3.0).unwrap());
        assert_eq!(toy.anchor_offset(), 0.001);
        let knots = serde_json::to_string(&AxisProfile::no2().knots.to_vec()).unwrap();
        let custom = anchor(&format!(
            r#"{{ "Potential": "KickAnchored", "AxisKnots": {knots}, "Parameters": {{ "Sigma": 3.727, "Epsilon": 262.17, "Cutoff": 9.3175, "AnchorOffset": 0.2083 }} }}"#
        ))
        .unwrap();
        assert_eq!(custom.params().axis, AxisProfile::no2());
        let error = |json: &str| anchor(json).unwrap_err();
        let base = r#""Parameters": { "Sigma": 3.727, "Epsilon": 262.17, "Cutoff": 9.3175 }"#;
        assert!(
            error(&format!(r#"{{ "Potential": "KickAnchored", {base} }}"#))
                .contains("exactly one of AxisModel")
        );
        assert!(
            error(&format!(
                r#"{{ "Potential": "KickAnchored", "AxisModel": "D=4.2,B=3", {base} }}"#
            ))
            .contains("No tabulated toy model")
        );
        assert!(
            error(&format!(
                r#"{{ "Potential": "KickAnchored", "AxisKnots": [[1.0, -1.0, 1.0]], {base} }}"#
            ))
            .contains("AxisKnots needs 97 knots")
        );
        assert!(
            error(&format!(
                r#"{{ "Potential": "KickAnchored", "AxisKnots": {knots}, {base} }}"#
            ))
            .contains("needs the parameter AnchorOffset")
        );
    }

    #[test]
    fn patchy_lj_takes_a_tabulated_model_or_its_parameters() {
        let base = r#""Sigma": 3.727, "Epsilon": 262.17, "Cutoff": 9.3175"#;
        let rod = |json: &str| parse(json).to_rod();
        let toy = rod(&format!(
            r#"{{ "Potential": "PatchyLJ", "PatchModel": "D=4,B=3", "Parameters": {{ {base} }} }}"#
        ))
        .unwrap();
        let want = PatchyLj::toy(4.0, 3.0).unwrap();
        let mut got = *toy.patchy_lj().unwrap().params();
        assert!((got.cutoff - want.params().cutoff).abs() < 1e-12);
        got.cutoff = want.params().cutoff;
        assert_eq!(got, *want.params());
        assert!((toy.bond_cutoff() - 0.9475 * 3.727).abs() < 1e-12);
        // The same by its parameters; a given one overrides the model.
        let m = want.params();
        let explicit = rod(&format!(
            r#"{{ "Potential": "patchylj", "Tail": "Shifted", "Parameters": {{ {base}, "BondEpsilon": {}, "BondDistance": {}, "BondWidth": {}, "PatchAngle": 25, "PatchWidth": 8 }} }}"#,
            m.bond_epsilon, m.bond_distance, m.bond_width
        ))
        .unwrap();
        let p = *explicit.patchy_lj().unwrap().params();
        assert_eq!(p.tail, AnchorTail::Shifted);
        assert_eq!(p.bond_epsilon, m.bond_epsilon);
        assert!((p.bond_cutoff - (m.bond_distance + m.bond_width)).abs() < 1e-12);
        let wider = rod(&format!(
            r#"{{ "Potential": "PatchyLJ", "PatchModel": "D=4,B=3", "Parameters": {{ {base}, "PatchAngle": 30 }} }}"#
        ))
        .unwrap();
        assert_eq!(wider.patchy_lj().unwrap().params().patch_angle, 30.0);
        let error = |json: &str| rod(json).unwrap_err();
        assert!(
            error(&format!(
                r#"{{ "Potential": "PatchyLJ", "Parameters": {{ {base} }} }}"#
            ))
            .contains("PatchyLJ needs the parameter BondDistance")
        );
        assert!(
            error(&format!(
                r#"{{ "Potential": "PatchyLJ", "PatchModel": "D=4,B=0", "Parameters": {{ {base} }} }}"#
            ))
            .contains("No tabulated patchy model")
        );
        assert!(
            error(&format!(
                r#"{{ "Potential": "PatchyLJ", "AxisModel": "NO2", "Parameters": {{ {base} }} }}"#
            ))
            .contains("does not take AxisModel")
        );
        assert!(
            error(&format!(
                r#"{{ "Potential": "PatchyLJ", "Parameters": {{ {base}, "AnchorOffset": 0.1 }} }}"#
            ))
            .contains("does not take the parameter AnchorOffset")
        );
        assert!(
            parse(&format!(
                r#"{{ "Potential": "PatchyLJ", "PatchModel": "D=4,B=3", "Parameters": {{ {base} }} }}"#
            ))
            .to_force_field()
            .unwrap_err()
            .contains("its component needs Sites")
        );
        assert!(
            parse(r#"{ "Potential": "LennardJones", "PatchModel": "D=4,B=3" }"#)
                .to_force_field()
                .unwrap_err()
                .contains("does not take PatchModel")
        );
    }
}
