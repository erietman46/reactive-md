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
//! | `Anchor`       | `Sigma`, `Epsilon`, `BondedSize`, `BondDepth`, `SizeSwitchLower`, `SizeSwitchUpper`, `DepthSwitchLower`, `DepthSwitchUpper`, `Cutoff` (beyond `2 a + max(SizeSwitchUpper, DepthSwitchUpper)`) |
//!
//! A parameter the potential does not take is an error. Units: energies
//! in Kelvin, distances in Angstrom, `BondBeta` in 1/Angstrom.
//!
//! `Anchor` is the pair potential of the rigid two-site molecules
//! (`crate::potentials::anchor`), and only theirs: its component needs
//! `Sites`, and `Sites` need it. Its patch distance `a` is the
//! `Sites.CorePatchDistance` of the component, the one source of the
//! molecule's geometry ([`ForceFieldInput::to_anchor`]); `Sigma` and
//! `Epsilon` are the Lennard-Jones pair of separated patches,
//! `BondedSize` and `BondDepth` (`k0` and `delta`) the pair of met
//! patches, and the size and the depth switch from one to the other
//! between their `Lower` and `Upper` patch distances. Next to
//! `Parameters`, the optional `Tail` (`ShiftedForce`, the default,
//! `Shifted` or `Truncated`) treats the cut-off.

use super::enums::PotentialKind;
use crate::potentials::{Anchor, AnchorParams, AnchorTail, ForceField, Morse, WangFrenkel};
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
    /// Anchor: the treatment of the pair at the cut-off (default
    /// `ShiftedForce`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tail: Option<AnchorTail>,
}

impl Default for ForceFieldInput {
    /// The pure Lennard-Jones fluid of the FORTRAN code.
    fn default() -> ForceFieldInput {
        ForceFieldInput {
            potential: PotentialKind::LennardJones,
            parameters: Parameters::default(),
            tail: None,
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
    /// Morse: the position of the minimum in Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_distance: Option<f64>,
    /// Anchor: the depth `delta` in Kelvin of the pair when the patches
    /// meet.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_depth: Option<f64>,
    /// Morse: the width in 1/Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_beta: Option<f64>,
    /// Anchor: the size `k0` in Angstrom of the pair when the patches
    /// meet.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bonded_size: Option<f64>,
    /// Anchor: the patch distance in Angstrom where the size switch from
    /// `BondedSize` to `Sigma` starts.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub size_switch_lower: Option<f64>,
    /// Anchor: the patch distance in Angstrom where the size switch ends.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub size_switch_upper: Option<f64>,
    /// Anchor: the patch distance in Angstrom where the depth switch from
    /// `BondDepth` to `Epsilon` starts.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub depth_switch_lower: Option<f64>,
    /// Anchor: the patch distance in Angstrom where the depth switch ends.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub depth_switch_upper: Option<f64>,
}

impl Parameters {
    /// The parameters by input name.
    fn named(&self) -> [(&'static str, Option<f64>); 11] {
        [
            ("Epsilon", self.epsilon),
            ("Sigma", self.sigma),
            ("Cutoff", self.cutoff),
            ("BondDistance", self.bond_distance),
            ("BondDepth", self.bond_depth),
            ("BondBeta", self.bond_beta),
            ("BondedSize", self.bonded_size),
            ("SizeSwitchLower", self.size_switch_lower),
            ("SizeSwitchUpper", self.size_switch_upper),
            ("DepthSwitchLower", self.depth_switch_lower),
            ("DepthSwitchUpper", self.depth_switch_upper),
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
            PotentialKind::Anchor => &[
                "Sigma",
                "Epsilon",
                "BondedSize",
                "BondDepth",
                "SizeSwitchLower",
                "SizeSwitchUpper",
                "DepthSwitchLower",
                "DepthSwitchUpper",
                "Cutoff",
            ],
        }
    }

    /// Check what the input gives against what the potential takes: a
    /// `Tail` only for Anchor, only the parameters of the potential, each
    /// a finite number.
    fn check_given(&self) -> Result<(), String> {
        if self.tail.is_some() && self.potential != PotentialKind::Anchor {
            return Err(format!(
                "Error ForceField !!! {} is no Anchor potential and does not take Tail",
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
    /// Anchor potential, which is not one of point particles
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
            PotentialKind::Anchor => Err(
                "Error ForceField !!! Anchor is the pair potential of rigid molecules: its component needs Sites"
                    .to_string(),
            ),
        }
    }

    /// The anchor kernel of rigid molecules whose patch sits
    /// `patch_distance` Angstrom from the core: the
    /// `Sites.CorePatchDistance` of the component, the one source of the
    /// patch distance `a`. The `Tail` is `ShiftedForce` unless given.
    ///
    /// # Errors
    ///
    /// `Error ForceField !!! ...`: another potential, a parameter Anchor
    /// does not take, a missing one, a non-finite or non-positive value,
    /// a switch whose `Lower` end is negative or not below its `Upper`
    /// end, or a `Cutoff` not beyond `2 a + max(SizeSwitchUpper,
    /// DepthSwitchUpper)`, where the patches stop acting; `Error Anchor
    /// !!! ...` for a patch distance that is not positive (see
    /// `Anchor::new`).
    pub fn to_anchor(&self, patch_distance: f64) -> Result<Anchor, String> {
        if self.potential != PotentialKind::Anchor {
            return Err(format!(
                "Error ForceField !!! Rigid molecules (Sites) need the Anchor potential, not {}",
                self.potential
            ));
        }
        self.check_given()?;
        let p = &self.parameters;
        let params = AnchorParams {
            sigma: self.required("Sigma", p.sigma)?,
            epsilon: self.required("Epsilon", p.epsilon)?,
            a: patch_distance,
            k0: self.required("BondedSize", p.bonded_size)?,
            delta: self.required("BondDepth", p.bond_depth)?,
            s_lo: self.required("SizeSwitchLower", p.size_switch_lower)?,
            s_hi: self.required("SizeSwitchUpper", p.size_switch_upper)?,
            z_lo: self.required("DepthSwitchLower", p.depth_switch_lower)?,
            z_hi: self.required("DepthSwitchUpper", p.depth_switch_upper)?,
            cutoff: self.required("Cutoff", p.cutoff)?,
            tail: self.tail.unwrap_or_default(),
        };
        check_positive(&[
            ("Sigma", params.sigma),
            ("Epsilon", params.epsilon),
            ("BondedSize", params.k0),
            ("BondDepth", params.delta),
        ])?;
        for (switch, lower, upper) in [
            ("Size", params.s_lo, params.s_hi),
            ("Depth", params.z_lo, params.z_hi),
        ] {
            if lower < 0.0 || lower >= upper {
                return Err(format!(
                    "Error ForceField !!! Need 0 <= {switch}SwitchLower < {switch}SwitchUpper, not {lower} and {upper}"
                ));
            }
        }
        let plain = params.plain_lj_distance();
        if params.cutoff <= plain {
            return Err(format!(
                "Error ForceField !!! The Anchor Cutoff {} A must lie beyond 2 CorePatchDistance + max(SizeSwitchUpper, DepthSwitchUpper) = {plain} A, where the patches stop acting",
                params.cutoff
            ));
        }
        Anchor::new(params)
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
            error(r#"{ "Potential": "LennardJones", "Parameters": { "BondDepth": 1.0 } }"#)
                .contains("does not take the parameter BondDepth")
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
                .contains("LennardJones is no Anchor potential and does not take Tail")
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
}
