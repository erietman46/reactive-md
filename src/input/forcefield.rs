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
//! | `PatchyLJ` | `Sigma`, `Epsilon`, `Cutoff`; with `PatchModel` nothing more, else `BondEpsilon`, `BondDistance`, `BarrierDistance`, `BarrierEnergy`, `PatchAngle`, `PatchWidth` (degrees); optional `BondCutoff` |
//!
//! A parameter the potential does not take is an error. Units: energies
//! in Kelvin, distances in Angstrom, `BondBeta` in 1/Angstrom.
//!
//! `PatchyLJ` (`crate::potentials::patchy_lj`) is the pair potential of
//! the patchy monomers, and only theirs: its component needs `Monomer`,
//! and `Monomer` needs it ([`ForceFieldInput::to_patchy_lj`]). It is a
//! Lennard-Jones core (`Sigma`, `Epsilon`, `Cutoff`) of the monomer
//! centres with one angular patch about the orientation of each and a
//! C2 double-well bond. Its bond is given by `"PatchModel": "W1=-3,DW=7"`,
//! one of the 16 single-bond models of Table 2 of the note (`w_1` = -2,
//! -3, -4, -10 and `Delta W` = 6.5, 7, 8, 9 in `k_B T` at `k_B T =
//! epsilon`; reduced, scaled by `Sigma` and `Epsilon`; the bond criterion
//! its PMF barrier top), or by the parameters `BondEpsilon` `epsilon_b`
//! (Kelvin), `BondDistance` `r_b` and `BarrierDistance` `r_h` (Angstrom),
//! `BarrierEnergy` `u_h` (Kelvin, may be negative), `PatchAngle`
//! `theta_max` and `PatchWidth` `dtheta` (degrees), with the bond
//! criterion `BondCutoff` (default `r_h`). Given parameters override
//! those of the model.
//!
//! The moment of inertia of a monomer is `Monomer.MomentOfInertia`
//! (mechanics only). The optional `Tail` (`Shifted`, the default, as in
//! the models, `ShiftedForce` or `Truncated`) treats the cut-off of the
//! centre distance.

use super::enums::PotentialKind;
use crate::potentials::{
    CoreTail, ForceField, Morse, PatchyLj, PatchyLjParams, PatchyModel, WangFrenkel,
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
    /// PatchyLJ: the treatment of the core at the cut-off (default
    /// `Shifted`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tail: Option<CoreTail>,
    /// PatchyLJ: the tabulated single-bond model `W1=<w_1>,DW=<Delta W>`
    /// (Table 2 of the note, e.g. `W1=-3,DW=7`).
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
    /// PatchyLJ: the bond depth `epsilon_b` in Kelvin.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_epsilon: Option<f64>,
    /// PatchyLJ: the position `r_h` of the bond barrier in Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub barrier_distance: Option<f64>,
    /// PatchyLJ: the energy `u_h` of the bond barrier in Kelvin.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub barrier_energy: Option<f64>,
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
            ("BondEpsilon", self.bond_epsilon),
            ("BarrierDistance", self.barrier_distance),
            ("BarrierEnergy", self.barrier_energy),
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
            PotentialKind::PatchyLj => &[
                "Sigma",
                "Epsilon",
                "Cutoff",
                "BondEpsilon",
                "BondDistance",
                "BarrierDistance",
                "BarrierEnergy",
                "PatchAngle",
                "PatchWidth",
                "BondCutoff",
            ],
        }
    }

    /// Check what the input gives against what the potential takes: a
    /// `Tail` and a `PatchModel` only for PatchyLJ, only the parameters
    /// of the potential, each a finite number.
    fn check_given(&self) -> Result<(), String> {
        let patchy = self.potential == PotentialKind::PatchyLj;
        for (name, given) in [
            ("Tail", self.tail.is_some()),
            ("PatchModel", self.patch_model.is_some()),
        ] {
            if given && !patchy {
                return Err(format!(
                    "Error ForceField !!! {} is no PatchyLJ potential and does not take {name}",
                    self.potential
                ));
            }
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
    /// PatchyLJ potential, which is not one of point particles
    /// ([`ForceFieldInput::to_patchy_lj`]).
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
            PotentialKind::PatchyLj => Err(format!(
                "Error ForceField !!! {} is the pair potential of patchy monomers: its component needs Monomer",
                self.potential
            )),
        }
    }

    /// The PatchyLJ kernel of the patchy monomers. The `Tail` is
    /// `Shifted` unless given.
    ///
    /// # Errors
    ///
    /// `Error ForceField !!! ...`: a potential of point particles, a
    /// parameter PatchyLJ
    /// does not take, a missing one (`Sigma`, `Epsilon`, `Cutoff`, and the
    /// bond without `PatchModel`), a non-finite value, a non-positive
    /// `Sigma` or `Epsilon`; `Error PatchyLJ !!! ...` for an unknown
    /// `PatchModel` and the checks of `PatchyLj::new`.
    pub fn to_patchy_lj(&self) -> Result<PatchyLj, String> {
        if self.potential != PotentialKind::PatchyLj {
            return Err(format!(
                "Error ForceField !!! Patchy monomers (Monomer) need the PatchyLJ potential, not {}",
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
        let barrier_distance = pick("BarrierDistance", p.barrier_distance, |m| {
            m.barrier_distance
        })?;
        let bond_cutoff = p
            .bond_cutoff
            .or_else(|| model.as_ref().map(|m| m.bond_cutoff))
            .unwrap_or(barrier_distance);
        PatchyLj::new(PatchyLjParams {
            sigma,
            epsilon,
            bond_epsilon: pick("BondEpsilon", p.bond_epsilon, |m| m.bond_epsilon)?,
            bond_distance,
            barrier_distance,
            barrier_energy: pick("BarrierEnergy", p.barrier_energy, |m| m.barrier_energy)?,
            patch_angle: pick("PatchAngle", p.patch_angle, |m| m.patch_angle)?,
            patch_width: pick("PatchWidth", p.patch_width, |m| m.patch_width)?,
            bond_cutoff,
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
            error(r#"{ "Potential": "LennardJones", "Parameters": { "PatchAngle": 1.0 } }"#)
                .contains("does not take the parameter PatchAngle")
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
                .contains("LennardJones is no PatchyLJ potential and does not take Tail")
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
    fn patchy_lj_takes_a_tabulated_model_or_its_parameters() {
        let base = r#""Sigma": 3.727, "Epsilon": 262.17, "Cutoff": 9.3175"#;
        let patchy = |json: &str| parse(json).to_patchy_lj();
        let from_model = patchy(&format!(
            r#"{{ "Potential": "PatchyLJ", "PatchModel": "W1=-3,DW=7", "Parameters": {{ {base} }} }}"#
        ))
        .unwrap();
        let want = PatchyLj::model(-3.0, 7.0).unwrap();
        let mut got = *from_model.params();
        assert!((got.cutoff - want.params().cutoff).abs() < 1e-12);
        got.cutoff = want.params().cutoff;
        assert_eq!(got, *want.params());
        assert!((from_model.bond_cutoff() - 0.8366 * 3.727).abs() < 1e-12);
        assert_eq!(from_model.tail(), CoreTail::Shifted);
        // The same by its parameters; a given one overrides the model.
        let m = want.params();
        let explicit = patchy(&format!(
            r#"{{ "Potential": "patchylj", "Tail": "ShiftedForce", "Parameters": {{ {base}, "BondEpsilon": {}, "BondDistance": {}, "BarrierDistance": {}, "BarrierEnergy": {}, "PatchAngle": 25, "PatchWidth": 5 }} }}"#,
            m.bond_epsilon, m.bond_distance, m.barrier_distance, m.barrier_energy
        ))
        .unwrap();
        let p = *explicit.params();
        assert_eq!(p.tail, CoreTail::ShiftedForce);
        assert_eq!(p.bond_epsilon, m.bond_epsilon);
        assert_eq!(p.barrier_energy, m.barrier_energy);
        assert!((p.bond_cutoff - m.barrier_distance).abs() < 1e-12);
        let wider = patchy(&format!(
            r#"{{ "Potential": "PatchyLJ", "PatchModel": "W1=-3,DW=7", "Parameters": {{ {base}, "PatchAngle": 25 }} }}"#
        ))
        .unwrap();
        assert_eq!(wider.params().patch_angle, 25.0);
        let error = |json: &str| patchy(json).unwrap_err();
        assert!(
            error(&format!(
                r#"{{ "Potential": "PatchyLJ", "Parameters": {{ {base} }} }}"#
            ))
            .contains("PatchyLJ needs the parameter BondDistance")
        );
        assert!(
            error(&format!(
                r#"{{ "Potential": "PatchyLJ", "PatchModel": "W1=-3,DW=0", "Parameters": {{ {base} }} }}"#
            ))
            .contains("No tabulated patchy model")
        );
        assert!(
            error(&format!(
                r#"{{ "Potential": "PatchyLJ", "Parameters": {{ {base}, "BondBeta": 0.1 }} }}"#
            ))
            .contains("does not take the parameter BondBeta")
        );
        assert!(
            parse(r#"{ "Potential": "Morse" }"#)
                .to_patchy_lj()
                .unwrap_err()
                .contains("need the PatchyLJ potential, not Morse")
        );
        assert!(
            parse(&format!(
                r#"{{ "Potential": "PatchyLJ", "PatchModel": "W1=-3,DW=7", "Parameters": {{ {base} }} }}"#
            ))
            .to_force_field()
            .unwrap_err()
            .contains("its component needs Monomer")
        );
        assert!(
            parse(r#"{ "Potential": "LennardJones", "PatchModel": "W1=-3,DW=7" }"#)
                .to_force_field()
                .unwrap_err()
                .contains("does not take PatchModel")
        );
    }
}
