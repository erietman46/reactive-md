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
//! | `KickMorse`    | `BondDistance`, `BondDepth`, `BondBeta`, `BarrierSigma`, `BarrierHeight`, `BarrierCurvature` (optional), `Epsilon`, `Sigma`, `Cutoff`, `CoordinationStrength`, `SwitchCutoff`, `SwitchWidth`, `PenaltyWidth` |
//! | `KickWF`       | as `KickMorse`, with `BondCutoffRatio` in place of `BondBeta` |
//! | `KickQuintic`  | as `KickMorse`, without `BondBeta` and `BarrierCurvature` (its curvatures follow from the energies) |
//! | `Anchor`       | `Sigma`, `Epsilon`, `BondedSize`, `BondDepth`, `SizeSwitchLower`, `SizeSwitchUpper`, `DepthSwitchLower`, `DepthSwitchUpper`, `Cutoff` (beyond `2 a + max(SizeSwitchUpper, DepthSwitchUpper)`) |
//!
//! A parameter the potential does not take is an error. For the Kick
//! potentials `Epsilon`, `Sigma` and `Cutoff` are the Wang-Frenkel
//! dispersion well, `BarrierSigma` the position of the barrier top; the
//! coordination switch runs from 1 at `SwitchCutoff - SwitchWidth` to 0
//! at `SwitchCutoff`. Units: energies in Kelvin, distances in Angstrom,
//! `BondBeta` in 1/Angstrom, `BarrierCurvature` in K/Angstrom^2.
//!
//! Every Kick pair potential combines with every coordination penalty:
//! next to `Parameters`, the optional `PenaltyGate` (`Tanh`, the default,
//! `Smoothstep` or `CubicHinge`) and `SwitchVariable` (`R`, the default,
//! or `R2`) pick the gate of `P(n)` and the variable the switch is linear
//! in. A Kick potential with extra extrema or other questionable choices
//! is legal; [`ForceFieldInput::warnings`] lists them.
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
use crate::coordination::{CoordinationPenalty, PenaltyGate, SwitchVariable};
use crate::potentials::{
    Anchor, AnchorParams, AnchorTail, ForceField, Kick, KickBond, Morse, WangFrenkel,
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
    /// Kick: the gate of the coordination penalty `P(n)` (default `Tanh`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub penalty_gate: Option<PenaltyGate>,
    /// Kick: the variable the coordination switch is linear in (default
    /// `R`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub switch_variable: Option<SwitchVariable>,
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
            penalty_gate: None,
            switch_variable: None,
            tail: None,
        }
    }
}

/// The parameters of every potential; each potential takes its own
/// subset.
#[derive(Deserialize, Serialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Default)]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
pub struct Parameters {
    /// Well depth in Kelvin (Kick: of the dispersion well).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub epsilon: Option<f64>,
    /// Size in Angstrom: where the pair energy crosses zero.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sigma: Option<f64>,
    /// Cut-off radius in Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cutoff: Option<f64>,
    /// Kick: the bond length in Angstrom; Morse: the position of the
    /// minimum.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_distance: Option<f64>,
    /// Kick: the bond-well depth in Kelvin; Anchor: the depth `delta` of
    /// the pair when the patches meet.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_depth: Option<f64>,
    /// Morse, KickMorse: the Morse width in 1/Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_beta: Option<f64>,
    /// KickWF: cut-off over sigma of the Wang-Frenkel bond well.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_cutoff_ratio: Option<f64>,
    /// Kick: the position of the barrier top in Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub barrier_sigma: Option<f64>,
    /// Kick: the barrier height in Kelvin.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub barrier_height: Option<f64>,
    /// Kick: the curvature at the barrier top in K/Angstrom^2; absent:
    /// the middle of the range that keeps the barrier monotonic.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub barrier_curvature: Option<f64>,
    /// Kick: the coordination penalty strength in Kelvin.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coordination_strength: Option<f64>,
    /// Kick: where the coordination switch reaches zero, in Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub switch_cutoff: Option<f64>,
    /// Kick: the width of the coordination switch in Angstrom.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub switch_width: Option<f64>,
    /// Kick: the width of the coordination penalty.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub penalty_width: Option<f64>,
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
    fn named(&self) -> [(&'static str, Option<f64>); 19] {
        [
            ("Epsilon", self.epsilon),
            ("Sigma", self.sigma),
            ("Cutoff", self.cutoff),
            ("BondDistance", self.bond_distance),
            ("BondDepth", self.bond_depth),
            ("BondBeta", self.bond_beta),
            ("BondCutoffRatio", self.bond_cutoff_ratio),
            ("BarrierSigma", self.barrier_sigma),
            ("BarrierHeight", self.barrier_height),
            ("BarrierCurvature", self.barrier_curvature),
            ("CoordinationStrength", self.coordination_strength),
            ("SwitchCutoff", self.switch_cutoff),
            ("SwitchWidth", self.switch_width),
            ("PenaltyWidth", self.penalty_width),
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
    /// Whether this is one of the Kick potentials (single component only).
    pub fn is_kick(&self) -> bool {
        matches!(
            self.potential,
            PotentialKind::KickMorse | PotentialKind::KickWf | PotentialKind::KickQuintic
        )
    }

    /// The parameter names the potential takes.
    fn accepted(&self) -> &'static [&'static str] {
        match self.potential {
            PotentialKind::LennardJones | PotentialKind::WangFrenkel => {
                &["Epsilon", "Sigma", "Cutoff"]
            }
            PotentialKind::Morse => &["Epsilon", "BondDistance", "BondBeta", "Cutoff"],
            PotentialKind::KickMorse => &[
                "Epsilon",
                "Sigma",
                "Cutoff",
                "BondDistance",
                "BondDepth",
                "BondBeta",
                "BarrierSigma",
                "BarrierHeight",
                "BarrierCurvature",
                "CoordinationStrength",
                "SwitchCutoff",
                "SwitchWidth",
                "PenaltyWidth",
            ],
            PotentialKind::KickWf => &[
                "Epsilon",
                "Sigma",
                "Cutoff",
                "BondDistance",
                "BondDepth",
                "BondCutoffRatio",
                "BarrierSigma",
                "BarrierHeight",
                "BarrierCurvature",
                "CoordinationStrength",
                "SwitchCutoff",
                "SwitchWidth",
                "PenaltyWidth",
            ],
            PotentialKind::KickQuintic => &[
                "Epsilon",
                "Sigma",
                "Cutoff",
                "BondDistance",
                "BondDepth",
                "BarrierSigma",
                "BarrierHeight",
                "CoordinationStrength",
                "SwitchCutoff",
                "SwitchWidth",
                "PenaltyWidth",
            ],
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
    /// `PenaltyGate` or `SwitchVariable` only with the coordination
    /// penalty, a `Tail` only for Anchor, only the parameters of the
    /// potential, each a finite number.
    fn check_given(&self) -> Result<(), String> {
        let anchor = self.potential == PotentialKind::Anchor;
        for (name, given, what, takes) in [
            (
                "PenaltyGate",
                self.penalty_gate.is_some(),
                "has no coordination penalty",
                self.is_kick(),
            ),
            (
                "SwitchVariable",
                self.switch_variable.is_some(),
                "has no coordination penalty",
                self.is_kick(),
            ),
            (
                "Tail",
                self.tail.is_some(),
                "is no Anchor potential",
                anchor,
            ),
        ] {
            if given && !takes {
                return Err(format!(
                    "Error ForceField !!! {} {what} and does not take {name}",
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
    /// take, a missing one, a non-finite or non-positive value, a Kick
    /// potential that cannot be built (see `Kick::new`), a `PenaltyGate`
    /// or `SwitchVariable` for a potential without the coordination
    /// penalty, or the Anchor potential, which is not one of point
    /// particles ([`ForceFieldInput::to_anchor`]).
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
            PotentialKind::KickMorse | PotentialKind::KickWf | PotentialKind::KickQuintic => {
                let bond = match self.potential {
                    PotentialKind::KickMorse => KickBond::Morse {
                        beta: required("BondBeta", p.bond_beta)?,
                    },
                    PotentialKind::KickWf => KickBond::WangFrenkel {
                        cutoff_ratio: required("BondCutoffRatio", p.bond_cutoff_ratio)?,
                    },
                    _ => KickBond::Quintic,
                };
                let kick = Kick::new(
                    bond,
                    required("BondDistance", p.bond_distance)?,
                    required("BondDepth", p.bond_depth)?,
                    required("BarrierSigma", p.barrier_sigma)?,
                    required("BarrierHeight", p.barrier_height)?,
                    p.barrier_curvature,
                    WangFrenkel::new(
                        required("Epsilon", p.epsilon)?,
                        required("Sigma", p.sigma)?,
                        required("Cutoff", p.cutoff)?,
                    ),
                    CoordinationPenalty {
                        strength: required("CoordinationStrength", p.coordination_strength)?,
                        switch_cutoff: required("SwitchCutoff", p.switch_cutoff)?,
                        switch_width: required("SwitchWidth", p.switch_width)?,
                        penalty_width: required("PenaltyWidth", p.penalty_width)?,
                        gate: self.penalty_gate.unwrap_or_default(),
                        switch_variable: self.switch_variable.unwrap_or_default(),
                    },
                )?;
                Ok(ForceField::Kick(Box::new(kick)))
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

    /// The warnings of a legal force field that may not be what was
    /// meant (see `Kick::warnings`); none for the other potentials.
    pub fn warnings(ff: &ForceField) -> Vec<String> {
        match ff {
            ForceField::Kick(k) => k.warnings(),
            _ => Vec::new(),
        }
    }

    /// This input with every optional parameter filled in from `ff` (its
    /// force field): the defaults, the automatic barrier curvature and
    /// the gate and switch variable of a Kick potential.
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
            ForceField::Kick(k) => {
                if k.bond != KickBond::Quintic {
                    p.barrier_curvature = Some(k.barrier_curvature);
                }
                done.penalty_gate = Some(k.coordination.gate);
                done.switch_variable = Some(k.coordination.switch_variable);
            }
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

    /// The Kick parameters of the explorer page's defaults (Kelvin) without
    /// the bond-well shape.
    pub(crate) const KICK: &str = r#""BondDistance": 1.7, "BondDepth": 12027.22, "BarrierSigma": 2.6, "BarrierHeight": 1202.722, "Epsilon": 120.2722, "Sigma": 3.031088913245535, "Cutoff": 6.06217782649107, "CoordinationStrength": 5000.0, "SwitchCutoff": 2.8, "SwitchWidth": 1.0, "PenaltyWidth": 0.05"#;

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
        for (potential, bond, expected) in [
            (
                "KickMorse",
                r#""BondBeta": 2.5"#,
                KickBond::Morse { beta: 2.5 },
            ),
            (
                "KickWF",
                r#""BondCutoffRatio": 2.0"#,
                KickBond::WangFrenkel { cutoff_ratio: 2.0 },
            ),
        ] {
            let input = parse(&format!(
                r#"{{ "Potential": "{potential}", "Parameters": {{ {KICK}, {bond} }} }}"#
            ));
            let Ok(ForceField::Kick(kick)) = input.to_force_field() else {
                panic!("{potential}");
            };
            assert_eq!(kick.bond, expected);
            assert_eq!(kick.coordination.strength, 5000.0);
            assert!((kick.dispersion.r_min() - 3.5).abs() < 1e-12);
            // The completed input records the automatic curvature.
            let done = input.completed(&ForceField::Kick(kick.clone()));
            assert_eq!(
                done.parameters.barrier_curvature,
                Some(kick.barrier_curvature)
            );
        }
    }

    #[test]
    fn every_kick_pair_part_combines_with_every_coordination_penalty() {
        use crate::coordination::{PenaltyGate, SwitchVariable};
        for (potential, bond) in [
            ("KickMorse", r#", "BondBeta": 2.5"#),
            ("KickWF", r#", "BondCutoffRatio": 2.0"#),
            ("KickQuintic", ""),
        ] {
            for (gate, expected_gate) in [
                ("tanh", PenaltyGate::Tanh),
                ("Smoothstep", PenaltyGate::Smoothstep),
                ("cubic-hinge", PenaltyGate::CubicHinge),
            ] {
                for (variable, expected_variable) in
                    [("R", SwitchVariable::R), ("r2", SwitchVariable::R2)]
                {
                    let input = parse(&format!(
                        r#"{{ "Potential": "{potential}", "Parameters": {{ {KICK}{bond} }}, "PenaltyGate": "{gate}", "SwitchVariable": "{variable}" }}"#
                    ));
                    let Ok(ForceField::Kick(kick)) = input.to_force_field() else {
                        panic!("{potential} {gate} {variable}");
                    };
                    assert_eq!(kick.coordination.gate, expected_gate);
                    assert_eq!(kick.coordination.switch_variable, expected_variable);
                    assert_eq!(kick.bond == KickBond::Quintic, potential == "KickQuintic");
                    // The completed input records the choices under their
                    // canonical names (and the curvature, except KickQuintic's).
                    let done = input.completed(&ForceField::Kick(kick.clone()));
                    assert_eq!(done.penalty_gate, Some(expected_gate));
                    assert_eq!(done.switch_variable, Some(expected_variable));
                    assert_eq!(
                        done.parameters.barrier_curvature.is_some(),
                        potential != "KickQuintic"
                    );
                }
            }
        }
        // Without the keys: the tanh gate and the switch in r.
        let Ok(ForceField::Kick(kick)) = parse(&format!(
            r#"{{ "Potential": "KickQuintic", "Parameters": {{ {KICK} }} }}"#
        ))
        .to_force_field() else {
            panic!("KickQuintic");
        };
        assert_eq!(
            (kick.coordination.gate, kick.coordination.switch_variable),
            (PenaltyGate::Tanh, SwitchVariable::R)
        );
        assert_eq!(
            ForceFieldInput::warnings(&ForceField::Kick(kick)),
            Vec::<String>::new()
        );
    }

    #[test]
    fn wrong_missing_and_bad_parameters_are_rejected() {
        let error = |json: &str| parse(json).to_force_field().unwrap_err();
        assert!(
            error(&format!(
                r#"{{ "Potential": "KickWF", "Parameters": {{ {KICK}, "BondBeta": 2.5 }} }}"#
            ))
            .contains("KickWF does not take the parameter BondBeta")
        );
        assert!(
            error(r#"{ "Potential": "LennardJones", "Parameters": { "BondDepth": 1.0 } }"#)
                .contains("does not take the parameter BondDepth")
        );
        assert!(error(r#"{ "Potential": "KickMorse", "Parameters": { "BondDistance": 1.7, "BondBeta": 2.5 } }"#).contains("needs the parameter BondDepth"));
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
        // A curvature that bends a segment back is legal and warns.
        let Ok(ForceField::Kick(bent)) = parse(&format!(r#"{{ "Potential": "KickMorse", "Parameters": {{ {KICK}, "BondBeta": 2.5, "BarrierCurvature": 1.0e9 }} }}"#)).to_force_field() else {
            panic!("a bent Kick potential is legal");
        };
        assert!(bent.warnings().iter().any(|w| w.contains("non-monotonic")));
        assert!(error(r#"{ "Potential": "Morse", "Parameters": { "Epsilon": 1.0, "BondDistance": 3.8, "BondBeta": 1.6 } }"#).contains("Morse needs the parameter Cutoff"));
        assert!(error(r#"{ "Potential": "Morse", "Parameters": { "Epsilon": 1.0, "BondDistance": 3.8, "BondBeta": 1.6, "Cutoff": 9.0, "Sigma": 3.0 } }"#).contains("Morse does not take the parameter Sigma"));
        assert!(error(r#"{ "Potential": "Morse", "Parameters": { "Epsilon": 1.0, "BondDistance": 3.8, "BondBeta": 0.0, "Cutoff": 9.0 } }"#).contains("Error ForceField.BondBeta !!! Must be positive"));
        assert!(error(r#"{ "Potential": "Morse", "Parameters": { "Epsilon": 1.0, "BondDistance": 3.8, "BondBeta": 1.6, "Cutoff": 3.0 } }"#).contains("Cutoff must be larger than BondDistance"));
        // KickQuintic takes no curvature and no bond-well shape; only the
        // Kick potentials take a gate or a switch variable.
        assert!(
            error(&format!(
                r#"{{ "Potential": "KickQuintic", "Parameters": {{ {KICK}, "BarrierCurvature": 5.0 }} }}"#
            ))
            .contains("KickQuintic does not take the parameter BarrierCurvature")
        );
        assert!(
            error(&format!(
                r#"{{ "Potential": "KickQuintic", "Parameters": {{ {KICK}, "BondBeta": 2.5 }} }}"#
            ))
            .contains("KickQuintic does not take the parameter BondBeta")
        );
        assert!(
            error(r#"{ "Potential": "LennardJones", "PenaltyGate": "Smoothstep" }"#)
                .contains("LennardJones has no coordination penalty and does not take PenaltyGate")
        );
        assert!(
            error(r#"{ "Potential": "WangFrenkel", "SwitchVariable": "R2" }"#)
                .contains("does not take SwitchVariable")
        );
        assert!(
            serde_json::from_str::<ForceFieldInput>(
                r#"{ "Potential": "KickQuintic", "PenaltyGate": "Sigmoid" }"#
            )
            .is_err()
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
