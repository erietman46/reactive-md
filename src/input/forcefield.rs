//! The `ForceField` of a component in `input.json` and its conversion
//! to the [`ForceField`] of the simulation.

use crate::potentials::ForceField;
use serde::Deserialize;

/// The parameters of a pair potential. All fields are optional and
/// default to the pure Lennard-Jones fluid of the FORTRAN code:
/// epsilon = 1 K, sigma = 1 Angstrom, cut-off 2.5 Angstrom.
#[derive(Deserialize, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "PascalCase", default)]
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

/// The pair potential of a component: Lennard-Jones (the default) or
/// Wang-Frenkel, each with its [`PotentialParams`]. The potential is
/// selected with the `Potential` key:
///
/// ```json
/// "ForceField": {
///     "Potential": "LennardJones",
///     "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5
/// }
/// ```
#[derive(Deserialize, Debug, Clone, Copy, PartialEq)]
#[serde(tag = "Potential")]
pub enum ForceFieldInput {
    /// The 12-6 Lennard-Jones potential, shifted at the cut-off.
    LennardJones(PotentialParams),
    /// The Wang-Frenkel potential (finite ranged, no shift needed; the
    /// cut-off must be larger than sigma).
    WangFrenkel(PotentialParams),
}

impl Default for ForceFieldInput {
    fn default() -> ForceFieldInput {
        ForceFieldInput::LennardJones(PotentialParams::default())
    }
}

impl From<ForceFieldInput> for ForceField {
    fn from(ff: ForceFieldInput) -> ForceField {
        let params = match ff {
            ForceFieldInput::LennardJones(p) => p,
            ForceFieldInput::WangFrenkel(p) => p,
        };
        match ff {
            ForceFieldInput::LennardJones(_) => {
                ForceField::lennard_jones(params.epsilon, params.sigma, params.cutoff)
            }
            ForceFieldInput::WangFrenkel(_) => {
                ForceField::wang_frenkel(params.epsilon, params.sigma, params.cutoff)
            }
        }
    }
}
