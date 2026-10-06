//! The kind of simulation and the statistical-mechanical ensemble of
//! `input.json` (`"SimulationType"`, `"Ensemble"`).

use serde::Deserialize;

/// The kind of simulation; like RASPA3's `"SimulationType"`.
/// Only Monte Carlo is implemented by this code.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimulationType {
    #[serde(rename = "MonteCarlo")]
    MonteCarlo,
}

/// The statistical-mechanical ensemble (FORTRAN `Iensemble`: 1 = Nvt,
/// 2 = Npt, 3 = Muvt, 4 = Gibbs). Named `EnsembleKind` because `Ensemble`
/// is the simulation state struct in `crate::system`.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnsembleKind {
    #[serde(rename = "NVT")]
    Nvt,
    #[serde(rename = "NPT")]
    Npt,
    /// The grand-canonical ensemble; only with the cargo feature `muvt`
    /// (without it an input with "Ensemble": "MuVT" is rejected).
    #[cfg(feature = "muvt")]
    #[serde(rename = "MuVT")]
    Muvt,
    Gibbs,
}

impl EnsembleKind {
    /// The FORTRAN `Iensemble` code, used by the sampling routines.
    pub fn id(self) -> usize {
        match self {
            EnsembleKind::Nvt => 1,
            EnsembleKind::Npt => 2,
            #[cfg(feature = "muvt")]
            EnsembleKind::Muvt => 3,
            EnsembleKind::Gibbs => 4,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            EnsembleKind::Nvt => "NVT",
            EnsembleKind::Npt => "NPT",
            #[cfg(feature = "muvt")]
            EnsembleKind::Muvt => "MuVT",
            EnsembleKind::Gibbs => "Gibbs",
        }
    }

    /// Whether this is the grand-canonical ensemble (always false without
    /// the cargo feature `muvt`).
    pub fn is_muvt(self) -> bool {
        #[cfg(feature = "muvt")]
        return self == EnsembleKind::Muvt;
        #[cfg(not(feature = "muvt"))]
        false
    }

    /// Number of simulation boxes: 2 for the Gibbs ensemble, 1 otherwise.
    pub(super) fn number_of_systems(self) -> usize {
        match self {
            EnsembleKind::Gibbs => 2,
            _ => 1,
        }
    }
}
