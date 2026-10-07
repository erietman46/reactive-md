//! The kind of simulation and the statistical-mechanical ensemble of
//! `input.json` (`"SimulationType"`, `"Ensemble"`).

use serde::Deserialize;

/// The kind of simulation; the field exists for RASPA3-style inputs, and
/// only Monte Carlo is implemented.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimulationType {
    #[serde(rename = "MonteCarlo")]
    MonteCarlo,
}

/// The statistical-mechanical ensemble: how many boxes are simulated and
/// which trial moves run (every move is accepted or rejected with the
/// Metropolis test at the systems' `ExternalTemperature`).
// Named `EnsembleKind` because `Ensemble` is the simulation state struct
// in `crate::system`.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnsembleKind {
    /// One box of fixed volume: particle translations only.
    #[serde(rename = "NVT")]
    Nvt,
    /// One box coupled to a pressure bath: particle translations plus
    /// volume moves that drive the box towards `ExternalPressure`.
    #[serde(rename = "NPT")]
    Npt,
    /// The grand-canonical ensemble: particle translations plus
    /// insertions and removals that drive the particle count towards
    /// the fugacity. Only with the cargo feature `muvt` (without it an
    /// input with "Ensemble": "MuVT" is rejected).
    #[cfg(feature = "muvt")]
    #[serde(rename = "MuVT")]
    Muvt,
    /// Two boxes sharing a fixed total volume: particle translations
    /// in both, particle swaps between them, and volume moves that
    /// redistribute the total volume between them.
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

    /// Whether this is the two-box Gibbs ensemble.
    pub fn is_gibbs(self) -> bool {
        self == EnsembleKind::Gibbs
    }

    /// Number of simulation boxes: 2 for the Gibbs ensemble, 1 otherwise.
    pub(super) fn number_of_systems(self) -> usize {
        match self {
            EnsembleKind::Gibbs => 2,
            _ => 1,
        }
    }
}
