//! The enumerated values of `input.json`. Every one is matched without
//! regard to case, `-` and `_` (`"NVT"`, `"nvt"`, `"full-scan"`), and
//! printed and recorded under its canonical name.

/// Define a unit enum of the input: the canonical name of every variant,
/// `name()`, `Display`, a case-insensitive `Deserialize`, `Serialize` and
/// the JSON schema (the canonical names).
macro_rules! input_enum {
    ($(#[$meta:meta])* pub enum $name:ident {
        $($(#[$vmeta:meta])* $variant:ident = $text:literal,)+
    }) => {
        $(#[$meta])*
        #[derive(Debug, Clone, Copy, PartialEq, Eq, schemars::JsonSchema)]
        pub enum $name {
            $($(#[$vmeta])* #[schemars(rename = $text)] $variant,)+
        }

        impl $name {
            /// The canonical input name.
            pub fn name(self) -> &'static str {
                match self {
                    $($name::$variant => $text,)+
                }
            }
        }

        impl std::fmt::Display for $name {
            fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str(self.name())
            }
        }

        impl<'de> serde::Deserialize<'de> for $name {
            fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
                let text = String::deserialize(d)?;
                let key = |t: &str| t.to_ascii_lowercase().replace(['-', '_'], "");
                [$(($text, $name::$variant)),+]
                    .into_iter()
                    .find(|(t, _)| key(t) == key(&text))
                    .map(|(_, v)| v)
                    .ok_or_else(|| serde::de::Error::unknown_variant(&text, &[$($text),+]))
            }
        }

        impl serde::Serialize for $name {
            fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
                s.serialize_str(self.name())
            }
        }
    };
}

pub(crate) use input_enum;

input_enum! {
    /// The kind of simulation.
    pub enum SimulationType {
        /// Monte Carlo: every cycle is `max(20, N)` trial moves.
        MonteCarlo = "MonteCarlo",
        /// Molecular dynamics: every cycle is one time step of the
        /// integrator (`Ensemble`: NVE, or NVT with the SVR thermostat).
        MolecularDynamics = "MolecularDynamics",
    }
}

input_enum! {
    /// The statistical-mechanical ensemble: the number of boxes and the
    /// trial moves that run.
    pub enum EnsembleKind {
        /// One box of fixed volume: molecular dynamics at conserved
        /// energy; no Monte Carlo run.
        Nve = "NVE",
        /// One box of fixed volume: translations (MonteCarlo), or the
        /// SVR thermostat after every time step (MolecularDynamics).
        Nvt = "NVT",
        /// One box at `ExternalPressure`: translations and volume changes.
        Npt = "NPT",
        /// Two boxes of fixed total volume: translations, Gibbs volume
        /// changes and Gibbs swaps.
        Gibbs = "Gibbs",
    }
}

impl EnsembleKind {
    /// The number of boxes.
    pub fn number_of_systems(self) -> usize {
        if self == EnsembleKind::Gibbs { 2 } else { 1 }
    }

    /// Whether the volume of a box changes during the run.
    pub fn has_volume_moves(self) -> bool {
        matches!(self, EnsembleKind::Npt | EnsembleKind::Gibbs)
    }
}

input_enum! {
    /// Where the tabular outputs go: CSV files, `output.h5`, or both.
    #[derive(Default)]
    pub enum OutputFormat {
        /// CSV files (and the movie file) only.
        Csv = "CSV",
        /// `output.h5` only.
        Hdf5 = "HDF5",
        /// Both.
        #[default]
        Both = "Both",
    }
}

impl OutputFormat {
    /// Whether the CSV (and movie) files are written.
    pub fn csv(self) -> bool {
        self != OutputFormat::Hdf5
    }

    /// Whether `output.h5` is written.
    pub fn hdf5(self) -> bool {
        self != OutputFormat::Csv
    }
}

input_enum! {
    /// The pseudo-random number generator of the run.
    #[derive(Default)]
    pub enum RandomGenerator {
        /// The 32-bit Mersenne Twister: the stream of the FORTRAN code.
        #[default]
        Mt19937 = "MT19937",
        /// The 64-bit Mersenne Twister.
        Mt19937_64 = "MT19937_64",
        /// xoshiro256++ (Blackman and Vigna), seeded by SplitMix64.
        Xoshiro256PlusPlus = "Xoshiro256++",
        /// PCG64 (O'Neill's XSL-RR 128/64 LCG).
        Pcg64 = "PCG64",
    }
}

input_enum! {
    /// A pair potential.
    pub enum PotentialKind {
        /// Lennard-Jones.
        LennardJones = "LennardJones",
        /// Wang-Frenkel.
        WangFrenkel = "WangFrenkel",
        /// Morse.
        Morse = "Morse",
        /// Kick with a Morse bond well.
        KickMorse = "KickMorse",
        /// Kick with a Wang-Frenkel bond well.
        KickWf = "KickWF",
        /// Kick with an r^-12 core and quintic segments in r^2.
        KickQuintic = "KickQuintic",
    }
}

input_enum! {
    /// The gate of the Kick coordination penalty `P(n)`.
    pub enum PenaltyGateKind {
        /// `(n - 1)^2 (1 + tanh((n - 1)/delta))/2`.
        Tanh = "Tanh",
        /// `(n - 1)^2` times the quintic smoothstep of `(n - 1)/delta`.
        Smoothstep = "Smoothstep",
        /// `(n - 1)^3 / (n - 1 + delta)` above one neighbor.
        CubicHinge = "CubicHinge",
    }
}

input_enum! {
    /// The variable the Kick coordination switch is linear in.
    pub enum SwitchVariableKind {
        /// The distance `r`.
        R = "R",
        /// The squared distance `r^2` (no square root).
        R2 = "R2",
    }
}

impl From<PenaltyGateKind> for crate::coordination::PenaltyGate {
    fn from(kind: PenaltyGateKind) -> Self {
        match kind {
            PenaltyGateKind::Tanh => Self::Tanh,
            PenaltyGateKind::Smoothstep => Self::Smoothstep,
            PenaltyGateKind::CubicHinge => Self::CubicHinge,
        }
    }
}

impl From<crate::coordination::PenaltyGate> for PenaltyGateKind {
    fn from(gate: crate::coordination::PenaltyGate) -> Self {
        match gate {
            crate::coordination::PenaltyGate::Tanh => Self::Tanh,
            crate::coordination::PenaltyGate::Smoothstep => Self::Smoothstep,
            crate::coordination::PenaltyGate::CubicHinge => Self::CubicHinge,
        }
    }
}

impl From<SwitchVariableKind> for crate::coordination::SwitchVariable {
    fn from(kind: SwitchVariableKind) -> Self {
        match kind {
            SwitchVariableKind::R => Self::R,
            SwitchVariableKind::R2 => Self::R2,
        }
    }
}

impl From<crate::coordination::SwitchVariable> for SwitchVariableKind {
    fn from(variable: crate::coordination::SwitchVariable) -> Self {
        match variable {
            crate::coordination::SwitchVariable::R => Self::R,
            crate::coordination::SwitchVariable::R2 => Self::R2,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_match_without_regard_to_case_and_separators() {
        for text in ["NVT", "nvt", "Nvt"] {
            let kind: EnsembleKind = serde_json::from_str(&format!("\"{text}\"")).unwrap();
            assert_eq!(kind, EnsembleKind::Nvt);
        }
        let kind: PotentialKind = serde_json::from_str("\"kick-wf\"").unwrap();
        assert_eq!(kind, PotentialKind::KickWf);
        assert_eq!(kind.to_string(), "KickWF");
        assert_eq!(serde_json::to_string(&kind).unwrap(), "\"KickWF\"");
        let err = serde_json::from_str::<OutputFormat>("\"NetCDF\"").unwrap_err();
        assert!(
            err.to_string().contains("unknown variant `NetCDF`"),
            "{err}"
        );
    }
}

input_enum! {
    /// Where in the velocity-Verlet step a Müller-Plathe swap acts
    /// (`SwapPlacement`).
    pub enum SwapPlacement {
        /// After the step, as Müller-Plathe and LAMMPS: the shadow energy
        /// moves by `+h^2/12` of the swap's change of `Q`.
        End = "End",
        /// In the middle of the drift: `-h^2/24` of it, the drift of the
        /// end placement reversed and halved.
        Middle = "Middle",
        /// One swap in three at the end, two in the middle: the mean
        /// drift cancels.
        Staggered = "Staggered",
    }
}

impl SwapPlacement {
    /// Whether swap number `k` (0-based, of the stage) acts in the middle
    /// of the drift.
    pub fn in_middle(self, k: usize) -> bool {
        match self {
            SwapPlacement::End => false,
            SwapPlacement::Middle => true,
            SwapPlacement::Staggered => !k.is_multiple_of(3),
        }
    }
}

input_enum! {
    /// A box axis: the gradient direction of NEMD (`Nemd.GradientAxis`)
    /// or the momentum component Müller-Plathe exchanges
    /// (`MullerPlathe.MomentumComponent`).
    pub enum Axis {
        /// x.
        X = "x",
        /// y.
        Y = "y",
        /// z.
        Z = "z",
    }
}

impl Axis {
    /// The index of the axis in a position or velocity: 0, 1 or 2.
    pub fn index(self) -> usize {
        match self {
            Axis::X => 0,
            Axis::Y => 1,
            Axis::Z => 2,
        }
    }
}
