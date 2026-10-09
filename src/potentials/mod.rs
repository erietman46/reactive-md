//! The pair potentials. Every potential has its own module with the same
//! layout: a parameter struct (what the input sets) whose `kernel()`
//! builds a precomputed kernel struct with
//! `energy_virial(r2) -> (vir, upot)` and `cutoff()`.
//!
//! - [`ForceField`]: the parameters of a species - an enum over the
//!   potentials;
//! - [`PairPotential`]: the kernel of a pair of species - an enum over
//!   the kernels, built once per species pair by [`PairPotential::table`]
//!   and evaluated by the hot loops.
//!
//! Pair parameters of two species follow the Lorentz-Berthelot combining
//! rules ([`ForceField::combine`]); different potential types do not mix.
//! Units are the RASPA3 unit system (see [`crate::units`]): energies in
//! Kelvin, lengths in Angstrom.

pub mod kick;
pub mod lennardjones;
pub mod wangfrenkel;

pub use kick::{Kick, KickBond, KickKernel};
pub use lennardjones::{LennardJones, LjKernel};
pub use wangfrenkel::{WangFrenkel, WfKernel};

use crate::system::Component;

/// The force field of a species: the pair potential with its parameters.
/// The default is the pure Lennard-Jones fluid of the FORTRAN code.
#[derive(Debug, Clone, PartialEq)]
pub enum ForceField {
    /// The 12-6 Lennard-Jones potential, shifted at the cut-off.
    LennardJones(LennardJones),
    /// The Wang-Frenkel potential.
    WangFrenkel(WangFrenkel),
    /// The Kick potential with its coordination penalty (KickMorse /
    /// KickWF); single component only. Boxed: it is much larger than the
    /// other variants.
    Kick(Box<Kick>),
}

impl Default for ForceField {
    fn default() -> ForceField {
        ForceField::LennardJones(LennardJones::default())
    }
}

impl ForceField {
    pub fn lennard_jones(epsilon: f64, sigma: f64, cutoff: f64) -> ForceField {
        ForceField::LennardJones(LennardJones::new(epsilon, sigma, cutoff))
    }

    pub fn wang_frenkel(epsilon: f64, sigma: f64, cutoff: f64) -> ForceField {
        ForceField::WangFrenkel(WangFrenkel::new(epsilon, sigma, cutoff))
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        match self {
            ForceField::LennardJones(lj) => lj.cutoff,
            ForceField::WangFrenkel(wf) => wf.cutoff,
            ForceField::Kick(k) => k.cutoff(),
        }
    }

    /// The precomputed pair kernel.
    pub fn kernel(&self) -> PairPotential {
        match self {
            ForceField::LennardJones(lj) => PairPotential::LennardJones(lj.kernel()),
            ForceField::WangFrenkel(wf) => PairPotential::WangFrenkel(wf.kernel()),
            ForceField::Kick(k) => PairPotential::Kick(Box::new(k.kernel())),
        }
    }

    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2`. Builds the kernel on every call: not for hot loops.
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        self.kernel().energy_virial(r2)
    }

    /// The potential name (the input's `Potential`) with its parameters
    /// `(name, value, unit)` under their input names and units: the
    /// summary of the stdout header and of `output.h5`.
    pub fn describe(&self) -> (&'static str, Vec<(&'static str, f64, &'static str)>) {
        let pair = |e: f64, s: f64, c: f64| {
            vec![("Epsilon", e, "K"), ("Sigma", s, "A"), ("Cutoff", c, "A")]
        };
        match self {
            ForceField::LennardJones(lj) => ("LennardJones", pair(lj.epsilon, lj.sigma, lj.cutoff)),
            ForceField::WangFrenkel(wf) => ("WangFrenkel", pair(wf.epsilon, wf.sigma, wf.cutoff)),
            ForceField::Kick(k) => {
                let (name, shape) = match k.bond {
                    KickBond::Morse { beta } => ("KickMorse", ("BondBeta", beta, "1/A")),
                    KickBond::WangFrenkel { cutoff_ratio } => {
                        ("KickWF", ("BondCutoffRatio", cutoff_ratio, ""))
                    }
                };
                let mut params = vec![
                    ("BondDistance", k.bond_distance, "A"),
                    ("BondDepth", k.bond_depth, "K"),
                    shape,
                    ("BarrierSigma", k.barrier_distance, "A"),
                    ("BarrierHeight", k.barrier_height, "K"),
                    ("BarrierCurvature", k.barrier_curvature, "K/A^2"),
                ];
                params.extend(pair(
                    k.dispersion.epsilon,
                    k.dispersion.sigma,
                    k.dispersion.cutoff,
                ));
                params.extend([
                    ("CoordinationStrength", k.coordination.lambda, "K"),
                    ("SwitchCutoff", k.coordination.cutoff, "A"),
                    ("SwitchWidth", k.coordination.width, "A"),
                    ("PenaltyWidth", k.coordination.delta, ""),
                ]);
                (name, params)
            }
        }
    }

    /// The pair force field of two species: Lorentz-Berthelot,
    /// `epsilon_ij = sqrt(epsilon_i epsilon_j)`, `sigma_ij = (sigma_i +
    /// sigma_j)/2` and the smaller of the two cut-off radii.
    ///
    /// # Panics
    ///
    /// If the two force fields are of different potential types, or two
    /// different Kick potentials.
    pub fn combine(a: &ForceField, b: &ForceField) -> ForceField {
        let mix = |e1: f64, s1: f64, c1: f64, e2: f64, s2: f64, c2: f64| {
            ((e1 * e2).sqrt(), f64::midpoint(s1, s2), c1.min(c2))
        };
        match (a, b) {
            (ForceField::LennardJones(x), ForceField::LennardJones(y)) => {
                let (e, s, c) = mix(x.epsilon, x.sigma, x.cutoff, y.epsilon, y.sigma, y.cutoff);
                ForceField::lennard_jones(e, s, c)
            }
            (ForceField::WangFrenkel(x), ForceField::WangFrenkel(y)) => {
                let (e, s, c) = mix(x.epsilon, x.sigma, x.cutoff, y.epsilon, y.sigma, y.cutoff);
                ForceField::wang_frenkel(e, s, c)
            }
            (ForceField::Kick(x), ForceField::Kick(y)) if x == y => ForceField::Kick(x.clone()),
            _ => panic!(
                "Error ForceField !!! Mixing different potentials (or two different Kick potentials) is not supported"
            ),
        }
    }
}

/// The precomputed pair kernel of two species, evaluated by the hot
/// loops.
#[derive(Debug, Clone, PartialEq)]
pub enum PairPotential {
    LennardJones(LjKernel),
    WangFrenkel(WfKernel),
    /// Boxed: keeps the table entries of the other kernels small.
    Kick(Box<KickKernel>),
}

impl PairPotential {
    /// The kernel table of a set of species: entry `(i, j)` is the
    /// kernel of species `i` with species `j` (Lorentz-Berthelot mixed).
    pub fn table(components: &[Component]) -> Vec<Vec<PairPotential>> {
        components
            .iter()
            .map(|a| {
                components
                    .iter()
                    .map(|b| ForceField::combine(&a.force_field, &b.force_field).kernel())
                    .collect()
            })
            .collect()
    }

    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2` (Angstrom^2); the virial is `-r dU/dr`. `(0, 0)` at
    /// and beyond the cut-off.
    #[inline]
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        match self {
            PairPotential::LennardJones(k) => k.energy_virial(r2),
            PairPotential::WangFrenkel(k) => k.energy_virial(r2),
            PairPotential::Kick(k) => k.energy_virial(r2),
        }
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        match self {
            PairPotential::LennardJones(k) => k.cutoff(),
            PairPotential::WangFrenkel(k) => k.cutoff(),
            PairPotential::Kick(k) => k.cutoff(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordination::CoordinationPenalty;

    #[test]
    fn combine_uses_lorentz_berthelot_rules() {
        for (ctor, a, b) in [
            (
                ForceField::lennard_jones as fn(f64, f64, f64) -> ForceField,
                ForceField::lennard_jones(4.0, 1.0, 3.0),
                ForceField::lennard_jones(9.0, 3.0, 2.5),
            ),
            (
                ForceField::wang_frenkel,
                ForceField::wang_frenkel(4.0, 1.0, 3.0),
                ForceField::wang_frenkel(9.0, 3.0, 2.5),
            ),
        ] {
            let pair = ForceField::combine(&a, &b);
            assert_eq!(pair, ctor(6.0, 2.0, 2.5));
            assert_eq!(pair, ForceField::combine(&b, &a));
            assert_eq!(ForceField::combine(&a, &a), a);
        }
        // Mixing potential types is rejected.
        let lj = ForceField::default();
        let wf = ForceField::wang_frenkel(1.0, 1.0, 2.5);
        assert!(std::panic::catch_unwind(|| ForceField::combine(&wf, &lj)).is_err());
    }

    #[test]
    fn the_table_holds_every_species_pair() {
        let component = |name: &str, ff| Component {
            name: name.to_string(),
            mass: 1.0,
            force_field: ff,
            fugacity: 0.0,
        };
        let components = [
            component("Ar", ForceField::lennard_jones(119.8, 3.405, 8.5)),
            component("Xe", ForceField::lennard_jones(229.0, 4.1, 9.0)),
        ];
        let table = PairPotential::table(&components);
        assert_eq!(table[0][0], components[0].force_field.kernel());
        assert_eq!(table[1][1], components[1].force_field.kernel());
        assert_eq!(table[0][1], table[1][0]);
        let mixed = ForceField::combine(&components[0].force_field, &components[1].force_field);
        assert_eq!(table[0][1], mixed.kernel());
        assert_eq!(table[0][1].cutoff(), 8.5);
    }

    #[test]
    fn describe_reports_the_input_names_and_values() {
        let param = |ff: &ForceField, name: &str| {
            ff.describe()
                .1
                .iter()
                .find(|p| p.0 == name)
                .unwrap_or_else(|| panic!("no parameter {name}"))
                .1
        };
        let lj = ForceField::lennard_jones(119.8, 3.405, 8.5);
        assert_eq!(lj.describe().0, "LennardJones");
        assert_eq!(param(&lj, "Sigma"), 3.405);
        let wf = ForceField::wang_frenkel(50.0, 3.0, 8.0);
        assert_eq!(wf.describe().0, "WangFrenkel");
        assert_eq!(param(&wf, "Epsilon"), 50.0);

        let pen = CoordinationPenalty {
            lambda: 200.0,
            cutoff: 2.2,
            width: 0.3,
            delta: 0.5,
        };
        for (bond, name, key, value) in [
            (KickBond::Morse { beta: 1.5 }, "KickMorse", "BondBeta", 1.5),
            (
                KickBond::WangFrenkel { cutoff_ratio: 1.8 },
                "KickWF",
                "BondCutoffRatio",
                1.8,
            ),
        ] {
            let kick = Kick::new(
                bond,
                1.7,
                120.0,
                2.6,
                1500.0,
                None,
                WangFrenkel::new(44.0, 3.0, 7.0),
                pen,
            )
            .unwrap();
            let ff = ForceField::Kick(Box::new(kick));
            assert_eq!(ff.describe().0, name);
            assert_eq!(param(&ff, key), value);
            for (key, value) in [
                ("BondDistance", 1.7),
                ("BondDepth", 120.0),
                ("BarrierSigma", 2.6),
                ("BarrierHeight", 1500.0),
                ("Epsilon", 44.0),
                ("Sigma", 3.0),
                ("Cutoff", 7.0),
                ("CoordinationStrength", 200.0),
                ("SwitchCutoff", 2.2),
                ("SwitchWidth", 0.3),
                ("PenaltyWidth", 0.5),
            ] {
                assert_eq!(param(&ff, key), value, "{name} {key}");
            }
            assert!(param(&ff, "BarrierCurvature") > 0.0);
        }
    }
}
