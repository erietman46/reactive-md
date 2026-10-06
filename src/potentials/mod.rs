//! The pair force fields of the particles, each potential in its own
//! module ([`lennardjones`], [`wangfrenkel`], [`kick`]) so further
//! potentials can be added the same way:
//!
//! - [`ForceField`]: the force field every particle carries - an enum
//!   over the implemented potentials, dispatching to the implementation
//!   modules;
//! - [`PairPotential`]: the precomputed pair kernel of two species, the
//!   plain-arithmetic form the hot loops of `epart`/`etot` evaluate.
//!
//! Every particle carries its own settings (see
//! [`crate::system::Particle`]), so the systems can in principle hold
//! particles with different force fields; pair parameters follow the
//! Lorentz-Berthelot combining rules (see [`ForceField::combine`]). The
//! default is the pure Lennard-Jones fluid of the FORTRAN code.
//!
//! Units are the RASPA3 unit system (see [`crate::units`]): `epsilon`
//! in Kelvin, `sigma` and the cut-off radius in Angstrom.

pub mod kick;
pub mod lennardjones;
pub mod wangfrenkel;

pub use kick::{Kick, KickBond};
pub use lennardjones::LennardJones;
pub use wangfrenkel::WangFrenkel;

use crate::system::Component;

/// The force field of a particle: the pair potential with its parameters.
/// Every particle carries its own settings (see
/// [`crate::system::Particle`]); pair parameters follow the
/// Lorentz-Berthelot combining rules (see [`ForceField::combine`]). The
/// default is the pure Lennard-Jones fluid of the FORTRAN code.
#[derive(Debug, Clone, PartialEq)]
pub enum ForceField {
    /// The 12-6 Lennard-Jones potential, shifted at the cut-off.
    LennardJones(LennardJones),
    /// The Wang-Frenkel potential (see [`WangFrenkel`]).
    WangFrenkel(WangFrenkel),
    /// The Kick bond-barrier-dispersion potential with its coordination
    /// penalty (KickMorse / KickWF, see [`Kick`]); single component only.
    /// Boxed: every particle carries its force field, and the Kick
    /// parameters would otherwise enlarge every particle of every run.
    Kick(Box<Kick>),
}

impl Default for ForceField {
    /// The pure 1-1 Lennard-Jones fluid of the FORTRAN code.
    fn default() -> ForceField {
        ForceField::LennardJones(LennardJones::default())
    }
}

impl ForceField {
    /// A Lennard-Jones force field with the given `epsilon` (Kelvin),
    /// `sigma` (Angstrom) and cut-off radius (Angstrom).
    pub fn lennard_jones(epsilon: f64, sigma: f64, cutoff: f64) -> ForceField {
        ForceField::LennardJones(LennardJones::new(epsilon, sigma, cutoff))
    }

    /// A Wang-Frenkel force field with the given `epsilon` (Kelvin),
    /// `sigma` (Angstrom) and cut-off radius (Angstrom).
    pub fn wang_frenkel(epsilon: f64, sigma: f64, cutoff: f64) -> ForceField {
        ForceField::WangFrenkel(WangFrenkel::new(epsilon, sigma, cutoff))
    }

    /// The well depth `epsilon` in Kelvin (Kick: the bond-well depth).
    pub fn epsilon(&self) -> f64 {
        match self {
            ForceField::LennardJones(lj) => lj.epsilon,
            ForceField::WangFrenkel(wf) => wf.epsilon,
            ForceField::Kick(k) => k.bond_depth,
        }
    }

    /// The size parameter `sigma` in Angstrom (Kick: the bond length).
    pub fn sigma(&self) -> f64 {
        match self {
            ForceField::LennardJones(lj) => lj.sigma,
            ForceField::WangFrenkel(wf) => wf.sigma,
            ForceField::Kick(k) => k.bond_distance,
        }
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        match self {
            ForceField::LennardJones(lj) => lj.cutoff,
            ForceField::WangFrenkel(wf) => wf.cutoff,
            ForceField::Kick(k) => k.cutoff(),
        }
    }

    /// The pair force field of two particles, with the Lorentz-Berthelot
    /// combining rules: `epsilon_ij = sqrt(epsilon_i * epsilon_j)`,
    /// `sigma_ij = (sigma_i + sigma_j)/2` and the smaller of the two
    /// cut-off radii. Mixing particles with different potential types is
    /// not supported (the simulation is single-component).
    pub fn combine(a: &ForceField, b: &ForceField) -> ForceField {
        match (a, b) {
            (ForceField::LennardJones(x), ForceField::LennardJones(y)) => {
                ForceField::LennardJones(LennardJones::combine(x, y))
            }
            (ForceField::WangFrenkel(x), ForceField::WangFrenkel(y)) => {
                ForceField::WangFrenkel(WangFrenkel {
                    epsilon: (x.epsilon * y.epsilon).sqrt(),
                    sigma: 0.5 * (x.sigma + y.sigma),
                    cutoff: x.cutoff.min(y.cutoff),
                })
            }
            // A Kick component is only simulated on its own (validated
            // in the input), so it only meets itself.
            (ForceField::Kick(x), ForceField::Kick(y)) if x == y => ForceField::Kick(x.clone()),
            _ => panic!(
                "Mixing different potentials (or two different Kick potentials) is not supported !!!"
            ),
        }
    }

    /// The pair energy and virial (vir, upot) in Kelvin at the squared
    /// distance `r2` (Angstrom^2). The virial is `-r dU/dr`.
    /// Returns `(0.0, 0.0)` beyond the cut-off.
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        match self {
            ForceField::LennardJones(lj) => {
                let rcutsq = lj.cutoff * lj.cutoff;
                if r2 < rcutsq {
                    let ecut = lj.cutoff_energy();
                    let sr2 = lj.sigma * lj.sigma / r2; // (sigma/r)^2
                    let sr6 = sr2 * sr2 * sr2; // (sigma/r)^6
                    (
                        48.0 * lj.epsilon * sr6 * (sr6 - 0.5),
                        4.0 * lj.epsilon * sr6 * (sr6 - 1.0) - ecut,
                    )
                } else {
                    (0.0, 0.0)
                }
            }
            ForceField::WangFrenkel(wf) => wf.energy_virial(r2),
            ForceField::Kick(k) => k.energy_virial(r2),
        }
    }
}

/// The precomputed pair kernel of two species: the combined pair
/// potential with all derived constants folded in, so the pair loop of
/// `epart`/`etot` is plain arithmetic.
///
/// Built once per (species, species) combination by [`PairPotential::table`]
/// from the components' force fields (Lorentz-Berthelot mixing); the hot
/// loops used to recompute the mixing rules and the cut-off shift
/// (`powi(6)`/`powi(3)`) for *every* pair interaction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PairPotential {
    /// The 12-6 Lennard-Jones potential, shifted at the cut-off:
    /// `U(r) = 4 eps ((s/r)^12 - (s/r)^6) - ecut` for `r^2 < rcutsq`.
    LennardJones {
        /// Well depth `epsilon` in Kelvin.
        epsilon: f64,
        /// `sigma^2` in Angstrom^2.
        sigma2: f64,
        /// Cut-off radius squared in Angstrom^2.
        rcutsq: f64,
        /// The shifted potential at the cut-off (`Ecut`).
        ecut: f64,
    },
    /// The Wang-Frenkel potential (see [`WangFrenkel`]):
    /// `U(r) = eps alpha ((s/r)^2 - 1)((rc/r)^2 - 1)^2` for
    /// `r^2 < rcutsq`; no shift is needed (it vanishes at the cut-off).
    WangFrenkel {
        /// Well depth `epsilon` in Kelvin.
        epsilon: f64,
        /// The normalization constant `alpha` (see [`WangFrenkel::alpha`]).
        alpha: f64,
        /// `sigma^2` in Angstrom^2.
        sigma2: f64,
        /// Cut-off radius squared in Angstrom^2.
        rcutsq: f64,
    },
    /// The Kick pair potential (see [`Kick`]); its coordination penalty
    /// is the many-body part in `crate::coordination`.
    Kick(Kick),
}

impl PairPotential {
    /// The precomputed kernel of a (combined) pair force field.
    pub fn of(ff: &ForceField) -> PairPotential {
        match ff {
            ForceField::LennardJones(lj) => PairPotential::LennardJones {
                epsilon: lj.epsilon,
                sigma2: lj.sigma * lj.sigma,
                rcutsq: lj.cutoff * lj.cutoff,
                ecut: lj.cutoff_energy(),
            },
            ForceField::WangFrenkel(wf) => PairPotential::WangFrenkel {
                epsilon: wf.epsilon,
                alpha: wf.alpha(),
                sigma2: wf.sigma * wf.sigma,
                rcutsq: wf.cutoff * wf.cutoff,
            },
            ForceField::Kick(k) => PairPotential::Kick(**k),
        }
    }

    /// The pair-potential table of a set of species: entry `(i, j)` is
    /// the kernel of species `i` and species `j`, combined with the
    /// Lorentz-Berthelot mixing rules. Mixing potential types
    /// (Lennard-Jones with Wang-Frenkel) is not supported.
    pub fn table(components: &[Component]) -> Vec<Vec<PairPotential>> {
        let mixed = |i: usize, j: usize| {
            PairPotential::of(&ForceField::combine(
                &components[i].force_field,
                &components[j].force_field,
            ))
        };
        (0..components.len())
            .map(|i| (0..components.len()).map(|j| mixed(i, j)).collect())
            .collect()
    }

    /// The pair energy and virial (vir, upot) in Kelvin at the squared
    /// distance `r2` (Angstrom^2). The virial is `-r dU/dr`.
    /// Returns `(0.0, 0.0)` beyond the cut-off.
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        match self {
            PairPotential::LennardJones {
                epsilon,
                sigma2,
                rcutsq,
                ecut,
            } => {
                if r2 < *rcutsq {
                    let sr2 = *sigma2 / r2; // (sigma/r)^2
                    let sr6 = sr2 * sr2 * sr2; // (sigma/r)^6
                    (
                        48.0 * *epsilon * sr6 * (sr6 - 0.5),
                        4.0 * *epsilon * sr6 * (sr6 - 1.0) - *ecut,
                    )
                } else {
                    (0.0, 0.0)
                }
            }
            PairPotential::WangFrenkel {
                epsilon,
                alpha,
                sigma2,
                rcutsq,
            } => {
                if r2 < *rcutsq {
                    let s2 = *sigma2 / r2; // (sigma/r)^2
                    let c2 = *rcutsq / r2; // (rcut/r)^2
                    let a = s2 - 1.0;
                    let b = c2 - 1.0;
                    let pref = *epsilon * *alpha;
                    (
                        pref * (2.0 * s2 * b * b + 4.0 * c2 * a * b),
                        pref * a * b * b,
                    )
                } else {
                    (0.0, 0.0)
                }
            }
            PairPotential::Kick(k) => k.energy_virial(r2),
        }
    }

    /// The cut-off radius of the kernel in Angstrom.
    pub fn cutoff(&self) -> f64 {
        match self {
            PairPotential::LennardJones { rcutsq, .. }
            | PairPotential::WangFrenkel { rcutsq, .. } => rcutsq.sqrt(),
            PairPotential::Kick(k) => k.cutoff(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_force_field_is_the_pure_lj_fluid() {
        let ff = ForceField::default();
        assert_eq!(ff, ForceField::lennard_jones(1.0, 1.0, 2.5));
    }

    #[test]
    fn combine_uses_lorentz_berthelot_rules() {
        let a = ForceField::lennard_jones(4.0, 1.0, 3.0);
        let b = ForceField::lennard_jones(9.0, 3.0, 2.5);
        let pair = ForceField::combine(&a, &b);
        assert_eq!(pair.epsilon(), 6.0);
        assert_eq!(pair.sigma(), 2.0);
        assert_eq!(pair.cutoff(), 2.5); // the smaller of the two
        // The rules are symmetric.
        assert_eq!(pair, ForceField::combine(&b, &a));
        // A particle with itself gives its own parameters back.
        let self_pair = ForceField::combine(&a, &a);
        assert_eq!(self_pair.epsilon(), a.epsilon());
        assert_eq!(self_pair.sigma(), a.sigma());
        assert_eq!(self_pair.cutoff(), a.cutoff());
    }

    #[test]
    fn wang_frenkel_combine_uses_lorentz_berthelot_rules() {
        let a = ForceField::wang_frenkel(4.0, 1.0, 3.0);
        let b = ForceField::wang_frenkel(9.0, 3.0, 2.5);
        let pair = ForceField::combine(&a, &b);
        assert_eq!(pair, ForceField::wang_frenkel(6.0, 2.0, 2.5));
        // Mixing potential types is rejected.
        let lj = ForceField::lennard_jones(1.0, 1.0, 2.5);
        let result = std::panic::catch_unwind(|| ForceField::combine(&a, &lj));
        assert!(result.is_err());
    }

    #[test]
    fn pair_potential_kernel_matches_the_reference_force_field() {
        // The precomputed kernel must be identical to the reference
        // ForceField::energy_virial for both potentials, inside the
        // cut-off and beyond it.
        for ff in [
            ForceField::lennard_jones(119.8, 3.405, 8.5),
            ForceField::wang_frenkel(119.8, 3.405, 6.0),
        ] {
            let kernel = PairPotential::of(&ff);
            for &r in &[0.9, 2.0, 3.405, 5.0, 6.0, 8.5, 9.0] {
                assert_eq!(
                    kernel.energy_virial(r * r),
                    ff.energy_virial(r * r),
                    "r = {r}"
                );
            }
            assert_eq!(kernel.cutoff(), ff.cutoff());
        }
    }

    #[test]
    fn pair_potential_table_combines_every_species_pair() {
        let components = [
            Component {
                name: "Ar".to_string(),
                mass: 39.948,
                force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
            },
            Component {
                name: "Xe".to_string(),
                mass: 131.29,
                force_field: ForceField::lennard_jones(229.0, 4.1, 9.0),
            },
        ];
        let table = PairPotential::table(&components);
        assert_eq!(table.len(), 2);
        assert_eq!(table[0].len(), 2);
        // The diagonal is the species with itself; the off-diagonal is
        // the Lorentz-Berthelot mix (and symmetric).
        assert_eq!(table[0][0], PairPotential::of(&components[0].force_field));
        assert_eq!(table[1][1], PairPotential::of(&components[1].force_field));
        assert_eq!(table[0][1], table[1][0]);
        let mixed = ForceField::combine(&components[0].force_field, &components[1].force_field);
        assert_eq!(table[0][1], PairPotential::of(&mixed));
        assert_eq!(table[0][1].cutoff(), 8.5); // the smaller cut-off
    }
}
