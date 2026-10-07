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

/// The Lorentz-Berthelot combining rules on `(epsilon, sigma, cutoff)`:
/// `epsilon_ij = sqrt(epsilon_i * epsilon_j)`, `sigma_ij = (sigma_i +
/// sigma_j)/2` and the smaller of the two cut-off radii.
fn lorentz_berthelot(a: (f64, f64, f64), b: (f64, f64, f64)) -> (f64, f64, f64) {
    ((a.0 * b.0).sqrt(), f64::midpoint(a.1, b.1), a.2.min(b.2))
}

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

    /// The name of the potential (the input's `Potential` key) with its
    /// full parameter list - the `Parameters` of the input, under their
    /// input names and in their input units: the complete summary the
    /// stdout header prints and the reproduction record of `output.h5`
    /// stores. A potential rebuilt from these numbers is exactly the
    /// simulated one (the derived values - the Wang-Frenkel wells and
    /// curvatures of a Kick potential - follow from its `new`).
    pub fn describe(&self) -> (String, Vec<(&'static str, f64, &'static str)>) {
        match self {
            ForceField::LennardJones(lj) => (
                "LennardJones".to_string(),
                vec![
                    ("Epsilon", lj.epsilon, "K"),
                    ("Sigma", lj.sigma, "A"),
                    ("Cutoff", lj.cutoff, "A"),
                ],
            ),
            ForceField::WangFrenkel(wf) => (
                "WangFrenkel".to_string(),
                vec![
                    ("Epsilon", wf.epsilon, "K"),
                    ("Sigma", wf.sigma, "A"),
                    ("Cutoff", wf.cutoff, "A"),
                ],
            ),
            ForceField::Kick(k) => {
                let mut params = vec![
                    ("BondDistance", k.bond_distance, "A"),
                    ("BondDepth", k.bond_depth, "K"),
                ];
                match k.bond {
                    kick::KickBond::Morse { beta } => params.push(("BondBeta", beta, "1/A")),
                    kick::KickBond::WangFrenkel { cutoff_ratio } => {
                        params.push(("BondCutoffRatio", cutoff_ratio, ""));
                    }
                }
                params.extend([
                    ("BarrierSigma", k.barrier_distance, "A"),
                    ("BarrierHeight", k.barrier_height, "K"),
                    ("BarrierCurvature", k.barrier_curvature, "K/A^2"),
                    ("Epsilon", k.dispersion_depth, "K"),
                    ("Sigma", k.dispersion_wf.sigma, "A"),
                    ("Cutoff", k.dispersion_wf.cutoff, "A"),
                    ("CoordinationStrength", k.coordination.lambda, "K"),
                    ("SwitchCutoff", k.coordination.cutoff, "A"),
                    ("SwitchWidth", k.coordination.width, "A"),
                    ("PenaltyWidth", k.coordination.delta, ""),
                ]);
                let name = match k.bond {
                    kick::KickBond::Morse { .. } => "KickMorse",
                    kick::KickBond::WangFrenkel { .. } => "KickWF",
                };
                (name.to_string(), params)
            }
        }
    }

    /// The pair force field of two particles, with the Lorentz-Berthelot
    /// combining rules: `epsilon_ij = sqrt(epsilon_i * epsilon_j)`,
    /// `sigma_ij = (sigma_i + sigma_j)/2` and the smaller of the two
    /// cut-off radii. Mixing particles with different potential types is
    /// not supported (the simulation is single-component).
    ///
    /// # Panics
    ///
    /// If the two force fields are of different potential types, or two
    /// Kick potentials with different parameters: mixing them is not
    /// supported.
    pub fn combine(a: &ForceField, b: &ForceField) -> ForceField {
        match (a, b) {
            (ForceField::LennardJones(x), ForceField::LennardJones(y)) => {
                let (e, s, c) = lorentz_berthelot(
                    (x.epsilon, x.sigma, x.cutoff),
                    (y.epsilon, y.sigma, y.cutoff),
                );
                ForceField::lennard_jones(e, s, c)
            }
            (ForceField::WangFrenkel(x), ForceField::WangFrenkel(y)) => {
                let (e, s, c) = lorentz_berthelot(
                    (x.epsilon, x.sigma, x.cutoff),
                    (y.epsilon, y.sigma, y.cutoff),
                );
                ForceField::wang_frenkel(e, s, c)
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
    /// Returns `(0.0, 0.0)` beyond the cut-off. Not for hot loops: it
    /// builds the pair kernel ([`PairPotential::of`]) on every call.
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        PairPotential::of(self).energy_virial(r2)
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
            } => LennardJones::kernel(*epsilon, *sigma2, *rcutsq, *ecut, r2),
            PairPotential::WangFrenkel {
                epsilon,
                alpha,
                sigma2,
                rcutsq,
            } => WangFrenkel::kernel(*epsilon, *alpha, *sigma2, *rcutsq, r2),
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
    use crate::coordination::CoordinationPenalty;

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
    fn pair_kernels_match_the_textbook_formulas() {
        // The kernels against the plain formulas: LJ shifted by its value
        // at the cut-off, WF unshifted; the virial is -r dU/dr.
        let (eps, sig) = (119.8, 3.405);
        let lj_u = |r: f64| 4.0 * eps * ((sig / r).powi(12) - (sig / r).powi(6));
        let lj_vir = |r: f64| 48.0 * eps * ((sig / r).powi(12) - 0.5 * (sig / r).powi(6));
        let wf = WangFrenkel::new(eps, sig, 6.0);
        let wf_u = |r: f64| {
            eps * wf.alpha() * ((sig / r).powi(2) - 1.0) * ((6.0 / r).powi(2) - 1.0).powi(2)
        };
        let lj = ForceField::lennard_jones(eps, sig, 8.5);
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * (1.0 + b.abs());
        for &r in &[0.9, 2.0, 3.405, 5.0, 5.9, 8.4] {
            let (vir, u) = lj.energy_virial(r * r);
            assert!(
                close(u, lj_u(r) - lj_u(8.5)) && close(vir, lj_vir(r)),
                "LJ at {r}"
            );
            if r < 6.0 {
                let (_, u) = ForceField::WangFrenkel(wf).energy_virial(r * r);
                assert!(close(u, wf_u(r)), "WF at {r}");
            }
        }
        // Zero at the cut-off and beyond.
        for &r2 in &[8.5 * 8.5, 81.0] {
            assert_eq!(lj.energy_virial(r2), (0.0, 0.0));
        }
        assert_eq!(ForceField::WangFrenkel(wf).energy_virial(36.0), (0.0, 0.0));
        assert_eq!(PairPotential::of(&lj).cutoff(), 8.5);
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

    /// The parameter of `params` named `name` (the input key).
    fn param(ff: &ForceField, name: &str) -> f64 {
        let (_, params) = ff.describe();
        let &(n, value, _) = params
            .iter()
            .find(|&&(n, _, _)| n == name)
            .unwrap_or_else(|| panic!("no parameter {name} in {:?}", params));
        assert_eq!(n, name);
        value
    }

    #[test]
    fn describe_reports_the_input_names_and_values() {
        // Lennard-Jones: the three input parameters.
        let lj = ForceField::lennard_jones(119.8, 3.405, 8.5);
        assert_eq!(lj.describe().0, "LennardJones");
        assert_eq!(param(&lj, "Epsilon"), 119.8);
        assert_eq!(param(&lj, "Sigma"), 3.405);
        assert_eq!(param(&lj, "Cutoff"), 8.5);

        // Wang-Frenkel: the same three.
        let wf = ForceField::wang_frenkel(50.0, 3.0, 8.0);
        assert_eq!(wf.describe().0, "WangFrenkel");
        assert_eq!(param(&wf, "Epsilon"), 50.0);

        // A Kick potential: its full input form, Morse bond variant -
        // the bond, barrier, dispersion and penalty parameters.
        let kick = ForceField::Kick(Box::new(
            Kick::new(
                kick::KickBond::Morse { beta: 1.5 },
                1.7,
                120.0,
                2.6,
                1500.0,
                None,
                44.0,
                3.0,
                7.0,
                CoordinationPenalty::new(200.0, 2.2, 0.3, 0.5),
            )
            .unwrap(),
        ));
        assert_eq!(kick.describe().0, "KickMorse");
        assert_eq!(param(&kick, "BondDistance"), 1.7);
        assert_eq!(param(&kick, "BondDepth"), 120.0);
        assert_eq!(param(&kick, "BondBeta"), 1.5);
        assert_eq!(param(&kick, "BarrierSigma"), 2.6);
        assert_eq!(param(&kick, "BarrierHeight"), 1500.0);
        assert!(param(&kick, "BarrierCurvature") > 0.0);
        assert_eq!(param(&kick, "Epsilon"), 44.0);
        assert_eq!(param(&kick, "Sigma"), 3.0);
        assert_eq!(param(&kick, "Cutoff"), 7.0);
        assert_eq!(param(&kick, "CoordinationStrength"), 200.0);
        assert_eq!(param(&kick, "SwitchCutoff"), 2.2);
        assert_eq!(param(&kick, "SwitchWidth"), 0.3);
        assert_eq!(param(&kick, "PenaltyWidth"), 0.5);

        // The Wang-Frenkel bond variant reports the cutoff ratio.
        let kick_wf = ForceField::Kick(Box::new(
            Kick::new(
                kick::KickBond::WangFrenkel { cutoff_ratio: 1.8 },
                1.7,
                120.0,
                2.6,
                1500.0,
                None,
                44.0,
                3.0,
                7.0,
                CoordinationPenalty::new(200.0, 2.2, 0.3, 0.5),
            )
            .unwrap(),
        ));
        assert_eq!(kick_wf.describe().0, "KickWF");
        assert_eq!(param(&kick_wf, "BondCutoffRatio"), 1.8);
    }
}
