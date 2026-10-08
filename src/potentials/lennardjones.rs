//! The 12-6 Lennard-Jones potential, shifted to zero at the cut-off
//! radius - the default force field of the FORTRAN code (`Rcut = 2.5` in
//! `mc.f`).

/// The Lennard-Jones force field of a particle: the 12-6 potential, shifted
/// to zero at the cut-off radius.
///
/// Every particle carries its own settings (see
/// [`crate::system::Particle`]), so the systems can in principle hold
/// particles with different force fields; pair parameters follow the
/// Lorentz-Berthelot combining rules (see
/// [`ForceField::combine`](crate::potentials::ForceField::combine)).
/// The default is the pure Lennard-Jones fluid of the FORTRAN code.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LennardJones {
    /// Well depth `epsilon` in Kelvin.
    pub epsilon: f64,
    /// Size parameter `sigma` in Angstrom.
    pub sigma: f64,
    /// Cut-off radius in Angstrom: pairs at a larger distance do not
    /// interact, and the pair potential is shifted to zero there.
    pub cutoff: f64,
}

impl Default for LennardJones {
    /// The pure 1-1 Lennard-Jones fluid of the FORTRAN code
    /// (`Rcut = 2.5` in `mc.f`).
    fn default() -> LennardJones {
        LennardJones {
            epsilon: 1.0,
            sigma: 1.0,
            cutoff: 2.5,
        }
    }
}

impl LennardJones {
    /// A Lennard-Jones force field with the given `epsilon`, `sigma` and
    /// cut-off radius.
    pub fn new(epsilon: f64, sigma: f64, cutoff: f64) -> LennardJones {
        LennardJones {
            epsilon,
            sigma,
            cutoff,
        }
    }

    /// The shifted potential at the cut-off radius (`Ecut` in the FORTRAN
    /// code): the value subtracted from every pair energy so that it is
    /// zero at the cut-off.
    pub fn cutoff_energy(&self) -> f64 {
        let rcutsq = self.cutoff * self.cutoff;
        let sigma2 = self.sigma * self.sigma;
        // (sigma/rcut)^6 by explicit products: powi may round differently
        // per call site (compile-time vs run-time evaluation).
        let inv6 = (sigma2 * sigma2 * sigma2) / (rcutsq * rcutsq * rcutsq);
        4.0 * self.epsilon * inv6 * (inv6 - 1.0)
    }

    /// The pair energy and virial `(vir, upot)` at the squared distance
    /// `r2` from the precomputed constants (`sigma^2`, the squared
    /// cut-off and the shift `Ecut`): the one place of the formula, used
    /// by the pair kernel of the hot loops. `(0, 0)` beyond the cut-off.
    #[inline]
    pub fn kernel(epsilon: f64, sigma2: f64, rcutsq: f64, ecut: f64, r2: f64) -> (f64, f64) {
        if r2 < rcutsq {
            let sr2 = sigma2 / r2; // (sigma/r)^2
            let sr6 = sr2 * sr2 * sr2; // (sigma/r)^6
            (
                48.0 * epsilon * sr6 * (sr6 - 0.5),
                4.0 * epsilon * sr6 * (sr6 - 1.0) - ecut,
            )
        } else {
            (0.0, 0.0)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::LennardJones;
    use crate::potentials::ForceField;

    #[test]
    fn cutoff_energy_matches_fortran() {
        // mc.f: Rcutsq = (2.5d0)**2, Ecut = Rcutsq**3; Ecut = 1/Ecut;
        //      Ecut = 4*Ecut*(Ecut-1)
        let ff = LennardJones::default();
        let inv6 = 1.0f64 / 2.5f64.powi(6);
        assert_eq!(ff.cutoff_energy(), 4.0 * inv6 * (inv6 - 1.0));
        // The Lennard-Jones potential at the cut-off radius.
        assert!((ff.cutoff_energy() - 4.0 * (inv6 * inv6 - inv6)).abs() < 1e-15);
    }

    #[test]
    fn lennard_jones_energy_virial_matches_the_fortran_terms() {
        let lj = LennardJones::default();
        let (vir, upot) = lj_terms(&lj, 1.0);
        assert_eq!(
            ForceField::lennard_jones(lj.epsilon, lj.sigma, lj.cutoff).energy_virial(1.0),
            (vir, upot)
        );
        // Beyond the cut-off.
        assert_eq!(
            ForceField::lennard_jones(1.0, 1.0, 2.5).energy_virial(2.6 * 2.6),
            (0.0, 0.0)
        );
    }

    /// The FORTRAN epart terms at squared distance `r2` (sigma = 1).
    fn lj_terms(lj: &LennardJones, r2: f64) -> (f64, f64) {
        let mut x = 1.0 / r2;
        x = x * x * x; // 1/r^6
        (
            48.0 * x * (x - 0.5),
            4.0 * x * (x - 1.0) - lj.cutoff_energy(),
        )
    }
}
