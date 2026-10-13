//! The Morse pair potential (P. M. Morse, Phys. Rev. 34, 57 (1929)),
//! shifted to zero at the cut-off radius:
//!
//! `U(r) = epsilon (e^{-2 beta (r - bond_distance)} - 2 e^{-beta (r - bond_distance)}) - U_cut`
//!
//! with its minimum `-epsilon` (before the shift) at `bond_distance`; finite at
//! `r = 0`. The bond well of the KickMorse potential is the unshifted
//! Morse kernel (an infinite cut-off, [`Morse::unshifted`]).

/// The Morse parameters of a species. `epsilon` in Kelvin, `bond_distance` and
/// the cut-off in Angstrom, `beta` in 1/Angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Morse {
    /// Well depth `epsilon` in Kelvin.
    pub epsilon: f64,
    /// The position of the minimum in Angstrom.
    pub bond_distance: f64,
    /// The width `beta` in 1/Angstrom: the larger, the narrower the well.
    pub beta: f64,
    /// Cut-off radius in Angstrom.
    pub cutoff: f64,
}

impl Morse {
    /// Depth `epsilon` in Kelvin, minimum at `bond_distance` in Angstrom, width
    /// `beta` in 1/Angstrom and cut-off `cutoff` in Angstrom.
    pub fn new(epsilon: f64, bond_distance: f64, beta: f64, cutoff: f64) -> Morse {
        Morse {
            epsilon,
            bond_distance,
            beta,
            cutoff,
        }
    }

    /// The Morse well without cut-off and shift: `U(bond_distance) = -epsilon`
    /// exactly.
    pub fn unshifted(epsilon: f64, bond_distance: f64, beta: f64) -> Morse {
        Morse::new(epsilon, bond_distance, beta, f64::INFINITY)
    }

    /// `d^2U/dr^2` at the minimum, `2 epsilon beta^2`.
    pub fn curvature_at_minimum(&self) -> f64 {
        2.0 * self.epsilon * self.beta * self.beta
    }

    /// The precomputed pair kernel of these parameters.
    pub fn kernel(&self) -> MorseKernel {
        let e = (-self.beta * (self.cutoff - self.bond_distance)).exp();
        MorseKernel {
            epsilon: self.epsilon,
            beta: self.beta,
            bond_distance: self.bond_distance,
            rcut2: self.cutoff * self.cutoff,
            ecut: self.epsilon * (e * e - 2.0 * e),
        }
    }
}

/// The precomputed Morse pair kernel: one square root and one
/// exponential per pair.
///
/// ```text
/// e    = exp(-beta (r - bond_distance))
/// upot = epsilon (e^2 - 2 e) - ecut
/// vir  = 2 epsilon beta r (e^2 - e)
/// ```
///
/// The shift `ecut` is the unshifted kernel at the cut-off (zero for an
/// infinite cut-off), so `upot(rcut) = 0` exactly.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MorseKernel {
    /// The well depth in Kelvin.
    pub epsilon: f64,
    /// The width `beta` in 1/Angstrom.
    pub beta: f64,
    /// The position of the minimum in Angstrom.
    pub bond_distance: f64,
    /// The squared cut-off radius in Angstrom^2.
    pub rcut2: f64,
    /// The shift: the unshifted kernel at the cut-off.
    pub ecut: f64,
}

impl MorseKernel {
    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2`; the virial is `-r dU/dr`. `(0, 0)` at and beyond
    /// the cut-off. A kernel of its own: the virial of
    /// [`MorseKernel::forces_virial_energy`] multiplies in another order
    /// (the force coefficient shares its factors) and rounds differently.
    #[inline]
    pub fn virial_energy(&self, r2: f64) -> (f64, f64) {
        if r2 < self.rcut2 {
            let r = r2.sqrt();
            let e = (-self.beta * (r - self.bond_distance)).exp();
            (
                2.0 * self.epsilon * self.beta * r * (e * e - e),
                self.epsilon * (e * e - 2.0 * e) - self.ecut,
            )
        } else {
            (0.0, 0.0)
        }
    }

    /// The pair force coefficient, virial and energy `(c, vir, upot)`
    /// in Kelvin at the squared distance `r2`: `c = -dU/dr / r` in
    /// K/Angstrom^2, so the force on one particle of the pair is
    /// `c (r_i - r_j)` and its partner's the mirror; the virial and
    /// the energy are the ones of [`MorseKernel::virial_energy`] in the
    /// same order. `(0, 0, 0)` at and beyond the cut-off.
    #[inline]
    pub fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        if r2 < self.rcut2 {
            let r = r2.sqrt();
            let e = (-self.beta * (r - self.bond_distance)).exp();
            // c = vir / r^2 = 2 epsilon beta (e^2 - e) / r.
            let f = 2.0 * self.epsilon * self.beta * (e * e - e);
            (f / r, f * r, self.epsilon * (e * e - 2.0 * e) - self.ecut)
        } else {
            (0.0, 0.0, 0.0)
        }
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        self.rcut2.sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::Morse;
    use crate::system::testing::du_dr;

    /// The textbook formula, shifted at the cut-off: `(vir, upot)`.
    fn textbook(m: &Morse, r: f64) -> (f64, f64) {
        let u = |r: f64| {
            let e = (-m.beta * (r - m.bond_distance)).exp();
            m.epsilon * (e * e - 2.0 * e)
        };
        let e = (-m.beta * (r - m.bond_distance)).exp();
        let du = 2.0 * m.epsilon * m.beta * (e - e * e);
        (-r * du, u(r) - u(m.cutoff))
    }

    #[test]
    fn the_kernel_matches_the_textbook_formula() {
        let m = Morse::new(119.8, 3.8, 1.6, 9.0);
        let k = m.kernel();
        for r in [0.0, 2.0, 3.5, 3.8, 4.5, 6.0, 8.9] {
            let (vir, u) = k.virial_energy(r * r);
            let (vir_ref, u_ref) = textbook(&m, r);
            let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * m.epsilon * (1.0 + b.abs());
            assert!(close(u, u_ref) && close(vir, vir_ref), "r = {r}");
        }
        // Zero at and beyond the cut-off, ~0 just inside it.
        assert_eq!(k.virial_energy(k.rcut2), (0.0, 0.0));
        assert_eq!(k.virial_energy(100.0), (0.0, 0.0));
        assert!(k.virial_energy(k.rcut2 * (1.0 - 1e-12)).1.abs() < 1e-9);
        assert_eq!(k.cutoff(), 9.0);
    }

    #[test]
    fn the_unshifted_well_has_its_minimum_at_r_min() {
        let k = Morse::unshifted(500.0, 1.7, 2.5).kernel();
        assert_eq!(k.ecut, 0.0);
        let (vir, u) = k.virial_energy(1.7 * 1.7);
        assert!((u + 500.0).abs() < 1e-12 && vir.abs() < 1e-9);
        assert!(k.virial_energy(1.0e6).0.is_finite());
    }

    #[test]
    fn the_virial_is_minus_r_du_dr_and_the_force_matches() {
        let m = Morse::new(119.8, 3.8, 1.6, 9.0);
        let k = m.kernel();
        for r in [2.5, 3.5, 3.8, 4.4, 7.0] {
            let du = du_dr(|r2| k.virial_energy(r2).1, r);
            let (vir, u) = k.virial_energy(r * r);
            assert!((vir + r * du).abs() < 1e-5 * (1.0 + vir.abs()), "r = {r}");
            let (c, vir_f, u_f) = k.forces_virial_energy(r * r);
            assert!((c - (-du / r)).abs() < 1e-5 * (1.0 + c.abs()), "r = {r}");
            assert!((vir_f - vir).abs() < 1e-12 * (1.0 + vir.abs()));
            assert_eq!(u_f, u);
        }
        assert_eq!(k.forces_virial_energy(81.0), (0.0, 0.0, 0.0));
    }
}
