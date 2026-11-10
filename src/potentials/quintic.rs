//! The bond well of the KickQuintic potential, a function of `r^2` only:
//!
//! `U(r) = -epsilon + a ((bond_distance/r)^6 - 1)^2`
//!
//! with its minimum `-epsilon` at `bond_distance`, the curvature
//! `U''(bond_distance) = 72 a / bond_distance^2`, and `U ~ a
//! (bond_distance/r)^12` as `r -> 0`. Beyond the minimum it rises towards
//! `a - epsilon`; the Kick potential uses it below the minimum only (as it
//! uses the unshifted Morse well), so it has no cut-off.

/// The parameters of the well. `epsilon` and `a` in Kelvin,
/// `bond_distance` in Angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuinticWell {
    /// Well depth `epsilon` in Kelvin.
    pub epsilon: f64,
    /// The position of the minimum in Angstrom.
    pub bond_distance: f64,
    /// The stiffness `a` in Kelvin: the larger, the narrower the well.
    pub a: f64,
}

impl QuinticWell {
    /// Depth `epsilon` in Kelvin, minimum at `bond_distance` in Angstrom,
    /// stiffness `a` in Kelvin.
    pub fn new(epsilon: f64, bond_distance: f64, a: f64) -> QuinticWell {
        QuinticWell {
            epsilon,
            bond_distance,
            a,
        }
    }

    /// The well with the curvature `k = U''(bond_distance)` in
    /// Kelvin/Angstrom^2: `a = k bond_distance^2 / 72`.
    #[cfg(test)]
    pub fn with_curvature(epsilon: f64, bond_distance: f64, k: f64) -> QuinticWell {
        QuinticWell::new(
            epsilon,
            bond_distance,
            k * bond_distance * bond_distance / 72.0,
        )
    }

    /// `d^2U/dr^2` at the minimum, `72 a / bond_distance^2`.
    pub fn curvature_at_minimum(&self) -> f64 {
        72.0 * self.a / (self.bond_distance * self.bond_distance)
    }

    /// The precomputed pair kernel of these parameters.
    pub fn kernel(&self) -> QuinticWellKernel {
        QuinticWellKernel {
            epsilon: self.epsilon,
            a: self.a,
            rmin2: self.bond_distance * self.bond_distance,
        }
    }
}

/// The precomputed well kernel: one divide per pair, no square root.
///
/// ```text
/// y    = (rmin2 / r^2)^3
/// upot = -epsilon + a (y - 1)^2
/// vir  = -2 r^2 dU/d(r^2) = 12 a (y - 1) y
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuinticWellKernel {
    /// The well depth in Kelvin.
    pub epsilon: f64,
    /// The stiffness in Kelvin.
    pub a: f64,
    /// The squared position of the minimum in Angstrom^2.
    pub rmin2: f64,
}

impl QuinticWellKernel {
    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2`; the virial is `-r dU/dr`. Inlined, the unused force
    /// coefficient of [`QuinticWellKernel::forces_virial_energy`] is not
    /// computed.
    #[inline]
    pub fn virial_energy(&self, r2: f64) -> (f64, f64) {
        let (_, vir, upot) = self.forces_virial_energy(r2);
        (vir, upot)
    }

    /// The pair force coefficient, virial and energy `(c, vir, upot)` in
    /// Kelvin at the squared distance `r2`: `c = -dU/dr / r` in
    /// K/Angstrom^2, so the force on one particle of the pair is `c (r_i -
    /// r_j)` and its partner's the mirror.
    #[inline]
    pub fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        let inv2 = 1.0 / r2;
        let z = self.rmin2 * inv2;
        let y = z * z * z;
        let d = y - 1.0;
        let vir = 12.0 * self.a * d * y;
        (vir * inv2, vir, -self.epsilon + self.a * d * d)
    }

    /// The cut-off radius in Angstrom: none.
    pub fn cutoff(&self) -> f64 {
        f64::INFINITY
    }
}

#[cfg(test)]
mod tests {
    use super::QuinticWell;
    use crate::system::testing::du_dr;

    #[test]
    fn the_minimum_and_its_curvature_are_the_parameters() {
        let w = QuinticWell::with_curvature(500.0, 1.7, 9000.0);
        let k = w.kernel();
        let (vir, u) = k.virial_energy(1.7 * 1.7);
        assert!((u + 500.0).abs() < 1e-12 && vir.abs() < 1e-12);
        assert!((w.curvature_at_minimum() - 9000.0).abs() < 1e-9);
        // The curvature by central differences of the slope.
        let h = 1e-5;
        let du = |r: f64| du_dr(|r2| k.virial_energy(r2).1, r);
        let fd = (du(1.7 + h) - du(1.7 - h)) / (2.0 * h);
        assert!((fd / 9000.0 - 1.0).abs() < 1e-5, "u''(r_min) = {fd}");
        // The repulsive wall of r^-12, and the plateau a - epsilon far out.
        let (_, near) = k.virial_energy(0.5 * 0.5);
        assert!((near / (w.a * (1.7_f64 / 0.5).powi(12)) - 1.0).abs() < 1e-2);
        assert!((k.virial_energy(1.0e6).1 - (w.a - 500.0)).abs() < 1e-6 * w.a);
        assert_eq!(k.cutoff(), f64::INFINITY);
    }

    #[test]
    fn the_virial_is_minus_r_du_dr_and_the_force_matches() {
        let k = QuinticWell::new(500.0, 1.7, 120.0).kernel();
        for r in [0.9, 1.3, 1.65, 1.75, 2.4] {
            let du = du_dr(|r2| k.virial_energy(r2).1, r);
            let (c, vir, _) = k.forces_virial_energy(r * r);
            assert!((vir + r * du).abs() < 1e-5 * (1.0 + vir.abs()), "r = {r}");
            assert!((c - (-du / r)).abs() < 1e-5 * (1.0 + c.abs()), "r = {r}");
        }
    }
}
