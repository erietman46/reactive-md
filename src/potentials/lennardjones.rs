//! The 12-6 Lennard-Jones potential, shifted to zero at the cut-off
//! radius - the default force field of the FORTRAN code (`Rcut = 2.5` in
//! `mc.f`) - or truncated with the analytic tail corrections
//! (`TailCorrections`, Brick-CFCMC `energy_correction.f`).

/// The Lennard-Jones parameters of a species: the 12-6 potential,
/// shifted to zero at the cut-off radius, or (`tail`) truncated there
/// with the tail corrections. `epsilon` in Kelvin, `sigma` and the
/// cut-off in Angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LennardJones {
    /// Well depth `epsilon` in Kelvin.
    pub epsilon: f64,
    /// Size parameter `sigma` in Angstrom.
    pub sigma: f64,
    /// Cut-off radius in Angstrom.
    pub cutoff: f64,
    /// Truncated without the shift, with the tail corrections.
    pub tail: bool,
}

impl Default for LennardJones {
    /// The pure 1-1 Lennard-Jones fluid of the FORTRAN code
    /// (`Rcut = 2.5` in `mc.f`).
    fn default() -> LennardJones {
        LennardJones::new(1.0, 1.0, 2.5)
    }
}

impl LennardJones {
    /// Depth `epsilon` in Kelvin, size `sigma` and cut-off `cutoff` in
    /// Angstrom.
    pub fn new(epsilon: f64, sigma: f64, cutoff: f64) -> LennardJones {
        LennardJones {
            epsilon,
            sigma,
            cutoff,
            tail: false,
        }
    }

    /// The precomputed pair kernel of these parameters.
    pub fn kernel(&self) -> LjKernel {
        let kernel = LjKernel::new(self.epsilon, self.sigma, self.cutoff);
        if self.tail {
            kernel.with_tail()
        } else {
            kernel
        }
    }
}

/// The precomputed Lennard-Jones pair kernel: one divide per pair, all
/// force-field constants folded in.
///
/// ```text
/// inv6 = (1 / r^2)^3
/// upot = inv6 * (a * inv6 - b) - ecut
/// vir  = inv6 * (a12 * inv6 - b6)
/// ```
///
/// with `a = 4 eps sigma^12`, `b = 4 eps sigma^6`, `a12 = 12 a`,
/// `b6 = 6 b`. The shift `ecut` is this kernel evaluated at the cut-off,
/// so `upot(rcut) = 0` exactly; 0 with the tail corrections.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LjKernel {
    /// `4 eps sigma^12` in Kelvin Angstrom^12.
    pub a: f64,
    /// `4 eps sigma^6` in Kelvin Angstrom^6.
    pub b: f64,
    /// `12 a`: the repulsion of the virial.
    pub a12: f64,
    /// `6 b`: the attraction of the virial.
    pub b6: f64,
    /// The squared cut-off radius in Angstrom^2.
    pub rcutsq: f64,
    /// The shift: the unshifted kernel at the cut-off (0 with `tail`).
    pub ecut: f64,
    /// The tail corrections `[energy, virial]` of the pair beyond the
    /// cut-off: `2 pi int_rc^inf r^2 f(r) dr` of `f = U` and `f = -r
    /// dU/dr`, so a box of volume `V` holding `N_i` and `N_j` of the two
    /// species gets `N_i N_j / V` times them per ordered species pair
    /// (`None`: shifted, no tail).
    pub tail: Option<[f64; 2]>,
}

impl LjKernel {
    /// The kernel of depth `epsilon`, diameter `sigma` and cut-off
    /// `cutoff`, shifted to zero at the cut-off (see
    /// [`LennardJones::kernel`]).
    fn new(epsilon: f64, sigma: f64, cutoff: f64) -> LjKernel {
        let s2 = sigma * sigma;
        let s6 = s2 * s2 * s2;
        let a = 4.0 * epsilon * s6 * s6;
        let b = 4.0 * epsilon * s6;
        let rcutsq = cutoff * cutoff;
        let inv2 = 1.0 / rcutsq;
        let inv6 = inv2 * inv2 * inv2;
        LjKernel {
            a,
            b,
            a12: 12.0 * a,
            b6: 6.0 * b,
            rcutsq,
            ecut: inv6 * (a * inv6 - b),
            tail: None,
        }
    }

    /// This kernel truncated without the shift, with its tail
    /// corrections: `2 pi [a / (9 rc^9) - b / (3 rc^3)]` and `2 pi [4 a /
    /// (3 rc^9) - 2 b / rc^3]`.
    #[must_use]
    pub fn with_tail(self) -> LjKernel {
        let rc3 = self.rcutsq * self.rcutsq.sqrt();
        let rc9 = rc3 * rc3 * rc3;
        let two_pi = 2.0 * std::f64::consts::PI;
        LjKernel {
            ecut: 0.0,
            tail: Some([
                two_pi * (self.a / (9.0 * rc9) - self.b / (3.0 * rc3)),
                two_pi * (4.0 * self.a / (3.0 * rc9) - 2.0 * self.b / rc3),
            ]),
            ..self
        }
    }

    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2`; the virial is `-r dU/dr`. `(0, 0)` at and beyond
    /// the cut-off. Inlined, the unused force coefficient of
    /// [`LjKernel::forces_virial_energy`] is not computed.
    #[inline]
    pub fn virial_energy(&self, r2: f64) -> (f64, f64) {
        let (_, vir, upot) = self.forces_virial_energy(r2);
        (vir, upot)
    }

    /// The pair force coefficient, virial and energy `(c, vir, upot)`
    /// in Kelvin at the squared distance `r2`: `c = -dU/dr / r` in
    /// K/Angstrom^2, so the force on one particle of the pair is
    /// `c (r_i - r_j)` and its partner's the mirror; the virial and
    /// the energy are the ones of [`LjKernel::virial_energy`]. `(0, 0,
    /// 0)` at and beyond the cut-off.
    #[inline]
    pub fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        if r2 < self.rcutsq {
            let inv2 = 1.0 / r2;
            let inv6 = inv2 * inv2 * inv2;
            // c = vir / r^2 without the division.
            let vir = inv6 * (self.a12 * inv6 - self.b6);
            (inv2 * vir, vir, inv6 * (self.a * inv6 - self.b) - self.ecut)
        } else {
            (0.0, 0.0, 0.0)
        }
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        self.rcutsq.sqrt()
    }

    /// The soft-core pair virial and energy `(vir, upot)` at the
    /// interaction scale `lambda` (0 to 1) of a fractional molecule of
    /// the CFC moves (Brick-CFCMC `energy_intermolecular.f`, `C_LJ = 6`):
    ///
    /// ```text
    /// R0   = 1 / ((r / sigma)^6 + alpha (1 - lambda))
    /// upot = lambda 4 eps [R0 (R0 - 1) - R0c (R0c - 1)]   (R0c: R0 at the cut-off)
    /// vir  = lambda 24 eps R0^2 (2 R0 - 1) (r / sigma)^6
    /// ```
    ///
    /// with `alpha` = [`SOFT_CORE_ALPHA`]; at `lambda = 1` the plain
    /// kernel, at `lambda = 0` nothing. `(0, 0)` at and beyond the
    /// cut-off.
    #[inline]
    pub fn virial_energy_lambda(&self, r2: f64, lambda: f64) -> (f64, f64) {
        if r2 >= self.rcutsq || lambda <= 0.0 {
            return (0.0, 0.0);
        }
        // sigma^6 = a / b, 4 eps = b^2 / a.
        let sigma6 = self.a / self.b;
        let four_eps = self.b * self.b / self.a;
        let offset = SOFT_CORE_ALPHA * (1.0 - lambda);
        let s = r2 * r2 * r2 / sigma6;
        let r0 = 1.0 / (s + offset);
        // The shift at the cut-off (none with the tail corrections).
        let r0c = 1.0 / (self.rcutsq * self.rcutsq * self.rcutsq / sigma6 + offset);
        let shift = if self.tail.is_some() {
            0.0
        } else {
            r0c * (r0c - 1.0)
        };
        (
            lambda * four_eps * 6.0 * r0 * r0 * (2.0 * r0 - 1.0) * s,
            lambda * four_eps * (r0 * (r0 - 1.0) - shift),
        )
    }
}

/// The soft-core offset `alpha` of [`LjKernel::virial_energy_lambda`]
/// (Brick-CFCMC `Alpha_Offset_LJ`).
pub const SOFT_CORE_ALPHA: f64 = 0.5;

#[cfg(test)]
mod tests {
    use super::LennardJones;
    use crate::system::testing::du_dr;

    /// The textbook formula, shifted at the cut-off: `(vir, upot)`.
    fn textbook(lj: &LennardJones, r: f64) -> (f64, f64) {
        let u = |r: f64| 4.0 * lj.epsilon * ((lj.sigma / r).powi(12) - (lj.sigma / r).powi(6));
        let vir = 48.0 * lj.epsilon * ((lj.sigma / r).powi(12) - 0.5 * (lj.sigma / r).powi(6));
        (vir, u(r) - u(lj.cutoff))
    }

    #[test]
    fn the_kernel_matches_the_textbook_formula() {
        for lj in [
            LennardJones::default(),
            LennardJones::new(119.8, 3.405, 8.5),
        ] {
            let k = lj.kernel();
            for x in [0.9, 1.0, 1.12, 1.5, 2.0, 2.4] {
                let r = x * lj.sigma;
                let (vir, u) = k.virial_energy(r * r);
                let (vir_ref, u_ref) = textbook(&lj, r);
                let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * lj.epsilon * (1.0 + b.abs());
                assert!(close(u, u_ref) && close(vir, vir_ref), "r = {r}");
            }
        }
    }

    #[test]
    fn the_soft_core_kernel_ends_at_the_plain_kernel_and_at_zero() {
        let k = LennardJones::new(119.8, 3.405, 8.5).kernel();
        for r in [0.5, 3.0, 3.405, 3.8, 5.0, 8.0] {
            let (v, u) = k.virial_energy_lambda(r * r, 1.0);
            let (v_ref, u_ref) = k.virial_energy(r * r);
            assert!((u - u_ref).abs() < 1e-9 * (1.0 + u_ref.abs()), "r {r}");
            assert!((v - v_ref).abs() < 1e-9 * (1.0 + v_ref.abs()), "r {r}");
            assert_eq!(k.virial_energy_lambda(r * r, 0.0), (0.0, 0.0));
            // Finite at the origin below full strength.
            assert!(k.virial_energy_lambda(1e-12, 0.5).1.is_finite());
            // The virial is -r dU/dr at an intermediate lambda.
            let du = du_dr(|r2| k.virial_energy_lambda(r2, 0.4).1, r);
            let vir = k.virial_energy_lambda(r * r, 0.4).0;
            assert!((vir + r * du).abs() < 1e-5 * (1.0 + vir.abs()), "r {r}");
        }
        assert_eq!(k.virial_energy_lambda(k.rcutsq, 0.4), (0.0, 0.0));
    }

    #[test]
    fn the_tail_kernel_is_unshifted_and_its_tail_is_the_integral_beyond_the_cut_off() {
        let lj = LennardJones {
            tail: true,
            ..LennardJones::new(119.8, 3.405, 8.5)
        };
        let k = lj.kernel();
        let shifted = LennardJones::new(119.8, 3.405, 8.5).kernel();
        for r in [3.0, 4.0, 8.0] {
            let (v, u) = k.virial_energy(r * r);
            let (v_ref, u_ref) = shifted.virial_energy(r * r);
            assert!((u - u_ref - shifted.ecut).abs() < 1e-9 && (v - v_ref).abs() < 1e-9);
            // The soft core at full strength is the unshifted kernel too.
            let (vl, ul) = k.virial_energy_lambda(r * r, 1.0 - 1e-12);
            assert!(
                (ul - u).abs() < 1e-6 * (1.0 + u.abs()) && (vl - v).abs() < 1e-6 * (1.0 + v.abs())
            );
        }
        // 2 pi int_rc^R r^2 f(r) dr by the midpoint rule out to R = 40 rc.
        let integral = |f: &dyn Fn(f64) -> f64| {
            let (rc, n) = (lj.cutoff, 400_000);
            let h = 39.0 * rc / f64::from(n);
            (0..n)
                .map(|i| rc + (f64::from(i) + 0.5) * h)
                .map(|r| r * r * f(r) * h)
                .sum::<f64>()
                * 2.0
                * std::f64::consts::PI
        };
        let unshifted =
            |r: f64| 4.0 * lj.epsilon * ((lj.sigma / r).powi(12) - (lj.sigma / r).powi(6));
        let virial =
            |r: f64| 48.0 * lj.epsilon * ((lj.sigma / r).powi(12) - 0.5 * (lj.sigma / r).powi(6));
        let [u, w] = k.tail.unwrap();
        assert!((u / integral(&unshifted) - 1.0).abs() < 1e-4, "{u}");
        assert!((w / integral(&virial) - 1.0).abs() < 1e-4, "{w}");
        assert_eq!(shifted.tail, None);
    }

    #[test]
    fn the_kernel_is_zero_at_and_beyond_the_cut_off() {
        let k = LennardJones::new(119.8, 3.405, 8.5).kernel();
        assert_eq!(k.virial_energy(k.rcutsq), (0.0, 0.0));
        assert_eq!(k.virial_energy(81.0), (0.0, 0.0));
        // The shift is the kernel at the cut-off: just inside, ~0.
        let (_, u) = k.virial_energy(k.rcutsq * (1.0 - 1e-12));
        assert!(u.abs() < 1e-12 * 119.8);
        assert_eq!(k.cutoff(), 8.5);
    }

    #[test]
    fn the_virial_is_minus_r_du_dr() {
        let k = LennardJones::new(119.8, 3.405, 8.5).kernel();
        for r in [3.0, 3.405, 3.8, 5.0, 8.0] {
            let du = du_dr(|r2| k.virial_energy(r2).1, r);
            let (vir, _) = k.virial_energy(r * r);
            assert!((vir + r * du).abs() < 1e-5 * (1.0 + vir.abs()), "r = {r}");
        }
    }

    #[test]
    fn the_force_is_the_gradient_over_r() {
        // c = -dU/dr / r, the textbook force magnitude over r; the
        // virial and the energy are the ones of virial_energy.
        for lj in [
            LennardJones::default(),
            LennardJones::new(119.8, 3.405, 8.5),
        ] {
            let k = lj.kernel();
            for r in [0.9, 1.0, 1.12, 1.5, 2.0, 2.4].map(|x| x * lj.sigma) {
                let (c, vir, u) = k.forces_virial_energy(r * r);
                let x = (lj.sigma / r).powi(6);
                let force = 24.0 * lj.epsilon * (2.0 * x * x - x) / r;
                let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * lj.epsilon * (1.0 + b.abs());
                assert!(close(c, force / r), "r = {r}");
                assert!(close(vir, k.virial_energy(r * r).0));
                assert!(close(u, k.virial_energy(r * r).1));
            }
        }
        // Zero at and beyond the cut-off.
        let k = LennardJones::new(119.8, 3.405, 8.5).kernel();
        assert_eq!(k.forces_virial_energy(k.rcutsq), (0.0, 0.0, 0.0));
        assert_eq!(k.forces_virial_energy(81.0), (0.0, 0.0, 0.0));
    }
}
