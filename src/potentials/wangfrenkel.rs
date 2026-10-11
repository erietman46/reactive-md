//! The Wang-Frenkel pair potential (Wang, Ramirez-Hinestrosa, Dobnikar
//! and Frenkel, PCCP 22, 10624 (2020), with the exponents `mu = nu = 1`
//! as in LAMMPS' `pair_style wf/cut` and HOOMD-blue's `WangFrenkel`):
//!
//! `U(r) = epsilon * alpha * ((sigma/r)^2 - 1) * ((rcut/r)^2 - 1)^2`
//!
//! for `r < rcut`, zero otherwise. Finite ranged and zero (with zero
//! slope) at the cut-off, so it needs no shift.

/// The Wang-Frenkel parameters of a species. `epsilon` in Kelvin (the
/// potential minimum is exactly `-epsilon`), `sigma` (where the
/// potential is zero) and the cut-off (larger than `sigma`) in Angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WangFrenkel {
    /// Well depth `epsilon` in Kelvin.
    pub epsilon: f64,
    /// Size parameter `sigma` in Angstrom.
    pub sigma: f64,
    /// Cut-off radius in Angstrom.
    pub cutoff: f64,
}

impl WangFrenkel {
    pub fn new(epsilon: f64, sigma: f64, cutoff: f64) -> WangFrenkel {
        WangFrenkel {
            epsilon,
            sigma,
            cutoff,
        }
    }

    /// The well with its minimum `-epsilon` at `r_min` and
    /// `cutoff / sigma = ratio`.
    pub fn with_minimum_at(r_min: f64, epsilon: f64, ratio: f64) -> WangFrenkel {
        let sigma = r_min / (ratio * (3.0 / (1.0 + 2.0 * ratio * ratio)).sqrt());
        WangFrenkel::new(epsilon, sigma, ratio * sigma)
    }

    /// The normalization `alpha = 27 m / (4 (m - 1)^3)`,
    /// `m = (rcut/sigma)^2`: the potential minimum is exactly `-epsilon`.
    pub fn alpha(&self) -> f64 {
        let m = self.cutoff * self.cutoff / (self.sigma * self.sigma);
        27.0 * m / (4.0 * (m - 1.0).powi(3))
    }

    /// The position of the minimum, `rcut sqrt(3 / (1 + 2 m))`.
    pub fn r_min(&self) -> f64 {
        let m = self.cutoff * self.cutoff / (self.sigma * self.sigma);
        self.cutoff * (3.0 / (1.0 + 2.0 * m)).sqrt()
    }

    /// `d^2U/dr^2` at `r` (inside the cut-off).
    pub fn curvature(&self, r: f64) -> f64 {
        let (a, b, r2) = (self.sigma * self.sigma, self.cutoff * self.cutoff, r * r);
        let (f, g) = (a / r2 - 1.0, b / r2 - 1.0);
        let (fp, gp) = (-2.0 * a / (r2 * r), -2.0 * b / (r2 * r));
        let (fpp, gpp) = (6.0 * a / (r2 * r2), 6.0 * b / (r2 * r2));
        self.epsilon
            * self.alpha()
            * (fpp * g * g + 4.0 * fp * g * gp + 2.0 * f * (gp * gp + g * gpp))
    }

    /// The precomputed pair kernel of these parameters.
    pub fn kernel(&self) -> WfKernel {
        WfKernel {
            pref: self.epsilon * self.alpha(),
            sigma2: self.sigma * self.sigma,
            rcutsq: self.cutoff * self.cutoff,
        }
    }
}

/// The precomputed Wang-Frenkel pair kernel: one divide per pair.
///
/// ```text
/// s2 = sigma^2 / r^2,  c2 = rcut^2 / r^2
/// upot = pref (s2 - 1) (c2 - 1)^2
/// vir  = pref (2 s2 (c2 - 1)^2 + 4 c2 (s2 - 1)(c2 - 1))
/// ```
///
/// with `pref = epsilon * alpha`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WfKernel {
    /// `epsilon * alpha` in Kelvin.
    pub pref: f64,
    /// `sigma^2` in Angstrom^2.
    pub sigma2: f64,
    /// The squared cut-off radius in Angstrom^2.
    pub rcutsq: f64,
}

impl WfKernel {
    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2`; the virial is `-r dU/dr`. `(0, 0)` at and beyond
    /// the cut-off.
    #[inline]
    pub fn virial_energy(&self, r2: f64) -> (f64, f64) {
        if r2 < self.rcutsq {
            let inv2 = 1.0 / r2;
            let s2 = self.sigma2 * inv2;
            let c2 = self.rcutsq * inv2;
            let a = s2 - 1.0;
            let b = c2 - 1.0;
            (
                self.pref * (2.0 * s2 * b * b + 4.0 * c2 * a * b),
                self.pref * a * b * b,
            )
        } else {
            (0.0, 0.0)
        }
    }

    /// The pair force coefficient, virial and energy `(c, vir, upot)`
    /// in Kelvin at the squared distance `r2`: `c = -dU/dr / r` in
    /// K/Angstrom^2, so the force on one particle of the pair is
    /// `c (r_i - r_j)` and its partner's the mirror; the virial and
    /// the energy are the ones of [`WfKernel::virial_energy`] in the
    /// same order. `(0, 0, 0)` at and beyond the cut-off.
    #[inline]
    pub fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        if r2 < self.rcutsq {
            let inv2 = 1.0 / r2;
            let s2 = self.sigma2 * inv2;
            let c2 = self.rcutsq * inv2;
            let a = s2 - 1.0;
            let b = c2 - 1.0;
            // c = vir / r^2 without the division.
            let vir = self.pref * (2.0 * s2 * b * b + 4.0 * c2 * a * b);
            (inv2 * vir, vir, self.pref * a * b * b)
        } else {
            (0.0, 0.0, 0.0)
        }
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        self.rcutsq.sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::WangFrenkel;

    #[test]
    fn the_kernel_matches_the_textbook_formula() {
        let wf = WangFrenkel::new(119.8, 3.405, 6.0);
        let k = wf.kernel();
        let u = |r: f64| {
            wf.epsilon
                * wf.alpha()
                * ((wf.sigma / r).powi(2) - 1.0)
                * ((wf.cutoff / r).powi(2) - 1.0).powi(2)
        };
        for r in [2.0, 3.0, 3.405, 4.0, 5.0, 5.9] {
            let (_, ur) = k.virial_energy(r * r);
            assert!(
                (ur - u(r)).abs() <= 1e-12 * wf.epsilon * (1.0 + u(r).abs()),
                "r = {r}"
            );
        }
    }

    #[test]
    fn the_minimum_is_minus_epsilon() {
        for (sigma, cutoff) in [(1.0, 1.5), (3.405, 8.5), (2.0, 2.4)] {
            let wf = WangFrenkel::new(119.8, sigma, cutoff);
            let (_, u) = wf.kernel().virial_energy(wf.r_min() * wf.r_min());
            assert!((u + wf.epsilon).abs() < 1e-9 * wf.epsilon, "minimum {u}");
            assert!(wf.curvature(wf.r_min()) > 0.0);
        }
        // with_minimum_at places that minimum.
        let wf = WangFrenkel::with_minimum_at(3.5, 50.0, 2.0);
        assert!((wf.r_min() - 3.5).abs() < 1e-12);
        assert!((wf.cutoff / wf.sigma - 2.0).abs() < 1e-12);
    }

    #[test]
    fn the_kernel_is_zero_at_and_beyond_the_cut_off() {
        let k = WangFrenkel::new(119.8, 3.405, 6.0).kernel();
        assert_eq!(k.virial_energy(36.0), (0.0, 0.0));
        assert_eq!(k.virial_energy(40.0), (0.0, 0.0));
        assert!(k.virial_energy(3.405 * 3.405).1.abs() < 1e-12);
        assert_eq!(k.cutoff(), 6.0);
    }

    #[test]
    fn the_virial_is_minus_r_du_dr() {
        let k = WangFrenkel::new(119.8, 3.405, 6.0).kernel();
        for r in [2.0, 3.0, 4.0, 5.0, 5.9] {
            let h = 1e-6 * r;
            let du = (k.virial_energy((r + h) * (r + h)).1 - k.virial_energy((r - h) * (r - h)).1)
                / (2.0 * h);
            let (vir, _) = k.virial_energy(r * r);
            assert!((vir + r * du).abs() < 1e-5 * (1.0 + vir.abs()), "r = {r}");
        }
    }

    #[test]
    fn the_curvature_matches_a_finite_difference() {
        let wf = WangFrenkel::new(119.8, 3.405, 6.0);
        let k = wf.kernel();
        let du = |r: f64| -k.virial_energy(r * r).0 / r;
        for r in [3.0, 4.0, 5.0] {
            let h = 1e-5;
            let fd = (du(r + h) - du(r - h)) / (2.0 * h);
            assert!(
                (wf.curvature(r) - fd).abs() < 1e-4 * (1.0 + fd.abs()),
                "r = {r}"
            );
        }
    }

    #[test]
    fn the_force_is_the_gradient_over_r() {
        // c = -dU/dr / r against a finite difference; the virial and
        // the energy are the ones of virial_energy.
        let wf = WangFrenkel::new(119.8, 3.405, 6.0);
        let k = wf.kernel();
        for r in [2.0, 3.0, 3.405, 4.0, 5.0, 5.9] {
            let (c, vir, u) = k.forces_virial_energy(r * r);
            let h = 1e-6 * r;
            let du = (k.virial_energy((r + h) * (r + h)).1 - k.virial_energy((r - h) * (r - h)).1)
                / (2.0 * h);
            assert!((c + du / r).abs() < 1e-5 * (1.0 + c.abs()), "r = {r}");
            assert!((vir - k.virial_energy(r * r).0).abs() < 1e-9 * wf.epsilon);
            assert!((u - k.virial_energy(r * r).1).abs() < 1e-9 * wf.epsilon);
        }
        // Zero at and beyond the cut-off.
        assert_eq!(k.forces_virial_energy(36.0), (0.0, 0.0, 0.0));
        assert_eq!(k.forces_virial_energy(40.0), (0.0, 0.0, 0.0));
    }
}
