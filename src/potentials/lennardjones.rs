//! The 12-6 Lennard-Jones potential, shifted to zero at the cut-off
//! radius - the default force field of the FORTRAN code (`Rcut = 2.5` in
//! `mc.f`).

/// The Lennard-Jones parameters of a species: the 12-6 potential,
/// shifted to zero at the cut-off radius. `epsilon` in Kelvin, `sigma`
/// and the cut-off in Angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LennardJones {
    /// Well depth `epsilon` in Kelvin.
    pub epsilon: f64,
    /// Size parameter `sigma` in Angstrom.
    pub sigma: f64,
    /// Cut-off radius in Angstrom.
    pub cutoff: f64,
}

impl Default for LennardJones {
    /// The pure 1-1 Lennard-Jones fluid of the FORTRAN code
    /// (`Rcut = 2.5` in `mc.f`).
    fn default() -> LennardJones {
        LennardJones::new(1.0, 1.0, 2.5)
    }
}

impl LennardJones {
    pub fn new(epsilon: f64, sigma: f64, cutoff: f64) -> LennardJones {
        LennardJones {
            epsilon,
            sigma,
            cutoff,
        }
    }

    /// The precomputed pair kernel of these parameters.
    pub fn kernel(&self) -> LjKernel {
        LjKernel::new(self.epsilon, self.sigma, self.cutoff)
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
/// so `upot(rcut) = 0` exactly.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LjKernel {
    pub a: f64,
    pub b: f64,
    pub a12: f64,
    pub b6: f64,
    /// The squared cut-off radius in Angstrom^2.
    pub rcutsq: f64,
    /// The shift: the unshifted kernel at the cut-off.
    pub ecut: f64,
}

impl LjKernel {
    pub fn new(epsilon: f64, sigma: f64, cutoff: f64) -> LjKernel {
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
        }
    }

    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2`; the virial is `-r dU/dr`. `(0, 0)` at and beyond
    /// the cut-off.
    #[inline]
    pub fn virial_energy(&self, r2: f64) -> (f64, f64) {
        if r2 < self.rcutsq {
            let inv2 = 1.0 / r2;
            let inv6 = inv2 * inv2 * inv2;
            (
                inv6 * (self.a12 * inv6 - self.b6),
                inv6 * (self.a * inv6 - self.b) - self.ecut,
            )
        } else {
            (0.0, 0.0)
        }
    }

    /// The pair force coefficient, virial and energy `(c, vir, upot)`
    /// in Kelvin at the squared distance `r2`: `c = -dU/dr / r` in
    /// K/Angstrom^2, so the force on one particle of the pair is
    /// `c (r_i - r_j)` and its partner's the mirror; the virial and
    /// the energy are the ones of [`LjKernel::virial_energy`] in the
    /// same order. `(0, 0, 0)` at and beyond the cut-off.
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
}

#[cfg(test)]
mod tests {
    use super::LennardJones;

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
            let h = 1e-6 * r;
            let du = (k.virial_energy((r + h) * (r + h)).1 - k.virial_energy((r - h) * (r - h)).1)
                / (2.0 * h);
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
