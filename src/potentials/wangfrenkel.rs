//! The Wang-Frenkel pair potential (Wang, Ramirez-Hinestrosa, Dobnikar
//! and Frenkel, PCCP 22, 10624 (2020), with the exponents `mu = nu = 1`
//! as in LAMMPS' `pair_style wf/cut` and HOOMD-blue's `WangFrenkel`):
//! finite ranged, unshifted, with a quadratic tail at the cut-off.

/// The Wang-Frenkel pair potential (Wang, Ramirez-Hinestrosa, Dobnikar and
/// Frenkel, PCCP 22, 10624 (2020), with the exponents `mu = nu = 1` as in
/// LAMMPS' `pair_style wf/cut` and HOOMD-blue's `WangFrenkel`):
///
/// `U(r) = epsilon * alpha * ((sigma/r)^2 - 1) * ((rcut/r)^2 - 1)^2`
///
/// for `r < rcut` and zero otherwise. The normalization constant `alpha`
/// is chosen so the minimum of the potential is exactly `-epsilon`
/// (see [`WangFrenkel::alpha`]). Like the Lennard-Jones potential it is
/// repulsive below `sigma` and attractive above, but it is finite ranged
/// and goes to zero quadratically at the cut-off, so it needs no
/// shifting. The well depth `epsilon` is in Kelvin, `sigma` and the
/// cut-off in Angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WangFrenkel {
    /// Well depth `epsilon` in Kelvin: the potential minimum is
    /// `-epsilon`.
    pub epsilon: f64,
    /// Size parameter `sigma` in Angstrom: the potential is zero at
    /// `sigma`.
    pub sigma: f64,
    /// Cut-off radius in Angstrom (larger than `sigma`): the potential
    /// and its derivative are zero there and beyond.
    pub cutoff: f64,
}

impl WangFrenkel {
    /// A Wang-Frenkel force field with the given `epsilon` (Kelvin),
    /// `sigma` (Angstrom) and cut-off radius (Angstrom).
    pub fn new(epsilon: f64, sigma: f64, cutoff: f64) -> WangFrenkel {
        WangFrenkel {
            epsilon,
            sigma,
            cutoff,
        }
    }

    /// The normalization constant `alpha` (Wang 2020, LAMMPS `wf/cut`):
    /// `alpha = 27 m / (4 (m - 1)^3)` with `m = (rcut/sigma)^2`, chosen
    /// so the potential minimum is exactly `-epsilon`.
    pub fn alpha(&self) -> f64 {
        let m = self.cutoff * self.cutoff / (self.sigma * self.sigma);
        27.0 * m / (4.0 * (m - 1.0).powi(3))
    }

    /// The position of the potential minimum:
    /// `rmin = rcut * sqrt(3 / (1 + 2 (rcut/sigma)^2))`.
    pub fn r_min(&self) -> f64 {
        let m = self.cutoff * self.cutoff / (self.sigma * self.sigma);
        self.cutoff * (3.0 / (1.0 + 2.0 * m)).sqrt()
    }

    /// The pair energy (vir, upot) in Kelvin at the squared distance `r2`
    /// (Angstrom^2). The virial is `-r dU/dr`, like in the Lennard-Jones
    /// routines. Returns `(0.0, 0.0)` at the cut-off and beyond.
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        WangFrenkel::kernel(
            self.epsilon,
            self.alpha(),
            self.sigma * self.sigma,
            self.cutoff * self.cutoff,
            r2,
        )
    }

    /// The pair energy and virial `(vir, upot)` at the squared distance
    /// `r2` from the precomputed constants (`alpha`, `sigma^2`, the
    /// squared cut-off): the one place of the formula, used by
    /// [`WangFrenkel::energy_virial`] and the pair kernel of the hot
    /// loops. `(0, 0)` at the cut-off and beyond.
    #[inline]
    pub fn kernel(epsilon: f64, alpha: f64, sigma2: f64, rcutsq: f64, r2: f64) -> (f64, f64) {
        if r2 < rcutsq {
            let s2 = sigma2 / r2; // (sigma/r)^2
            let c2 = rcutsq / r2; // (rcut/r)^2
            let a = s2 - 1.0;
            let b = c2 - 1.0;
            let pref = epsilon * alpha;
            (
                pref * (2.0 * s2 * b * b + 4.0 * c2 * a * b),
                pref * a * b * b,
            )
        } else {
            (0.0, 0.0)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::WangFrenkel;

    #[test]
    fn wang_frenkel_minimum_is_minus_epsilon() {
        // alpha and rmin as in Wang 2020 / the LAMMPS wf/cut docs:
        // alpha = 27 m / (4 (m-1)^3), rmin = rcut sqrt(3/(1+2m)), m = (rcut/sigma)^2.
        for &(sigma, cutoff) in &[(1.0, 1.5), (3.405, 8.5), (2.0, 2.4)] {
            let wf = WangFrenkel::new(119.8, sigma, cutoff);
            let m = cutoff * cutoff / (sigma * sigma);
            assert_eq!(wf.alpha(), 27.0 * m / (4.0 * (m - 1.0).powi(3)));
            assert_eq!(wf.r_min(), cutoff * (3.0 / (1.0 + 2.0 * m)).sqrt());
            // The potential minimum is exactly -epsilon.
            let (_, upot) = wf.energy_virial(wf.r_min() * wf.r_min());
            assert!(
                (upot + wf.epsilon).abs() < 1e-9 * wf.epsilon,
                "minimum {upot} is not -{}",
                wf.epsilon
            );
        }
    }

    #[test]
    fn wang_frenkel_shape_virial_and_cutoff() {
        let wf = WangFrenkel::new(119.8, 3.405, 6.0);
        // Zero at sigma and at the cut-off, attractive in between,
        // repulsive inside sigma.
        assert_eq!(wf.energy_virial(wf.sigma * wf.sigma).1, 0.0);
        assert_eq!(wf.energy_virial(wf.cutoff * wf.cutoff), (0.0, 0.0));
        assert_eq!(wf.energy_virial(wf.cutoff * wf.cutoff * 1.1), (0.0, 0.0));
        let (v_mid, u_mid) = wf.energy_virial(5.0 * 5.0);
        assert!(u_mid < 0.0);
        assert!(
            v_mid < 0.0,
            "at the minimum the virial is zero, and it is negative on the attractive slope"
        );
        let (v_in, u_in) = wf.energy_virial(2.0 * 2.0);
        assert!(u_in > 0.0);
        assert!(v_in > 0.0);
        // The virial is -r dU/dr: check against a central difference.
        for &r in &[2.0, 3.0, 4.0, 5.0, 5.9] {
            let h = 1e-6 * r;
            let um = wf.energy_virial((r - h) * (r - h)).1;
            let up = wf.energy_virial((r + h) * (r + h)).1;
            let fd = -r * (up - um) / (2.0 * h);
            let (v, _) = wf.energy_virial(r * r);
            assert!((v - fd).abs() < 1e-5 * fd.abs().max(1.0), "virial at r={r}");
        }
    }
}
