//! Port of `FORTRAN/Source/commons.inc`: the global simulation state.
//!
//! The FORTRAN code shares this state between all subroutines through the
//! common block `/Mycomms/`; in this port it lives in the [`System`] struct.
//!
//! All box and particle indices are 0-based in this port (the FORTRAN code
//! is 1-based): particles run over `0..npart`, boxes over `0..nbox`, and a
//! particle resides in box `0` or box `1`.

use rand::RngExt;
use rand_mt::Mt;

/// Maximum number of particles (`Parameter (Maxpart = 512)`).
pub const MAXPART: usize = 512;

/// Global simulation state (the common block `/Mycomms/`).
///
/// The MT19937 random number generator is the one deliberate difference with
/// the FORTRAN code: instead of `randomnumber.f` / `ran_uniform.f` we use the
/// `rand_mt` crate through the `rand` crate.
pub struct System {
    /// Number of particles (`Npart`).
    pub npart: usize,
    /// In which box is a particle (`Ibox`), 0-based.
    pub ibox: Vec<usize>,
    /// Number of particles per box (`Npbox`).
    pub npbox: [usize; 2],
    /// Number of boxes (`Nbox`): 2 for the Gibbs ensemble, 1 for the others.
    pub nbox: usize,
    /// Coordinates (`Rx`, `Ry`, `Rz`).
    pub rx: Vec<f64>,
    pub ry: Vec<f64>,
    pub rz: Vec<f64>,
    /// Box lengths (`Box`), indexed by box.
    pub box_: [f64; 2],
    /// Cut-off energy (`Ecut`): Lennard-Jones potential at the cut-off.
    pub ecut: f64,
    /// Cut-off radius squared (`Rcutsq`).
    pub rcutsq: f64,
    /// 1 / temperature (`Beta`).
    pub beta: f64,
    /// Total energy of a box (`Etotal`).
    pub etotal: [f64; 2],
    /// Total virial of a box (`Vtotal`).
    pub vtotal: [f64; 2],
    /// Random number generator (MT19937 via the `rand_mt` crate).
    pub rng: Mt,
}

impl System {
    /// Create an empty system with the given number of boxes, temperature
    /// and RNG seed. The cut-off must be set with [`System::set_lj_cutoff`].
    pub fn new(nbox: usize, temp: f64, seed: u32) -> System {
        System {
            npart: 0,
            ibox: vec![0; MAXPART],
            npbox: [0; 2],
            nbox,
            rx: vec![0.0; MAXPART],
            ry: vec![0.0; MAXPART],
            rz: vec![0.0; MAXPART],
            box_: [0.0, 0.0],
            ecut: 0.0,
            rcutsq: 0.0,
            beta: 1.0 / temp,
            etotal: [0.0, 0.0],
            vtotal: [0.0, 0.0],
            rng: Mt::new(seed),
        }
    }

    /// Set the cut-off radius and cut-off energy as in `mc.f`:
    /// `Rcutsq = (2.5)^2`, `Ecut = 4*inv6*(inv6 - 1)` with `inv6 = 1/2.5^6`
    /// (the shifted Lennard-Jones potential at the cut-off).
    pub fn set_lj_cutoff(&mut self) {
        self.rcutsq = 2.5f64 * 2.5;
        let inv6 = 1.0 / self.rcutsq.powi(3);
        self.ecut = 4.0 * inv6 * (inv6 - 1.0);
    }

    /// Uniform random number in [0, 1): the port of `Randomnumber()` /
    /// `Ran_Uniform()`, now backed by MT19937.
    pub fn random(&mut self) -> f64 {
        self.rng.random()
    }
}

/// Test helpers shared by the unit tests of the other modules.
#[cfg(test)]
pub(crate) mod testing {
    use super::*;

    /// A system with `npart` particles on a simple cubic lattice in box 0,
    /// both boxes of length `box_len`, temperature `temp`, RNG `seed`.
    pub fn test_system(npart: usize, box_len: f64, temp: f64, seed: u32) -> System {
        let mut s = System::new(1, temp, seed);
        s.set_lj_cutoff();
        s.box_ = [box_len, box_len];
        s.npart = npart;
        s.npbox = [npart, 0];
        let n = (npart as f64).cbrt().ceil() as usize;
        let step = box_len / n as f64;
        let mut k = 0;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    if k < npart {
                        s.rx[k] = (ix as f64 + 0.5) * step;
                        s.ry[k] = (iy as f64 + 0.5) * step;
                        s.rz[k] = (iz as f64 + 0.5) * step;
                        k += 1;
                    }
                }
            }
        }
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::test_system;

    #[test]
    fn new_initializes_state() {
        let s = System::new(2, 0.5, 42);
        assert_eq!(s.npart, 0);
        assert_eq!(s.nbox, 2);
        assert_eq!(s.ibox.len(), MAXPART);
        assert_eq!(s.rx.len(), MAXPART);
        assert_eq!(s.beta, 2.0);
        assert_eq!(s.npbox, [0, 0]);
        assert_eq!(s.etotal, [0.0, 0.0]);
    }

    #[test]
    fn lj_cutoff_matches_fortran() {
        // mc.f: Rcutsq = (2.5d0)**2, Ecut = Rcutsq**3; Ecut = 1/Ecut;
        //      Ecut = 4*Ecut*(Ecut-1)
        let mut s = System::new(1, 1.0, 0);
        s.set_lj_cutoff();
        assert_eq!(s.rcutsq, 6.25);
        let inv6 = 1.0f64 / 2.5f64.powi(6);
        assert_eq!(s.ecut, 4.0 * inv6 * (inv6 - 1.0));
        // The Lennard-Jones potential at the cut-off radius.
        assert!((s.ecut - 4.0 * (inv6 * inv6 - inv6)).abs() < 1e-15);
    }

    #[test]
    fn random_is_in_unit_interval_and_reproducible() {
        let mut a = test_system(0, 8.0, 1.0, 123);
        let mut b = test_system(0, 8.0, 1.0, 123);
        for _ in 0..1000 {
            let x = a.random();
            let y = b.random();
            assert_eq!(x, y);
            assert!((0.0..1.0).contains(&x));
        }
        let mut c = test_system(0, 8.0, 1.0, 124);
        assert_ne!(a.random(), c.random());
    }

    #[test]
    fn random_matches_direct_mt19937_stream() {
        let mut s = test_system(0, 8.0, 2.0, 7);
        let mut mt = Mt::new(7);
        for _ in 0..10 {
            let direct: f64 = mt.random();
            assert_eq!(s.random(), direct);
        }
    }
}
