//! Port of `FORTRAN/Source/epart.f`: energy of a single particle.

use crate::system::System;

impl System {
    /// Compute the energy and virial of particle `ipart` in box `ib` at
    /// position `(xi, yi, zi)`. Pass `ipart = None` for a test insertion
    /// (FORTRAN passes `Ipart = 0`). Returns `(vir, upot)`.
    pub fn epart(
        &self,
        ib: usize,
        xi: f64,
        yi: f64,
        zi: f64,
        ipart: Option<usize>,
    ) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_[ib];
        let hbx = 0.5 * bx;

        for i in 0..self.npart {
            // FORTRAN: If(Ibox(I).Eq.Ib.And.I.Ne.Ipart)
            if self.ibox[i] == ib && Some(i) != ipart {
                let mut dx = self.rx[i] - xi;
                let mut dy = self.ry[i] - yi;
                let mut dz = self.rz[i] - zi;

                // Minimum image convention.
                if dx > hbx {
                    dx -= bx;
                } else if dx < -hbx {
                    dx += bx;
                }
                if dy > hbx {
                    dy -= bx;
                } else if dy < -hbx {
                    dy += bx;
                }
                if dz > hbx {
                    dz -= bx;
                } else if dz < -hbx {
                    dz += bx;
                }

                let mut r2 = dx * dx + dy * dy + dz * dz;

                if r2 < self.rcutsq {
                    r2 = 1.0 / r2;
                    r2 = r2 * r2 * r2; // 1/r^6
                    upot += 4.0 * r2 * (r2 - 1.0) - self.ecut;
                    vir += 48.0 * r2 * (r2 - 0.5);
                }
            }
        }

        (vir, upot)
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::test_system;
    use crate::system::System;

    /// Lennard-Jones pair potential and virial as computed by epart.f.
    fn lj_pair(s: &System, r: f64) -> (f64, f64) {
        let x = 1.0 / r.powi(6);
        (
            48.0 * x * (x - 0.5), // virial
            4.0 * x * (x - 1.0) - s.ecut, // shifted potential
        )
    }

    #[test]
    fn single_pair_at_unit_distance() {
        let mut s = test_system(2, 8.0, 1.0, 1);
        s.rx[0] = 1.0;
        s.ry[0] = 1.0;
        s.rz[0] = 1.0;
        s.rx[1] = 2.0;
        s.ry[1] = 1.0;
        s.rz[1] = 1.0;
        let (vir, upot) = s.epart(0, 2.0, 1.0, 1.0, Some(1));
        let (exp_vir, exp_u) = lj_pair(&s, 1.0);
        assert!((upot - exp_u).abs() < 1e-12);
        assert!((vir - exp_vir).abs() < 1e-12);
        // Particle 1 sees the same pair.
        let (vir0, u0) = s.epart(0, 1.0, 1.0, 1.0, Some(0));
        assert_eq!(upot, u0);
        assert_eq!(vir, vir0);
    }

    #[test]
    fn pair_beyond_cutoff_contributes_nothing() {
        let mut s = test_system(2, 20.0, 1.0, 1);
        s.rx[0] = 0.0;
        s.rx[1] = 2.6; // > cut-off 2.5
        let (vir, upot) = s.epart(0, 0.0, 0.0, 0.0, Some(0));
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn minimum_image_wraps_through_boundary() {
        let mut s = test_system(2, 8.0, 1.0, 1);
        s.rx[0] = 0.0;
        s.rx[1] = 7.5; // image distance 0.5
        s.ry[1] = 0.0;
        s.rz[1] = 0.0;
        let (vir, upot) = s.epart(0, 0.0, 0.0, 0.0, Some(0));
        let (exp_vir, exp_u) = lj_pair(&s, 0.5);
        assert!((upot - exp_u).abs() < 1e-9);
        assert!((vir - exp_vir).abs() < 1e-6);
    }

    #[test]
    fn insertion_excludes_no_particle() {
        let s = test_system(4, 8.0, 1.0, 1);
        // Insertion point far from all particles (box corner region).
        let (vir, upot) = s.epart(0, 7.9, 7.9, 7.9, None);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn self_contribution_is_excluded_for_existing_particle() {
        let mut s = test_system(1, 8.0, 1.0, 1);
        s.rx[0] = 1.0;
        let (vir, upot) = s.epart(0, 1.0, 1.0, 1.0, Some(0));
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn only_particles_in_box_ib_are_seen() {
        let mut s = test_system(2, 8.0, 1.0, 1);
        s.nbox = 2;
        s.ibox[1] = 1;
        s.rx[0] = 1.0;
        s.rx[1] = 1.5; // would interact strongly if in the same box
        let (_, upot) = s.epart(0, 1.0, 1.0, 1.0, Some(0));
        assert_eq!(upot, 0.0);
        let (_, upot2) = s.epart(1, 1.5, 1.0, 1.0, Some(1));
        assert_eq!(upot2, 0.0);
    }

    #[test]
    fn energy_at_cutoff_radius_is_zero() {
        let mut s = test_system(2, 20.0, 1.0, 1);
        s.rx[0] = 0.0;
        s.rx[1] = 2.5; // exactly the cut-off: R2.Lt.Rcutsq is strict
        let (vir, upot) = s.epart(0, 0.0, 0.0, 0.0, Some(0));
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }
}
