//! Port of `FORTRAN/Source/epart.f`: energy of a single particle.

use crate::system::System;

impl System {
    /// Compute the energy and virial at `position` in this system,
    /// excluding the interaction with the particle at local index
    /// `exclude` (its own contribution). Pass `exclude = None` for a test
    /// insertion (FORTRAN passes `Ipart = 0`). Returns `(vir, upot)`.
    pub fn epart(&self, position: [f64; 3], exclude: Option<usize>) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;

        for (i, p) in self.particles.iter().enumerate() {
            // FORTRAN: If(Ibox(I).Eq.Ib.And.I.Ne.Ipart)
            if Some(i) == exclude {
                continue;
            }

            let mut dx = p.position[0] - position[0];
            let mut dy = p.position[1] - position[1];
            let mut dz = p.position[2] - position[2];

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

        (vir, upot)
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};
    use crate::system::System;

    /// Lennard-Jones pair potential and virial as computed by epart.f.
    fn lj_pair(s: &System, r: f64) -> (f64, f64) {
        let x = 1.0 / r.powi(6);
        (
            48.0 * x * (x - 0.5),    // virial
            4.0 * x * (x - 1.0) - s.ecut, // shifted potential
        )
    }

    #[test]
    fn single_pair_at_unit_distance() {
        let mut s = test_ensemble(2, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[0].particles[1].position = [2.0, 1.0, 1.0];
        let (vir, upot) = s.systems[0].epart([2.0, 1.0, 1.0], Some(1));
        let (exp_vir, exp_u) = lj_pair(&s.systems[0], 1.0);
        assert!((upot - exp_u).abs() < 1e-12);
        assert!((vir - exp_vir).abs() < 1e-12);
        // Particle 1 sees the same pair.
        let (vir0, u0) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0));
        assert_eq!(upot, u0);
        assert_eq!(vir, vir0);
    }

    #[test]
    fn pair_beyond_cutoff_contributes_nothing() {
        let mut s = test_ensemble(2, 20.0, 1.0, 1);
        s.systems[0].particles[0].position = [0.0; 3];
        s.systems[0].particles[1].position = [2.6, 0.0, 0.0]; // > cut-off 2.5
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0));
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn minimum_image_wraps_through_boundary() {
        let mut s = test_ensemble(2, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [0.0; 3];
        s.systems[0].particles[1].position = [7.5, 0.0, 0.0]; // image distance 0.5
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0));
        let (exp_vir, exp_u) = lj_pair(&s.systems[0], 0.5);
        assert!((upot - exp_u).abs() < 1e-9);
        assert!((vir - exp_vir).abs() < 1e-6);
    }

    #[test]
    fn insertion_excludes_no_particle() {
        let s = test_ensemble(4, 8.0, 1.0, 1);
        // Insertion point far from all particles (box corner region).
        let (vir, upot) = s.systems[0].epart([7.9, 7.9, 7.9], None);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn self_contribution_is_excluded_for_existing_particle() {
        let mut s = test_ensemble(1, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        let (vir, upot) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0));
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn particles_of_other_systems_are_not_seen() {
        let mut s = test_gibbs_ensemble(1, 1, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[1].particles[0].position = [1.5, 1.0, 1.0]; // would interact strongly if in the same box
        let (_, upot) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0));
        assert_eq!(upot, 0.0);
        let (_, upot2) = s.systems[1].epart([1.5, 1.0, 1.0], Some(0));
        assert_eq!(upot2, 0.0);
    }

    #[test]
    fn energy_at_cutoff_radius_is_zero() {
        let mut s = test_ensemble(2, 20.0, 1.0, 1);
        s.systems[0].particles[0].position = [0.0; 3];
        s.systems[0].particles[1].position = [2.5, 0.0, 0.0]; // exactly the cut-off: R2.Lt.Rcutsq is strict
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0));
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }
}
