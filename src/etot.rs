//! Port of `FORTRAN/Source/etot.f`: total energy of a box.

use crate::system::System;

impl System {
    /// Compute the total energy and virial of this system.
    /// Returns `(vir, upot)`.
    ///
    /// The pair parameters come from the precomputed species table - no
    /// mixing rules or cut-off constants are evaluated in this loop.
    pub fn etot(&self) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;

        for i in 0..self.particles.len() {
            for j in i + 1..self.particles.len() {
                // The precomputed kernel of the two species.
                let pair =
                    &self.pair_potentials[self.particles[i].species][self.particles[j].species];

                let mut dx = self.particles[i].position[0] - self.particles[j].position[0];
                let mut dy = self.particles[i].position[1] - self.particles[j].position[1];
                let mut dz = self.particles[i].position[2] - self.particles[j].position[2];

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

                let r2 = dx * dx + dy * dy + dz * dz;

                let (dvir, dupot) = pair.energy_virial(r2);
                upot += dupot;
                vir += dvir;
            }
        }

        (vir, upot)
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};
    use crate::forcefields::{ForceField, LennardJones, WangFrenkel};
    use crate::system::{Component, Ensemble};

    #[test]
    fn single_pair() {
        let mut s = test_ensemble(2, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[0].particles[1].position = [2.0, 1.0, 1.0];
        let (vir, upot) = s.systems[0].etot();
        let x = 1.0f64; // r = 1: (sigma/r)^6 = 1
        assert!(
            (upot - (4.0 * x * (x - 1.0) - LennardJones::default().cutoff_energy())).abs() < 1e-12
        );
        assert!((vir - 48.0 * x * (x - 0.5)).abs() < 1e-12);
    }

    #[test]
    fn mixed_force_fields_combine_pairwise() {
        // Two species: etot must use the precomputed cross pair of the
        // species table (Lorentz-Berthelot mixing).
        let a = Component {
            name: "A".to_string(),
            mass: 1.0,
            force_field: ForceField::lennard_jones(1.0, 1.0, 3.0),
        };
        let b = Component {
            name: "B".to_string(),
            mass: 2.0,
            force_field: ForceField::lennard_jones(4.0, 2.0, 3.0),
        };
        let mut s = Ensemble::new(&[20.0], 1.0, 1, &[a.clone(), b.clone()]);
        s.systems[0].add_particle(a.make_particle([0.0; 3], 0));
        s.systems[0].add_particle(b.make_particle([2.0, 0.0, 0.0], 1));

        let (vir, upot) = s.systems[0].etot();

        let pair = ForceField::combine(&a.force_field, &b.force_field);
        let lj = LennardJones::new(pair.epsilon(), pair.sigma(), pair.cutoff());
        let x = (lj.sigma / 2.0f64).powi(6);
        assert!((upot - (4.0 * lj.epsilon * x * (x - 1.0) - lj.cutoff_energy())).abs() < 1e-12);
        assert!((vir - 48.0 * lj.epsilon * x * (x - 0.5)).abs() < 1e-12);
    }

    #[test]
    fn wang_frenkel_pairs_counted_by_etot() {
        let component = Component {
            name: "Ar".to_string(),
            mass: 39.948,
            force_field: ForceField::wang_frenkel(119.8, 3.405, 6.0),
        };
        let mut s = Ensemble::new(&[20.0], 1.0, 1, &[component.clone()]);
        s.systems[0].add_particle(component.make_particle([0.0; 3], 0));
        s.systems[0].add_particle(component.make_particle([4.0, 0.0, 0.0], 0));

        let (vir, upot) = s.systems[0].etot();

        let expected = WangFrenkel::new(119.8, 3.405, 6.0).energy_virial(4.0 * 4.0);
        assert!((upot - expected.1).abs() < 1e-9);
        assert!((vir - expected.0).abs() < 1e-9);
        assert!(upot < 0.0);
    }

    #[test]
    fn empty_system_has_zero_energy() {
        let s = test_ensemble(0, 8.0, 1.0, 1);
        assert_eq!(s.systems[0].etot(), (0.0, 0.0));
        let s = test_ensemble(1, 8.0, 1.0, 1);
        assert_eq!(s.systems[0].etot(), (0.0, 0.0));
    }

    #[test]
    fn etot_is_half_the_sum_of_epart() {
        let mut s = test_ensemble(8, 8.0, 1.0, 5);
        // Jitter the lattice so not all distances are the same.
        for (i, p) in s.systems[0].particles.iter_mut().enumerate() {
            p.position[0] += 0.13 * (i as f64 % 3.0) - 0.1;
        }
        let (vir_tot, upot_tot) = s.systems[0].etot();
        let mut sum_u = 0.0;
        let mut sum_v = 0.0;
        for i in 0..s.systems[0].npart() {
            let (v, u) = s.systems[0].epart(s.systems[0].particles[i].position, Some(i), s.systems[0].particles[i].species);
            sum_u += u;
            sum_v += v;
        }
        assert!((upot_tot - 0.5 * sum_u).abs() < 1e-9 * (1.0 + upot_tot.abs()));
        assert!((vir_tot - 0.5 * sum_v).abs() < 1e-9 * (1.0 + vir_tot.abs()));
    }

    #[test]
    fn two_systems_are_independent() {
        let mut s = test_gibbs_ensemble(2, 2, 8.0, 1.0, 1);
        // Give both systems the same close pair; even though the pairs are
        // within the cut-off of each other across the boxes, each system
        // only counts its own pair.
        let positions = [[1.0, 1.0, 1.0], [2.0, 1.0, 1.0]];
        for sys in &mut s.systems {
            for (p, &pos) in sys.particles.iter_mut().zip(&positions) {
                p.position = pos;
            }
        }
        let (v0, u0) = s.systems[0].etot();
        let (v1, u1) = s.systems[1].etot();
        // Both boxes contain one close pair; energies must match.
        assert_eq!(u0, u1);
        assert_eq!(v0, v1);
        assert!(u0.abs() > 1e-3, "the pair is within the cut-off: {u0}");
    }
}
