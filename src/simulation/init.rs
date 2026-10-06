//! Port of `FORTRAN/Source/init.f`: generate an initial configuration.

use crate::moves::accept::accept;
use crate::system::Ensemble;

impl Ensemble {
    /// Generate an initial configuration: random particle positions
    /// followed by Monte Carlo displacements to remove initial overlaps
    /// (FORTRAN `Subroutine Init`). The systems are emptied first and
    /// `counts[s]` particles of species `s` are distributed over the
    /// boxes; every particle gets the component of its species.
    pub fn init(&mut self, counts: &[usize]) {
        let v0 = self.systems[0].box_.volume();
        let v1 = self
            .systems
            .get(1)
            .map(|s| s.box_.volume())
            .unwrap_or(0.0);

        // Fraction of the total volume of box 1.
        let fac = v0 / (v0 + v1);

        for sys in &mut self.systems {
            sys.particles.clear();
            sys.invalidate_neighbor_list();
        }

        // Generate random coordinates and place particles in a box.
        let npart: usize = counts.iter().sum();
        for (species, &count) in counts.iter().enumerate() {
            for _ in 0..count {
                let ib = if self.nbox() == 1 {
                    0
                } else if self.random() < fac {
                    0
                } else {
                    1
                };

                let bl = self.systems[ib].box_.length();
                let position = [
                    self.random() * bl,
                    self.random() * bl,
                    self.random() * bl,
                ];

                let particle = self.components[species].make_particle(position, species);
                self.systems[ib].add_particle(particle);
            }
        }

        // Monte Carlo displacements to remove initial overlaps.
        // Note: like init.f, these moves are accepted with
        // exp(-0.5*(Unew-Uold)) (temperature 2).
        for _ in 0..npart * 50 {
            let (isys, ipart) = self.select_particle();

            // FORTRAN draws x, y and z displacements in that order.
            let dx = self.random() - 0.5;
            let dy = self.random() - 0.5;
            let dz = self.random() - 0.5;

            let bl = self.systems[isys].box_.length();

            let old = self.systems[isys].particles[ipart].position;
            let mut new = old;

            for (c, d) in new.iter_mut().zip([dx, dy, dz]) {
                *c += d;
                if *c < 0.0 {
                    *c += bl;
                } else if *c > bl {
                    *c -= bl;
                }
            }

            // The probe is the particle itself, of its own species.
            // force field. Like the production moves the pair energy
            // is gathered over the Verlet-list neighbors of the
            // particle (the equilibration displacement is 0.5 per axis,
            // as it is in init.f).
            let species = self.systems[isys].particles[ipart].species;

            const EQUIL_DELTA: f64 = 0.5;
            self.systems[isys].ensure_neighbor_list(EQUIL_DELTA);
            let (_, uold) = self.systems[isys].epart_list(ipart, old, species);
            let (_, unew) = self.systems[isys].epart_list(ipart, new, species);

            if accept(&mut self.rng, (-0.5 * (unew - uold)).exp()) {
                let dist = (dx * dx + dy * dy + dz * dz).sqrt();
                self.systems[isys].note_accepted_move(ipart, dist);
                self.systems[isys].particles[ipart].position = new;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};
    use crate::system::{Component, Ensemble};

    /// All particle positions of the ensemble, box by box.
    fn positions(ens: &Ensemble) -> Vec<Vec<[f64; 3]>> {
        ens.systems
            .iter()
            .map(|sys| sys.particles.iter().map(|p| p.position).collect())
            .collect()
    }

    #[test]
    fn single_box_places_all_particles_in_box_zero() {
        let mut s = Ensemble::new(&[8.0], 1.0, 42, &[Component::new("LJ")]);
        s.init(&[27]);
        assert_eq!(s.nbox(), 1);
        assert_eq!(s.systems[0].npart(), 27);
        for p in &s.systems[0].particles {
            for c in p.position {
                assert!((0.0..=8.0).contains(&c));
            }
        }
    }

    #[test]
    fn two_boxes_split_the_particles() {
        let mut s = test_gibbs_ensemble(0, 0, 8.0, 1.0, 7);
        s.init(&[40]);
        assert_eq!(s.npart(), 40);
        assert!(s.systems[0].npart() > 0 && s.systems[1].npart() > 0);
        for sys in &s.systems {
            for p in &sys.particles {
                for c in p.position {
                    assert!((0.0..=8.0).contains(&c));
                }
            }
        }
        // Both boxes are roughly equally likely (equal sizes).
        assert!(s.systems[0].npart() + s.systems[1].npart() == 40);
    }

    #[test]
    fn deterministic_for_fixed_seed() {
        let mut a = test_ensemble(0, 8.0, 1.0, 99);
        let mut b = test_ensemble(0, 8.0, 1.0, 99);
        a.init(&[8]);
        b.init(&[8]);
        assert_eq!(positions(&a), positions(&b));
        assert_eq!(a.npart(), b.npart());
    }

    #[test]
    fn overlaps_are_reduced_by_the_equilibration_moves() {
        let mut s = test_ensemble(0, 8.0, 1.0, 42);
        s.init(&[32]);
        // After 50*Npart equilibration moves at effective temperature 2,
        // no two particles may sit on top of each other.
        for sys in &s.systems {
            for i in 0..sys.npart() {
                for j in i + 1..sys.npart() {
                    let d2 = (sys.particles[i].position[0] - sys.particles[j].position[0])
                        .powi(2)
                        + (sys.particles[i].position[1] - sys.particles[j].position[1])
                            .powi(2)
                        + (sys.particles[i].position[2] - sys.particles[j].position[2])
                            .powi(2);
                    assert!(d2 > 0.25, "particles {i} and {j} overlap");
                }
            }
        }
    }

    #[test]
    fn empty_system_initializes_cleanly() {
        let mut s = Ensemble::new(&[8.0], 1.0, 1, &[Component::new("LJ")]);
        s.init(&[0]);
        assert_eq!(s.npart(), 0);
        assert_eq!(s.systems[0].npart(), 0);
    }
}
