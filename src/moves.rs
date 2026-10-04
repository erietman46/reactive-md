//! Port of `FORTRAN/Source/move.f`: displace a randomly selected particle.
//!
//! The pair energies of the trial come from the Verlet neighbor list
//! (`crate::verlet`): the trial displacement stays inside the skin of
//! the list, so no rebuild is forced by a trial itself.

use crate::accept::accept;
use crate::system::Ensemble;

impl Ensemble {
    /// Displace a randomly selected particle. `av` accumulates the
    /// acceptance statistics: `av[0]` accepted, `av[1]` attempted
    /// (FORTRAN arguments `Av1`, `Av2`).
    pub fn move_particle(&mut self, av: &mut [f64; 2], delta: f64) {
        if self.npart() == 0 {
            return;
        }

        // FORTRAN: Ipart = 1 + Int(Dble(Npart)*Randomnumber())
        let (isys, ipart) = self.select_particle();

        // FORTRAN draws the x, y and z displacements in that order.
        let dx = (2.0 * self.random() - 1.0) * delta;
        let dy = (2.0 * self.random() - 1.0) * delta;
        let dz = (2.0 * self.random() - 1.0) * delta;

        let bl = self.systems[isys].box_.length();

        let old = self.systems[isys].particles[ipart].position;
        let mut new = old;

        // Put back in the box.
        for (c, d) in new.iter_mut().zip([dx, dy, dz]) {
            *c += d;
            if *c < 0.0 {
                *c += bl;
            } else if *c > bl {
                *c -= bl;
            }
        }

        // The probe is the particle itself, of its own species. The pair
        // energy is gathered over the Verlet-list neighbors of the
        // particle instead of all particles (the trial displacement
        // stays inside the skin of the list, see `verlet.rs`).
        let species = self.systems[isys].particles[ipart].species;

        self.systems[isys].ensure_neighbor_list(delta);
        let (virold, uold) = self.systems[isys].epart_list(ipart, old, species);
        let (virnew, unew) = self.systems[isys].epart_list(ipart, new, species);

        let laccept = accept(&mut self.rng, (-self.beta * (unew - uold)).exp());

        av[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            // The physical displacement is the trial offset (the wrap
            // back into the box does not change any pair distance);
            // one add per acceptance drives the rebuild trigger.
            let dist = (dx * dx + dy * dy + dz * dz).sqrt();

            let sys = &mut self.systems[isys];
            sys.etotal += unew - uold;
            sys.vtotal += virnew - virold;

            sys.note_accepted_move(ipart, dist);
            sys.particles[ipart].position = new;
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::test_ensemble;
    use crate::system::Ensemble;

    /// Fill etotal/vtotal of every system from a fresh etot calculation.
    fn refresh(ens: &mut Ensemble) {
        for sys in &mut ens.systems {
            let (v, e) = sys.etot();
            sys.vtotal = v;
            sys.etotal = e;
        }
    }

    /// All particle positions of the ensemble, box by box.
    fn positions(ens: &Ensemble) -> Vec<Vec<[f64; 3]>> {
        ens.systems
            .iter()
            .map(|sys| sys.particles.iter().map(|p| p.position).collect())
            .collect()
    }

    #[test]
    fn zero_particles_is_a_no_op() {
        let mut s = test_ensemble(0, 8.0, 1.0, 1);
        let mut av = [0.0; 2];
        s.move_particle(&mut av, 0.5);
        assert_eq!(av, [0.0, 0.0]);
    }

    #[test]
    fn zero_delta_changes_nothing() {
        let mut s = test_ensemble(8, 8.0, 0.7, 1);
        refresh(&mut s);
        let before = positions(&s);
        let etotal: Vec<f64> = s.systems.iter().map(|sys| sys.etotal).collect();
        let mut av = [0.0; 2];
        for _ in 0..50 {
            s.move_particle(&mut av, 0.0);
        }
        assert_eq!(av, [50.0, 50.0]); // factor exp(0) = 1 is always accepted
        assert_eq!(positions(&s), before);
        assert_eq!(
            s.systems.iter().map(|sys| sys.etotal).collect::<Vec<_>>(),
            etotal
        );
    }

    #[test]
    fn bookkeeping_stays_consistent() {
        let mut s = test_ensemble(10, 8.0, 0.7, 42);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..500 {
            s.move_particle(&mut av, 0.5);
        }
        assert_eq!(av[1], 500.0);
        assert!(av[0] > 0.0);
        // Incrementally updated energies must match a full recomputation.
        let (v, e) = s.systems[0].etot();
        assert!(
            (e - s.systems[0].etotal).abs() < 1e-8 * (1.0 + e.abs()),
            "etotal {} vs recomputed {e}",
            s.systems[0].etotal
        );
        assert!(
            (v - s.systems[0].vtotal).abs() < 1e-8 * (1.0 + v.abs()),
            "vtotal {} vs recomputed {v}",
            s.systems[0].vtotal
        );
        // Coordinates stay inside the box.
        for sys in &s.systems {
            for p in &sys.particles {
                for c in p.position {
                    assert!((0.0..=sys.box_.length()).contains(&c));
                }
            }
        }
    }

    #[test]
    fn attempts_counter_counts_every_call() {
        let mut s = test_ensemble(4, 8.0, 0.7, 9);
        let mut av = [0.0; 2];
        for n in 1..=100 {
            s.move_particle(&mut av, 2.0);
            assert_eq!(av[1], n as f64);
        }
    }
}
