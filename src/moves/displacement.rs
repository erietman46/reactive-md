//! Port of `FORTRAN/Source/move.f`: displace a randomly selected particle.
//!
//! The pair energies of the trial come from the Verlet neighbor list
//! (`crate::neighbors`): the trial displacement stays inside the skin of
//! the list, so no rebuild is forced by a trial itself.

use crate::moves::accept::accept;
use crate::system::Ensemble;

/// Acceptance rule of a displacement: `exp(-beta (U_new - U_old))`.
#[inline]
pub fn displacement_factor(beta: f64, uold: f64, unew: f64) -> f64 {
    (-beta * (unew - uold)).exp()
}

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
        // stays inside the skin of the list, see `crate::neighbors`).
        let species = self.systems[isys].particles[ipart].species;

        self.systems[isys].ensure_neighbor_list(delta);
        let (virold, uold) = self.systems[isys].epart_list(ipart, old, species);
        let (virnew, unew) = self.systems[isys].epart_list(ipart, new, species);

        let laccept = accept(&mut self.rng, displacement_factor(self.beta, uold, unew));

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
    use super::displacement_factor;
    use crate::moves::testing::refresh;
    use crate::system::testing::test_ensemble;
    use crate::system::Ensemble;

    /// All particle positions of the ensemble, box by box.
    fn positions(ens: &Ensemble) -> Vec<Vec<[f64; 3]>> {
        ens.systems
            .iter()
            .map(|sys| sys.particles.iter().map(|p| p.position).collect())
            .collect()
    }

    #[test]
    fn acceptance_rule_is_the_boltzmann_factor_of_the_energy_change() {
        assert_eq!(displacement_factor(0.5, 1.0, 3.0), (-1.0f64).exp());
        assert_eq!(displacement_factor(0.5, 3.0, 1.0), 1.0f64.exp());
        assert_eq!(displacement_factor(2.0, -4.0, -4.0), 1.0);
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

    #[test]
    fn displacements_sample_the_boltzmann_pair_distribution() {
        // Detailed balance check: two LJ particles (epsilon = T, sigma = 1,
        // cut-off 2.5, box 6), so the minimum-image distance r < L/2 has
        // P(r) ~ r^2 exp(-u(r)/T). Compared: the fraction of r < 1.5
        // among r < 3, exact by a midpoint integral over the code's own
        // pair energy.
        let box_len = 6.0;
        let mut pair = test_ensemble(2, box_len, 1.0, 1);
        let mut weight = |r: f64| {
            pair.systems[0].particles[0].position = [0.5, 0.5, 0.5];
            pair.systems[0].particles[1].position = [0.5 + r, 0.5, 0.5];
            r * r * (-pair.beta * pair.systems[0].etot().1).exp()
        };
        let integral = |w: &mut dyn FnMut(f64) -> f64, a: f64, b: f64| {
            let n = 3000;
            let h = (b - a) / n as f64;
            (0..n).map(|i| w(a + (i as f64 + 0.5) * h)).sum::<f64>() * h
        };
        let exact = integral(&mut weight, 0.0, 1.5) / integral(&mut weight, 0.0, 3.0);

        let mut s = test_ensemble(2, box_len, 1.0, 7);
        refresh(&mut s);
        let mut av = [0.0; 2];
        let (mut near, mut inside) = (0.0, 0.0);
        for step in 0..400_000 {
            s.move_particle(&mut av, 1.0);
            if step < 10_000 {
                continue;
            }
            let [a, b] = [s.systems[0].particles[0].position, s.systems[0].particles[1].position];
            let r = (0..3)
                .map(|k| {
                    let d = b[k] - a[k];
                    let d = d - box_len * (d / box_len).round();
                    d * d
                })
                .sum::<f64>()
                .sqrt();
            if r < 3.0 {
                inside += 1.0;
                if r < 1.5 {
                    near += 1.0;
                }
            }
        }
        let sampled = near / inside;
        assert!((sampled - exact).abs() < 0.015, "P(r < 1.5 | r < 3): sampled {sampled}, exact {exact}");
    }
}
