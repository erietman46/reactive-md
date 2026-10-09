//! Port of `FORTRAN_SMIT_VLUGT/Source/move.f`: the translation of a randomly
//! selected particle (the translation move, RASPA3's wording).
//!
//! The pair energies of the trial come from the Verlet neighbor list
//! (`crate::neighbors`): the trial displacement stays inside the skin of
//! the list, so no rebuild is forced by a trial itself.

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::system::{Ensemble, wrap_into_box};

/// Acceptance rule of a translation: `exp(-beta (U_new - U_old))`.
#[inline]
pub fn translation_factor(beta: f64, uold: f64, unew: f64) -> f64 {
    (-beta * (unew - uold)).exp()
}

impl Ensemble {
    /// Translate a randomly selected particle with the maximum
    /// displacement `delta` for every box and species. `av` accumulates
    /// the acceptance statistics: `av[0]` accepted, `av[1]` attempted
    /// (FORTRAN arguments `Av1`, `Av2`).
    pub fn translation(&mut self, av: &mut [f64; 2], delta: f64) {
        self.translate(av, Some(delta));
    }

    /// Translate a randomly selected particle with the maximum
    /// displacement of its box and species
    /// ([`System::delta_translation`](crate::system::System::delta_translation),
    /// adjusted by `crate::moves::update_deltas`).
    pub fn translation_adaptive(&mut self, av: &mut [f64; 2]) {
        self.translate(av, None);
    }

    /// The translation move: `delta` for every particle, or `None` for
    /// the per-box, per-species maximum displacement.
    fn translate(&mut self, av: &mut [f64; 2], delta: Option<f64>) {
        if self.npart() == 0 {
            return;
        }

        // FORTRAN: Ipart = 1 + Int(Dble(Npart)*Randomnumber())
        let (isys, ipart) = self.select_particle();

        // The probe is the particle itself, of its own species. The
        // Verlet-list policy is the largest displacement of the box, so
        // the trials of every species stay inside the skin.
        let species = self.systems[isys].particles[ipart].species;
        let (delta, policy) = match delta {
            Some(d) => (d, d),
            None => (
                self.systems[isys].delta_translation[species],
                self.systems[isys].max_displacement(),
            ),
        };

        // FORTRAN draws the x, y and z displacements in that order.
        let dx = (2.0 * self.random() - 1.0) * delta;
        let dy = (2.0 * self.random() - 1.0) * delta;
        let dz = (2.0 * self.random() - 1.0) * delta;

        let bl = self.systems[isys].box_.length();

        let old = self.systems[isys].particles[ipart].position;
        let mut new = [old[0] + dx, old[1] + dy, old[2] + dz];
        let mut crossings = [0; 3];
        wrap_into_box(&mut new, &mut crossings, bl);

        // The pair energy is gathered over the Verlet-list neighbors of
        // the particle instead of all particles (the trial displacement
        // stays inside the skin of the list, see `crate::neighbors`).
        self.systems[isys].ensure_neighbor_list(policy);
        let (virold, uold) = self.systems[isys].epart(old, Some(ipart), species, WalkMode::Auto);
        let (virnew, unew) = self.systems[isys].epart(new, Some(ipart), species, WalkMode::Auto);

        // The coordination penalty (Kick potentials, 0 otherwise): the
        // trial counts of the particle and its neighbors, and the change
        // of E_c, which joins the pair energy change.
        let dcoord = self.systems[isys].coordination_trial_move(ipart, old, new);

        let laccept = accept(
            &mut self.rng,
            translation_factor(self.beta, uold, unew + dcoord),
        );

        av[1] += 1.0;
        self.systems[isys].stats.translation[1] += 1.0;
        self.systems[isys].window_translation[species][1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;
            self.systems[isys].stats.translation[0] += 1.0;
            self.systems[isys].window_translation[species][0] += 1.0;

            // The physical displacement is the trial offset (the wrap
            // back into the box does not change any pair distance);
            // one add per acceptance drives the rebuild trigger.
            let dist = (dx * dx + dy * dy + dz * dz).sqrt();

            let sys = &mut self.systems[isys];
            sys.etotal += unew - uold + dcoord;
            sys.vtotal += virnew - virold;

            sys.note_accepted_move(ipart, dist);
            let p = &mut sys.particles[ipart];
            p.position = new;
            for (image, k) in p.image.iter_mut().zip(crossings) {
                *image += k;
            }
            sys.coordination_commit();
        } else {
            self.systems[isys].coordination_restore();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::translation_factor;
    use crate::moves::testing::refresh;
    use crate::neighbors::WalkMode;
    use crate::system::Ensemble;
    use crate::system::distance;
    use crate::system::testing::test_ensemble;
    use crate::system::testing::{
        check_kick_running_state, check_running_energy, test_kick_ensemble,
    };
    use rand::RngExt;
    use rand_mt::Mt;

    /// All particle positions of the ensemble, box by box.
    fn positions(ens: &Ensemble) -> Vec<Vec<[f64; 3]>> {
        ens.systems
            .iter()
            .map(|sys| sys.particles.iter().map(|p| p.position).collect())
            .collect()
    }

    #[test]
    fn acceptance_rule_is_the_boltzmann_factor_of_the_energy_change() {
        assert_eq!(translation_factor(0.5, 1.0, 3.0), (-1.0f64).exp());
        assert_eq!(translation_factor(0.5, 3.0, 1.0), 1.0f64.exp());
        assert_eq!(translation_factor(2.0, -4.0, -4.0), 1.0);
    }

    #[test]
    fn zero_particles_is_a_no_op() {
        let mut s = test_ensemble(0, 8.0, 1.0, 1);
        let mut av = [0.0; 2];
        s.translation(&mut av, 0.5);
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
            s.translation(&mut av, 0.0);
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
            s.translation(&mut av, 0.5);
        }
        assert_eq!(av[1], 500.0);
        assert!(av[0] > 0.0);
        // Incrementally updated energies must match a full recomputation.
        check_running_energy(&s, 1e-8, "translation");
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
    fn crossings_are_counted_in_the_image() {
        // One free particle: every move is accepted. The unwrapped
        // position never jumps by a box length, the wrapped one stays
        // inside the box, and the walk crosses the faces.
        let mut s = test_ensemble(1, 8.0, 1.0, 3);
        let mut av = [0.0; 2];
        let mut before = s.systems[0].particles[0].unwrapped(8.0);
        for _ in 0..2000 {
            s.translation(&mut av, 1.5);
            let p = &s.systems[0].particles[0];
            let now = p.unwrapped(8.0);
            for k in 0..3 {
                assert!((now[k] - before[k]).abs() <= 1.5 + 1e-12);
                assert!((0.0..8.0).contains(&p.position[k]));
            }
            before = now;
        }
        assert_eq!(av[0], 2000.0);
        assert_ne!(s.systems[0].particles[0].image, [0; 3]);
    }

    #[test]
    fn attempts_counter_counts_every_call() {
        let mut s = test_ensemble(4, 8.0, 0.7, 9);
        let mut av = [0.0; 2];
        for n in 1..=100 {
            s.translation(&mut av, 2.0);
            assert_eq!(av[1], f64::from(n));
        }
    }

    #[test]
    fn translations_sample_the_boltzmann_pair_distribution() {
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
            r * r * (-pair.beta * pair.systems[0].etot(1.0, WalkMode::FullScan).1).exp()
        };
        let integral = |w: &mut dyn FnMut(f64) -> f64, a: f64, b: f64| {
            let n = 3000;
            let h = (b - a) / f64::from(n);
            (0..n).map(|i| w(a + (f64::from(i) + 0.5) * h)).sum::<f64>() * h
        };
        let exact = integral(&mut weight, 0.0, 1.5) / integral(&mut weight, 0.0, 3.0);

        let mut s = test_ensemble(2, box_len, 1.0, 7);
        refresh(&mut s);
        let mut av = [0.0; 2];
        let (mut near, mut inside) = (0.0, 0.0);
        for step in 0..400_000 {
            s.translation(&mut av, 1.0);
            if step < 10_000 {
                continue;
            }
            let [a, b] = [
                s.systems[0].particles[0].position,
                s.systems[0].particles[1].position,
            ];
            let r = distance(a, b, box_len);
            if r < 3.0 {
                inside += 1.0;
                if r < 1.5 {
                    near += 1.0;
                }
            }
        }
        let sampled = near / inside;
        assert!(
            (sampled - exact).abs() < 0.015,
            "P(r < 1.5 | r < 3): sampled {sampled}, exact {exact}"
        );
    }

    #[test]
    fn kick_translations_keep_energy_and_coordination_exact() {
        // A Kick liquid: bonds form and break, the running energy (pair +
        // coordination) and every running coordination number stay equal
        // to a full recount.
        let mut s = test_kick_ensemble(&[60], 14.0, 300.0, 3);
        let mut av = [0.0; 2];
        for step in 0..3000 {
            s.translation(&mut av, 0.8);
            if step % 500 == 0 {
                check_kick_running_state(&s, "translation");
            }
        }
        assert!(av[0] > 100.0, "the moves must be accepted: {av:?}");
        check_kick_running_state(&s, "translation");
        assert!(
            s.systems[0].mean_coordination() > 0.0,
            "some bonds must form"
        );
    }

    #[test]
    fn kick_translations_sample_the_boltzmann_pair_distribution() {
        // Detailed balance check with the coordination penalty in the
        // acceptance: two Kick particles in a 13 A box at 300 K, so the
        // pair distance r < L/2 has P(r) ~ r^2 exp(-(u(r) + E_c(r))/T)
        // with E_c(r) = 2 lambda (P(s(r)) - P(0)). Compared: the bonded
        // fraction r < r_h (inside the barrier) among r < 6.5, exact by a
        // midpoint integral over the code's own energies.
        let box_len = 13.0;
        let mut pair = test_kick_ensemble(&[2], box_len, 300.0, 1);
        let mut weight = |r: f64| {
            let sys = &mut pair.systems[0];
            sys.particles[0].position = [0.5, 0.5, 0.5];
            sys.particles[1].position = [0.5 + r, 0.5, 0.5];
            let energy = sys.etot(1.0, WalkMode::FullScan).1
                + sys.coordination_energy(&sys.coordination_counts());
            r * r * (-pair.beta * energy).exp()
        };
        let integral = |w: &mut dyn FnMut(f64) -> f64, a: f64, b: f64| {
            let n = 6000;
            let h = (b - a) / f64::from(n);
            (0..n).map(|i| w(a + (f64::from(i) + 0.5) * h)).sum::<f64>() * h
        };
        let exact = integral(&mut weight, 0.0, 2.6) / integral(&mut weight, 0.0, 6.5);

        let mut s = test_kick_ensemble(&[2], box_len, 300.0, 7);
        let mut av = [0.0; 2];
        let (mut bonded, mut inside) = (0.0, 0.0);
        for step in 0..600_000 {
            s.translation(&mut av, 1.0);
            if step < 10_000 {
                continue;
            }
            let [a, b] = [
                s.systems[0].particles[0].position,
                s.systems[0].particles[1].position,
            ];
            let r = distance(a, b, box_len);
            if r < 6.5 {
                inside += 1.0;
                if r < 2.6 {
                    bonded += 1.0;
                }
            }
        }
        let sampled = bonded / inside;
        assert!(
            exact > 0.05 && exact < 0.95,
            "the test needs both states populated: {exact}"
        );
        assert!(
            (sampled - exact).abs() < 0.02,
            "bonded fraction: sampled {sampled}, exact {exact}"
        );
    }

    #[test]
    fn kick_translations_sample_the_trimer_penalty() {
        // Detailed balance check of the coordination penalty, which only a
        // trimer feels: three Kick particles in an 8.5 A box at 300 K. The
        // observable is the trimer fraction, the probability that some
        // particle has n > 1.5 (two bonded neighbors). The exact value is
        // a brute-force integral: particle 0 at the origin (translation
        // invariance), particles 1 and 2 uniform in the box, weighted
        // with exp(-E/T), E = pair energy + E_c from the code's own
        // functions. The penalty (3 kT) suppresses trimers about
        // e^-3-fold, so an acceptance without it fails by far.
        let box_len = 8.5;
        let mut probe = test_kick_ensemble(&[3], box_len, 300.0, 1);
        let mut rng = Mt::new(11);
        let trimer = |sys: &crate::system::System| sys.particles.iter().any(|p| p.cn_old > 1.5);
        let (mut w_sum, mut w_trimer) = (0.0, 0.0);
        for _ in 0..400_000 {
            let sys = &mut probe.systems[0];
            sys.particles[0].position = [0.0; 3];
            for i in 1..3 {
                sys.particles[i].position = [0; 3].map(|_| rng.random::<f64>() * box_len);
            }
            sys.reset_energy();
            let w = (-probe.beta * sys.etotal).exp();
            w_sum += w;
            if trimer(&probe.systems[0]) {
                w_trimer += w;
            }
        }
        let exact = w_trimer / w_sum;

        let mut s = test_kick_ensemble(&[3], box_len, 300.0, 7);
        let mut av = [0.0; 2];
        let (mut trimers, mut n) = (0.0, 0.0);
        for step in 0..3_000_000 {
            s.translation(&mut av, 1.5);
            if step >= 20_000 {
                n += 1.0;
                if trimer(&s.systems[0]) {
                    trimers += 1.0;
                }
            }
        }
        let sampled = trimers / n;
        assert!(exact > 0.005, "the test needs trimers: {exact}");
        assert!(
            (sampled / exact - 1.0).abs() < 0.2,
            "trimer fraction: sampled {sampled}, exact {exact}"
        );
    }
}
