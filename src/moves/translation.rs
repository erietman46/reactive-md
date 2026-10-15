//! Port of `FORTRAN_SMIT_VLUGT/Source/move.f`: the translation of a
//! random particle by up to `MaximumDisplacement` per axis.

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::system::{Ensemble, System, wrap_into_box};
use rand::RngExt;

/// Acceptance rule of a translation: `exp(-beta (U_new - U_old))`.
#[inline]
pub fn translation_factor(beta: f64, u_old: f64, u_new: f64) -> f64 {
    (-beta * (u_new - u_old)).exp()
}

impl Ensemble {
    /// A random particle `(box, index)`, each weighted by `box_weight`
    /// of its box: uniform over all particles when the boxes have equal
    /// weights (`mc.f`). `None` without a candidate.
    pub(crate) fn select_particle_by(
        &mut self,
        box_weight: impl Fn(&System) -> f64,
    ) -> Option<(usize, usize)> {
        let pmax = self.systems.iter().map(&box_weight).fold(0.0, f64::max);
        let weight = |s: &System| box_weight(s) / pmax;
        let total: f64 = self
            .systems
            .iter()
            .map(|s| weight(s) * s.npart() as f64)
            .sum();
        // NaN when every weight is 0.
        if total.is_nan() || total <= 0.0 {
            return None;
        }
        let mut x = loop {
            // FORTRAN: Ipart = 1 + Int(Dble(Npart)*Randomnumber())
            let x = total * self.rng.random::<f64>();
            if x < total {
                break x;
            }
        };
        for (b, sys) in self.systems.iter().enumerate() {
            let w = weight(sys);
            let share = w * sys.npart() as f64;
            if x < share {
                return Some((b, ((x / w) as usize).min(sys.npart() - 1)));
            }
            x -= share;
        }
        None
    }

    /// A trial displacement of `old` in box `b` by up to `delta` per
    /// axis (FORTRAN draws x, y and z in that order): the new position
    /// wrapped into the box, the squared length of the displacement and
    /// the box crossings.
    pub(crate) fn random_displacement(
        &mut self,
        b: usize,
        old: [f64; 3],
        delta: f64,
    ) -> ([f64; 3], f64, [isize; 3]) {
        let d = [0; 3].map(|_| (2.0 * self.random() - 1.0) * delta);
        let mut new = [old[0] + d[0], old[1] + d[1], old[2] + d[2]];
        let mut crossings = [0; 3];
        wrap_into_box(&mut new, &mut crossings, self.systems[b].box_.length());
        (new, d[0] * d[0] + d[1] * d[1] + d[2] * d[2], crossings)
    }

    /// Adjust the maximum displacement of every box towards 50%
    /// acceptance, capped at the largest cut-off.
    pub fn adjust_translation(&mut self) {
        for sys in &mut self.systems {
            let cap = sys.max_cutoff();
            sys.translation.adjust(cap);
        }
    }

    /// Translate a random particle (FORTRAN `Subroutine Mcmove`); with
    /// fractional molecules (CFC), one of them with their share of all
    /// the molecules.
    pub fn translation(&mut self) {
        let nfrac: usize = self.systems.iter().map(|s| s.fractional.len()).sum();
        if nfrac > 0 {
            let all = (nfrac + self.npart()) as f64;
            if self.random() * all < nfrac as f64 {
                return self.cfc_translation();
            }
        }
        let Some((isys, ipart)) = self.select_particle_by(|s| s.translation.weight) else {
            return;
        };
        let delta = self.systems[isys].translation.max_step;
        let species = self.systems[isys].particles.get(ipart).species();

        let old = self.systems[isys].particles.get(ipart).position();
        let (new, _, crossings) = self.random_displacement(isys, old, delta);

        self.ensure_list(isys);
        let sys = &mut self.systems[isys];
        let (vir_old, u_old) = sys.epart(old, Some(ipart), species, WalkMode::Auto);
        let (vir_new, u_new) = sys.epart(new, Some(ipart), species, WalkMode::Auto);
        let dcoord = sys.coordination_trial_move(ipart, old, new);

        let accepted = accept(
            &mut self.rng,
            translation_factor(self.beta, u_old, u_new + dcoord),
        );
        let sys = &mut self.systems[isys];
        sys.translation.record(accepted);
        sys.coordination_finish(accepted);
        if accepted {
            sys.etotal += u_new - u_old + dcoord;
            sys.vtotal += vir_new - vir_old;
            let mut p = sys.particles.get_mut(ipart);
            p.set_position(new);
            for (image, k) in p.image_mut().iter_mut().zip(crossings) {
                *image += k;
            }
            sys.note_accepted_move(ipart);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::translation_factor;
    use crate::moves::MIN_TRIALS;
    use crate::system::distance;
    use crate::system::testing::{
        all_potentials, check_running_state, ensemble, kick_morse, lj, midpoint_integral,
    };
    use rand::RngExt;
    use rand_mt::Mt;

    #[test]
    fn the_adjustment_caps_the_displacement_at_the_cutoff() {
        // An ideal gas accepts every trial: the step doubles per window
        // up to the LJ cut-off 2.5 A.
        let mut s = ensemble(&[lj()], &[&[20]], 20.0, 1.0e9, 1);
        s.systems[0].translation.max_step = 1.0;
        for _ in 0..3 {
            for _ in 0..=MIN_TRIALS {
                s.translation();
            }
            s.adjust_translation();
        }
        assert_eq!(s.systems[0].translation.max_step, 2.5);
    }

    #[test]
    fn the_rule_is_the_boltzmann_factor_of_the_energy_change() {
        assert_eq!(translation_factor(0.5, 1.0, 3.0), (-1.0f64).exp());
        assert_eq!(translation_factor(0.5, 3.0, 1.0), 1.0f64.exp());
        assert_eq!(translation_factor(2.0, -4.0, -4.0), 1.0);
    }

    #[test]
    fn the_bookkeeping_counts_every_trial_and_keeps_the_particles_in_the_box() {
        // No particle: nothing to do.
        let mut s = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 1);
        s.translation();
        assert_eq!(s.systems[0].translation.attempted, 0);
        // A zero step changes nothing and is always accepted.
        let mut s = ensemble(&[lj()], &[&[8]], 8.0, 0.7, 1);
        s.systems[0].translation.max_step = 0.0;
        let before = s.systems[0].particles.clone();
        for _ in 0..50 {
            s.translation();
        }
        assert_eq!(s.systems[0].translation.accepted, 50);
        assert_eq!(s.systems[0].particles, before);
        // One free particle crosses the faces: the image counts them, the
        // unwrapped position never jumps.
        let mut s = ensemble(&[lj()], &[&[1]], 8.0, 1.0, 3);
        s.systems[0].translation.max_step = 1.5;
        let mut last = s.systems[0].particles.get(0).unwrapped([8.0; 3]);
        for _ in 0..2000 {
            s.translation();
            let p = s.systems[0].particles.get(0);
            let now = p.unwrapped([8.0; 3]);
            for k in 0..3 {
                assert!((now[k] - last[k]).abs() <= 1.5 + 1e-12);
                assert!((0.0..8.0).contains(&p.position()[k]));
            }
            last = now;
        }
        assert_ne!(s.systems[0].particles.get(0).image(), [0; 3]);
    }

    #[test]
    fn the_particle_pick_follows_the_box_probabilities() {
        // Equal probabilities: uniform over all particles; probability 0
        // in box 2: only box 1 moves.
        let mut s = ensemble(&[lj()], &[&[10], &[30]], 10.0, 1.0, 1);
        for _ in 0..4000 {
            s.translation();
        }
        let share = s.systems[0].translation.attempted as f64 / 4000.0;
        assert!((share - 0.25).abs() < 0.03, "{share}");
        let in_box_2 = s.systems[1].translation.attempted;
        s.systems[1].translation.weight = 0.0;
        for _ in 0..100 {
            s.translation();
        }
        assert_eq!(s.systems[1].translation.attempted, in_box_2);
    }

    #[test]
    fn the_running_state_stays_exact_for_every_potential() {
        for (name, component, temp) in all_potentials() {
            let mut s = ensemble(&[component], &[&[60]], 14.0, temp, 3);
            s.systems[0].translation.max_step = 0.8;
            for _ in 0..3000 {
                s.translation();
            }
            assert!(s.systems[0].translation.accepted > 100, "{name}");
            check_running_state(&s, 1e-7, name);
        }
    }

    #[test]
    fn translations_sample_the_boltzmann_pair_distribution() {
        // Two particles in a periodic box: the minimum-image distance r
        // has P(r) ~ r^2 exp(-beta (u(r) + E_c(r))). The near fraction of
        // the code's own energies (midpoint integral) against the
        // sampled one: LJ at T = epsilon, Kick with its coordination
        // penalty at 300 K.
        for (component, box_len, temp, near, far, steps) in [
            (lj(), 6.0, 1.0, 1.5, 3.0, 400_000),
            (kick_morse(300.0), 13.0, 300.0, 2.6, 6.5, 600_000),
        ] {
            let mut pair = ensemble(std::slice::from_ref(&component), &[&[2]], box_len, temp, 1);
            let mut weight = |r: f64| {
                let sys = &mut pair.systems[0];
                sys.particles.get_mut(0).set_position([0.5, 0.5, 0.5]);
                sys.particles.get_mut(1).set_position([0.5 + r, 0.5, 0.5]);
                r * r * (-pair.beta * sys.energy_full_scan().1).exp()
            };
            let exact = midpoint_integral(&mut weight, 0.0, near)
                / midpoint_integral(&mut weight, 0.0, far);

            let mut s = ensemble(&[component], &[&[2]], box_len, temp, 7);
            s.systems[0].translation.max_step = 1.0;
            let (mut inside, mut total) = (0.0, 0.0);
            for step in 0..steps {
                s.translation();
                if step >= 10_000 {
                    let p = &s.systems[0].particles;
                    let r = distance(p.get(0).position(), p.get(1).position(), [box_len; 3]);
                    if r < far {
                        total += 1.0;
                        if r < near {
                            inside += 1.0;
                        }
                    }
                }
            }
            assert!(exact > 0.05 && exact < 0.95, "{exact}");
            assert!(
                (inside / total - exact).abs() < 0.02,
                "sampled {} exact {exact}",
                inside / total
            );
        }
    }

    #[test]
    fn kick_translations_sample_the_trimer_penalty() {
        // Three Kick particles: the trimer fraction (some particle with
        // n > 1.5) is suppressed by the coordination penalty. Exact value:
        // a brute-force integral over the code's own energies.
        let box_len = 8.5;
        let mut probe = ensemble(&[kick_morse(300.0)], &[&[3]], box_len, 300.0, 1);
        let mut rng = Mt::new(11);
        let trimer = |sys: &crate::system::System| sys.particles.iter().any(|p| p.cn_old() > 1.5);
        let (mut w_sum, mut w_trimer) = (0.0, 0.0);
        for _ in 0..400_000 {
            let sys = &mut probe.systems[0];
            sys.particles.get_mut(0).set_position([0.0; 3]);
            for i in 1..3 {
                sys.particles
                    .get_mut(i)
                    .set_position([0; 3].map(|_| rng.random::<f64>() * box_len));
            }
            sys.reset_energy();
            let w = (-probe.beta * sys.etotal).exp();
            w_sum += w;
            if trimer(&probe.systems[0]) {
                w_trimer += w;
            }
        }
        let exact = w_trimer / w_sum;

        let mut s = ensemble(&[kick_morse(300.0)], &[&[3]], box_len, 300.0, 7);
        s.systems[0].translation.max_step = 1.5;
        let (mut trimers, mut n) = (0.0, 0.0);
        for step in 0..3_000_000 {
            s.translation();
            if step >= 20_000 {
                n += 1.0;
                if trimer(&s.systems[0]) {
                    trimers += 1.0;
                }
            }
        }
        assert!(exact > 0.005, "the test needs trimers: {exact}");
        assert!(
            (trimers / n / exact - 1.0).abs() < 0.2,
            "sampled {} exact {exact}",
            trimers / n
        );
    }
}
