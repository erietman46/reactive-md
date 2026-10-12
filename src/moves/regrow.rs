//! The regrow of a random particle: the translation of `translation.rs`
//! with the new position drawn uniformly anywhere in the box instead of
//! within `MaximumDisplacement` of the old one. The draw does not depend
//! on the old position, so the proposal is symmetric and the acceptance
//! rule is the translation's: `exp(-beta (U_new - U_old))`.
//!
//! The new position can lie far from the old one: its energy and
//! coordination come from a walk that does not use the particle's own
//! neighbor list (`WalkMode::Away`), and an accepted regrow moves the
//! particle to the cell of its new position and dirties the lists
//! (`System::note_relocated`), as an insertion does. The images stay as
//! they are: the unwrapped trajectory of a regrown particle jumps.

use crate::moves::accept::accept;
use crate::moves::translation::translation_factor;
use crate::neighbors::WalkMode;
use crate::system::Ensemble;

impl Ensemble {
    /// Regrow a random particle anywhere in its box.
    pub fn regrow(&mut self) {
        let Some((isys, ipart)) = self.select_particle_by(|s| s.regrow.probability) else {
            return;
        };
        let species = self.systems[isys].particles[ipart].species;

        let bl = self.systems[isys].box_.length();
        let old = self.systems[isys].particles[ipart].position;
        let new = [
            self.random() * bl[0],
            self.random() * bl[1],
            self.random() * bl[2],
        ];

        self.ensure_list(isys);
        let sys = &mut self.systems[isys];
        let (virold, uold) = sys.epart(old, Some(ipart), species, WalkMode::Auto);
        let (virnew, unew) = sys.epart(new, Some(ipart), species, WalkMode::Away);
        let dcoord = sys.coordination_trial_regrow(ipart, old, new);

        let accepted = accept(
            &mut self.rng,
            translation_factor(self.beta, uold, unew + dcoord),
        );
        let sys = &mut self.systems[isys];
        sys.regrow.record(accepted);
        if accepted {
            sys.etotal += unew - uold + dcoord;
            sys.vtotal += virnew - virold;
            sys.particles[ipart].position = new;
            sys.note_relocated(ipart);
            sys.coordination_commit();
        } else {
            sys.coordination_restore();
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::system::distance;
    use crate::system::testing::{
        all_potentials, check_running_state, ensemble, lj, midpoint_integral,
    };

    #[test]
    fn the_bookkeeping_counts_every_trial_and_keeps_the_particles_in_the_box() {
        // No particle, or no regrow weight: nothing to do.
        let mut s = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 1);
        s.systems[0].regrow.probability = 1.0;
        s.regrow();
        assert_eq!(s.systems[0].regrow.attempted, 0);
        let mut s = ensemble(&[lj()], &[&[8]], 8.0, 1.0, 1);
        s.regrow();
        assert_eq!(s.systems[0].regrow.attempted, 0);
        // One free particle lands anywhere: every trial is accepted, the
        // images never change.
        let mut s = ensemble(&[lj()], &[&[1]], 8.0, 1.0, 3);
        s.systems[0].regrow.probability = 1.0;
        let image = s.systems[0].particles[0].image;
        let (mut far, mut last) = (0, s.systems[0].particles[0].position);
        for _ in 0..1000 {
            s.regrow();
            let p = &s.systems[0].particles[0];
            assert!(p.position.iter().all(|x| (0.0..8.0).contains(x)));
            assert_eq!(p.image, image);
            if distance(p.position, last, [8.0; 3]) > 2.5 {
                far += 1;
            }
            last = p.position;
        }
        assert_eq!(s.systems[0].regrow.accepted, 1000);
        assert!(far > 500, "the new position is independent of the old one");
    }

    #[test]
    fn the_particle_pick_follows_the_box_probabilities() {
        // Equal probabilities: uniform over all particles; probability 0
        // in box 2: only box 1 regrows.
        let mut s = ensemble(&[lj()], &[&[10], &[30]], 10.0, 1.0, 1);
        for sys in &mut s.systems {
            sys.regrow.probability = 1.0;
        }
        for _ in 0..4000 {
            s.regrow();
        }
        let share = s.systems[0].regrow.attempted as f64 / 4000.0;
        assert!((share - 0.25).abs() < 0.03, "{share}");
        let in_box_2 = s.systems[1].regrow.attempted;
        s.systems[1].regrow.probability = 0.0;
        for _ in 0..100 {
            s.regrow();
        }
        assert_eq!(s.systems[1].regrow.attempted, in_box_2);
    }

    #[test]
    fn the_running_state_stays_exact_for_every_potential() {
        // A dilute fluid: a random position in a dense liquid overlaps.
        // The Kick potentials check the coordination trial of a regrow.
        for (name, component, temp) in all_potentials() {
            let mut s = ensemble(&[component], &[&[25]], 14.0, temp, 3);
            s.systems[0].regrow.probability = 1.0;
            for _ in 0..3000 {
                s.regrow();
            }
            assert!(s.systems[0].regrow.accepted > 100, "{name}");
            check_running_state(&s, 1e-7, name);
        }
    }

    #[test]
    fn regrows_between_translations_keep_the_lists_and_the_grids_exact() {
        // Argon Lennard-Jones and Wang-Frenkel (cut-off 6 A) in a dilute
        // box with list and grid on, and in a small box with both off:
        // the regrows relocate particles in the cell grid the
        // translations then walk.
        for (name, component, temp) in all_potentials().into_iter().take(2) {
            for (box_len, n, grid) in [(40.0, 300, true), (14.0, 25, false)] {
                let what = format!("{name}, box {box_len}");
                let mut s = ensemble(std::slice::from_ref(&component), &[&[n]], box_len, temp, 11);
                let sys = &mut s.systems[0];
                sys.regrow.probability = 1.0;
                sys.translation.max_step = 0.5;
                for _ in 0..4 {
                    for _ in 0..5_000 {
                        s.translation();
                        s.regrow();
                    }
                    check_running_state(&s, 1e-7, &what);
                }
                let sys = &s.systems[0];
                assert_eq!(sys.verlet.grid_usable(), grid, "{what}");
                assert!(sys.regrow.accepted > 1000, "{what}");
            }
        }
    }

    #[test]
    fn regrows_sample_the_boltzmann_pair_distribution() {
        // As the translation test: two particles, the near fraction of the
        // minimum-image distance against the integral over the code's own
        // energies: reduced Lennard-Jones and argon Wang-Frenkel.
        for (component, box_len, temp, near, far, steps) in [
            (lj(), 6.0, 1.0, 1.5, 3.0, 400_000),
            (all_potentials().remove(1).1, 14.0, 150.0, 4.2, 7.0, 400_000),
        ] {
            let mut pair = ensemble(std::slice::from_ref(&component), &[&[2]], box_len, temp, 1);
            let mut weight = |r: f64| {
                let sys = &mut pair.systems[0];
                sys.particles[0].position = [0.5, 0.5, 0.5];
                sys.particles[1].position = [0.5 + r, 0.5, 0.5];
                r * r * (-pair.beta * sys.energy_full_scan().1).exp()
            };
            let exact = midpoint_integral(&mut weight, 0.0, near)
                / midpoint_integral(&mut weight, 0.0, far);

            let mut s = ensemble(&[component], &[&[2]], box_len, temp, 7);
            s.systems[0].regrow.probability = 1.0;
            let (mut inside, mut total) = (0.0, 0.0);
            for step in 0..steps {
                s.regrow();
                if step >= 10_000 {
                    let p = &s.systems[0].particles;
                    let r = distance(p[0].position, p[1].position, [box_len; 3]);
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
}
