//! Port of `FORTRAN_SMIT_VLUGT/Source/swap_gibbs.f`: a particle moves from
//! one box of the Gibbs ensemble to a random position in the other. The
//! removal probe walks the donor box's list, the insertion probe the
//! receiving box's grid; an accepted swap dirties both lists.

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::system::Ensemble;

/// Acceptance rule of a Gibbs swap from the donor box (`npart_del`
/// particles, volume `vol_del`) to the receiving box:
/// `N_del V_add / (V_del (N_add + 1)) exp(-beta (U_add - U_del))`. The
/// counts are box totals: the particle is picked over the whole donor
/// box.
#[inline]
pub fn gibbs_swap_factor(
    beta: f64,
    npart_del: usize,
    npart_add: usize,
    vol_del: f64,
    vol_add: f64,
    u_del: f64,
    u_add: f64,
) -> f64 {
    (npart_del as f64 * vol_add / (vol_del * (npart_add + 1) as f64))
        * (-beta * (u_add - u_del)).exp()
}

impl Ensemble {
    /// Move a random particle to the other box (FORTRAN `Subroutine
    /// Swap_Gibbs`).
    ///
    /// # Panics
    ///
    /// When a box holds 1 or fewer particles before or after the swap.
    pub fn gibbs_swap(&mut self) {
        for sys in &self.systems {
            assert!(
                sys.npart() > 1,
                "Error GibbsSwap !!! Box {} holds {} particle(s): every box needs at least 2",
                sys.id + 1,
                sys.npart()
            );
        }
        let (iadd, idel) = if self.random() < 0.5 { (0, 1) } else { (1, 0) };
        // FORTRAN: pick over all particles until one is in the donor box.
        let ipart = loop {
            let (isys, i) = self.select_particle();
            if isys == idel {
                break i;
            }
        };
        let p = self.systems[idel].particles.get(ipart);
        let (at, species) = (p.fixed(), p.species());
        self.ensure_list(idel);
        self.ensure_list(iadd);
        let (vir_del, u_del) =
            self.systems[idel].epart_at(at, Some(ipart), species, WalkMode::Auto);
        let new_position = self.random_position(iadd);
        let (vir_add, u_add) =
            self.systems[iadd].epart(new_position, None, species, WalkMode::Auto);

        // The coordination penalty: the donor loses the particle's
        // contacts, the receiver gains new ones.
        let u_del = u_del - self.systems[idel].coordination_trial_remove(ipart);
        let (dc_add, cn) = self.systems[iadd].coordination_trial_insert(new_position);
        let u_add = u_add + dc_add;
        // The tail corrections of one particle fewer and one more.
        let tail_del = self.systems[idel].tail_change_one(species, -1.0);
        let tail_add = self.systems[iadd].tail_change_one(species, 1.0);
        let (u_del, vir_del) = (u_del - tail_del.1, vir_del - tail_del.0);
        let (u_add, vir_add) = (u_add + tail_add.1, vir_add + tail_add.0);

        let factor = gibbs_swap_factor(
            self.beta,
            self.systems[idel].npart(),
            self.systems[iadd].npart(),
            self.systems[idel].box_.volume(),
            self.systems[iadd].box_.volume(),
            u_del,
            u_add,
        );
        let accepted = accept(&mut self.rng, factor);
        self.gibbs_swap.record(accepted);
        self.systems[idel].coordination_finish(accepted);
        self.systems[iadd].coordination_finish(accepted);
        if accepted {
            let mut particle = self.systems[idel].remove_particle(ipart);
            particle.position = new_position;
            particle.image = [0; 3];
            (particle.cn_old, particle.cn_new) = (cn, cn);
            self.systems[iadd].add_particle(particle);
            self.systems[iadd].etotal += u_add;
            self.systems[iadd].vtotal += vir_add;
            self.systems[idel].etotal -= u_del;
            self.systems[idel].vtotal -= vir_del;
            assert!(
                self.systems[idel].npart() > 1,
                "Error GibbsSwap !!! Box {} has {} particle(s) left after a swap: every box needs at least 2",
                idel + 1,
                self.systems[idel].npart()
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::gibbs_swap_factor;
    use crate::system::testing::{all_potentials, argon, check_running_state, ensemble, lj, xenon};

    #[test]
    fn the_rule_uses_the_box_totals_and_volumes() {
        // beta 1, N_del 10, N_add 4, V_del 100, V_add 200, U_del -1,
        // U_add -2: 10 * 200 / (100 * 5) * e.
        let factor = gibbs_swap_factor(1.0, 10, 4, 100.0, 200.0, -1.0, -2.0);
        assert!((factor / (4.0 * 1.0f64.exp()) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_bookkeeping_conserves_every_species() {
        let mut s = ensemble(&[argon(), xenon()], &[&[12, 6], &[6, 12]], 8.0, 2.0, 11);
        for _ in 0..500 {
            s.gibbs_swap();
        }
        assert_eq!(s.gibbs_swap.attempted, 500);
        assert!(s.gibbs_swap.accepted > 0);
        for species in 0..2 {
            let total: usize = s
                .systems
                .iter()
                .map(|sys| sys.npart_of_species(species))
                .sum();
            assert_eq!(total, 18);
        }
        // A box with 1 or fewer particles before or after a swap stops the run.
        for counts in [
            &[&[8][..], &[0][..]],
            &[&[8][..], &[1][..]],
            &[&[2][..], &[2][..]],
        ] {
            let mut s = ensemble(&[lj()], counts, 200.0, 1.0e6, 3);
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                for _ in 0..20 {
                    s.gibbs_swap();
                }
            }));
            assert!(result.is_err(), "{counts:?}");
        }
    }

    #[test]
    fn the_running_state_stays_exact_for_every_potential() {
        for (name, component, temp) in all_potentials() {
            let mut s = ensemble(&[component], &[&[30], &[10]], 14.0, temp, 9);
            for sys in &mut s.systems {
                sys.translation.max_step = 0.8;
            }
            for _ in 0..400 {
                for _ in 0..5 {
                    s.translation();
                }
                s.gibbs_swap();
            }
            let m = s.gibbs_swap;
            assert!(m.accepted > 0 && m.accepted < m.attempted, "{name}: {m:?}");
            assert_eq!(s.npart(), 40);
            check_running_state(&s, 1e-7, name);
        }
    }

    #[test]
    fn gibbs_swaps_sample_the_ideal_gas_split() {
        // Dilute and hot: every particle is in box 1 with probability
        // V1 / (V1 + V2) = 8 / (8 + 2.197) = 8000 / 10197, whatever its species.
        let mut s = ensemble(&[argon(), xenon()], &[&[40, 8], &[15, 4]], 200.0, 1.0e6, 5);
        s.systems[1].set_box_length([130.0; 3]);
        let (mut sum, mut n) = (0.0, 0.0);
        for step in 0..200_000 {
            s.gibbs_swap();
            if step >= 10_000 {
                sum += s.systems[0].npart_of_species(1) as f64;
                n += 1.0;
            }
        }
        let expected = 12.0 * 8000.0 / 10_197.0;
        assert!(
            (sum / n - expected).abs() < 0.15,
            "<N_Xe,box1> = {} vs {expected}",
            sum / n
        );
    }
}
