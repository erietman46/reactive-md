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
    udel: f64,
    uadd: f64,
) -> f64 {
    (npart_del as f64 * vol_add / (vol_del * (npart_add + 1) as f64))
        * (-beta * (uadd - udel)).exp()
}

impl Ensemble {
    /// Move a random particle to the other box (FORTRAN `Subroutine
    /// Swap_Gibbs`). An empty donor box is a rejected trial.
    pub fn gibbs_swap(&mut self) {
        let (iadd, idel) = if self.random() < 0.5 { (0, 1) } else { (1, 0) };
        if self.systems[idel].npart() == 0 {
            self.gibbs_swap.record(false);
            return;
        }
        // FORTRAN: pick over all particles until one is in the donor box.
        let ipart = loop {
            let (isys, i) = self.select_particle();
            if isys == idel {
                break i;
            }
        };
        let position = self.systems[idel].particles[ipart].position;
        let species = self.systems[idel].particles[ipart].species;
        self.ensure_list(idel);
        self.ensure_list(iadd);
        let (virdel, udel) =
            self.systems[idel].epart(position, Some(ipart), species, WalkMode::Auto);
        let bl = self.systems[iadd].box_.length();
        let new_position = [
            self.random() * bl[0],
            self.random() * bl[1],
            self.random() * bl[2],
        ];
        let (viradd, uadd) = self.systems[iadd].epart(new_position, None, species, WalkMode::Auto);

        // The coordination penalty: the donor loses the particle's
        // contacts, the receiver gains new ones.
        let udel = udel - self.systems[idel].coordination_trial_remove(ipart);
        let (dc_add, cn) = self.systems[iadd].coordination_trial_insert(new_position);
        let uadd = uadd + dc_add;
        // The tail corrections of one particle fewer and one more.
        let tail = [-1.0, 1.0].map(|sign| {
            let b = if sign < 0.0 { idel } else { iadd };
            self.systems[b].tail_change_one(species, sign)
        });
        let (udel, virdel) = (udel - tail[0].1, virdel - tail[0].0);
        let (uadd, viradd) = (uadd + tail[1].1, viradd + tail[1].0);

        let factor = gibbs_swap_factor(
            self.beta,
            self.systems[idel].npart(),
            self.systems[iadd].npart(),
            self.systems[idel].box_.volume(),
            self.systems[iadd].box_.volume(),
            udel,
            uadd,
        );
        let accepted = accept(&mut self.rng, factor);
        self.gibbs_swap.record(accepted);
        if accepted {
            self.systems[idel].coordination_commit();
            self.systems[iadd].coordination_commit();
            let mut particle = self.systems[idel].remove_particle(ipart);
            particle.position = new_position;
            particle.image = [0; 3];
            (particle.cn_old, particle.cn_new) = (cn, cn);
            self.systems[iadd].add_particle(particle);
            self.systems[iadd].etotal += uadd;
            self.systems[iadd].vtotal += viradd;
            self.systems[idel].etotal -= udel;
            self.systems[idel].vtotal -= virdel;
        } else {
            self.systems[idel].coordination_restore();
            self.systems[iadd].coordination_restore();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::gibbs_swap_factor;
    use crate::system::SimulationBox;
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
        let mut s = ensemble(&[argon(), xenon()], &[&[4, 2], &[2, 4]], 8.0, 2.0, 11);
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
            assert_eq!(total, 6);
        }
        // An empty donor box: rejected trials.
        let mut s = ensemble(&[lj()], &[&[8], &[0]], 8.0, 0.7, 3);
        for _ in 0..10 {
            s.gibbs_swap();
        }
        assert_eq!(s.gibbs_swap.attempted, 10);
        assert_eq!(s.systems[0].npart() + s.systems[1].npart(), 8);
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
        // V1 / (V1 + V2) = 8/9, whatever its species.
        let mut s = ensemble(&[argon(), xenon()], &[&[40, 8], &[0, 0]], 200.0, 1.0e6, 5);
        s.systems[1].box_ = SimulationBox::new([100.0; 3]);
        let (mut sum, mut n) = (0.0, 0.0);
        for step in 0..200_000 {
            s.gibbs_swap();
            if step >= 10_000 {
                sum += s.systems[0].npart_of_species(1) as f64;
                n += 1.0;
            }
        }
        assert!(
            (sum / n - 64.0 / 9.0).abs() < 0.15,
            "<N_Xe,box1> = {}",
            sum / n
        );
    }
}
