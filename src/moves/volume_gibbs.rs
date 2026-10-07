//! Port of `FORTRAN_SMIT_VLUGT/Source/volume_gibbs.f`: volume exchange between the
//! two boxes of the Gibbs ensemble (total volume conserved). The energy
//! probes run through the Verlet lists as in the NpT volume move (see
//! `volume_npt.rs`).

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::system::Ensemble;

/// Acceptance rule of a Gibbs volume exchange, `V_1 + V_2` fixed,
/// `npart[i]` particles in box `i`:
/// `exp(-beta dU + N_1 ln(V_1' / V_1) + N_2 ln(V_2' / V_2))`.
#[inline]
pub fn gibbs_volume_factor(
    beta: f64,
    uold: [f64; 2],
    unew: [f64; 2],
    volold: [f64; 2],
    volnew: [f64; 2],
    npart: [usize; 2],
) -> f64 {
    (-beta * (unew[0] + unew[1] - uold[0] - uold[1])
        + npart[0] as f64 * (volnew[0] / volold[0]).ln()
        + npart[1] as f64 * (volnew[1] / volold[1]).ln())
    .exp()
}

impl Ensemble {
    /// Volume change in the Gibbs ensemble
    /// (FORTRAN `Subroutine Volume_Gibbs(Av1,Av2,Delta)`). `delta` is the
    /// maximum volume change in cubic Angstrom.
    ///
    /// # Panics
    ///
    /// If a trial box shrinks below twice the largest cut-off
    /// (`Error Volume; Rcut Is Too Smal !!!`, the FORTRAN message).
    pub fn volume_gibbs(&mut self, av: &mut [f64; 2], delta: f64) {
        let boxold = [self.systems[0].box_.length(), self.systems[1].box_.length()];
        let volold = [boxold[0].powi(3), boxold[1].powi(3)];

        let volnew1 = volold[0] + (2.0 * self.random() - 1.0) * delta;

        // Reject negative volume.
        if volnew1 <= 0.0 {
            return;
        }

        // Total volume is conserved.
        let volnew = [volnew1, volold[0] + volold[1] - volnew1];

        if volnew[1] <= 0.0 {
            return;
        }

        let mut df = [0.0; 2];
        let mut boxnew = [0.0; 2];
        for i in 0..2 {
            df[i] = (volnew[i] / volold[i]).powf(1.0 / 3.0);
            boxnew[i] = volnew[i].powf(1.0 / 3.0);
        }

        assert!(
            self.max_cutoff() <= 0.5 * boxnew[0].min(boxnew[1]),
            "Error Volume; Rcut Is Too Smal !!!"
        );

        // Transform coordinates; keep the old positions for rejection.
        let old_positions: Vec<Vec<[f64; 3]>> = self
            .systems
            .iter()
            .map(|sys| sys.particles.iter().map(|p| p.position).collect())
            .collect();
        for (i, sys) in self.systems.iter_mut().enumerate() {
            sys.box_.set_length(boxnew[i]);
            for p in &mut sys.particles {
                for c in &mut p.position {
                    *c *= df[i];
                }
            }
        }

        // Compute new energies: through the Verlet lists when their
        // skins cover the rescales, the exact full scan otherwise.
        let (virnew1, unew1) = self.systems[0].etot(df[0], WalkMode::Auto);
        let (virnew2, unew2) = self.systems[1].etot(df[1], WalkMode::Auto);
        // Plus the coordination energies of the rescaled boxes (Kick
        // potentials, 0 otherwise): recounts into the trial counts.
        let unew1 = unew1 + self.systems[0].coordination_trial_volume(df[0]);
        let unew2 = unew2 + self.systems[1].coordination_trial_volume(df[1]);

        let factor = gibbs_volume_factor(
            self.beta,
            [self.systems[0].etotal, self.systems[1].etotal],
            [unew1, unew2],
            volold,
            volnew,
            [self.systems[0].npart(), self.systems[1].npart()],
        );
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;
        // The joint exchange touches both boxes: each counts it.
        for sys in &mut self.systems {
            sys.stats.volume[1] += 1.0;
            sys.window_volume[1] += 1.0;
        }

        // Accept or reject.
        if laccept {
            av[0] += 1.0;
            for sys in &mut self.systems {
                sys.stats.volume[0] += 1.0;
                sys.window_volume[0] += 1.0;
            }

            self.systems[0].etotal = unew1;
            self.systems[0].vtotal = virnew1;

            self.systems[1].etotal = unew2;
            self.systems[1].vtotal = virnew2;

            // The rescales eat the skin budgets like displacement
            // drifts: the lists stay valid, the drift bookkeeping
            // tracks the new geometry.
            for (i, sys) in self.systems.iter_mut().enumerate() {
                sys.note_volume_accepted(df[i]);
                sys.coordination_commit();
            }
        } else {
            // Reject, restore coordinates.
            for (i, sys) in self.systems.iter_mut().enumerate() {
                sys.coordination_restore();
                sys.box_.set_length(boxold[i]);
                for (p, &old) in sys.particles.iter_mut().zip(&old_positions[i]) {
                    p.position = old;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::gibbs_volume_factor;
    use crate::moves::testing::{first_draw, refresh};
    use crate::system::testing::test_gibbs_ensemble;
    use crate::system::testing::{
        check_kick_running_state, check_running_energy, test_kick_ensemble,
    };

    #[test]
    fn acceptance_rule_has_the_volume_terms_of_both_boxes() {
        // beta 1, dU = 3, V (100, 200) -> (150, 150), N (3, 5):
        // exp(-3) 1.5^3 0.75^5.
        let factor = gibbs_volume_factor(
            1.0,
            [0.0, 0.0],
            [1.0, 2.0],
            [100.0, 200.0],
            [150.0, 150.0],
            [3, 5],
        );
        let exact = (-3.0f64).exp() * 1.5f64.powi(3) * 0.75f64.powi(5);
        assert!((factor / exact - 1.0).abs() < 1e-12, "{factor} vs {exact}");
    }

    #[test]
    fn gibbs_conserves_total_volume_and_stays_consistent() {
        let mut s = test_gibbs_ensemble(32, 32, 8.0, 0.7, 42);
        refresh(&mut s);
        let vtot0 = s.systems[0].box_.volume() + s.systems[1].box_.volume();
        let mut av = [0.0; 2];
        for _ in 0..200 {
            s.volume_gibbs(&mut av, 10.0);
        }
        assert_eq!(av[1], 200.0);
        assert!(av[0] > 0.0);
        let vtot = s.systems[0].box_.volume() + s.systems[1].box_.volume();
        assert!((vtot - vtot0).abs() < 1e-8 * vtot0);
        for sys in &s.systems {
            assert!(sys.box_.length() > 5.0);
        }
        check_running_energy(&s, 1e-8, "Gibbs volume");
    }

    #[test]
    fn gibbs_rejects_when_second_volume_becomes_negative() {
        // Volnew(1) = 512 + (2r-1)*Delta > 1024 makes Volnew(2) < 0.
        // Pick a seed with r > 0.5 and compute the required Delta.
        let mut seed = 1;
        while first_draw(seed) <= 0.5 {
            seed += 1;
        }
        let r = first_draw(seed);
        let delta = 513.0 / (2.0 * r - 1.0); // Volnew(1) >= 1025
        let mut s = test_gibbs_ensemble(32, 32, 8.0, 0.7, seed);
        refresh(&mut s);
        let mut av = [0.0; 2];
        s.volume_gibbs(&mut av, delta);
        assert_eq!(av, [0.0, 0.0]);
        assert_eq!(
            [s.systems[0].box_.length(), s.systems[1].box_.length()],
            [8.0, 8.0]
        );
    }

    #[test]
    fn gibbs_volume_moves_with_active_lists_stay_consistent() {
        // The Gibbs volume move rescales both boxes per attempt (the
        // total volume is conserved): both lists serve their box's
        // probe, both stay valid across accepted moves, and both
        // bookkeepings match the exact full scans.
        let mut s = test_gibbs_ensemble(64, 64, 24.0, 0.7, 42);
        for sys in &mut s.systems {
            sys.ensure_neighbor_list(0.5);
        }
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..300 {
            s.volume_gibbs(&mut av, 200.0);
            check_running_energy(&s, 1e-6, "Gibbs volume");
        }
        assert!(av[0] > 0.0, "some volume moves must be accepted");
        for sys in &s.systems {
            assert!(sys.verlet.valid, "box {} list must stay valid", sys.id);
        }
    }

    #[test]
    fn gibbs_volume_moves_sample_the_ideal_gas_split() {
        // Detailed balance check on an ideal gas (T = 1e6 K against
        // epsilon = 1 K, boxes far larger than sigma): V1 + V2 fixed,
        // P(V1) ~ V1^N1 V2^N2  =>  <V1 / V> = (N1 + 1) / (N1 + N2 + 2).
        // Enough particles keep the boxes far from the 2 x cut-off
        // limit, where the move panics.
        let (n1, n2) = (20, 60);
        let mut s = test_gibbs_ensemble(n1, n2, 1.0e5_f64.cbrt(), 1.0e6, 3);
        refresh(&mut s);
        let total = s.systems[0].box_.volume() + s.systems[1].box_.volume();
        let mut av = [0.0; 2];
        let (mut sum, mut count) = (0.0, 0.0);
        for step in 0..100_000 {
            s.volume_gibbs(&mut av, 1.0e4);
            if step >= 10_000 {
                sum += s.systems[0].box_.volume() / total;
                count += 1.0;
            }
        }
        let sampled = sum / count;
        let exact = (n1 + 1) as f64 / (n1 + n2 + 2) as f64;
        assert!(
            (sampled - exact).abs() < 0.003,
            "<V1/V> = {sampled}, exact {exact}"
        );
    }

    #[test]
    fn kick_gibbs_volume_moves_keep_energy_and_coordination_exact() {
        let mut s = test_kick_ensemble(&[25, 25], 17.0, 300.0, 5);
        let (mut avd, mut avv) = ([0.0; 2], [0.0; 2]);
        for _ in 0..300 {
            for _ in 0..10 {
                s.translation(&mut avd, 0.8);
            }
            s.volume_gibbs(&mut avv, 150.0);
        }
        assert!(avv[0] > 0.0 && avv[0] < avv[1], "{avv:?}");
        check_kick_running_state(&s, "Gibbs volume");
    }
}
