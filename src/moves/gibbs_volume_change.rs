//! Port of `FORTRAN_SMIT_VLUGT/Source/volume_gibbs.f`: the volume exchange
//! between the two boxes of the Gibbs ensemble at fixed total volume.
//! The energies come from the neighbor walks at the rescale, as in
//! `volume_change.rs`.

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::system::Ensemble;

/// Acceptance rule of a Gibbs volume change, `V_1 + V_2` fixed,
/// `npart[i]` particles in box `i`:
/// `exp(-beta dU + N_1 ln(V_1' / V_1) + N_2 ln(V_2' / V_2))`.
#[inline]
pub fn gibbs_volume_change_factor(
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
    /// Adjust the maximum Gibbs volume change towards 50% acceptance,
    /// capped at 0.4 times the smaller box volume.
    pub fn adjust_gibbs_volume_change(&mut self) {
        let cap = 0.4
            * self
                .systems
                .iter()
                .map(|s| s.box_.volume())
                .fold(f64::INFINITY, f64::min);
        self.gibbs_volume_change.adjust(cap);
    }

    /// Exchange volume between the two boxes (FORTRAN `Subroutine
    /// Volume_Gibbs`).
    ///
    /// # Panics
    ///
    /// When a trial box edge falls below twice the cut-off (see
    /// `System::rescale`).
    pub fn gibbs_volume_change(&mut self) {
        let delta = self.gibbs_volume_change.max_step;
        let volold = [self.systems[0].box_.volume(), self.systems[1].box_.volume()];
        let volnew1 = volold[0] + (2.0 * self.random() - 1.0) * delta;
        let volnew = [volnew1, volold[0] + volold[1] - volnew1];

        let mut df = [0.0; 2];
        let mut before = Vec::new();
        let mut unew = [0.0; 2];
        let mut virnew = [0.0; 2];
        for (i, sys) in self.systems.iter_mut().enumerate() {
            let (scale, snapshot) = sys.rescale(volnew[i]);
            df[i] = scale;
            before.push(snapshot);
            let (v, u) = sys.etot(scale, WalkMode::Auto);
            unew[i] = u + sys.coordination_trial_volume(scale);
            virnew[i] = v;
        }
        let factor = gibbs_volume_change_factor(
            self.beta,
            [self.systems[0].etotal, self.systems[1].etotal],
            unew,
            volold,
            volnew,
            [self.systems[0].nscaled(), self.systems[1].nscaled()],
        );

        let accepted = accept(&mut self.rng, factor);
        self.gibbs_volume_change.record(accepted);
        for ((i, sys), snapshot) in self.systems.iter_mut().enumerate().zip(before) {
            if accepted {
                sys.etotal = unew[i];
                sys.vtotal = virnew[i];
                sys.note_volume_accepted(df[i]);
                sys.coordination_commit();
            } else {
                sys.coordination_restore();
                sys.restore(snapshot);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::gibbs_volume_change_factor;
    use crate::moves::MIN_TRIALS;
    use crate::system::testing::{all_potentials, check_running_state, ensemble, lj};

    #[test]
    fn the_adjustment_caps_the_volume_change_at_40_percent_of_the_smaller_box() {
        let mut s = ensemble(&[lj()], &[&[0], &[0]], 10.0, 1.0, 1);
        s.systems[1].rescale(500.0);
        s.gibbs_volume_change.max_step = 150.0;
        for _ in 0..=MIN_TRIALS {
            s.gibbs_volume_change.record(true);
        }
        s.adjust_gibbs_volume_change();
        assert!((s.gibbs_volume_change.max_step - 200.0).abs() < 1e-9);
    }

    #[test]
    fn the_rule_has_the_volume_terms_of_both_boxes() {
        // beta 1, dU = 3, V (100, 200) -> (150, 150), N (3, 5).
        let factor = gibbs_volume_change_factor(
            1.0,
            [0.0, 0.0],
            [1.0, 2.0],
            [100.0, 200.0],
            [150.0, 150.0],
            [3, 5],
        );
        let exact = (-3.0f64).exp() * 1.5f64.powi(3) * 0.75f64.powi(5);
        assert!((factor / exact - 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_bookkeeping_conserves_the_total_volume() {
        let mut s = ensemble(&[lj()], &[&[32], &[32]], 8.0, 0.7, 42);
        s.gibbs_volume_change.max_step = 10.0;
        let total = s.systems[0].box_.volume() + s.systems[1].box_.volume();
        for _ in 0..200 {
            s.gibbs_volume_change();
        }
        let m = s.gibbs_volume_change;
        assert_eq!(m.attempted, 200);
        assert!(m.accepted > 0);
        let now = s.systems[0].box_.volume() + s.systems[1].box_.volume();
        assert!((now - total).abs() < 1e-8 * total);
    }

    #[test]
    #[should_panic(expected = "a box under 2 x cut-off is not allowed")]
    fn a_trial_box_under_twice_the_cutoff_stops_the_run() {
        // Steps of 1e6 A^3 on two 512 A^3 boxes: one trial box falls
        // below (2 rcut)^3 = 125 A^3 at the first trial.
        let mut s = ensemble(&[lj()], &[&[8], &[8]], 8.0, 0.7, 42);
        s.gibbs_volume_change.max_step = 1.0e6;
        for _ in 0..100 {
            s.gibbs_volume_change();
        }
    }

    #[test]
    fn the_running_state_stays_exact_for_every_potential() {
        for (name, component, temp) in all_potentials() {
            let mut s = ensemble(&[component], &[&[25], &[25]], 17.0, temp, 5);
            for sys in &mut s.systems {
                sys.translation.max_step = 0.8;
            }
            s.gibbs_volume_change.max_step = 150.0;
            for _ in 0..300 {
                for _ in 0..10 {
                    s.translation();
                }
                s.gibbs_volume_change();
            }
            let m = s.gibbs_volume_change;
            assert!(m.accepted > 0 && m.accepted < m.attempted, "{name}: {m:?}");
            check_running_state(&s, 1e-7, name);
        }
    }

    #[test]
    fn gibbs_volume_changes_sample_the_ideal_gas_split() {
        // An ideal gas, V1 + V2 fixed: P(V1) ~ V1^N1 V2^N2, so
        // <V1 / V> = (N1 + 1) / (N1 + N2 + 2).
        let (n1, n2) = (20, 60);
        let mut s = ensemble(&[lj()], &[&[n1], &[n2]], 1.0e5_f64.cbrt(), 1.0e6, 3);
        s.gibbs_volume_change.max_step = 1.0e4;
        let total = s.systems[0].box_.volume() + s.systems[1].box_.volume();
        let (mut sum, mut count) = (0.0, 0.0);
        for step in 0..100_000 {
            s.gibbs_volume_change();
            if step >= 10_000 {
                sum += s.systems[0].box_.volume() / total;
                count += 1.0;
            }
        }
        let exact = (n1 + 1) as f64 / (n1 + n2 + 2) as f64;
        assert!(
            (sum / count - exact).abs() < 0.003,
            "<V1/V> = {}",
            sum / count
        );
    }
}
