//! Port of `FORTRAN_VLUGT_HENS/SOURCE/update_deltas.f` (Brick-CFCMC): the
//! maximum displacement of the translation moves and the maximum volume
//! change of the volume moves, adjusted towards 50% acceptance.
//!
//! Every box counts its trials per species (translations) and per box
//! (volume moves) in a window. Once a window holds more than
//! [`MIN_TRIALS`] trials, its step is scaled by `2 x acceptance`, clamped
//! to `[0.5, 2]` (at most halved or doubled per update), and the window
//! starts over. Like Brick, the driver calls this once per cycle during
//! the initialization cycles only: production runs with the final, fixed
//! steps (adjusting them while sampling breaks detailed balance).
//!
//! The caps: the maximum displacement at half the box edge, the maximum
//! volume change at 0.4 times the box volume (both Brick's).

use crate::system::System;

/// The trials a window must exceed before its step is updated
/// (Brick: `TrialTranslation(Ib,Tm).GT.5000.0d0`).
pub const MIN_TRIALS: f64 = 5000.0;

/// The scale factor of a window `[accepted, attempted]`: `2 x acceptance`
/// clamped to `[0.5, 2]`, and the window is reset. `None` (window kept)
/// while it holds at most [`MIN_TRIALS`] trials.
fn scale_factor(window: &mut [f64; 2]) -> Option<f64> {
    if window[1] <= MIN_TRIALS {
        return None;
    }
    let rm = (2.0 * window[0] / window[1]).clamp(0.5, 2.0);
    *window = [0.0; 2];
    Some(rm)
}

impl System {
    /// Update the maximum displacement of every species and the maximum
    /// volume change of this box from their acceptance windows (Brick
    /// `Update_Deltas`); a window with too few trials leaves its step
    /// unchanged.
    pub fn update_deltas(&mut self) {
        let half_box = 0.5 * self.box_.length();
        for (delta, window) in self
            .delta_translation
            .iter_mut()
            .zip(&mut self.window_translation)
        {
            if let Some(rm) = scale_factor(window) {
                *delta = (rm * *delta).min(half_box);
            }
        }
        if let Some(rm) = scale_factor(&mut self.window_volume) {
            self.delta_volume = (rm * self.delta_volume).min(0.4 * self.box_.volume());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::moves::testing::refresh;
    use crate::system::testing::{argon, liquid_box, test_mixture_ensemble};

    #[test]
    fn the_step_follows_twice_the_acceptance_clamped() {
        let mut s = argon(8, 20.0);
        for (accepted, expected) in [
            (3000.0, 0.5), // 50%: unchanged
            (1800.0, 0.3), // 30%: x 0.6
            (600.0, 0.25), // 10%: x 0.2, clamped to halving
            (4800.0, 0.8), // 80%: x 1.6
            (6000.0, 1.0), // 100%: doubled
        ] {
            s.systems[0].delta_translation = vec![0.5];
            s.systems[0].window_translation = vec![[accepted, 6000.0]];
            s.systems[0].update_deltas();
            assert!((s.systems[0].delta_translation[0] - expected).abs() < 1e-9);
            // The window starts over.
            assert_eq!(s.systems[0].window_translation[0], [0.0; 2]);
        }
    }

    #[test]
    fn no_update_before_the_window_is_full() {
        let mut s = argon(8, 20.0);
        s.systems[0].delta_translation = vec![0.5];
        s.systems[0].window_translation = vec![[0.0, MIN_TRIALS]];
        s.systems[0].update_deltas();
        assert_eq!(s.systems[0].delta_translation[0], 0.5);
        assert_eq!(s.systems[0].window_translation[0], [0.0, MIN_TRIALS]);
    }

    #[test]
    fn the_steps_are_capped() {
        let mut s = argon(8, 20.0);
        // Half the box for the displacement.
        s.systems[0].delta_translation = vec![8.0];
        s.systems[0].window_translation = vec![[6000.0, 6000.0]];
        // 0.4 V for the volume change.
        s.systems[0].delta_volume = 3000.0;
        s.systems[0].window_volume = [6000.0, 6000.0];
        s.systems[0].update_deltas();
        assert_eq!(s.systems[0].delta_translation[0], 10.0);
        assert_eq!(s.systems[0].delta_volume, 0.4 * 8000.0);
    }

    #[test]
    fn mixtures_count_and_adjust_per_box_and_species() {
        // Two boxes, two species in each: four independent windows.
        let mut s = test_mixture_ensemble(&[(20, 10), (10, 20)], 20.0, 150.0, 3);
        refresh(&mut s);
        s.set_max_displacement(0.3);
        let mut av = [0.0; 2];
        for _ in 0..2000 {
            s.translation_adaptive(&mut av);
        }
        for sys in &s.systems {
            let windows = &sys.window_translation;
            // Every trial lands in the window of its box and species.
            assert_eq!(windows[0][1] + windows[1][1], sys.stats.translation[1]);
            assert_eq!(windows[0][0] + windows[1][0], sys.stats.translation[0]);
            for (species, window) in windows.iter().enumerate() {
                assert!(window[1] > 0.0, "species {species} got no trials");
            }
        }
        assert_eq!(
            s.systems
                .iter()
                .map(|x| x.stats.translation[1])
                .sum::<f64>(),
            av[1]
        );
        // Each window drives only its own step.
        s.systems[1].window_translation[0] = [6000.0, 6000.0];
        s.systems[1].update_deltas();
        assert_eq!(s.systems[1].delta_translation, vec![0.6, 0.3]);
        assert_eq!(s.systems[0].delta_translation, vec![0.3, 0.3]);
        // The largest step of the box sets its list policy.
        assert_eq!(s.systems[1].max_displacement(), 0.6);
    }

    #[test]
    fn the_adjustment_converges_to_half_acceptance() {
        // Liquid argon from far too small and far too large steps: both
        // end at about 50% acceptance.
        for start in [0.01, 5.0] {
            let n = 108;
            let mut s = argon(n, liquid_box(n));
            refresh(&mut s);
            s.set_max_displacement(start);
            let mut av = [0.0; 2];
            for _ in 0..12 {
                for _ in 0..=(MIN_TRIALS as usize) {
                    s.translation_adaptive(&mut av);
                }
                s.systems[0].update_deltas();
            }
            let window = 20_000;
            let mut av = [0.0; 2];
            for _ in 0..window {
                s.translation_adaptive(&mut av);
            }
            let acceptance = av[0] / av[1];
            assert!(
                (0.4..0.6).contains(&acceptance),
                "start {start} A: acceptance {acceptance} at delta {}",
                s.systems[0].delta_translation[0]
            );
        }
    }
}
