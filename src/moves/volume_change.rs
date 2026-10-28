//! Port of `FORTRAN_SMIT_VLUGT/Source/volume_npt.f`: the volume change of
//! one box at the pressure `ExternalPressure` (NPT). The positions scale
//! with the box; the new energy comes from the neighbor walks at the
//! rescale (`System::etot` with `WalkMode::Auto`).

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::system::{Ensemble, Snapshot, System};

/// The volume trial of one box: the linear scale of the rescale, the
/// state before it, and the virial and energy `(vir, upot)` at the
/// trial volume (the pairs and the coordination penalty).
#[derive(Clone, Copy)]
pub(crate) struct VolumeTrial {
    scale: f64,
    before: Snapshot,
    pub vir: f64,
    pub upot: f64,
}

impl System {
    /// Rescale the box to `volume` and take its energy there: the pairs
    /// from the walks at the rescale, the coordination penalty from its
    /// trial counts.
    ///
    /// # Panics
    ///
    /// When the trial box edge falls below twice the cut-off (see
    /// [`System::rescale`]).
    pub(crate) fn volume_trial(&mut self, volume: f64) -> VolumeTrial {
        let (scale, before) = self.rescale(volume);
        let (vir, upot) = self.etot(scale, WalkMode::Auto);
        let upot = upot + self.coordination_trial_volume(scale);
        VolumeTrial {
            scale,
            before,
            vir,
            upot,
        }
    }

    /// Keep the volume trial (`accepted`: its energy, virial and the
    /// lists' rescale) or put the box back.
    pub(crate) fn finish_volume_trial(&mut self, trial: VolumeTrial, accepted: bool) {
        self.coordination_finish(accepted);
        if accepted {
            self.etotal = trial.upot;
            self.vtotal = trial.vir;
            self.note_volume_accepted(trial.scale);
        } else {
            self.restore(trial.before);
        }
    }
}

/// Acceptance rule of a volume change of a box with `npart` particles
/// (uniform in V): `exp(-beta (dU + P dV) + N ln(V_new / V_old))`,
/// written with `N ln(V_new / V_old) / beta` inside the bracket as in
/// `volume_npt.f` (the NPT algorithm of Frenkel and Smit).
#[inline]
pub fn volume_change_factor(
    beta: f64,
    u_old: f64,
    u_new: f64,
    press: f64,
    vol_old: f64,
    vol_new: f64,
    npart: usize,
) -> f64 {
    (-beta
        * (u_new - u_old + press * (vol_new - vol_old)
            - npart as f64 * (vol_new / vol_old).ln() / beta))
        .exp()
}

impl Ensemble {
    /// Adjust the maximum volume change of every box towards 50%
    /// acceptance, capped at 0.4 times its volume.
    pub fn adjust_volume_change(&mut self) {
        for sys in &mut self.systems {
            let cap = 0.4 * sys.box_.volume();
            sys.volume_change.adjust(cap);
        }
    }

    /// Change the volume of box `isys` (FORTRAN `Subroutine Volume_Npt`).
    ///
    /// # Panics
    ///
    /// When the trial box edge falls below twice the cut-off (see
    /// `System::rescale`).
    pub fn volume_change(&mut self, isys: usize) {
        let delta = self.systems[isys].volume_change.max_step;
        let vol_old = self.systems[isys].box_.volume();
        let vol_new = vol_old + self.random_step(delta);
        let sys = &mut self.systems[isys];
        let trial = sys.volume_trial(vol_new);
        let factor = volume_change_factor(
            self.beta,
            sys.etotal,
            trial.upot,
            sys.external_pressure,
            vol_old,
            vol_new,
            sys.npart(),
        );

        let accepted = accept(&mut self.rng, factor);
        let sys = &mut self.systems[isys];
        sys.volume_change.record(accepted);
        sys.finish_volume_trial(trial, accepted);
    }
}

#[cfg(test)]
mod tests {
    use super::volume_change_factor;
    use crate::moves::MIN_TRIALS;
    use crate::system::testing::{all_potentials, check_running_state, ensemble, lj};

    #[test]
    fn the_adjustment_caps_the_volume_change_at_40_percent() {
        let mut s = ensemble(&[lj()], &[&[0]], 10.0, 1.0, 1);
        s.systems[0].volume_change.max_step = 300.0;
        for _ in 0..=MIN_TRIALS {
            s.systems[0].volume_change.record(true);
        }
        s.adjust_volume_change();
        assert_eq!(s.systems[0].volume_change.max_step, 400.0);
    }

    #[test]
    fn the_rule_has_the_pressure_and_volume_terms() {
        // beta 0.5, dU 0, P 2, V 100 -> 110, N 10: 1.1^10 exp(-10).
        let factor = volume_change_factor(0.5, 0.0, 0.0, 2.0, 100.0, 110.0, 10);
        assert!((factor / (1.1f64.powi(10) * (-10.0f64).exp()) - 1.0).abs() < 1e-12);
        assert_eq!(
            volume_change_factor(1.0, 1.0, 2.0, 0.0, 50.0, 50.0, 7),
            (-1.0f64).exp()
        );
    }

    #[test]
    fn the_bookkeeping_counts_every_trial() {
        // A zero step is always accepted and changes nothing.
        let mut s = ensemble(&[lj()], &[&[8]], 8.0, 0.7, 1);
        s.systems[0].volume_change.max_step = 0.0;
        for _ in 0..20 {
            s.volume_change(0);
        }
        assert_eq!(s.systems[0].volume_change.accepted, 20);
        assert!((s.systems[0].box_.length()[0] - 8.0).abs() < 1e-12);
    }

    #[test]
    #[should_panic(expected = "a box under 2 x cut-off is not allowed")]
    fn a_trial_box_under_twice_the_cutoff_stops_the_run() {
        // Volume steps of 1e6 A^3 on a 512 A^3 box: a trial volume below
        // (2 rcut)^3 = 125 A^3 comes within a few trials.
        let mut s = ensemble(&[lj()], &[&[8]], 8.0, 0.7, 1);
        s.systems[0].volume_change.max_step = 1.0e6;
        for _ in 0..100 {
            s.volume_change(0);
        }
    }

    #[test]
    fn the_running_state_stays_exact_for_every_potential() {
        for (name, component, temp) in all_potentials() {
            let mut s = ensemble(&[component], &[&[30]], 16.0, temp, 5);
            s.systems[0].translation.max_step = 0.8;
            s.systems[0].volume_change.max_step = 150.0;
            s.systems[0].external_pressure = 1.5;
            for _ in 0..300 {
                for _ in 0..10 {
                    s.translation();
                }
                s.volume_change(0);
            }
            let m = s.systems[0].volume_change;
            assert!(m.accepted > 0 && m.accepted < m.attempted, "{name}: {m:?}");
            check_running_state(&s, 1e-7, name);
        }
    }

    #[test]
    fn volume_changes_sample_the_ideal_gas_volume() {
        // An ideal gas (T = 1e6 K against epsilon = 1 K):
        // P(V) ~ V^N exp(-beta P V), so <V> = (N + 1) / (beta P).
        let (n, temp, mean_v) = (30, 1.0e6, 1.0e5_f64);
        let mut s = ensemble(&[lj()], &[&[n]], mean_v.cbrt(), temp, 3);
        s.systems[0].external_pressure = (n + 1) as f64 * temp / mean_v;
        s.systems[0].volume_change.max_step = 3.0e4;
        let (mut sum, mut count) = (0.0, 0.0);
        for step in 0..200_000 {
            s.volume_change(0);
            if step >= 10_000 {
                sum += s.systems[0].box_.volume();
                count += 1.0;
            }
        }
        assert!(
            (sum / count / mean_v - 1.0).abs() < 0.02,
            "<V> = {}",
            sum / count
        );
    }
}
