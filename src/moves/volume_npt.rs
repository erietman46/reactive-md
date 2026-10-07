//! Port of `FORTRAN_SMIT_VLUGT/Source/volume_npt.f`: volume change in the NpT
//! ensemble.
//!
//! The new total energy of the rescaled configuration comes from the
//! Verlet neighbor list (`System::etot` with `WalkMode::Auto`): a uniform rescale
//! preserves the list membership (every pair distance scales by `df`),
//! so the list serves the probe as long as its skin budget covers the
//! rescale - and falls back to the plain O(N^2) `System::etot` where
//! it does not (or where the list is off, as in the small boxes). The
//! "before" energy is the running incremental bookkeeping
//! (`System::etotal`), never recomputed. An accepted move folds its
//! rescale into the drift budget (`System::note_volume_accepted`)
//! instead of invalidating the list; a rejected move restores the
//! exact old positions and changes nothing. The driver's start and
//! end-of-run audits (`crate::simulation`) use the plain `etot` - the exact,
//! list-independent check (see the module docs of `crate::neighbors`). The
//! same holds for the Gibbs volume move (`volume_gibbs.rs`).

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::system::Ensemble;

/// Acceptance rule of an NpT volume change with `npart` particles
/// (uniform in V): `exp(-beta (dU + P dV - N ln(V_new / V_old) / beta))`.
#[inline]
pub fn npt_volume_factor(
    beta: f64,
    uold: f64,
    unew: f64,
    press: f64,
    volold: f64,
    volnew: f64,
    npart: usize,
) -> f64 {
    (-beta
        * (unew - uold + press * (volnew - volold) - npart as f64 * (volnew / volold).ln() / beta))
        .exp()
}

impl Ensemble {
    /// Volume change in the NpT ensemble
    /// (FORTRAN `Subroutine Volume_Npt(Av1,Av2,Delta,Press)`). `delta` is
    /// the maximum volume change in cubic Angstrom and `press` the
    /// pressure in the internal unit `Kelvin / Angstrom^3` (convert a
    /// Pascal pressure with
    /// [`crate::units::pressure_pa_to_kelvin_per_a3`]).
    ///
    /// # Panics
    ///
    /// If the trial box shrinks below twice the largest cut-off
    /// (`Error Volume; Rcut Is Too Smal !!!`, the FORTRAN message).
    pub fn volume_npt(&mut self, av: &mut [f64; 2], delta: f64, press: f64) {
        let boxold = self.systems[0].box_.length();
        let volold = boxold.powi(3);
        let volnew = volold + (2.0 * self.random() - 1.0) * delta;

        // Reject negative volume.
        if volnew <= 0.0 {
            return;
        }

        // Scale box length.
        let boxnew = volnew.powf(1.0 / 3.0);
        let df = boxnew / boxold;

        assert!(
            self.max_cutoff() <= 0.5 * boxnew,
            "Error Volume; Rcut Is Too Smal !!!"
        );

        // Transform coordinates; keep the old positions for rejection.
        let old_positions: Vec<[f64; 3]> = self.systems[0]
            .particles
            .iter()
            .map(|p| p.position)
            .collect();
        {
            let sys = &mut self.systems[0];
            sys.box_.set_length(boxnew);
            for p in &mut sys.particles {
                for c in &mut p.position {
                    *c *= df;
                }
            }
        }

        // Compute new energy: through the Verlet list when its skin
        // covers the rescale, the exact full scan otherwise.
        let (virnew, unew) = self.systems[0].etot(df, WalkMode::Auto);
        // Plus the coordination energy of the rescaled box (Kick
        // potentials, 0 otherwise): a recount into the trial counts.
        let unew = unew + self.systems[0].coordination_trial_volume(df);

        let factor = npt_volume_factor(
            self.beta,
            self.systems[0].etotal,
            unew,
            press,
            volold,
            volnew,
            self.npart(),
        );
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;
        self.systems[0].stats.volume[1] += 1.0;
        self.systems[0].window_volume[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;
            self.systems[0].stats.volume[0] += 1.0;
            self.systems[0].window_volume[0] += 1.0;

            let sys = &mut self.systems[0];
            sys.etotal = unew;
            sys.vtotal = virnew;
            // The rescale eats the skin budget like a displacement
            // drift: the list stays valid, the drift bookkeeping
            // tracks the new geometry.
            sys.note_volume_accepted(df);
            sys.coordination_commit();
        } else {
            // Reject, restore coordinates.
            let sys = &mut self.systems[0];
            sys.coordination_restore();
            sys.box_.set_length(boxold);
            for (p, &old) in sys.particles.iter_mut().zip(&old_positions) {
                p.position = old;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::npt_volume_factor;
    use crate::moves::testing::{first_draw, refresh, seed_with_first_draw_below};
    use crate::system::testing::test_ensemble;
    use crate::system::testing::{
        check_kick_running_state, check_running_energy, test_kick_ensemble,
    };

    #[test]
    fn acceptance_rule_has_the_pressure_and_volume_terms() {
        // beta 0.5, dU 0, P 2, V 100 -> 110, N 10:
        // exp(-0.5 (2 * 10 - 10 ln 1.1 / 0.5)) = 1.1^10 exp(-10).
        let factor = npt_volume_factor(0.5, 0.0, 0.0, 2.0, 100.0, 110.0, 10);
        let exact = 1.1f64.powi(10) * (-10.0f64).exp();
        assert!((factor / exact - 1.0).abs() < 1e-12, "{factor} vs {exact}");
        // No pressure, no volume change: only the energy counts.
        assert_eq!(
            npt_volume_factor(1.0, 1.0, 2.0, 0.0, 50.0, 50.0, 7),
            (-1.0f64).exp()
        );
    }

    #[test]
    fn npt_zero_volume_change_is_always_accepted() {
        let mut s = test_ensemble(8, 8.0, 0.7, 1);
        refresh(&mut s);
        let before: Vec<[f64; 3]> = s.systems[0].particles.iter().map(|p| p.position).collect();
        let mut av = [0.0; 2];
        for _ in 0..20 {
            s.volume_npt(&mut av, 0.0, 1.0);
        }
        assert_eq!(av, [20.0, 20.0]);
        // Volnew**(1/3) of an exact cube has rounding of order 1e-14.
        assert!((s.systems[0].box_.length() - 8.0).abs() < 1e-12);
        for (p, &b) in s.systems[0].particles.iter().zip(&before) {
            for (x, y) in p.position.iter().zip(b) {
                assert!((x - y).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn npt_rejects_negative_volume_without_counting() {
        // Choose a seed and Delta such that the very first volume move
        // produces Volnew <= 0.
        let seed = seed_with_first_draw_below(0.5);
        let r = first_draw(seed);
        let delta = 513.0 / (1.0 - 2.0 * r); // Volnew = 512 - (1-2r)*Delta <= -1
        let mut s = test_ensemble(4, 8.0, 0.7, seed);
        refresh(&mut s);
        let mut av = [0.0; 2];
        s.volume_npt(&mut av, delta, 1.0);
        assert_eq!(av, [0.0, 0.0]);
        assert_eq!(s.systems[0].box_.length(), 8.0);
    }

    #[test]
    fn npt_bookkeeping_stays_consistent() {
        // 64 particles in a box of 8 (rho = 0.125) at pressure 0.1 are
        // close to equilibrium, so the volume walk stays well above the
        // cut-off bound (box > 5).
        let mut s = test_ensemble(64, 8.0, 0.7, 42);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..200 {
            s.volume_npt(&mut av, 5.0, 0.1);
        }
        assert_eq!(av[1], 200.0);
        assert!(av[0] > 0.0);
        assert!(s.systems[0].box_.length() > 5.0);
        check_running_energy(&s, 1e-8, "NpT volume");
    }

    #[test]
    fn npt_counts_the_volume_moves_into_the_system_stats() {
        // The per-box statistics of the single box mirror the totals.
        let mut s = test_ensemble(64, 8.0, 0.7, 42);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..200 {
            s.volume_npt(&mut av, 5.0, 0.1);
        }
        assert_eq!(s.systems[0].stats.volume, av);
    }

    #[test]
    fn npt_panics_when_box_becomes_smaller_than_twice_rcut() {
        // Shrink the box below 5.0 (twice the cut-off radius 2.5).
        let seed = seed_with_first_draw_below(0.5);
        let r = first_draw(seed);
        // Volnew = 512 - (1-2r)*Delta < 125  =>  box < 5.
        let delta = 388.0 / (1.0 - 2.0 * r);
        let mut s = test_ensemble(2, 8.0, 0.7, seed);
        refresh(&mut s);
        let mut av = [0.0; 2];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            s.volume_npt(&mut av, delta, 0.0);
        }));
        assert!(result.is_err());
    }

    #[test]
    fn npt_volume_moves_with_an_active_list_stay_consistent() {
        // A large box keeps the list active (the small boxes of the
        // tests above run the disabled-list fallback): the volume
        // probes run through the list, accepted rescales fold into the
        // drift budget instead of invalidating, and the incremental
        // bookkeeping matches the exact full scan throughout.
        let mut s = test_ensemble(64, 24.0, 0.7, 42);
        s.systems[0].ensure_neighbor_list(0.5);
        assert!(s.systems[0].verlet.valid);
        refresh(&mut s);
        let mut avd = [0.0; 2];
        let mut avv = [0.0; 2];
        for _ in 0..400 {
            // The driver mix: translation moves, then a volume move.
            for _ in 0..10 {
                s.translation(&mut avd, 0.5);
            }
            s.volume_npt(&mut avv, 200.0, 0.0);
            check_running_energy(&s, 1e-6, "NpT volume");
        }
        assert!(avv[1] > 0.0);
        assert!(avv[0] > 0.0, "some volume moves must be accepted");
    }

    #[test]
    fn npt_volume_moves_sample_the_ideal_gas_volume() {
        // Detailed balance check on an ideal gas (T = 1e6 K against
        // epsilon = 1 K, a box far larger than sigma):
        // P(V) ~ V^N exp(-P V / T)  =>  <V> = (N + 1) T / P. Enough
        // particles keep the box far from the 2 x cut-off limit, where
        // the move panics.
        let (n, temp, mean_v) = (30, 1.0e6, 1.0e5);
        let press = (n + 1) as f64 * temp / mean_v;
        let mut s = test_ensemble(n, mean_v.cbrt(), temp, 3);
        refresh(&mut s);
        let mut av = [0.0; 2];
        let (mut sum, mut count) = (0.0, 0.0);
        for step in 0..200_000 {
            s.volume_npt(&mut av, 3.0e4, press);
            if step >= 10_000 {
                sum += s.systems[0].box_.volume();
                count += 1.0;
            }
        }
        let sampled = sum / count;
        assert!(
            (sampled / mean_v - 1.0).abs() < 0.02,
            "<V> = {sampled}, exact {mean_v}"
        );
    }

    #[test]
    fn kick_volume_moves_keep_energy_and_coordination_exact() {
        // Volume moves rescale every distance: the coordination numbers
        // are recounted for the trial and committed or restored.
        let mut s = test_kick_ensemble(&[30], 16.0, 300.0, 5);
        let (mut avd, mut avv) = ([0.0; 2], [0.0; 2]);
        for _ in 0..300 {
            for _ in 0..10 {
                s.translation(&mut avd, 0.8);
            }
            s.volume_npt(&mut avv, 150.0, 1.5);
            assert!(
                s.systems[0].box_.length() > 12.2,
                "keep the box above twice the cut-off"
            );
        }
        assert!(
            avv[0] > 0.0 && avv[0] < avv[1],
            "volume moves must be accepted and rejected: {avv:?}"
        );
        check_kick_running_state(&s, "NpT volume");
    }
}
