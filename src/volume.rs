//! Port of `FORTRAN/Source/volume_npt.f` and `volume_gibbs.f`: volume moves.
//!
//! The new total energy of the rescaled configuration comes from the
//! Verlet neighbor list ([`System::etot_list`]): a uniform rescale
//! preserves the list membership (every pair distance scales by `df`),
//! so the list serves the probe as long as its skin budget covers the
//! rescale - and falls back to the plain O(N^2) [`System::etot`] where
//! it does not (or where the list is off, as in the small boxes). The
//! "before" energy is the running incremental bookkeeping
//! (`System::etotal`), never recomputed. An accepted move folds its
//! rescale into the drift budget ([`System::note_volume_accepted`])
//! instead of invalidating the list; a rejected move restores the
//! exact old positions and changes nothing. The driver's start and
//! end-of-run audits (`src/main.rs`) use the plain `etot` - the exact,
//! list-independent check (see the module docs of `verlet.rs`).

use crate::accept::accept;
use crate::system::Ensemble;

impl Ensemble {
    /// Volume change in the NpT ensemble
    /// (FORTRAN `Subroutine Volume_Npt(Av1,Av2,Delta,Press)`). `delta` is
    /// the maximum volume change in cubic Angstrom and `press` the
    /// pressure in the internal unit `Kelvin / Angstrom^3` (convert a
    /// Pascal pressure with
    /// [`crate::units::pressure_pa_to_kelvin_per_a3`]).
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

        if self.max_cutoff() > 0.5 * boxnew {
            panic!("Error Volume; Rcut Is Too Smal !!!");
        }

        // Transform coordinates; keep the old positions for rejection.
        let old_positions: Vec<[f64; 3]> = self
            .systems[0]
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
        let (virnew, unew) = self.systems[0].etot_list(df);

        let factor = (-self.beta
            * (unew - self.systems[0].etotal
                + press * (volnew - volold)
                - self.npart() as f64 * (volnew / volold).ln() / self.beta))
        .exp();
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            let sys = &mut self.systems[0];
            sys.etotal = unew;
            sys.vtotal = virnew;
            // The rescale eats the skin budget like a displacement
            // drift: the list stays valid, the drift bookkeeping
            // tracks the new geometry.
            sys.note_volume_accepted(df);
        } else {
            // Reject, restore coordinates.
            let sys = &mut self.systems[0];
            sys.box_.set_length(boxold);
            for (p, &old) in sys.particles.iter_mut().zip(&old_positions) {
                p.position = old;
            }
        }
    }

    /// Volume change in the Gibbs ensemble
    /// (FORTRAN `Subroutine Volume_Gibbs(Av1,Av2,Delta)`). `delta` is the
    /// maximum volume change in cubic Angstrom.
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

        if self.max_cutoff() > 0.5 * boxnew[0].min(boxnew[1]) {
            panic!("Error Volume; Rcut Is Too Smal !!!");
        }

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
        let (virnew1, unew1) = self.systems[0].etot_list(df[0]);
        let (virnew2, unew2) = self.systems[1].etot_list(df[1]);

        let factor = (-self.beta
            * (unew1 + unew2 - self.systems[0].etotal - self.systems[1].etotal)
            + self.systems[0].npart() as f64 * (volnew[0] / volold[0]).ln()
            + self.systems[1].npart() as f64 * (volnew[1] / volold[1]).ln())
        .exp();
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            self.systems[0].etotal = unew1;
            self.systems[0].vtotal = virnew1;

            self.systems[1].etotal = unew2;
            self.systems[1].vtotal = virnew2;

            // The rescales eat the skin budgets like displacement
            // drifts: the lists stay valid, the drift bookkeeping
            // tracks the new geometry.
            for (i, sys) in self.systems.iter_mut().enumerate() {
                sys.note_volume_accepted(df[i]);
            }
        } else {
            // Reject, restore coordinates.
            for (i, sys) in self.systems.iter_mut().enumerate() {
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
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};
    use crate::system::Ensemble;
    use rand::RngExt;
    use rand_mt::Mt;

    fn refresh(ens: &mut Ensemble) {
        for sys in &mut ens.systems {
            let (v, e) = sys.etot();
            sys.vtotal = v;
            sys.etotal = e;
        }
    }

    /// The first uniform draw of a freshly seeded ensemble.
    fn first_draw(seed: u32) -> f64 {
        Mt::new(seed).random::<f64>()
    }

    /// Find a seed whose first draw lies below `limit`.
    fn seed_with_first_draw_below(limit: f64) -> u32 {
        let mut seed = 1;
        while first_draw(seed) >= limit {
            seed += 1;
        }
        seed
    }

    #[test]
    fn npt_zero_volume_change_is_always_accepted() {
        let mut s = test_ensemble(8, 8.0, 0.7, 1);
        refresh(&mut s);
        let before: Vec<[f64; 3]> = s.systems[0]
            .particles
            .iter()
            .map(|p| p.position)
            .collect();
        let mut av = [0.0; 2];
        for _ in 0..20 {
            s.volume_npt(&mut av, 0.0, 1.0);
        }
        assert_eq!(av, [20.0, 20.0]);
        // Volnew**(1/3) of an exact cube has rounding of order 1e-14.
        assert!((s.systems[0].box_.length() - 8.0).abs() < 1e-12);
        for (p, &b) in s.systems[0].particles.iter().zip(&before) {
            for c in 0..3 {
                assert!((p.position[c] - b[c]).abs() < 1e-12);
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
        let (v, e) = s.systems[0].etot();
        assert!((e - s.systems[0].etotal).abs() < 1e-8 * (1.0 + e.abs()));
        assert!((v - s.systems[0].vtotal).abs() < 1e-8 * (1.0 + v.abs()));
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
            let (v, e) = sys.etot();
            assert!((e - sys.etotal).abs() < 1e-8 * (1.0 + e.abs()), "box {}", sys.id);
            assert!((v - sys.vtotal).abs() < 1e-8 * (1.0 + v.abs()), "box {}", sys.id);
        }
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
            [
                s.systems[0].box_.length(),
                s.systems[1].box_.length()
            ],
            [8.0, 8.0]
        );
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
            // The driver mix: displacement moves, then a volume move.
            for _ in 0..10 {
                s.move_particle(&mut avd, 0.5);
            }
            s.volume_npt(&mut avv, 200.0, 0.0);
            let sys = &s.systems[0];
            let (v, e) = sys.etot();
            assert!(
                (e - sys.etotal).abs() < 1e-6 * (1.0 + e.abs()),
                "energy bookkeeping {} vs recomputed {e}",
                sys.etotal
            );
            assert!(
                (v - sys.vtotal).abs() < 1e-6 * (1.0 + v.abs()),
                "virial bookkeeping {} vs recomputed {v}",
                sys.vtotal
            );
        }
        assert!(avv[1] > 0.0);
        assert!(avv[0] > 0.0, "some volume moves must be accepted");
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
            for sys in &s.systems {
                let (v, e) = sys.etot();
                assert!(
                    (e - sys.etotal).abs() < 1e-6 * (1.0 + e.abs()),
                    "box {}: energy bookkeeping {} vs recomputed {e}",
                    sys.id,
                    sys.etotal
                );
                assert!(
                    (v - sys.vtotal).abs() < 1e-6 * (1.0 + v.abs()),
                    "box {}: virial bookkeeping {} vs recomputed {v}",
                    sys.id,
                    sys.vtotal
                );
            }
        }
        assert!(av[0] > 0.0, "some volume moves must be accepted");
        for sys in &s.systems {
            assert!(sys.verlet.valid, "box {} list must stay valid", sys.id);
        }
    }
}
