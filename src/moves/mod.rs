//! The trial moves. One file per move type, each holding the move (a
//! method on [`Ensemble`]), its acceptance rule (the Boltzmann factor
//! handed to the Metropolis test [`accept::accept`]) and their tests:
//!
//! | File              | Move                          | FORTRAN          |
//! |-------------------|-------------------------------|------------------|
//! | `accept.rs`       | Metropolis acceptance test    | `accept.f`       |
//! | `translation.rs`  | particle translation           | `move.f`         |
//! | `volume_npt.rs`   | NpT volume change             | `volume_npt.f`   |
//! | `volume_gibbs.rs` | Gibbs volume exchange         | `volume_gibbs.f` |
//! | `swap_gibbs.rs`   | Gibbs particle swap           | `swap_gibbs.f`   |
//! | `swap_muvt.rs`    | muVT insertion / removal (feature `muvt`) | `swap_add.f`, `swap_rem.f` |
//!
//! Every move has a statistical detailed-balance test: a small system with
//! an exactly known distribution, sampled by that move alone.

use crate::system::Ensemble;

pub mod accept;
pub mod swap_gibbs;
pub mod translation;
pub mod update_deltas;
// The grand-canonical insertion and removal moves: cargo feature `muvt`.
#[cfg(feature = "muvt")]
pub mod swap_muvt;
pub mod volume_gibbs;
pub mod volume_npt;

impl Ensemble {
    /// Ensure a fresh neighbor list of system `isys` for a swap probe.
    fn ensure_list(&mut self, isys: usize) {
        let delta = self.systems[isys].max_displacement();
        self.systems[isys].ensure_neighbor_list(delta);
    }
}

/// Helpers shared by the tests of the moves.
#[cfg(test)]
mod testing {
    use crate::system::Ensemble;
    use rand::RngExt;
    use rand_mt::Mt;

    /// Start the running energy of every system from full scans.
    pub(super) fn refresh(ens: &mut Ensemble) {
        for sys in &mut ens.systems {
            sys.reset_energy();
        }
    }

    /// The first uniform draw of a freshly seeded ensemble.
    pub(super) fn first_draw(seed: u32) -> f64 {
        Mt::new(seed).random::<f64>()
    }

    /// Find a seed whose first draw lies below `limit`.
    pub(super) fn seed_with_first_draw_below(limit: f64) -> u32 {
        let mut seed = 1;
        while first_draw(seed) >= limit {
            seed += 1;
        }
        seed
    }
}

#[cfg(test)]
mod tests {
    use super::testing::refresh;
    use crate::system::testing::test_gibbs_ensemble;

    /// The per-box acceptance statistics of the moves split the global
    /// `av` totals: the translation moves count in the box of the
    /// moved particle, the Gibbs swaps in the donor box (each swap has
    /// exactly one donor), and the joint Gibbs volume move in both
    /// boxes (their counts are equal to the total).
    #[test]
    fn per_box_acceptance_counts_split_the_totals() {
        let mut ens = test_gibbs_ensemble(32, 32, 8.0, 0.7, 42);
        refresh(&mut ens);
        let mut avd = [0.0; 2];
        let mut avs = [0.0; 2];
        let mut avv = [0.0; 2];
        for _ in 0..300 {
            ens.translation(&mut avd, 0.1);
            ens.swap_gibbs(&mut avs);
            ens.volume_gibbs(&mut avv, 10.0);
        }
        assert!(avd[1] > 0.0 && avs[1] > 0.0 && avv[1] > 0.0);

        for sys in &ens.systems {
            // Displacement: every move belongs to exactly one box.
            assert!(
                sys.stats.translation[1] > 0.0,
                "both boxes must have displaced particles"
            );
            // The joint volume move counts in both boxes.
            assert_eq!(sys.stats.volume, avv);
        }
        // The per-box counters sum to the global totals.
        let sum = |kind: usize| {
            ens.systems
                .iter()
                .map(|sys| sys.stats.translation[kind] + sys.stats.swap[kind])
                .sum::<f64>()
        };
        assert_eq!(sum(1), avd[1] + avs[1]);
        assert_eq!(sum(0), avd[0] + avs[0]);
        // Some of each move type was accepted, so the rates are real.
        assert!(avs[0] > 0.0, "some swaps must be accepted");
    }
}
