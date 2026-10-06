//! The trial moves. One file per move type, each holding the move (a
//! method on [`Ensemble`]), its acceptance rule (the Boltzmann factor
//! handed to the Metropolis test [`accept::accept`]) and their tests:
//!
//! | File              | Move                          | FORTRAN          |
//! |-------------------|-------------------------------|------------------|
//! | `accept.rs`       | Metropolis acceptance test    | `accept.f`       |
//! | `displacement.rs` | particle displacement         | `move.f`         |
//! | `volume_npt.rs`   | NpT volume change             | `volume_npt.f`   |
//! | `volume_gibbs.rs` | Gibbs volume exchange         | `volume_gibbs.f` |
//! | `swap_gibbs.rs`   | Gibbs particle swap           | `swap_gibbs.f`   |
//! | `swap_muvt.rs`    | muVT insertion / removal (feature `muvt`) | `swap_add.f`, `swap_rem.f` |
//!
//! Every move has a statistical detailed-balance test: a small system with
//! an exactly known distribution, sampled by that move alone.

use crate::system::Ensemble;

pub mod accept;
pub mod displacement;
pub mod swap_gibbs;
// The grand-canonical insertion and removal moves: cargo feature `muvt`.
#[cfg(feature = "muvt")]
pub mod swap_muvt;
pub mod volume_gibbs;
pub mod volume_npt;

impl Ensemble {
    /// Ensure a fresh neighbor list of system `isys` for a swap probe.
    fn ensure_list(&mut self, isys: usize) {
        self.systems[isys].ensure_neighbor_list(self.max_displacement);
    }
}

/// Helpers shared by the tests of the moves.
#[cfg(test)]
mod testing {
    use crate::system::Ensemble;
    use rand::RngExt;
    use rand_mt::Mt;

    /// Fill etotal/vtotal of every system from a fresh etot calculation.
    pub(super) fn refresh(ens: &mut Ensemble) {
        for sys in &mut ens.systems {
            let (v, e) = sys.etot();
            sys.vtotal = v;
            sys.etotal = e;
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
