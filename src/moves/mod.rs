//! The trial moves. One file per move, each with the same layout: the
//! acceptance factor (`<move>_factor`; the Boltzmann factor of
//! `accept.rs` for the moves with a symmetric proposal), the move as a method of
//! [`Ensemble`], and the tests - the acceptance rule, the bookkeeping,
//! the running state against a full recomputation for every potential,
//! and detailed balance.
//!
//! | Move                | Acts on       | File                     | FORTRAN          |
//! |---------------------|---------------|--------------------------|------------------|
//! | translation         | one box       | `translation.rs`         | `move.f`         |
//! | regrow              | one box       | `regrow.rs`              | -                |
//! | hybrid MC           | one box       | `hybrid_mc.rs`            | - (RASPA3 `hybridmc`) |
//! | volume change       | one box (NPT) | `volume_change.rs`       | `volume_npt.f`   |
//! | Gibbs volume change | both boxes    | `gibbs_volume_change.rs` | `volume_gibbs.f` |
//! | Gibbs swap          | both boxes    | `gibbs_swap.rs`          | `swap_gibbs.f`   |
//! | reaction            | a random box  | `reaction.rs`            | `reaction.f` (Polat et al. 2024) |
//! | CFC lambda, hybrid  | a fractional group | `cfc/`     | Brick-CFCMC `lambdamove.f`, `*_hybrid.f` |
//!
//! Every move keeps its settings and acceptance counts in a
//! [`TrialMove`]: the moves within a box in its `System`, the Gibbs moves
//! and the reactions in the `Ensemble`, the CFC moves in their
//! `Fractional` group. The step adjustment towards 50% acceptance is
//! [`TrialMove::adjust`], driven by `Ensemble::adjust_steps`; the cap of
//! each step (`adjust_<move>`) lives in the file of its move. The
//! hybrid MC move adjusts its time step (its `TrialMove` `max_step`)
//! towards 65% acceptance instead. The Metropolis test is `accept.rs`
//! (`accept.f`).

use crate::system::Ensemble;

pub mod accept;
pub mod cfc;
pub mod gibbs_swap;
pub mod gibbs_volume_change;
pub mod hybrid_mc;
pub mod reaction;
pub mod regrow;
pub mod translation;
pub mod volume_change;

/// The trials a window must exceed before its step is adjusted (Brick:
/// `TrialTranslation(Ib,Tm).GT.5000.0d0`).
pub const MIN_TRIALS: u64 = 5000;

/// One trial move: its weight in the move selection, its maximum step
/// and its acceptance counts. The step depends on the move: the
/// displacement per axis in Angstrom (translation, CFC translation),
/// the volume change in Angstrom^3 (volume and Gibbs volume changes),
/// the time step in fs (hybrid MC) and the lambda change (CFC lambda).
/// The regrow, the swaps, the reactions and the CFC swap and change
/// moves have no step (0).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrialMove {
    /// The relative weight in the move selection (0: off).
    pub weight: f64,
    /// The maximum step.
    pub max_step: f64,
    /// The accepted trials of the run.
    pub accepted: u64,
    /// The attempted trials of the run.
    pub attempted: u64,
    /// The step adjustments of the run.
    pub adjustments: u64,
    /// The accepted trials since the last step adjustment.
    window_accepted: u64,
    /// The attempted trials since the last step adjustment.
    window_attempted: u64,
}

impl TrialMove {
    /// A move of weight `weight` and maximum step `max_step`, no
    /// trials yet.
    pub fn new(weight: f64, max_step: f64) -> TrialMove {
        TrialMove {
            weight,
            max_step,
            accepted: 0,
            attempted: 0,
            adjustments: 0,
            window_accepted: 0,
            window_attempted: 0,
        }
    }

    /// Set the counts of the adjustment window (tests).
    #[cfg(test)]
    pub(crate) fn set_window(&mut self, accepted: u64, attempted: u64) {
        (self.window_accepted, self.window_attempted) = (accepted, attempted);
    }

    /// Count one trial.
    pub fn record(&mut self, accepted: bool) {
        self.attempted += 1;
        self.window_attempted += 1;
        if accepted {
            self.accepted += 1;
            self.window_accepted += 1;
        }
    }

    /// Clear the counts, keeping the weight and the step (the start of
    /// the production).
    pub fn reset_counts(&mut self) {
        *self = TrialMove::new(self.weight, self.max_step);
    }

    /// The accepted fraction of the trials (0 without trials).
    pub fn acceptance(&self) -> f64 {
        self.accepted as f64 / self.attempted.max(1) as f64
    }

    /// Scale the step towards 50% acceptance (Brick `Update_Deltas`): by
    /// 2 x acceptance of the window, clamped to `[0.5, 2]` and capped at
    /// `cap`, once the window holds more than [`MIN_TRIALS`] trials.
    pub fn adjust(&mut self, cap: f64) {
        self.adjust_towards(0.5, MIN_TRIALS, cap);
    }

    /// Scale the step towards the acceptance `target`: by the window's
    /// acceptance over `target`, clamped to `[0.5, 2]` and capped at
    /// `cap`, once the window holds more than `min_trials` trials.
    pub fn adjust_towards(&mut self, target: f64, min_trials: u64, cap: f64) {
        if self.window_attempted > min_trials {
            let acceptance = self.window_accepted as f64 / self.window_attempted as f64;
            let factor = (acceptance / target).clamp(0.5, 2.0);
            self.max_step = (factor * self.max_step).min(cap);
            (self.window_accepted, self.window_attempted) = (0, 0);
            self.adjustments += 1;
        }
    }
}

/// A trial move of the selection.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Move {
    /// A particle of any box (weighted by the boxes' probabilities).
    Translation,
    /// A particle of any box regrown anywhere in its box (weighted by
    /// the boxes' probabilities).
    Regrow,
    /// The hybrid Monte Carlo/molecular dynamics move of one box.
    HybridMc(usize),
    /// The volume change of one box (NPT).
    VolumeChange(usize),
    /// The volume exchange between the two boxes (Gibbs).
    GibbsVolumeChange,
    /// A particle moved to the other box (Gibbs).
    GibbsSwap,
    /// Reaction `r` of `Ensemble::reactions`, forward or reverse, in a
    /// random box.
    Reaction(usize),
    /// The lambda move of a random fractional group (CFC).
    CfcLambda,
    /// The hybrid move (swap or identity change) of a random fractional
    /// group (CFC).
    CfcHybrid,
}

impl Ensemble {
    /// Every move with its weight, in the selection order of `mc.f`:
    /// the volume changes, the hybrid MC moves, the Gibbs volume change,
    /// the Gibbs swap, the translations, the regrows, the reactions,
    /// then the CFC moves.
    fn moves(&self) -> impl Iterator<Item = (Move, f64)> + '_ {
        let n = self.nbox();
        let volume = (0..n).map(|b| (Move::VolumeChange(b), self.systems[b].volume_change.weight));
        let hybrid = (0..n).map(|b| (Move::HybridMc(b), self.systems[b].hybrid_mc.weight));
        let translation: f64 = self.systems.iter().map(|s| s.translation.weight).sum();
        let regrow: f64 = self.systems.iter().map(|s| s.regrow.weight).sum();
        volume
            .chain(hybrid)
            .chain([
                (Move::GibbsVolumeChange, self.gibbs_volume_change.weight),
                (Move::GibbsSwap, self.gibbs_swap.weight),
                (Move::Translation, translation),
                (Move::Regrow, regrow),
            ])
            .chain(
                self.reactions
                    .iter()
                    .enumerate()
                    .map(|(r, reaction)| (Move::Reaction(r), reaction.trial.weight)),
            )
            .chain(
                [
                    (Move::CfcLambda, self.cfc.lambda_probability),
                    (Move::CfcHybrid, self.cfc.hybrid_probability),
                ]
                .into_iter()
                .filter(|_| !self.fractionals.is_empty()),
            )
            .filter(|&(_, p)| p > 0.0)
    }

    /// Draw a move with the normalized weights of `Ensemble::moves`;
    /// `None` when no move has a weight.
    pub fn select_move(&mut self) -> Option<Move> {
        let total: f64 = self.moves().map(|(_, p)| p).sum();
        let rm = self.random();
        let mut cumulative = 0.0;
        let mut last = None;
        for (mv, p) in self.moves() {
            cumulative += p / total;
            last = Some(mv);
            if rm < cumulative {
                break;
            }
        }
        last
    }

    /// Attempt one trial move.
    pub fn attempt(&mut self, mv: Move) {
        match mv {
            Move::Translation => self.translation(),
            Move::CfcLambda => {
                let g = self.select_fractional();
                self.cfc_lambda(g);
                self.wang_landau_update(g);
            }
            Move::CfcHybrid => {
                let g = self.select_fractional();
                self.cfc_hybrid(g);
                self.wang_landau_update(g);
            }
            Move::Regrow => self.regrow(),
            Move::HybridMc(b) => self.hybrid_mc(b),
            Move::VolumeChange(b) => self.volume_change(b),
            Move::GibbsVolumeChange => self.gibbs_volume_change(),
            Move::GibbsSwap => self.gibbs_swap(),
            Move::Reaction(r) => self.reaction(r),
        }
    }

    /// Adjust every maximum step towards its target acceptance (once per
    /// equilibration cycle), each move with the rule of its own file.
    pub fn adjust_steps(&mut self) {
        self.adjust_translation();
        self.adjust_hybrid_mc();
        self.adjust_volume_change();
        self.adjust_gibbs_volume_change();
    }

    /// Clear the counts of every move (see [`TrialMove::reset_counts`]).
    pub fn reset_move_counts(&mut self) {
        for sys in &mut self.systems {
            sys.translation.reset_counts();
            sys.regrow.reset_counts();
            sys.hybrid_mc.reset_counts();
            sys.volume_change.reset_counts();
        }
        self.gibbs_volume_change.reset_counts();
        self.gibbs_swap.reset_counts();
        for reaction in &mut self.reactions {
            reaction.trial.reset_counts();
        }
        for f in &mut self.fractionals {
            f.lambda_move.reset_counts();
            f.swap.reset_counts();
            f.change.reset_counts();
        }
    }

    /// Ensure fresh neighbor lists of box `isys` for its moves (see
    /// [`System::list_delta`](crate::system::System::list_delta)).
    fn ensure_list(&mut self, isys: usize) {
        let delta = self.systems[isys].list_delta();
        self.systems[isys].ensure_neighbor_list(delta);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{argon, ensemble, lj};

    #[test]
    fn the_step_follows_twice_the_acceptance_clamped() {
        for (accepted, expected) in [
            (3000, 0.5),
            (1800, 0.3),
            (600, 0.25),
            (4800, 0.8),
            (6000, 1.0),
        ] {
            let mut m = TrialMove::new(1.0, 0.5);
            m.set_window(accepted, 6000);
            m.adjust(10.0);
            assert!((m.max_step - expected).abs() < 1e-12, "{accepted}");
            assert_eq!(
                (m.window_accepted, m.window_attempted, m.adjustments),
                (0, 0, 1)
            );
        }
        // Not before the window is full; capped.
        let mut m = TrialMove::new(1.0, 0.5);
        m.set_window(0, MIN_TRIALS);
        m.adjust(10.0);
        assert_eq!(m.max_step, 0.5);
        m.set_window(6000, 6000);
        m.adjust(0.7);
        assert_eq!(m.max_step, 0.7);
    }

    #[test]
    fn the_counts_record_every_trial() {
        let mut m = TrialMove::new(1.0, 0.5);
        assert_eq!(m.acceptance(), 0.0);
        for accepted in [true, false, true, true] {
            m.record(accepted);
        }
        assert_eq!((m.accepted, m.attempted), (3, 4));
        assert_eq!(m.acceptance(), 0.75);
    }

    #[test]
    fn the_selection_follows_the_normalized_weights() {
        let mut ens = ensemble(&[lj()], &[&[4], &[4]], 10.0, 1.0, 5);
        ens.systems[0].translation.weight = 1.0;
        ens.systems[1].translation.weight = 1.0;
        ens.systems[0].hybrid_mc.weight = 0.5;
        ens.gibbs_volume_change.weight = 0.5;
        ens.gibbs_swap.weight = 0.5;
        ens.systems[1].regrow.weight = 0.5;
        let mut counts = [0usize; 5];
        for _ in 0..30_000 {
            match ens.select_move().unwrap() {
                Move::GibbsVolumeChange => counts[0] += 1,
                Move::HybridMc(0) => counts[3] += 1,
                Move::GibbsSwap => counts[1] += 1,
                Move::Translation => counts[2] += 1,
                Move::Regrow => counts[4] += 1,
                other @ (Move::VolumeChange(_)
                | Move::HybridMc(1..)
                | Move::Reaction(_)
                | Move::CfcLambda
                | Move::CfcHybrid) => {
                    panic!("{other:?} has no weight")
                }
            }
        }
        // Weights 0.5 : 0.5 : 2 : 0.5 : 0.5.
        for (count, expected) in counts.iter().zip([0.125, 0.125, 0.5, 0.125, 0.125]) {
            assert!(
                (*count as f64 / 30_000.0 - expected).abs() < 0.01,
                "{counts:?}"
            );
        }
        // No weight, no move.
        let mut none = ensemble(&[lj()], &[&[4]], 10.0, 1.0, 5);
        none.systems[0].translation.weight = 0.0;
        assert_eq!(none.select_move(), None);
    }

    #[test]
    fn the_adjustment_converges_to_half_acceptance() {
        // Liquid argon from far too small and far too large steps.
        for start in [0.01, 5.0] {
            let mut s = ensemble(&[argon()], &[&[108]], 16.5, 87.3, 42);
            s.systems[0].translation.max_step = start;
            for _ in 0..12 {
                for _ in 0..=MIN_TRIALS {
                    s.translation();
                }
                s.adjust_steps();
            }
            let before = s.systems[0].translation;
            for _ in 0..20_000 {
                s.translation();
            }
            let after = s.systems[0].translation;
            let acceptance = (after.accepted - before.accepted) as f64
                / (after.attempted - before.attempted) as f64;
            assert!(
                (0.4..0.6).contains(&acceptance),
                "start {start} A: acceptance {acceptance} at {}",
                after.max_step
            );
        }
    }
}
