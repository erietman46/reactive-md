//! The committed states of the molecules of box 1 over time, and the
//! association and dissociation events of the stable states (the
//! `cluster_events` table, `cluster-sampling.md`).
//!
//! A molecule commits to a state when it enters one. By the stable
//! states it keeps its last stable state while it passes through the
//! window between them, so a bond that stretches into the window and
//! comes back is not an event; by the hard cut-off every change of label
//! is a change of state. Every molecule keeps the sample `since` at
//! which its committed state last changed: "in the same state throughout
//! `[t0, t]`" is `since <= t0`, an end-point test the order-n correlator
//! can use without the samples in between.

use super::states::NEITHER;
use crate::io::table::Table;

/// The committed state of every molecule by one criterion.
pub struct Commitment {
    /// Whether a molecule in neither state keeps its committed state
    /// (the stable states) rather than committing to neither (hard).
    keep_through_window: bool,
    /// Per molecule: the committed label ([`NEITHER`] before the first
    /// state) and the sample at which it last changed.
    committed: Vec<u32>,
    since: Vec<usize>,
}

impl Commitment {
    /// `n` molecules, none committed yet.
    pub fn new(n: usize, keep_through_window: bool) -> Commitment {
        Commitment {
            keep_through_window,
            committed: vec![NEITHER; n],
            since: vec![0; n],
        }
    }

    /// Commit every molecule to its label `labels` of sample `sample`.
    pub fn update(&mut self, labels: &[u32], sample: usize) {
        for (i, &label) in labels.iter().enumerate() {
            let in_window = self.keep_through_window && label == NEITHER;
            if !in_window && label != self.committed[i] {
                self.committed[i] = label;
                self.since[i] = sample;
            }
        }
    }

    /// The committed label of every molecule.
    pub fn committed(&self) -> &[u32] {
        &self.committed
    }

    /// The sample at which every molecule's committed state last
    /// changed.
    pub fn since(&self) -> &[usize] {
        &self.since
    }
}

/// The partner of molecule `i` when the two are committed to each other.
fn mutual_partner(committed: &[u32], i: usize) -> Option<usize> {
    let p = committed[i];
    (p < NEITHER && committed[p as usize] == i as u32).then_some(p as usize)
}

/// The events of the committed stable dimers: a pair whose molecules
/// commit to each other associates, a committed pair that one of them
/// leaves dissociates.
pub struct Events {
    /// The committed labels before the current sample.
    previous: Vec<u32>,
    associations: usize,
    dissociations: usize,
    /// The committed pairs after the last sample.
    pairs: usize,
    /// The committed pairs summed over the sample intervals so far: the
    /// time spent in committed dimers in units of the interval.
    pair_intervals: usize,
    samples: usize,
}

impl Events {
    /// The events of `n` molecules.
    pub fn new(n: usize) -> Events {
        Events {
            previous: vec![NEITHER; n],
            associations: 0,
            dissociations: 0,
            pairs: 0,
            pair_intervals: 0,
            samples: 0,
        }
    }

    /// Commit the stable states `stable` to the `labels` of sample
    /// `sample` and count the events between the committed pairs before
    /// and after.
    pub fn record(&mut self, stable: &mut Commitment, labels: &[u32], sample: usize) {
        self.previous.copy_from_slice(stable.committed());
        stable.update(labels, sample);
        self.count(stable.committed());
    }

    /// Count the pairs committed in `previous` and not in `committed`
    /// (dissociations) and the other way round (associations), each pair
    /// once from its lower index. A molecule's first commitment (from
    /// [`NEITHER`]) is where the run starts observing it, not an event.
    fn count(&mut self, committed: &[u32]) {
        if self.samples > 0 {
            self.pair_intervals += self.pairs;
        }
        self.pairs = 0;
        for i in 0..committed.len() {
            let was = mutual_partner(&self.previous, i);
            let is = mutual_partner(committed, i);
            if was.is_some_and(|p| p > i && is != Some(p)) {
                self.dissociations += 1;
            }
            if let Some(q) = is.filter(|&q| q > i) {
                self.pairs += 1;
                let observed = self.previous[i] != NEITHER && self.previous[q] != NEITHER;
                if was != Some(q) && observed {
                    self.associations += 1;
                }
            }
        }
        self.samples += 1;
    }

    /// One row, `interval` fs per sample: `time_fs` (from the first
    /// sample to the last), `associations`, `dissociations`, their rates
    /// in the box `association_rate_per_ps` and
    /// `dissociation_rate_per_ps`, `committed_dimers` (the mean number of
    /// committed pairs) and `dimer_lifetime_fs` (the time in committed
    /// pairs per dissociation). NaN where a denominator is 0.
    pub fn table(&self, interval: f64) -> Table {
        let ratio = |a: f64, b: f64| if b > 0.0 { a / b } else { f64::NAN };
        let intervals = self.samples.saturating_sub(1) as f64;
        let time_fs = intervals * interval;
        let (associations, dissociations) = (self.associations as f64, self.dissociations as f64);
        let pair_time_fs = self.pair_intervals as f64 * interval;
        let mut table = Table::new(
            &[
                "time_fs",
                "associations",
                "dissociations",
                "association_rate_per_ps",
                "dissociation_rate_per_ps",
                "committed_dimers",
                "dimer_lifetime_fs",
            ],
            &["associations", "dissociations"],
        );
        table.push_row(&[
            time_fs,
            associations,
            dissociations,
            ratio(1000.0 * associations, time_fs),
            ratio(1000.0 * dissociations, time_fs),
            ratio(self.pair_intervals as f64, intervals),
            ratio(pair_time_fs, dissociations),
        ]);
        table
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::clusters::states::MONOMER;

    const M: u32 = MONOMER;
    const N: u32 = NEITHER;

    /// The events of the stable-state labels `script`, one sample each.
    fn events_of(script: &[&[u32]]) -> Events {
        let n = script[0].len();
        let mut stable = Commitment::new(n, true);
        let mut events = Events::new(n);
        for (sample, labels) in script.iter().enumerate() {
            events.record(&mut stable, labels, sample);
        }
        events
    }

    #[test]
    fn the_stable_states_keep_their_state_through_the_window() {
        let script: [&[u32]; 4] = [&[1, 0], &[N, N], &[M, M], &[N, N]];
        let mut hard = Commitment::new(2, false);
        let mut stable = Commitment::new(2, true);
        for (sample, labels) in script.iter().enumerate() {
            hard.update(labels, sample);
            stable.update(labels, sample);
        }
        assert_eq!((hard.committed(), hard.since()), (&[N, N][..], &[3, 3][..]));
        assert_eq!(
            (stable.committed(), stable.since()),
            (&[M, M][..], &[2, 2][..])
        );
    }

    #[test]
    fn recrossings_inside_the_window_are_not_events() {
        let events = events_of(&[
            // A dimer from the start: observed, not formed.
            &[1, 0],
            // Into the window and back, twice.
            &[N, N],
            &[1, 0],
            &[N, N],
            // Two stable monomers: one dissociation.
            &[M, M],
            &[N, N],
            &[M, M],
            &[N, N],
            // A stable dimer again: one association.
            &[1, 0],
        ]);
        assert_eq!((events.associations, events.dissociations), (1, 1));
        // The pair is committed over the intervals ending at samples 1
        // to 4.
        assert_eq!((events.pairs, events.pair_intervals), (1, 4));
        let table = events.table(2.0);
        let row: Vec<f64> = table.columns.iter().map(|c| c[0]).collect();
        assert_eq!(row, [16.0, 1.0, 1.0, 62.5, 62.5, 0.5, 8.0]);
    }

    #[test]
    fn a_change_of_partner_is_one_dissociation_and_one_association() {
        // 1 leaves 0 for 2 while 0 is in the window, then 0 becomes a
        // monomer: the pair 0-1 ended when 1 left.
        let events = events_of(&[&[1, 0, M], &[N, 2, 1], &[M, 2, 1]]);
        assert_eq!((events.associations, events.dissociations), (1, 1));
        assert_eq!(events.pairs, 1);
    }

    #[test]
    fn the_first_commitment_is_not_an_event() {
        // 0 and 1 start in the window and commit later.
        let events = events_of(&[&[N, N, M], &[1, 0, M]]);
        assert_eq!((events.associations, events.dissociations), (0, 0));
        assert_eq!(events.pairs, 1);
    }
}
