//! The dimer lifetime correlation functions of box 1 (the
//! `cluster_lifetime` table, `docs/cluster-sampling.md`): the dimers of a
//! time origin that are still dimers a lag later.

use super::commitment::Commitment;
use super::states::{Criterion, NEITHER, Snapshot};
use crate::io::table::Table;

/// The dimers of a time origin and how many of them survive to a later
/// sample.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Survival {
    /// The molecules in a dimer at the origin.
    pub dimers: f64,
    /// Those in a dimer with the same partner now (intermittent).
    pub same_partner: f64,
    /// Those whose committed state has not changed since the origin
    /// (continuous).
    pub unbroken: f64,
}

/// The [`Survival`] from the origin at sample `t0` with the labels
/// `labels0` to the current `labels`; `since` holds the sample at which
/// every molecule's committed state last changed. A dimer is unbroken
/// while neither of its two molecules has changed its committed state:
/// a molecule in the transition window keeps its committed partner, but
/// once that partner commits to another state the dimer is gone (as
/// the state-gated displacements and the events count it).
pub fn survival(labels0: &[u32], labels: &[u32], since: &[usize], t0: usize) -> Survival {
    let mut s = Survival {
        dimers: 0.0,
        same_partner: 0.0,
        unbroken: 0.0,
    };
    // A molecule in a dimer has its partner as label, below NEITHER.
    for i in (0..labels0.len()).filter(|&i| labels0[i] < NEITHER) {
        let partner = labels0[i] as usize;
        s.dimers += 1.0;
        s.same_partner += f64::from(u8::from(labels[i] == labels0[i]));
        s.unbroken += f64::from(u8::from(since[i] <= t0 && since[partner] <= t0));
    }
    s
}

/// The column names, in the order of [`Lifetime::sums`].
const NAMES: [&str; 3] = ["hard_intermittent", "hard_continuous", "stable_states"];

/// The sums of the correlation functions per bin of the correlator.
pub struct Lifetime {
    /// Per bin, per column: the summed correlation and its summed
    /// normalization (the dimers at the origins).
    sums: Vec<[[f64; 2]; 3]>,
}

impl Lifetime {
    /// The correlation functions over `bins` bins.
    pub fn new(bins: usize) -> Lifetime {
        Lifetime {
            sums: vec![[[0.0; 2]; 3]; bins],
        }
    }

    /// Correlate the time origin `origin` with the current sample `now`
    /// into `bin`; labels and `commitments` in the order of
    /// [`Criterion::ALL`]. The hard dimers give the intermittent and the
    /// continuous function, the stable states the continuous one: a
    /// stable dimer survives until its molecules reach another stable
    /// state, which then absorbs.
    pub fn add(
        &mut self,
        bin: usize,
        origin: &Snapshot,
        now: &Snapshot,
        commitments: &[Commitment],
    ) {
        let survival_by = |c: Criterion| {
            let k = c.index();
            survival(
                &origin.labels[k],
                &now.labels[k],
                commitments[k].since(),
                origin.sample,
            )
        };
        let hard = survival_by(Criterion::Hard);
        let stable = survival_by(Criterion::StableStates);
        let columns = [
            (hard.same_partner, hard.dimers),
            (hard.unbroken, hard.dimers),
            (stable.unbroken, stable.dimers),
        ];
        for (sum, (correlation, dimers)) in self.sums[bin].iter_mut().zip(columns) {
            sum[0] += correlation;
            sum[1] += dimers;
        }
    }

    /// One row per lag `(bin, lag, correlations)` of `lags`: `time_fs`
    /// (`interval` fs per sample), `correlations` (the time origins), then
    /// `hard_intermittent`, `hard_continuous` and `stable_states`, each
    /// the summed correlation over the summed dimers at the origins (NaN
    /// without a dimer at any origin).
    pub fn table(&self, lags: &[(usize, usize, f64)], interval: f64) -> Table {
        let mut names = vec!["time_fs", "correlations"];
        names.extend(NAMES);
        let mut table = Table::new(&names, &["correlations"]);
        for &(bin, lag, n) in lags {
            let mut row = vec![lag as f64 * interval, n];
            row.extend(self.sums[bin].iter().map(|&[correlation, dimers]| {
                if dimers > 0.0 {
                    correlation / dimers
                } else {
                    f64::NAN
                }
            }));
            table.push_row(&row);
        }
        table
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::clusters::states::MONOMER;

    #[test]
    fn a_dimer_survives_while_its_state_is_unchanged() {
        // At the origin (sample 3) 0-1 and 2-3 are dimers, 4 a monomer.
        // Now 0-1 is a dimer again after a break at sample 5; 2-3 kept
        // its committed state, 3 being in the window of the stable
        // states.
        let labels0 = [1, 0, 3, 2, MONOMER];
        let labels = [1, 0, 3, NEITHER, MONOMER];
        let since = [5, 5, 0, 0, 0];
        let s = survival(&labels0, &labels, &since, 3);
        assert_eq!(
            s,
            Survival {
                dimers: 4.0,
                same_partner: 3.0,
                unbroken: 2.0
            }
        );
    }

    #[test]
    fn a_dimer_breaks_when_its_partner_rebonds_during_the_window() {
        // At the origin (sample 3) 0-1 is a stable dimer and 2 a
        // monomer. At sample 6 molecule 1 commits to a new stable dimer
        // with 2, while 0 sits in the transition window (labelled
        // NEITHER, its committed state unchanged): the dimer 0-1 is
        // broken for both molecules from sample 6 on.
        let labels0 = [1, 0, MONOMER];
        // Before: 0 in the window, 1 and 2 not yet committed elsewhere.
        let before = survival(&labels0, &[NEITHER, 0, MONOMER], &[0, 0, 0], 3);
        assert_eq!(before.unbroken, 2.0);
        let labels = [NEITHER, 2, 1];
        let since = [0, 6, 6];
        let after = survival(&labels0, &labels, &since, 3);
        assert_eq!(
            after,
            Survival {
                dimers: 2.0,
                same_partner: 0.0,
                unbroken: 0.0
            }
        );
    }
}
