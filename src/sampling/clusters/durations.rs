//! The distributions of the dimer lifetimes and of the monomer waiting
//! times of box 1 (the `cluster_waiting_times` table,
//! `docs/cluster-sampling.md`), from the committed events of the stable
//! states ([`super::commitment::Events`]).
//!
//! A dimer lifetime runs from the association of a committed pair to its
//! dissociation, a monomer waiting time from the dissociation that frees
//! a molecule to its next association. Only durations that start and end
//! inside the stage are kept: a pair committed at the first sample, or a
//! molecule first seen free, started before the run could see it, and a
//! duration still open at the end is not over (both are censored and
//! counted apart). Long durations are therefore under-represented unless
//! the stage is much longer than they are.

use crate::io::table::Table;

/// The completed durations of one kind, in samples.
#[derive(Debug, Default)]
pub struct Durations {
    pub(super) samples: Vec<usize>,
}

impl Durations {
    /// Record one duration of `samples` samples.
    pub fn push(&mut self, samples: usize) {
        self.samples.push(samples);
    }

    /// The number of completed durations.
    pub fn len(&self) -> usize {
        self.samples.len()
    }

    /// Whether no duration was completed.
    pub fn is_empty(&self) -> bool {
        self.samples.is_empty()
    }

    /// The mean duration in samples (NaN without one).
    pub fn mean(&self) -> f64 {
        if self.samples.is_empty() {
            return f64::NAN;
        }
        self.samples.iter().sum::<usize>() as f64 / self.samples.len() as f64
    }

    /// The longest duration in samples (0 without one).
    fn longest(&self) -> usize {
        self.samples.iter().copied().max().unwrap_or(0)
    }

    /// Per bin `[edges[k], edges[k + 1])` of `edges` (in samples): the
    /// durations in it and those at least `edges[k]` long.
    fn binned(&self, edges: &[usize]) -> Vec<(usize, usize)> {
        let mut sorted = self.samples.clone();
        sorted.sort_unstable();
        let at_least = |e: usize| sorted.len() - sorted.partition_point(|&d| d < e);
        edges
            .windows(2)
            .map(|w| (at_least(w[0]) - at_least(w[1]), at_least(w[0])))
            .collect()
    }
}

/// The ratio of consecutive bin edges: the bins widen geometrically, as
/// the durations of a reaction spread over decades.
const EDGE_RATIO: f64 = 1.2;

/// Bin edges in samples from 1 (the shortest duration) past `longest`:
/// each `EDGE_RATIO` times the last, rounded up, at least one more, so
/// the short durations get one bin per sample.
fn edges(longest: usize) -> Vec<usize> {
    let mut edges = vec![1];
    while edges[edges.len() - 1] <= longest {
        let last = edges[edges.len() - 1];
        edges.push(((last as f64 * EDGE_RATIO).ceil() as usize).max(last + 1));
    }
    edges
}

/// The table of the dimer `lifetimes` and the monomer `waits`,
/// `interval` fs per sample, on the same bins. One row per bin:
/// `lower_fs`, `upper_fs` (the bin is `[lower, upper)`), and per kind
/// the completed durations in the bin (`dimer_lifetimes`,
/// `monomer_waits`), their probability density per fs (normalized to 1
/// over the completed durations) and the survival function at the lower
/// edge, the fraction of the completed durations at least that long
/// (`dimer_survival`, `monomer_survival`; 1 in the first bin). NaN for a
/// kind without a completed duration.
pub fn table(lifetimes: &Durations, waits: &Durations, interval: f64) -> Table {
    let edges = edges(lifetimes.longest().max(waits.longest()));
    let kinds = [lifetimes.binned(&edges), waits.binned(&edges)];
    let totals = [lifetimes.len() as f64, waits.len() as f64];
    let mut table = Table::new(
        &[
            "lower_fs",
            "upper_fs",
            "dimer_lifetimes",
            "dimer_lifetime_density_per_fs",
            "dimer_survival",
            "monomer_waits",
            "monomer_wait_density_per_fs",
            "monomer_survival",
        ],
        &["dimer_lifetimes", "monomer_waits"],
    );
    let ratio = |a: f64, b: f64| if b > 0.0 { a / b } else { f64::NAN };
    for (k, w) in edges.windows(2).enumerate() {
        let (lower, upper) = (w[0] as f64 * interval, w[1] as f64 * interval);
        let mut row = vec![lower, upper];
        for (bins, total) in kinds.iter().zip(totals) {
            let (count, at_least) = (bins[k].0 as f64, bins[k].1 as f64);
            row.extend([
                count,
                ratio(count, total * (upper - lower)),
                ratio(at_least, total),
            ]);
        }
        table.push_row(&row);
    }
    table
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_edges_start_one_sample_apart_and_widen() {
        assert_eq!(edges(0), [1], "no duration, no bin");
        assert_eq!(edges(1), [1, 2]);
        assert_eq!(edges(12), [1, 2, 3, 4, 5, 6, 8, 10, 12, 15]);
    }

    #[test]
    fn the_table_bins_counts_densities_and_survival() {
        let mut lifetimes = Durations::default();
        for d in [1, 1, 2, 5] {
            lifetimes.push(d);
        }
        let waits = Durations::default();
        assert_eq!(lifetimes.mean(), 2.25);
        assert!(waits.mean().is_nan());
        let t = table(&lifetimes, &waits, 2.0);
        // Edges 1..=6 samples: 2 fs per sample.
        assert_eq!(t.columns[0], [2.0, 4.0, 6.0, 8.0, 10.0]);
        assert_eq!(t.columns[2], [2.0, 1.0, 0.0, 0.0, 1.0]);
        assert_eq!(t.columns[3], [0.25, 0.125, 0.0, 0.0, 0.125]);
        assert_eq!(t.columns[4], [1.0, 0.5, 0.25, 0.25, 0.25]);
        assert!(t.columns[6].iter().all(|x| x.is_nan()));
    }
}
