//! Block averages (as in RASPA3): the samples of a stage split into
//! [`NUMBER_OF_BLOCKS`] consecutive blocks of equal size, the spread of
//! the block values giving the uncertainty of the mean.
//!
//! The blocks are formed at the end from the samples the stage
//! completed, so a run stopped early (a signal, a failed cycle) still
//! has its samples in equal blocks. The samples are summed into at most
//! `MAX_BINS` bins of equal width; when the bins are full, neighbouring
//! pairs merge and the width doubles, so the memory stays bounded
//! however long the stage runs.
//!
//! A sample can carry a weight (the reweighting of the CFC bias, see
//! `Ensemble::sample_weight`): a bin then sums the weights and the
//! weighted values, and the "count" handed to the averages is the sum
//! of the weights, so `sums / count` is the weighted mean. Unit weights
//! give the plain sums and counts.

use crate::io::table::Table;

/// The number of blocks of a stage.
pub const NUMBER_OF_BLOCKS: usize = 5;

/// The most bins kept (even: they merge in pairs). After the first merge
/// a block holds at least `MAX_BINS / 2 / NUMBER_OF_BLOCKS` bins, so the
/// block sizes differ by at most one bin in 20.
const MAX_BINS: usize = 200;

/// The running sums of a vector of values per sample, in bins of
/// consecutive samples.
pub struct Blocks {
    /// The samples per full bin.
    width: usize,
    /// Per bin: the number of samples, the sum of their weights and the
    /// sums of their weighted values.
    bins: Vec<(usize, f64, Vec<f64>)>,
    len: usize,
}

impl Blocks {
    /// Sums of `len` values per sample.
    pub fn new(len: usize) -> Blocks {
        Blocks {
            width: 1,
            bins: Vec::new(),
            len,
        }
    }

    /// Add one sample: its `len` values.
    #[cfg(test)]
    fn add(&mut self, values: &[f64]) {
        self.add_weighted(values, 1.0);
    }

    /// Add one sample of weight `weight`: its `len` values.
    pub fn add_weighted(&mut self, values: &[f64], weight: f64) {
        debug_assert_eq!(values.len(), self.len);
        if self.bins.last().is_none_or(|b| b.0 == self.width) {
            if self.bins.len() == MAX_BINS {
                self.merge();
            }
            self.bins.push((0, 0.0, vec![0.0; self.len]));
        }
        // The branch above leaves a bin open: the last one.
        let last = self.bins.len() - 1;
        let (count, weights, sums) = &mut self.bins[last];
        *count += 1;
        *weights += weight;
        for (sum, x) in sums.iter_mut().zip(values) {
            *sum += weight * x;
        }
    }

    /// Merge neighbouring pairs of the (full) bins.
    fn merge(&mut self) {
        let bins = std::mem::take(&mut self.bins);
        let mut pairs = bins.into_iter();
        while let (Some(mut a), Some(b)) = (pairs.next(), pairs.next()) {
            a.0 += b.0;
            a.1 += b.1;
            add_into(&mut a.2, &b.2);
            self.bins.push(a);
        }
        self.width *= 2;
    }

    /// The weight (unit weights: the number of samples) and the sums of
    /// the weighted values over the whole stage.
    pub fn total(&self) -> (f64, Vec<f64>) {
        let mut sums = vec![0.0; self.len];
        let mut count = 0.0;
        for (_, w, s) in &self.bins {
            count += w;
            add_into(&mut sums, s);
        }
        (count, sums)
    }

    /// The blocks: per block the weight (unit weights: the number of
    /// samples) and the sums of the weighted values. A bin goes to the
    /// block its first sample falls in; with fewer samples than blocks
    /// some blocks stay empty and are left out.
    pub fn blocks(&self) -> Vec<(f64, Vec<f64>)> {
        let total: usize = self.bins.iter().map(|b| b.0).sum();
        let mut blocks = vec![(0.0, vec![0.0; self.len]); NUMBER_OF_BLOCKS];
        let mut start = 0;
        for (n, w, s) in &self.bins {
            let (count, sums) = &mut blocks[start * NUMBER_OF_BLOCKS / total];
            *count += *w;
            add_into(sums, s);
            start += n;
        }
        blocks.retain(|b| b.0 > 0.0);
        blocks
    }
}

/// Add `values` to `sums` element by element.
fn add_into(sums: &mut [f64], values: &[f64]) {
    for (sum, x) in sums.iter_mut().zip(values) {
        *sum += x;
    }
}

/// The values `f(count, sums)` of a stage and their uncertainty: `f`
/// of the whole stage, and per value the [`standard_error`] of `f` over
/// the blocks.
fn mean_and_error(blocks: &Blocks, f: impl Fn(f64, &[f64]) -> Vec<f64>) -> (Vec<f64>, Vec<f64>) {
    let (count, sums) = blocks.total();
    let mean = f(count, &sums);
    let per_block: Vec<Vec<f64>> = blocks.blocks().iter().map(|(n, s)| f(*n, s)).collect();
    let error = (0..mean.len())
        .map(|k| standard_error(&per_block.iter().map(|v| v[k]).collect::<Vec<_>>()))
        .collect();
    (mean, error)
}

/// The table of columns `names` (`box` first) with two rows per box,
/// `statistic` `mean` and `std`: the 1-based box and the
/// `mean_and_error` of `f` over the box's `blocks`.
pub fn box_statistics_table(
    names: &[String],
    blocks: &[Blocks],
    f: impl Fn(f64, &[f64]) -> Vec<f64>,
) -> Table {
    let mut table = Table::new(names, &["box"]).labelled("statistic");
    for (b, blocks) in blocks.iter().enumerate() {
        let (mean, error) = mean_and_error(blocks, &f);
        let id = (b + 1) as f64;
        table.push_labelled_row("mean", &[&[id], mean.as_slice()].concat());
        table.push_labelled_row("std", &[&[id], error.as_slice()].concat());
    }
    table
}

/// The standard error of the mean of the block values `values`:
/// `s / sqrt(n)`, `s` their sample standard deviation; NaN for fewer
/// than two blocks.
fn standard_error(values: &[f64]) -> f64 {
    let n = values.len() as f64;
    if values.len() < 2 {
        return f64::NAN;
    }
    let mean = values.iter().sum::<f64>() / n;
    let variance = values.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0);
    (variance / n).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The samples `0..n` as blocks of one value.
    fn counted(n: usize) -> Blocks {
        let mut b = Blocks::new(1);
        for i in 0..n {
            b.add(&[i as f64]);
        }
        b
    }

    #[test]
    fn weights_count_as_weights() {
        // Two samples of weights 1 and 3: the total weight is 4 and the
        // weighted sum 1 * 1 + 3 * 3.
        let mut b = Blocks::new(1);
        b.add_weighted(&[1.0], 1.0);
        b.add_weighted(&[3.0], 3.0);
        assert_eq!(b.total(), (4.0, vec![10.0]));
        let weight: f64 = b.blocks().iter().map(|(w, _)| w).sum();
        assert_eq!(weight, 4.0);
    }

    #[test]
    fn the_samples_split_into_equal_consecutive_blocks() {
        let b = counted(100);
        let blocks = b.blocks();
        assert_eq!(blocks.len(), NUMBER_OF_BLOCKS);
        for (k, (count, sums)) in blocks.iter().enumerate() {
            assert_eq!(*count, 20.0);
            // The sum of 20k..20k+20.
            assert_eq!(sums[0], (20 * k..20 * k + 20).sum::<usize>() as f64);
        }
        assert_eq!(b.total(), (100.0, vec![4950.0]));
    }

    #[test]
    fn merged_bins_keep_the_blocks_nearly_equal() {
        // Past several merges, at a count that fills no bin width.
        let n = 123_457;
        let b = counted(n);
        assert!(b.bins.len() <= MAX_BINS);
        let blocks = b.blocks();
        assert_eq!(blocks.len(), NUMBER_OF_BLOCKS);
        let counts: Vec<f64> = blocks.iter().map(|b| b.0).collect();
        assert_eq!(counts.iter().sum::<f64>(), n as f64);
        for count in counts {
            assert!((count / (n as f64 / 5.0) - 1.0).abs() < 0.05, "{count}");
        }
        assert_eq!(b.total().1[0], (0..n).sum::<usize>() as f64);
    }

    #[test]
    fn few_samples_leave_blocks_out() {
        assert_eq!(counted(3).blocks().len(), 3);
        assert_eq!(counted(0).blocks(), []);
    }

    #[test]
    fn the_standard_error_is_the_spread_over_the_root_of_the_blocks() {
        // Mean 3, sample variance 2.5: sqrt(2.5 / 5).
        let e = standard_error(&[1.0, 2.0, 3.0, 4.0, 5.0]);
        assert!((e - 0.5f64.sqrt()).abs() < 1e-15);
        assert!(standard_error(&[1.0]).is_nan());
    }
}
