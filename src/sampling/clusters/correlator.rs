//! The time origins and lags of the cluster lifetimes, displacements
//! and dimer-fraction correlation: the order-n algorithm ([`OrderN`],
//! logarithmic lags) or linear origins (every lag up to `MaxLag`, an
//! origin every `OriginInterval` samples, as lionanalysis).

use crate::sampling::emd::order_n::OrderN;
use std::collections::VecDeque;

crate::input::input_enum! {
    /// The time origins and lags of the time correlations of `Clusters`.
    #[derive(Default)]
    pub enum CorrelatorKind {
        /// The order-n algorithm: logarithmic lags.
        #[default]
        OrderN = "OrderN",
        /// Linear origins: every lag up to `MaxLag`.
        Linear = "Linear",
    }
}

/// Stored values of type `T`, each correlated with later samples at its
/// lags; a correlation adds to the bin of its lag.
pub enum Correlator<T> {
    /// The order-n blocks and their elements per block (bin `block *
    /// elements + element`).
    OrderN(OrderN<T>, usize),
    /// Linear origins (bin `lag - 1`).
    Linear(Linear<T>),
}

impl<T: Clone> Correlator<T> {
    /// The correlator of `kind`: `OrderN` with `order_n_blocks` blocks of
    /// `order_n_block_elements` elements, or `Linear` up to `max_lag`
    /// samples with an origin every `origin_interval` samples.
    pub fn new(
        kind: CorrelatorKind,
        order_n_blocks: usize,
        order_n_block_elements: usize,
        max_lag: usize,
        origin_interval: usize,
    ) -> Correlator<T> {
        match kind {
            CorrelatorKind::OrderN => Correlator::OrderN(
                OrderN::new(order_n_blocks, order_n_block_elements),
                order_n_block_elements,
            ),
            CorrelatorKind::Linear => Correlator::Linear(Linear::new(max_lag, origin_interval)),
        }
    }

    /// The number of bins.
    pub fn bins(&self) -> usize {
        match self {
            Correlator::OrderN(order, elements) => order.blocks() * elements,
            Correlator::Linear(linear) => linear.max_lag,
        }
    }

    /// Take the sample `current`: `correlate(bin, stored)` with every
    /// stored value due.
    pub fn sample(&mut self, current: &T, mut correlate: impl FnMut(usize, &T)) {
        match self {
            Correlator::OrderN(order, elements) => {
                let e = *elements;
                order.sample(current, |i, j, stored| correlate(i * e + j, stored));
            }
            Correlator::Linear(linear) => linear.sample(current, correlate),
        }
    }

    /// Every lag with a correlation, shortest first: `(bin, lag in
    /// samples, correlations)`.
    pub fn lags(&self) -> Vec<(usize, usize, f64)> {
        match self {
            Correlator::OrderN(order, elements) => order
                .lags()
                .into_iter()
                .map(|(i, j, lag, n)| (i * elements + j, lag, n))
                .collect(),
            Correlator::Linear(linear) => linear
                .correlations
                .iter()
                .enumerate()
                .filter(|(_, n)| **n > 0.0)
                .map(|(bin, &n)| (bin, bin + 1, n))
                .collect(),
        }
    }
}

/// Linear origins: a stored origin every `interval` samples, correlated
/// with every later sample up to `max_lag` samples on.
pub struct Linear<T> {
    max_lag: usize,
    interval: usize,
    /// The samples taken.
    count: usize,
    /// The open origins, oldest first: the sample each was taken at.
    origins: VecDeque<(usize, T)>,
    /// Per lag `1..=max_lag`: the correlations added up.
    correlations: Vec<f64>,
}

impl<T: Clone> Linear<T> {
    /// Lags up to `max_lag` samples, an origin every `interval` samples.
    pub fn new(max_lag: usize, interval: usize) -> Linear<T> {
        Linear {
            max_lag,
            interval,
            count: 0,
            origins: VecDeque::new(),
            correlations: vec![0.0; max_lag],
        }
    }

    fn sample(&mut self, current: &T, mut correlate: impl FnMut(usize, &T)) {
        for (start, stored) in &self.origins {
            let bin = self.count - start - 1;
            self.correlations[bin] += 1.0;
            correlate(bin, stored);
        }
        while self
            .origins
            .front()
            .is_some_and(|(start, _)| self.count - start >= self.max_lag)
        {
            self.origins.pop_front();
        }
        if self.count.is_multiple_of(self.interval) {
            self.origins.push_back((self.count, current.clone()));
        }
        self.count += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linear_origins_correlate_every_lag_up_to_the_longest() {
        // The samples are the sample numbers: bin b sees lag b + 1.
        let mut linear = Correlator::Linear(Linear::new(5, 2));
        let mut seen = vec![0usize; 5];
        for t in 0..20usize {
            linear.sample(&t, |bin, stored| {
                assert_eq!(t - stored, bin + 1);
                seen[bin] += 1;
            });
        }
        // Origins at 0, 2, ..., 18; lag L reaches those up to 19 - L.
        assert_eq!(seen, [10, 9, 9, 8, 8]);
        let lags = linear.lags();
        assert_eq!(
            lags.iter().map(|l| l.1).collect::<Vec<_>>(),
            [1, 2, 3, 4, 5]
        );
        assert_eq!(lags[4].2, 8.0);
    }

    #[test]
    fn order_n_bins_are_block_and_element() {
        let mut order = Correlator::OrderN(OrderN::new(2, 3), 3);
        assert_eq!(order.bins(), 6);
        for t in 0..30usize {
            order.sample(&t, |bin, stored| {
                assert_eq!(t - stored, (3 - bin % 3) * 3usize.pow((bin / 3) as u32));
            });
        }
        let lags: Vec<usize> = order.lags().iter().map(|l| l.1).collect();
        assert_eq!(lags, [1, 2, 3, 6, 9]);
    }
}
