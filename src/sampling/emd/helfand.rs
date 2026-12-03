//! The Einstein-Helfand form of a Green-Kubo integral, shared by the
//! shear viscosity ([`super::Viscosity`]) and the thermal conductivity
//! ([`super::ThermalConductivity`]). For a current `j(t)` with the
//! Green-Kubo integral `int_0^inf <j(t) j(0)> dt`, the Helfand moment
//! `G(t) = int_0^t j dt'` gives
//!
//! ```text
//! <(G(t) - G(0))^2> = 2 int_0^t (t - t') <j(t') j(0)> dt'  ->  2 t int_0^inf <j(t) j(0)> dt,
//! ```
//!
//! so the integral is half the long-time slope of the mean squared
//! moment, which [`HelfandMoments`] correlates over the lags of the
//! order-n algorithm ([`super::order_n`]). Several currents with the same
//! integral (the five shear stresses, the three components of the heat
//! current) are averaged.
//!
//! The moments are integrated with the trapezoidal rule over the
//! samples, one every `interval` fs: the interval must stay well below
//! the decay time of the correlation. The trapezoid makes the mean
//! squared moment `O(interval^2)` lower at the shortest lags and leaves
//! the slope unchanged to the same order (see the Ornstein-Uhlenbeck
//! test of `viscosity.rs`).

use super::order_n::OrderN;

/// The order-n correlations of the Helfand moments of `K` currents with
/// the same Green-Kubo integral, and the mean temperature of the samples.
pub struct HelfandMoments<const K: usize> {
    order: OrderN<[f64; K]>,
    /// The time between two samples in fs.
    interval: f64,
    /// The moments, in the unit of the currents times fs.
    moments: [f64; K],
    /// The currents of the last sample (none before the first).
    last: Option<[f64; K]>,
    /// The instantaneous temperatures of the samples, summed.
    temperatures: f64,
    samples: usize,
    /// Per block and element: the summed `|dG|^2` of the `K` moments.
    sums: Vec<Vec<f64>>,
}

impl<const K: usize> HelfandMoments<K> {
    /// `blocks` blocks of `elements` elements, one sample every
    /// `interval` fs.
    pub fn new(blocks: usize, elements: usize, interval: f64) -> HelfandMoments<K> {
        HelfandMoments {
            order: OrderN::new(blocks, elements),
            interval,
            moments: [0.0; K],
            last: None,
            temperatures: 0.0,
            samples: 0,
            sums: vec![vec![0.0; elements]; blocks],
        }
    }

    /// The samples taken.
    pub fn samples(&self) -> usize {
        self.samples
    }

    /// The mean of the temperatures of the samples in Kelvin (0 before
    /// the first).
    pub fn mean_temperature(&self) -> f64 {
        self.temperatures / self.samples.max(1) as f64
    }

    /// Take the sample of the currents `currents` at the instantaneous
    /// temperature `temperature`: advance the moments by the trapezoid
    /// since the last sample and correlate them.
    pub fn add(&mut self, currents: [f64; K], temperature: f64) {
        if let Some(last) = self.last {
            for ((g, j0), j1) in self.moments.iter_mut().zip(last).zip(currents) {
                *g += 0.5 * self.interval * (j0 + j1);
            }
        }
        self.last = Some(currents);
        self.temperatures += temperature;
        self.samples += 1;
        let HelfandMoments {
            order,
            moments,
            sums,
            ..
        } = self;
        order.sample(moments, |i, j, origin| {
            sums[i][j] += moments
                .iter()
                .zip(origin)
                .map(|(g, g0)| (g - g0).powi(2))
                .sum::<f64>();
        });
    }

    /// Every lag with a correlation, shortest first: `(lag in fs,
    /// correlations, msd)` with `msd` the mean squared moment `<(G(t) -
    /// G(0))^2>`, averaged over the `K` moments.
    pub fn mean_squared_moments(&self) -> Vec<(f64, f64, f64)> {
        self.order
            .lags()
            .into_iter()
            .map(|(i, j, lag, n)| {
                let msd = self.sums[i][j] / (n * K as f64);
                (lag as f64 * self.interval, n, msd)
            })
            .collect()
    }
}
