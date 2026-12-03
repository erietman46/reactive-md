//! The autocorrelation of the dimer fraction of box 1 (the
//! `cluster_fraction_correlation` table, `cluster-sampling.md`):
//! `C_f(t) = <df(0) df(t)> / <df^2>`, `df = f_d - <f_d>` with the mean
//! over the stage, and its running integral, the relaxation time
//! `tau_r(t) = int_0^t C_f`. Near equilibrium `C_f` decays as the
//! chemical relaxation of `2 NO2 <-> N2O4`: with `d[N2O4]/dt = k_a
//! [NO2]^2 - k_d [N2O4]`, `1 / tau_r = k_d + 4 k_a [NO2]_eq`.
//!
//! The stage mean is not known while sampling, so every lag keeps the
//! sums of `f(t0)`, `f(t0 + t)` and their product, and every sample the
//! sums of `f` and `f^2`; the end of the stage expands
//! `(f(t0) - m)(f(t0 + t) - m)` with the final mean `m`.

use crate::io::table::Table;

/// The sums of the dimer-fraction correlation.
pub struct FractionCorrelation {
    /// Per bin of the correlator: the sums of `f(t0)`, `f(t0 + t)` and
    /// `f(t0) f(t0 + t)`.
    lagged: Vec<[f64; 3]>,
    /// Over every sample: the count and the sums of `f` and `f^2`.
    samples: f64,
    sum: f64,
    sum2: f64,
}

impl FractionCorrelation {
    /// The correlation over `bins` bins.
    pub fn new(bins: usize) -> FractionCorrelation {
        FractionCorrelation {
            lagged: vec![[0.0; 3]; bins],
            samples: 0.0,
            sum: 0.0,
            sum2: 0.0,
        }
    }

    /// Count the dimer fraction `f` of one sample in the mean and the
    /// variance.
    pub fn record(&mut self, f: f64) {
        self.samples += 1.0;
        self.sum += f;
        self.sum2 += f * f;
    }

    /// Correlate the fraction `f0` of a time origin with the current one,
    /// `f`, into `bin`.
    pub fn add(&mut self, bin: usize, f0: f64, f: f64) {
        let s = &mut self.lagged[bin];
        s[0] += f0;
        s[1] += f;
        s[2] += f0 * f;
    }

    /// One row per lag `(bin, lag, correlations)` of `lags`: `time_fs`
    /// (`interval` fs per sample), `correlations` (the time origins),
    /// `dimer_fraction_correlation` (`C_f`) and `relaxation_time_fs`
    /// (`tau_r`, the trapezoidal integral of `C_f` from `C_f(0) = 1`
    /// through the lags so far). NaN while the fraction never changed.
    pub fn table(&self, lags: &[(usize, usize, f64)], interval: f64) -> Table {
        let mean = self.sum / self.samples;
        let variance = self.sum2 / self.samples - mean * mean;
        let points: Vec<(f64, f64)> = lags
            .iter()
            .map(|&(bin, lag, n)| {
                let [x, y, xy] = self.lagged[bin];
                let covariance = (xy - mean * (x + y)) / n + mean * mean;
                let c = if variance > 0.0 {
                    covariance / variance
                } else {
                    f64::NAN
                };
                (lag as f64 * interval, c)
            })
            .collect();
        let tau = running_integral(&points);
        let mut table = Table::new(
            &[
                "time_fs",
                "correlations",
                "dimer_fraction_correlation",
                "relaxation_time_fs",
            ],
            &["correlations"],
        );
        for ((&(t, c), &(_, _, n)), tau) in points.iter().zip(lags).zip(tau) {
            table.push_row(&[t, n, c, tau]);
        }
        table
    }
}

/// The running trapezoidal integral of a normalized correlation function
/// given at the times `points` `(t, C(t))`, shortest first, from
/// `C(0) = 1`: one value per point.
fn running_integral(points: &[(f64, f64)]) -> Vec<f64> {
    let mut previous = (0.0, 1.0);
    let mut integral = 0.0;
    points
        .iter()
        .map(|&(t, c)| {
            integral += 0.5 * (t - previous.0) * (c + previous.1);
            previous = (t, c);
            integral
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::clusters::correlator::{Correlator, CorrelatorKind};

    /// The table of the fraction series `series`, 2 fs apart, with the
    /// correlator `kind` (order-n: 3 blocks of 4; linear: up to 6
    /// samples, an origin every sample).
    fn correlated(series: &[f64], kind: CorrelatorKind) -> Table {
        let mut correlator = Correlator::new(kind, 3, 4, 6, 1);
        let mut fraction = FractionCorrelation::new(correlator.bins());
        for &f in series {
            fraction.record(f);
            correlator.sample(&f, |bin, &f0| fraction.add(bin, f0, f));
        }
        fraction.table(&correlator.lags(), 2.0)
    }

    #[test]
    fn an_alternating_fraction_anticorrelates_at_odd_lags() {
        // df = +-0.2 about the mean 0.4: C_f(L) = (-1)^L at every lag.
        let series: Vec<f64> = (0..100)
            .map(|t| if t % 2 == 0 { 0.2 } else { 0.6 })
            .collect();
        for kind in [CorrelatorKind::Linear, CorrelatorKind::OrderN] {
            let table = correlated(&series, kind);
            for (&t, &c) in table.columns[0].iter().zip(&table.columns[2]) {
                let lag = (t / 2.0) as usize;
                let expected = if lag.is_multiple_of(2) { 1.0 } else { -1.0 };
                assert!((c - expected).abs() < 1e-12, "{kind} lag {lag}: {c}");
            }
        }
        // Every lag up to 6; each trapezoid between +1 and -1 integrates
        // to 0.
        let linear = correlated(&series, CorrelatorKind::Linear);
        assert_eq!(linear.columns[0], [2.0, 4.0, 6.0, 8.0, 10.0, 12.0]);
        assert!(linear.columns[3].iter().all(|tau| tau.abs() < 1e-12));
    }

    #[test]
    fn a_constant_fraction_has_no_correlation() {
        let table = correlated(&[0.5; 20], CorrelatorKind::Linear);
        assert!(table.columns[2].iter().all(|c| c.is_nan()));
    }

    #[test]
    fn the_running_integral_is_exact_for_a_linear_decay() {
        // C(t) = 1 - t / 10: the integral t - t^2 / 20.
        let points: Vec<(f64, f64)> = [1.0, 2.0, 4.0, 10.0]
            .iter()
            .map(|&t| (t, 1.0 - t / 10.0))
            .collect();
        let integral = running_integral(&points);
        for (&(t, _), got) in points.iter().zip(integral) {
            assert!((got - (t - t * t / 20.0)).abs() < 1e-12, "t {t}: {got}");
        }
    }
}
