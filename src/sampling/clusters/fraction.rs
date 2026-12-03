//! The autocorrelation of the dimer fraction of box 1 (the
//! `cluster_fraction_correlation` table, `docs/cluster-sampling.md`):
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
//!
//! The `cluster_relaxation` table summarizes it: `tau_r` from the running
//! integral up to the first lag where `C_f` reaches zero (the noise of
//! the tail would otherwise make the plateau wander), and the stage
//! length in units of it. A stage shorter than [`MIN_RUNS_OVER_TAU`]
//! relaxation times, or one whose `C_f` never reaches zero within its
//! longest lag, gives a warning ([`Relaxation::warning`]): its `C_f`, its
//! mean dimer fraction and its event counts are then poorly converged.

use crate::io::table::Table;

/// The stage length, in relaxation times, below which the relaxation of
/// the dimer fraction is too poorly sampled to trust.
pub const MIN_RUNS_OVER_TAU: f64 = 20.0;

/// The relaxation time of the dimer fraction and the stage it comes
/// from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Relaxation {
    /// The stage length in fs, from the first sample to the last.
    pub stage_fs: f64,
    /// `tau_r`, the integral of `C_f` up to `cutoff_fs` (NaN when the
    /// dimer fraction never changed).
    pub tau_fs: f64,
    /// Where the integral stops: the first zero of `C_f`, or the longest
    /// lag.
    pub cutoff_fs: f64,
    /// Whether `C_f` reached zero; if not, `tau_fs` is a lower bound.
    pub decayed: bool,
}

impl Relaxation {
    /// The relaxation from the rows `(t, C_f(t), tau_r(t))` of the lags,
    /// shortest first, of a stage `stage_fs` long: `tau_r` is the integral
    /// of the piecewise-linear `C_f` (from `C_f(0) = 1`) up to its first
    /// zero, interpolated between the last positive lag and the first
    /// that is not, so a coarse long lag cannot add a large negative
    /// trapezoid.
    fn from_points(points: &[(f64, f64, f64)], stage_fs: f64) -> Relaxation {
        let zero = points.iter().position(|&(_, c, _)| c <= 0.0);
        let (cutoff_fs, tau_fs) = if let Some(k) = zero {
            let (t, c, _) = points[k];
            let (t0, c0, tau0) = if k == 0 {
                (0.0, 1.0, 0.0)
            } else {
                points[k - 1]
            };
            let crossing = t0 + (t - t0) * c0 / (c0 - c);
            (crossing, tau0 + 0.5 * c0 * (crossing - t0))
        } else {
            let last = points.last();
            last.map_or((f64::NAN, f64::NAN), |&(t, _, tau)| (t, tau))
        };
        let decayed = zero.is_some();
        Relaxation {
            stage_fs,
            tau_fs,
            cutoff_fs,
            decayed,
        }
    }

    /// The one-row `cluster_relaxation` table: `time_fs` (the stage),
    /// `relaxation_time_fs` (`tau_r`), `integration_cutoff_fs`,
    /// `decayed` (1 when `C_f` reached zero, else 0: `tau_r` is then a
    /// lower bound) and `stage_over_relaxation_time`.
    pub fn table(&self) -> Table {
        let mut table = Table::new(
            &[
                "time_fs",
                "relaxation_time_fs",
                "integration_cutoff_fs",
                "decayed",
                "stage_over_relaxation_time",
            ],
            &["decayed"],
        );
        table.push_row(&[
            self.stage_fs,
            self.tau_fs,
            self.cutoff_fs,
            f64::from(u8::from(self.decayed)),
            self.stage_fs / self.tau_fs,
        ]);
        table
    }

    /// The warning of a stage too short for its relaxation, if it is: its
    /// `C_f` never reached zero, or it lasted under [`MIN_RUNS_OVER_TAU`]
    /// relaxation times.
    pub fn warning(&self) -> Option<String> {
        let tau = self.tau_fs;
        if tau.is_nan() {
            return None;
        }
        if !self.decayed {
            return Some(format!(
                "Warning: the dimer-fraction correlation C_f has not reached zero by its longest lag ({:.6} fs): tau_r > {tau:.6} fs; lengthen the lags (OrderNBlocks, MaxLag) and the run to at least {MIN_RUNS_OVER_TAU} tau_r",
                self.cutoff_fs
            ));
        }
        let runs = self.stage_fs / tau;
        (runs < MIN_RUNS_OVER_TAU).then(|| {
            format!(
                "Warning: the run lasted {:.6} fs, only {runs:.3} relaxation times of the dimer fraction (tau_r = {tau:.6} fs); at least {MIN_RUNS_OVER_TAU} are needed for C_f, the mean dimer fraction and the event rates",
                self.stage_fs
            )
        })
    }
}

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
        let mut table = Table::new(
            &[
                "time_fs",
                "correlations",
                "dimer_fraction_correlation",
                "relaxation_time_fs",
            ],
            &["correlations"],
        );
        for ((t, c, tau), &(_, _, n)) in self.points(lags, interval).into_iter().zip(lags) {
            table.push_row(&[t, n, c, tau]);
        }
        table
    }

    /// The relaxation time of the stage from the lags `lags`, `interval`
    /// fs per sample.
    pub fn relaxation(&self, lags: &[(usize, usize, f64)], interval: f64) -> Relaxation {
        let stage_fs = (self.samples - 1.0).max(0.0) * interval;
        Relaxation::from_points(&self.points(lags, interval), stage_fs)
    }

    /// Per lag of `lags`: `(t, C_f(t), tau_r(t))`.
    fn points(&self, lags: &[(usize, usize, f64)], interval: f64) -> Vec<(f64, f64, f64)> {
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
        points
            .iter()
            .zip(tau)
            .map(|(&(t, c), tau)| (t, c, tau))
            .collect()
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

    /// The dimer fraction of `pairs` random telegraph pairs over `samples`
    /// samples: a bonded pair breaks with probability `off` per sample, a
    /// broken one bonds with probability `on`. Its `C_f(t)` is `(1 - on -
    /// off)^t`, `tau_r = -1 / ln(1 - on - off)` samples.
    fn telegraph(pairs: usize, samples: usize, on: f64, off: f64) -> Vec<f64> {
        use rand::SeedableRng;
        let mut rng = rand_pcg::Pcg64::seed_from_u64(7);
        let mut bonded = vec![false; pairs];
        (0..samples)
            .map(|_| {
                for b in &mut bonded {
                    let flip = if *b { off } else { on };
                    *b ^= crate::random::uniform(&mut rng) < flip;
                }
                bonded.iter().filter(|&&b| b).count() as f64 / pairs as f64
            })
            .collect()
    }

    /// The relaxation of the fraction series `series`, 1 fs apart, with
    /// every lag up to 300 samples (the coarse long lags of the order-n
    /// correlator would add the noise of the tail with large weights).
    fn relaxation_of(series: &[f64]) -> Relaxation {
        let mut correlator = Correlator::new(CorrelatorKind::Linear, 0, 0, 300, 1);
        let mut fraction = FractionCorrelation::new(correlator.bins());
        for &f in series {
            fraction.record(f);
            correlator.sample(&f, |bin, &f0| fraction.add(bin, f0, f));
        }
        fraction.relaxation(&correlator.lags(), 1.0)
    }

    #[test]
    fn a_telegraph_of_known_rates_relaxes_in_its_time() {
        let (on, off) = (0.02, 0.03);
        let tau = -1.0 / (1.0f64 - on - off).ln();
        // The error of tau_r falls as the run lengthens, not with the pairs.
        let long = relaxation_of(&telegraph(10, 200_000, on, off));
        assert!(long.decayed);
        assert!(
            (long.tau_fs / tau - 1.0).abs() < 0.05,
            "{} vs {tau}",
            long.tau_fs
        );
        assert_eq!(long.stage_fs, 199_999.0);
        assert_eq!(long.warning(), None, "10000 tau_r");
        // 10 tau_r: decayed, but too short.
        let short = relaxation_of(&telegraph(10, 200, on, off));
        let warning = short.warning().expect("a run of 10 tau_r");
        assert!(warning.contains("relaxation times"), "{warning}");
        let table = short.table();
        assert_eq!(table.columns[3], [f64::from(u8::from(short.decayed))]);
    }

    #[test]
    fn a_correlation_that_never_reaches_zero_is_a_lower_bound() {
        let points = [(1.0, 0.9, 0.95), (2.0, 0.8, 1.8)];
        let relaxation = Relaxation::from_points(&points, 1000.0);
        assert!(!relaxation.decayed);
        assert_eq!((relaxation.tau_fs, relaxation.cutoff_fs), (1.8, 2.0));
        let warning = relaxation.warning().unwrap();
        assert!(warning.contains("not reached zero"), "{warning}");
        // The first zero ends the integral: C_f falls from 0.5 at 1 fs
        // to -0.1 at 2 fs, through zero at 11/6 fs.
        let points = [(1.0, 0.5, 0.75), (2.0, -0.1, 0.95), (3.0, 0.1, 0.95)];
        let relaxation = Relaxation::from_points(&points, 1000.0);
        assert!(relaxation.decayed);
        assert!((relaxation.cutoff_fs - 11.0 / 6.0).abs() < 1e-12);
        assert!((relaxation.tau_fs - (0.75 + 0.25 * 5.0 / 6.0)).abs() < 1e-12);
        assert_eq!(relaxation.warning(), None);
    }
}
