//! The long-range radial distribution function (`radial_long`, the
//! optional `WriteRadialLong` output): the full range of
//! `FORTRAN_SMIT_VLUGT/Source/sample_radial.f` - every pair up to half the box.
//!
//! The FORTRAN code histograms all pairs; the default sampler of
//! `radial.rs` covers only the largest pair cut-off (the range the
//! structure analysis needs, served by the Verlet list / cell grid).
//! This sampler keeps the original range for good practice: the
//! full-range g(r) up to half the box, which no neighbor structure can
//! cover (the list radius is capped at half the box, and the tail of
//! the histogram lives outside it) - so it always scans all pairs,
//! once per sampled configuration, over the shared [`Histogram`].

use crate::io::table::Table;
use crate::neighbors::WalkMode;
use crate::neighbors::walk_pairs;
use crate::sampling::radial::Histogram;
use crate::system::Ensemble;
use crate::system::distance;

/// The radial distribution function accumulator of the long range
/// (the `radial_long` output): every pair of the first system up to
/// half its box, scanned in full - the FORTRAN range.
pub struct RadialLongSampler {
    /// The shared pair-distance histogram over `0..box/2`.
    pub(crate) hist: Histogram,
}

impl Default for RadialLongSampler {
    fn default() -> RadialLongSampler {
        RadialLongSampler::new()
    }
}

impl RadialLongSampler {
    pub fn new() -> RadialLongSampler {
        RadialLongSampler {
            hist: Histogram::new(),
        }
    }

    /// `Ichoise = 1`: reset the histogram; the `Maxx - 1` bins cover
    /// `0..box/2` with respect to the first system.
    pub fn reset(&mut self, ens: &Ensemble) {
        let hbx = 0.5 * ens.systems[0].box_.length();
        self.hist.reset(hbx);
    }

    /// `Ichoise = 2`: histogram all pairs of the current configuration
    /// (minimum image with respect to the first system). The full
    /// range is beyond every neighbor structure, so this is always the
    /// full scan - forced through the shared walk of
    /// `crate::neighbors::walk`, which also gives it the one loop
    /// implementation of the codebase.
    pub fn sample(&mut self, ens: &Ensemble) {
        self.hist.count_sample();
        let sys = &ens.systems[0];
        let bx = sys.box_.length();
        walk_pairs!(
            sys,
            WalkMode::FullScan,
            crate::neighbors::ListKind::Pair,
            1.0,
            |i, j, pi, pj| {
                let r = distance(pi.position, pj.position, bx);
                self.hist.bin_pair(r);
            }
        );
    }

    /// `Ichoise = 3`: the radial distribution function, one row per bin
    /// (`r[A]` the bin centre, `g(r)`), over `0..box/2`.
    pub fn table(&self, ens: &Ensemble) -> Table {
        self.hist.table(&ens.systems[0])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::RadialSampler;
    use crate::sampling::radial::MAXX;
    use crate::system::testing::{argon, jitter, test_ensemble};
    use rand_mt::Mt;

    #[test]
    fn reset_computes_bin_size_from_the_box() {
        let mut r = RadialLongSampler::new();
        let ens = test_ensemble(2, 8.0, 1.0, 1);
        r.reset(&ens);
        assert_eq!(r.hist.rmax, 4.0);
        assert_eq!(r.hist.delta, 499.0 / 4.0);
        assert_eq!(r.hist.ggt, 0.0);
        assert_eq!(r.hist.gg, [0.0; MAXX]);
    }

    #[test]
    fn single_pair_lands_in_expected_bin() {
        let mut r = RadialLongSampler::new();
        let mut ens = test_ensemble(2, 8.0, 1.0, 1);
        ens.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        ens.systems[0].particles[1].position = [2.0, 1.0, 1.0]; // distance 1.0
        r.reset(&ens);
        r.sample(&ens);
        assert_eq!(r.hist.ggt, 1.0);
        let binsize = 1.0 / r.hist.delta;
        let a = (1.0 * r.hist.delta) as usize;
        assert_eq!(r.hist.gg[a], 2.0);
        // All other bins are empty.
        let total: f64 = r.hist.gg.iter().sum();
        assert_eq!(total, 2.0);
        let _ = binsize;
    }

    #[test]
    fn pairs_at_half_the_box_length_are_ignored() {
        let mut r = RadialLongSampler::new();
        let mut ens = test_ensemble(2, 8.0, 1.0, 1);
        ens.systems[0].particles[0].position = [0.0; 3];
        ens.systems[0].particles[1].position = [4.0, 0.0, 0.0]; // minimum image distance 4.0 == hbx
        r.reset(&ens);
        r.sample(&ens);
        // The count condition is R2.Lt.Hbx (strictly), so this is zero.
        assert_eq!(r.hist.gg.iter().sum::<f64>(), 0.0);
    }

    #[test]
    fn write_produces_expected_normalised_value() {
        let mut r = RadialLongSampler::new();
        let mut ens = test_ensemble(2, 8.0, 1.0, 1);
        ens.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        ens.systems[0].particles[1].position = [2.0, 1.0, 1.0]; // distance 1.0
        r.reset(&ens);
        r.sample(&ens);

        let mut out = Vec::new();
        r.table(&ens).write_csv(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(text.starts_with("r_A,g(r)\n"));
        let lines: Vec<&str> = text.lines().skip(1).collect();
        assert_eq!(lines.len(), MAXX - 1);

        // Expected value for the bin containing r = 1.0.
        let binsize = 1.0 / r.hist.delta;
        let a = (1.0 * r.hist.delta) as usize;
        let norm = 16.0 * f64::atan(1.0) / 3.0
            * (1.0 / 512.0)
            * binsize.powi(3)
            * (((a + 1) as f64).powi(3) - (a as f64).powi(3));
        let expected = 2.0 * (1.0 / (1.0 * 2.0)) / norm;

        let (r_written, g_written): (f64, f64) = {
            let mut it = lines[a].split(',');
            (
                it.next().unwrap().parse().unwrap(),
                it.next().unwrap().parse().unwrap(),
            )
        };
        // The CSV values are rounded to six decimals (the exact numbers
        // live in output.h5), so the comparison allows that rounding.
        assert!((r_written - (a as f64 + 0.5) * binsize).abs() < 1.0e-6);
        assert!((g_written - expected).abs() <= 5.0e-7 * (1.0 + expected.abs()));

        // Bins without pairs are zero.
        let zero_line = lines[0].split(',').nth(1).unwrap();
        assert_eq!(zero_line.parse::<f64>().unwrap(), 0.0);
    }

    /// The long range covers the pairs between the cut-off and half the
    /// box as well, so it sees strictly more pairs than the default
    /// sampler of `radial.rs` (which is exact within its range).
    #[test]
    fn long_range_sees_more_pairs_than_the_cutoff_range() {
        let mut ens = argon(1024, 60.0);
        jitter(&mut ens, &mut Mt::new(13), 2.0);

        let mut cutoff = RadialSampler::new();
        cutoff.reset(&ens);
        cutoff.sample(&ens, WalkMode::Auto);

        let mut long = RadialLongSampler::new();
        long.reset(&ens);
        long.sample(&ens);

        assert!(
            cutoff.hist.gg.iter().sum::<f64>() > 0.0,
            "pairs inside rcut"
        );
        assert!(
            long.hist.gg.iter().sum::<f64>() > cutoff.hist.gg.iter().sum::<f64>(),
            "the long range sees the pairs beyond the cut-off too"
        );
    }
}
