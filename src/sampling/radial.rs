//! Port of `FORTRAN_SMIT_VLUGT/Source/sample_radial.f`: the radial distribution
//! function of the default range - the pairs inside the largest pair
//! cut-off - and the pair-distance histogram both radial samplers share.
//!
//! The FORTRAN subroutine `Sample_Radial(Ichoise)` uses `Save`d static
//! state; here that state lives in the [`Histogram`] shared by
//! [`RadialSampler`] and the long-range sampler of `radial_long.rs`
//! (`RadialLongSampler`, the optional `WriteRadialLong` output). The
//! selector maps onto methods: 1 -> `reset`, 2 -> `sample`,
//! 3 -> `table`.
//!
//! # The default range and its acceleration
//!
//! The FORTRAN code histograms every pair up to half the box. The
//! default [`RadialSampler`] histograms only up to the largest pair
//! cut-off `rcut`: the bins an analysis of the structure uses are the
//! ones inside the cut-off, and the range shrink turns the histogram
//! into a candidate for the shared walk of `crate::neighbors::walk` -
//! like the energy probes, but exact (the histogram is not an
//! approximation): [`RadialSampler::sample`] takes the `WalkMode`
//! flag, `Auto` runs the dynamic level selection (the Verlet list
//! gather, the cell-grid stencil while the list is dirty, the full
//! scan when neither structure is valid or worth its overhead) and
//! `FullScan` forces the plain scan - the reference the tests bin
//! against. The candidate set of every level contains every pair
//! within `rcut` (the list radius exceeds it by twice the skin, and
//! the grid stencil covers the list sphere); the range check of
//! [`Histogram::bin_pair`] drops the rest, so the levels agree pair
//! for pair.
//!
//! The caller (the driver) ensures a fresh list/grid once per sampled
//! cycle, like the probes do; the positions stay the source of truth,
//! the derived structures only decide *which* pairs are visited.

use crate::io::table::Table;
use crate::neighbors::WalkMode;
use crate::neighbors::walk_pairs;
use crate::system::{Ensemble, System};

/// `Parameter(Maxx = 500)`: number of bins.
pub const MAXX: usize = 500;

/// The minimum-image distance between two positions in a cubic box of
/// edge `bx` (the same convention as the energy probes: the image is
/// at most half the box away).
pub(crate) fn image_distance(a: [f64; 3], b: [f64; 3], bx: f64) -> f64 {
    let hbx = 0.5 * bx;
    let mut dx = a[0] - b[0];
    let mut dy = a[1] - b[1];
    let mut dz = a[2] - b[2];
    if dx > hbx {
        dx -= bx;
    } else if dx < -hbx {
        dx += bx;
    }
    if dy > hbx {
        dy -= bx;
    } else if dy < -hbx {
        dy += bx;
    }
    if dz > hbx {
        dz -= bx;
    } else if dz < -hbx {
        dz += bx;
    }
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// The pair-distance histogram the radial samplers share (the `Save`d
/// variables of sample_radial.f: `Ggt`, `Gg(Maxx)` and `Delta`): the
/// `Maxx - 1` bins cover `0..rmax`, the range of its sampler.
pub(crate) struct Histogram {
    /// Histogram of pair distances (`Gg`).
    pub(crate) gg: [f64; MAXX],
    /// Number of samples (`Ggt`).
    pub(crate) ggt: f64,
    /// 1 / bin size (`Delta` in sample_radial.f is 1/binsize until the
    /// write phase, where it is inverted).
    pub(crate) delta: f64,
    /// The histogram range `0..rmax` in Angstrom: the largest pair
    /// cut-off (the default sampler) or half the box (the long one).
    pub(crate) rmax: f64,
}

impl Histogram {
    pub(crate) fn new() -> Histogram {
        Histogram {
            gg: [0.0; MAXX],
            ggt: 0.0,
            delta: 0.0,
            rmax: 0.0,
        }
    }

    /// Reset the histogram; the `Maxx - 1` bins cover `0..rmax`.
    pub(crate) fn reset(&mut self, rmax: f64) {
        self.gg = [0.0; MAXX];
        self.ggt = 0.0;
        self.rmax = rmax;
        self.delta = (MAXX as f64 - 1.0) / rmax;
    }

    /// Count one sampled configuration (`Ggt = Ggt + 1`).
    pub(crate) fn count_sample(&mut self) {
        self.ggt += 1.0;
    }

    /// Histogram one pair at minimum-image distance `r` (each pair
    /// contributes `2.0` to its bin, the convention of sample_radial.f).
    #[inline]
    pub(crate) fn bin_pair(&mut self, r: f64) {
        if r < self.rmax {
            let a = (r * self.delta) as usize;
            self.gg[a] += 2.0;
        }
    }

    /// The radial distribution function, one row per bin (`r[A]` the
    /// bin centre, `g(r)`), over the range of the owning sampler.
    pub(crate) fn table(&self, sys: &System) -> Table {
        let npart = sys.npart() as f64;
        let ggt = 1.0 / (self.ggt * npart);
        let binsize = 1.0 / self.delta;

        let bx = sys.box_.length();
        // 16*atan(1)/3 = 4*pi/3 as in sample_radial.f.
        let norm_pref =
            16.0 * f64::atan(1.0) / 3.0 * ((npart - 1.0) / bx.powi(3)) * binsize.powi(3);

        let mut table = Table::new(&["r[A]", "g(r)"]);
        for i in 1..MAXX {
            let norm = norm_pref * ((i as f64).powi(3) - ((i - 1) as f64).powi(3));
            table.push_row(&[(i as f64 - 0.5) * binsize, self.gg[i - 1] * ggt / norm]);
        }
        table
    }
}

/// The radial distribution function accumulator of the default range
/// (the `radial` output): the pairs of the first system inside its
/// largest pair cut-off, histogrammed from the Verlet list / cell
/// grid whenever they are fresh and worth their overhead (see the
/// module docs).
pub struct RadialSampler {
    /// The shared pair-distance histogram over `0..rcut`.
    pub(crate) hist: Histogram,
}

impl Default for RadialSampler {
    fn default() -> RadialSampler {
        RadialSampler::new()
    }
}

impl RadialSampler {
    pub fn new() -> RadialSampler {
        RadialSampler {
            hist: Histogram::new(),
        }
    }

    /// `Ichoise = 1`: reset the histogram. The `Maxx - 1` bins cover
    /// `0..rcut` with respect to the first system (`rcut` its largest
    /// pair cut-off).
    pub fn reset(&mut self, ens: &Ensemble) {
        let rmax = ens.systems[0].max_pair_cutoff();
        self.hist.reset(rmax);
    }

    /// `Ichoise = 2`: histogram the pairs of the current configuration
    /// (minimum image with respect to the first system) inside the
    /// cut-off, over the shared walk of `crate::neighbors::walk`:
    /// `mode` selects the candidate set - [`WalkMode::Auto`] gathers
    /// the Verlet list / walks the cell-grid stencil while they are
    /// fresh and worth their overhead (the driver ensures a fresh list
    /// once per sampled cycle) and falls back to the full scan when
    /// neither is, [`WalkMode::FullScan`] forces the plain scan (the
    /// reference). Exact at every level: the candidates are a
    /// superset of the pairs within the cut-off, and `bin_pair`'s
    /// range check drops the rest.
    pub fn sample(&mut self, ens: &Ensemble, mode: WalkMode) {
        self.hist.count_sample();

        let sys = &ens.systems[0];
        let bx = sys.box_.length();
        walk_pairs!(
            sys,
            mode,
            crate::neighbors::ListKind::Pair,
            1.0,
            |i, j, pi, pj| {
                let r = image_distance(pi.position, pj.position, bx);
                self.hist.bin_pair(r);
            }
        );
    }

    /// `Ichoise = 3`: the radial distribution function, one row per bin
    /// (`r[A]` the bin centre, `g(r)`), over `0..rcut`.
    pub fn table(&self, ens: &Ensemble) -> Table {
        self.hist.table(&ens.systems[0])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{argon, jitter, liquid_box, test_ensemble};
    use rand_mt::Mt;

    #[test]
    fn reset_computes_bin_size_from_the_cutoff() {
        let mut r = RadialSampler::new();
        let ens = test_ensemble(2, 8.0, 1.0, 1);
        r.reset(&ens);
        // The default force field of the test ensemble: cut-off 2.5 A.
        assert_eq!(r.hist.rmax, 2.5);
        assert_eq!(r.hist.delta, 499.0 / 2.5);
        assert_eq!(r.hist.ggt, 0.0);
        assert_eq!(r.hist.gg, [0.0; MAXX]);
    }

    #[test]
    fn default_range_ignores_pairs_beyond_the_cutoff() {
        let mut r = RadialSampler::new();
        let mut ens = test_ensemble(2, 8.0, 1.0, 1);
        // No neighbor list was built: the full scan with the cut-off
        // check (the fallback of the small boxes).
        ens.systems[0].particles[0].position = [0.0; 3];
        ens.systems[0].particles[1].position = [3.0, 0.0, 0.0]; // > cutoff 2.5
        r.reset(&ens);
        r.sample(&ens, WalkMode::Auto);
        assert_eq!(r.hist.gg.iter().sum::<f64>(), 0.0);

        // Inside the cut-off the pair is histogrammed.
        ens.systems[0].particles[1].position = [2.0, 0.0, 0.0];
        r.reset(&ens);
        r.sample(&ens, WalkMode::Auto);
        assert_eq!(r.hist.gg.iter().sum::<f64>(), 2.0);
    }

    /// The histogram taken over the Verlet list and over the cell grid
    /// must equal the full-scan reference pair by pair: the
    /// acceleration only decides which pairs are visited, the
    /// positions stay the source of truth.
    #[test]
    fn histogram_from_the_list_and_grid_matches_the_full_scan() {
        // (256, 40 A): the list serves the histogram, the stencil of
        // the grid covers the box, so the grid falls back to the full
        // scan. (1024, 60 A): both the list and the real grid stencil.
        for &(npart, box_len) in &[(256, 40.0), (1024, 60.0)] {
            let mut ens = argon(npart, box_len);
            jitter(&mut ens, &mut Mt::new(13), 2.0);

            // The reference: the forced plain full scan.
            let mut reference = RadialSampler::new();
            reference.reset(&ens);
            reference.sample(&ens, WalkMode::FullScan);
            assert!(
                reference.hist.gg.iter().sum::<f64>() > 0.0,
                "pairs inside rcut"
            );

            // Over the Verlet list (valid after the rebuild), the
            // dynamic Auto walk and the forced list level.
            ens.systems[0].ensure_neighbor_list(0.5);
            assert!(ens.systems[0].verlet.valid, "{npart}: the list is active");
            for mode in [WalkMode::Auto, WalkMode::List] {
                let mut via_list = RadialSampler::new();
                via_list.reset(&ens);
                via_list.sample(&ens, mode);
                assert_eq!(
                    via_list.hist.gg, reference.hist.gg,
                    "{npart} particles, mode {mode:?}: the list"
                );
            }

            // Over the cell grid (a dirty list, a live grid: the state
            // after an insertion or removal) - the forced grid level,
            // and the Auto walk that picks it there.
            ens.systems[0].verlet.valid = false;
            for mode in [WalkMode::Auto, WalkMode::Grid] {
                let mut via_grid = RadialSampler::new();
                via_grid.reset(&ens);
                via_grid.sample(&ens, mode);
                assert_eq!(
                    via_grid.hist.gg, reference.hist.gg,
                    "{npart} particles, mode {mode:?}: the grid"
                );
            }
        }
    }

    /// A small box disables the list and the grid (the volume-fraction
    /// cutoff); the histogram then runs at the pre-list full-scan speed
    /// - and stays exact.
    #[test]
    fn small_box_falls_back_to_the_full_scan() {
        let mut ens = argon(256, liquid_box(256));
        jitter(&mut ens, &mut Mt::new(7), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(!ens.systems[0].verlet.valid);
        assert!(!ens.systems[0].verlet.grid_valid);

        // The expected counts: every pair inside the cut-off, by hand.
        let rcut = ens.systems[0].max_pair_cutoff();
        let bl = ens.systems[0].box_.length();
        let npart = ens.systems[0].npart();
        let mut expected = 0.0;
        for i in 0..npart {
            let pi = ens.systems[0].particles[i].position;
            for j in i + 1..npart {
                if image_distance(pi, ens.systems[0].particles[j].position, bl) < rcut {
                    expected += 2.0;
                }
            }
        }
        assert!(expected > 0.0, "pairs inside the cut-off");

        let mut r = RadialSampler::new();
        r.reset(&ens);
        r.sample(&ens, WalkMode::Auto);
        assert_eq!(r.hist.gg.iter().sum::<f64>(), expected);
    }
}
