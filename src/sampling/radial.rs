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
//! into a candidate for the acceleration of `crate::neighbors` - like
//! the energy probes, but exact (the histogram is not an
//! approximation):
//!
//! - the **Verlet list**: built with radius
//!   `rcut + 2 * threshold + tmax >= rcut + 2 * threshold`, so every
//!   pair currently inside `rcut` is in the list (the validity bound of
//!   the module docs of `crate::neighbors`); the gather reads the CSR
//!   neighbors of each particle and counts each unordered pair once
//!   (`k > i`), skipping the pairs of the skin;
//! - the **cell grid**: with a dirty list (an insertion or removal
//!   invalidated it) but a live grid, the pairs come from the
//!   `(2*reach+1)^3` stencil around the build-time cell of each
//!   particle, again counting `k > i` once - the grid places the
//!   particles by their build-time positions, and every pair inside
//!   `rcut` now was within the list radius then;
//! - the **full scan**: with neither structure valid (nothing built
//!   yet, the volume-fraction cutoff disabled them, or a stencil that
//!   wraps the box), all pairs are scanned with the plain cut-off
//!   check - the pre-list speed, and exactly what those sizes want.
//!
//! The caller (the driver) ensures a fresh list/grid once per sampled
//! cycle, like the probes do; the positions stay the source of truth,
//! the derived structures only decide *which* pairs are visited.

use crate::io::table::Table;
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

    /// The full pair scan of sample_radial.f, with the range check of
    /// the owning sampler: every unordered pair `i < j` once, via the
    /// minimum image. The only path of the long sampler, the fallback
    /// of the default one.
    pub(crate) fn histogram_all_pairs(&mut self, sys: &System) {
        let bx = sys.box_.length();

        for i in 0..sys.npart() {
            let pi = sys.particles[i].position;
            for j in i + 1..sys.npart() {
                let r = image_distance(pi, sys.particles[j].position, bx);
                self.bin_pair(r);
            }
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
    /// cut-off, gathered from the Verlet list / cell grid when they
    /// are available - falling back to the full scan.
    pub fn sample(&mut self, ens: &Ensemble) {
        self.hist.count_sample();

        let sys = &ens.systems[0];
        if !(self.sample_list(sys) || self.sample_grid(sys)) {
            self.hist.histogram_all_pairs(sys);
        }
    }

    /// Histogram the pairs inside the cut-off gathered over the Verlet
    /// neighbor list (see the module docs): every pair currently within
    /// `rcut` is in the list, the pairs of the skin are skipped by the
    /// range check. Each unordered pair is visited from both ends, so
    /// only `k > i` is counted. Returns `false` when there is no valid
    /// list (never built, invalidated by an insertion or removal, or
    /// disabled by the volume-fraction cutoff) - the caller falls back.
    fn sample_list(&mut self, sys: &System) -> bool {
        if !sys.verlet.valid {
            return false;
        }
        // The generalized freshness bound of `crate::neighbors` (with no
        // volume change since the rebuild this is the plain
        // displacement-maximum check): with it, every pair currently
        // inside `rcut <= radius - 2 * threshold` was inside the list
        // radius at build time.
        debug_assert!(
            sys.verlet.volume_scale_since_rebuild * sys.verlet.radius
                - 2.0 * sys.verlet.displacement_max
                >= sys.verlet.radius - 2.0 * sys.verlet.threshold,
            "radial sample on a stale neighbor list"
        );

        let bx = sys.box_.length();

        for i in 0..sys.npart() {
            let pi = sys.particles[i].position;
            for &k in sys.verlet.neighbors_of(i) {
                if k as usize > i {
                    let r = image_distance(pi, sys.particles[k as usize].position, bx);
                    self.hist.bin_pair(r);
                }
            }
        }
        true
    }

    /// Histogram the pairs inside the cut-off from the cell grid (see
    /// the module docs): the stencil around the *build-time* cell of
    /// each particle - the chains hold build-time positions, and the
    /// drift since the rebuild stays inside the stencil reach - again
    /// counting only `k > i`, once per unordered pair. Returns `false`
    /// when the grid cannot serve the histogram: nothing built yet, a
    /// dirty grid, or a stencil that would visit cells twice (it wraps
    /// the box) or cover most of it (the chain hops lose against the
    /// sequential full scan) - the caller falls back.
    fn sample_grid(&mut self, sys: &System) -> bool {
        let verlet = &sys.verlet;
        let nc = verlet.cell_nc;
        let reach = verlet.cell_reach;
        let stencil = (2 * reach + 1) as f64;
        if !verlet.grid_valid
            || reach == 0
            || nc < 2 * reach + 1
            || (stencil / nc as f64).powi(3) >= verlet.max_stencil_fraction
        {
            return false;
        }
        debug_assert!(
            verlet.volume_scale_since_rebuild * verlet.radius - 2.0 * verlet.displacement_max
                >= verlet.radius - 2.0 * verlet.threshold,
            "radial sample on a stale cell grid"
        );

        let bx = sys.box_.length();
        let nci = nc as i64;
        let rch = reach as i64;

        for i in 0..sys.npart() {
            let pi = sys.particles[i].position;
            // The build-time cell of particle `i` (a flat index).
            let cell = i64::from(verlet.particle_cell[i]);
            let cz = cell % nci;
            let cy = (cell / nci) % nci;
            let cx = cell / (nci * nci);
            for dz in -rch..=rch {
                let z = (cz + dz).rem_euclid(nci);
                for dy in -rch..=rch {
                    let y = (cy + dy).rem_euclid(nci);
                    for dx in -rch..=rch {
                        let x = (cx + dx).rem_euclid(nci);
                        let c = ((x * nci + y) * nci + z) as usize;
                        let mut k = verlet.cell_head[c];
                        while k >= 0 {
                            let k_usize = k as usize;
                            k = verlet.cell_next[k_usize];
                            if k_usize > i {
                                let r = image_distance(pi, sys.particles[k_usize].position, bx);
                                self.hist.bin_pair(r);
                            }
                        }
                    }
                }
            }
        }
        true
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
        r.sample(&ens);
        assert_eq!(r.hist.gg.iter().sum::<f64>(), 0.0);

        // Inside the cut-off the pair is histogrammed.
        ens.systems[0].particles[1].position = [2.0, 0.0, 0.0];
        r.reset(&ens);
        r.sample(&ens);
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

            // The reference: the plain full scan (no structures built).
            let mut reference = RadialSampler::new();
            reference.reset(&ens);
            reference.sample(&ens);
            assert!(
                reference.hist.gg.iter().sum::<f64>() > 0.0,
                "pairs inside rcut"
            );

            // Over the Verlet list (valid after the rebuild).
            ens.systems[0].ensure_neighbor_list(0.5);
            assert!(ens.systems[0].verlet.valid, "{npart}: the list is active");
            let mut via_list = RadialSampler::new();
            via_list.reset(&ens);
            via_list.sample(&ens);
            assert_eq!(
                via_list.hist.gg, reference.hist.gg,
                "{npart} particles: the list"
            );

            // Over the cell grid (a dirty list, a live grid: the state
            // after an insertion or removal).
            ens.systems[0].verlet.valid = false;
            let mut via_grid = RadialSampler::new();
            via_grid.reset(&ens);
            via_grid.sample(&ens);
            assert_eq!(
                via_grid.hist.gg, reference.hist.gg,
                "{npart} particles: the grid"
            );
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
        r.sample(&ens);
        assert_eq!(r.hist.gg.iter().sum::<f64>(), expected);
    }
}
