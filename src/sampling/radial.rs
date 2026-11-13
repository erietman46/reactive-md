//! Port of `FORTRAN_SMIT_VLUGT/Source/sample_radial.f`: the radial
//! distribution function of box 1, over one of two ranges - up to the
//! largest pair cut-off (`Sampling.Radial`, any ensemble; walked over the
//! neighbor list or grid) or up to half the box (`Sampling.RadialLong`, the
//! FORTRAN range, fixed boxes only; a full scan).

use crate::io::table::Table;
use crate::neighbors::{ListKind, WalkMode, walk_pairs};
use crate::sampling::Sampler;
use crate::system::{Ensemble, fixed_distance2};

/// The number of bin edges: `RADIAL_EDGES - 1` bins cover the range (`Maxx`).
pub const RADIAL_EDGES: usize = 500;

/// The range of a radial distribution function.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RadialRange {
    /// Up to the largest pair cut-off.
    Cutoff,
    /// Up to half the box.
    HalfBox,
}

/// The pair-distance histogram of box 1.
pub struct Radial {
    range: RadialRange,
    /// The histogram range in Angstrom and its bins per Angstrom.
    rmax: f64,
    inv_bin: f64,
    /// Every pair counts 2 in its bin (`Gg`).
    hist: Vec<f64>,
    /// The sum over the samples of `N (N - 1) / V`, the
    /// ideal-gas pair density of the sampled box: the normalization that
    /// holds as N and V change (NPT, Gibbs).
    norm: f64,
}

impl Radial {
    /// The histogram of box 1 of `ens` over `range`.
    pub fn new(ens: &Ensemble, range: RadialRange) -> Radial {
        let sys = &ens.systems[0];
        let rmax = match range {
            RadialRange::Cutoff => sys.max_cutoff(),
            RadialRange::HalfBox => 0.5 * sys.box_.min_length(),
        };
        Radial {
            range,
            rmax,
            inv_bin: (RADIAL_EDGES - 1) as f64 / rmax,
            hist: vec![0.0; RADIAL_EDGES],
            norm: 0.0,
        }
    }

    /// One row per bin: `r_A` (the bin centre) and `g`, each sample
    /// normalized with its own particle count and volume.
    pub fn table(&self) -> Table {
        let bin = 1.0 / self.inv_bin;
        // 16 atan(1) / 3 = 4 pi / 3 as in sample_radial.f.
        let shell = 16.0 * f64::atan(1.0) / 3.0 * self.norm * bin.powi(3);
        let mut table = Table::new(&["r_A", "g"], &[]);
        for i in 1..RADIAL_EDGES {
            let ideal = shell * ((i as f64).powi(3) - ((i - 1) as f64).powi(3));
            table.push_row(&[(i as f64 - 0.5) * bin, self.hist[i - 1] / ideal]);
        }
        table
    }
}

impl Sampler for Radial {
    /// Add every pair distance of box 1 within the range.
    fn sample(&mut self, ens: &mut Ensemble) {
        let n = ens.systems[0].npart() as f64;
        self.norm += n * (n - 1.0) / ens.systems[0].box_.volume();
        let mode = match self.range {
            RadialRange::Cutoff => {
                // The radius of the moves' lists: no rebuild for a
                // radius of its own.
                let delta = ens.systems[0].list_delta();
                ens.systems[0].ensure_neighbor_list(delta);
                WalkMode::Auto
            }
            RadialRange::HalfBox => WalkMode::FullScan,
        };
        let sys = &ens.systems[0];
        let s = sys.particles.spacing();
        // The candidates beyond the range (with a margin over the rounding
        // of rmax^2) skip the square root; the exact test follows it.
        let rmax2 = self.rmax * self.rmax * (1.0 + 1e-9);
        walk_pairs!(sys, mode, ListKind::Pair, 1.0, |i, j, pi, pj| {
            let r2 = fixed_distance2(pi.fixed(), pj.fixed(), s);
            if r2 < rmax2 {
                let r = r2.sqrt();
                if r < self.rmax {
                    self.hist[(r * self.inv_bin) as usize] += 2.0;
                }
            }
        });
    }

    /// No table when box 1 never held two particles (a Gibbs box that
    /// emptied): every `g` would be 0/0.
    fn tables(&self, _ens: &Ensemble) -> Vec<(&'static str, Table)> {
        if self.norm == 0.0 {
            return Vec::new();
        }
        let name = match self.range {
            RadialRange::Cutoff => "radial",
            RadialRange::HalfBox => "radial_long",
        };
        vec![(name, self.table())]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::distance;
    use crate::system::testing::{argon, ensemble, jitter, liquid_box, lj};
    use rand_mt::Mt;

    #[test]
    fn a_sample_walks_the_list_of_the_moves() {
        // Hybrid moves and no translations: the moves' list radius
        // follows the hybrid drift, and the sample walks that list
        // without a rebuild of its own.
        let mut ens = ensemble(&[argon()], &[&[256]], 40.0, 87.3, 42);
        let sys = &mut ens.systems[0];
        sys.translation.weight = 0.0;
        sys.hybrid_drift = 0.3;
        sys.ensure_neighbor_list(sys.list_delta());
        let rebuilds = sys.verlet.rebuilds;
        let mut radial = Radial::new(&ens, RadialRange::Cutoff);
        radial.sample(&mut ens);
        assert_eq!(ens.systems[0].verlet.rebuilds, rebuilds);
    }

    #[test]
    fn a_box_without_a_pair_writes_no_table() {
        // One particle: no pair in any sample, so no g(r) rather than a
        // column of NaN; two particles give the table.
        for (n, tables) in [(1, 0), (2, 1)] {
            let mut ens = ensemble(&[lj()], &[&[n]], 8.0, 1.0, 1);
            let mut radial = Radial::new(&ens, RadialRange::HalfBox);
            radial.sample(&mut ens);
            assert_eq!(radial.tables(&ens).len(), tables, "{n} particles");
        }
    }

    #[test]
    fn the_ranges_set_the_bins() {
        let ens = ensemble(&[lj()], &[&[2]], 8.0, 1.0, 1);
        let cutoff = Radial::new(&ens, RadialRange::Cutoff);
        assert_eq!((cutoff.rmax, cutoff.inv_bin), (2.5, 499.0 / 2.5));
        let half = Radial::new(&ens, RadialRange::HalfBox);
        assert_eq!((half.rmax, half.inv_bin), (4.0, 499.0 / 4.0));
    }

    #[test]
    fn a_pair_lands_in_its_bin_within_the_range() {
        for (range, r, counted) in [
            (RadialRange::Cutoff, 2.0, true),
            (RadialRange::Cutoff, 3.0, false),
            (RadialRange::HalfBox, 3.0, true),
        ] {
            let mut ens = ensemble(&[lj()], &[&[2]], 8.0, 1.0, 1);
            ens.systems[0].particles.get_mut(0).set_position([1.0; 3]);
            ens.systems[0]
                .particles
                .get_mut(1)
                .set_position([1.0 + r, 1.0, 1.0]);
            let mut radial = Radial::new(&ens, range);
            radial.sample(&mut ens);
            if counted {
                assert_eq!(
                    radial.hist[(r * radial.inv_bin) as usize],
                    2.0,
                    "{range:?} {r}"
                );
            }
            assert_eq!(
                radial.hist.iter().sum::<f64>(),
                if counted { 2.0 } else { 0.0 }
            );
        }
    }

    #[test]
    fn every_sample_is_normalized_with_its_own_count() {
        // One pair sampled with 2 particles, then with a third out of its
        // range: g of the pair's bin is its 4 counts over the ideal pairs
        // of both samples, 2 + 6 over V.
        let mut ens = ensemble(&[lj()], &[&[2]], 8.0, 1.0, 1);
        ens.systems[0].particles.get_mut(0).set_position([1.0; 3]);
        ens.systems[0]
            .particles
            .get_mut(1)
            .set_position([2.0, 1.0, 1.0]);
        let mut radial = Radial::new(&ens, RadialRange::Cutoff);
        radial.sample(&mut ens);
        let far = ens.components[0].make_particle([5.0, 5.0, 5.0], 0);
        ens.systems[0].add_particle(far);
        radial.sample(&mut ens);
        let i = (1.0 * radial.inv_bin) as usize;
        let bin = 1.0 / radial.inv_bin;
        let shell = 4.0 / 3.0 * std::f64::consts::PI * bin.powi(3);
        let ideal = (2.0 + 6.0) / 512.0 * shell * (((i + 1) as f64).powi(3) - (i as f64).powi(3));
        let g = radial.table().columns[1][i];
        assert!((g - 4.0 / ideal).abs() < 1e-9 * g, "{g} vs {}", 4.0 / ideal);
    }

    #[test]
    fn every_walk_gives_the_full_scan_histogram() {
        // The list, the grid (a dirty list) and the self-off fallback of
        // a small box all bin exactly the pairs of the full scan.
        for (npart, box_len, dirty) in [
            (1024, 60.0, false),
            (1024, 60.0, true),
            (256, liquid_box(256), false),
        ] {
            let mut ens = ensemble(&[argon()], &[&[npart]], box_len, 87.3, 42);
            jitter(&mut ens, &mut Mt::new(13), 2.0);
            let mut full = Radial::new(&ens, RadialRange::HalfBox);
            full.sample(&mut ens);
            let mut cut = Radial::new(&ens, RadialRange::Cutoff);
            ens.systems[0].ensure_neighbor_list(0.5);
            if dirty {
                ens.systems[0].verlet.valid = false;
            }
            cut.sample(&mut ens);
            // The half-box bins are wider: compare the pair totals within
            // the cut-off, counted by hand.
            let sys = &ens.systems[0];
            let mut expected = 0.0;
            for i in 0..npart {
                for j in i + 1..npart {
                    if distance(
                        sys.particles.get(i).position(),
                        sys.particles.get(j).position(),
                        [box_len; 3],
                    ) < 8.5
                    {
                        expected += 2.0;
                    }
                }
            }
            assert!(expected > 0.0);
            assert_eq!(
                cut.hist.iter().sum::<f64>(),
                expected,
                "{npart} {box_len} {dirty}"
            );
            assert!(full.hist.iter().sum::<f64>() >= expected);
        }
    }

    #[test]
    fn the_long_range_of_an_ideal_gas_is_one() {
        // Random positions: g(r) = 1 over the whole range (the shells near
        // r = 0 hold few pairs; compare the outer half).
        let mut ens = ensemble(&[lj()], &[&[400]], 20.0, 1.0, 1);
        let mut rng = Mt::new(5);
        let mut radial = Radial::new(&ens, RadialRange::HalfBox);
        for _ in 0..20 {
            jitter(&mut ens, &mut rng, 40.0);
            radial.sample(&mut ens);
        }
        let t = radial.table();
        let outer = &t.columns[1][250..];
        let mean = outer.iter().sum::<f64>() / outer.len() as f64;
        assert!((mean - 1.0).abs() < 0.02, "g = {mean}");
    }
}
