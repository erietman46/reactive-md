//! The mean squared displacements of the monomers and of the dimer
//! centres of mass of box 1, counted only while they stay in their state
//! (the `cluster_diffusion` table, `docs/cluster-sampling.md`; lionanalysis
//! `TMSD` with `OldMemberEscape1 0 0 0 UR` and `NewMemberEscape1 -1 0 -1
//! UR`). A molecule in its state at the time origin contributes to a lag
//! while its committed state has not changed since; afterwards it drops
//! out of that origin. A molecule moves with the point of
//! [`ClusterSites::diffusion_points`](super::sites::ClusterSites::diffusion_points):
//! a point particle itself, a rigid molecule its centre of mass.

use super::commitment::Commitment;
use super::sites::LatticeImage;
use super::states::{Criterion, MONOMER, NEITHER, Snapshot};
use crate::io::table::Table;
use crate::system::{Fixed, norm2};

/// The unwrapped lattice point of a lattice point and its image counts:
/// the image count above the `Fixed::BITS` bits of the lattice point, so
/// the difference of two is exact over any number of box crossings.
pub(crate) fn unwrapped((q, image): LatticeImage) -> [i128; 3] {
    std::array::from_fn(|k| ((image[k] as i128) << Fixed::BITS) + q[k] as i128)
}

/// Twice the centre of mass of the dimer of `i` and `p` in lattice units:
/// `2 u_i` plus the minimum image of the bond, whole across the boundary.
fn doubled_centre(lattice: &[LatticeImage], i: usize, p: usize) -> [i128; 3] {
    let u = unwrapped(lattice[i]);
    let bond = |k: usize| lattice[p].0[k].wrapping_sub(lattice[i].0[k]) as isize as i128;
    std::array::from_fn(|k| 2 * u[k] + bond(k))
}

/// The sums of the state-gated displacements per bin of the correlator.
pub struct Diffusion {
    /// The criteria and the index of their labels in a [`Snapshot`].
    criteria: Vec<(usize, Criterion)>,
    /// Per bin, per criterion: the summed squared displacements and the
    /// contributions of the monomers, then of the dimers.
    sums: Vec<Vec<[f64; 4]>>,
}

impl Diffusion {
    /// The displacements by `criteria` (with the index of their labels
    /// and commitments) over `bins` bins.
    pub fn new(criteria: Vec<(usize, Criterion)>, bins: usize) -> Diffusion {
        Diffusion {
            sums: vec![vec![[0.0; 4]; criteria.len()]; bins],
            criteria,
        }
    }

    /// Correlate the time origin `origin` with the current sample `now`
    /// into `bin` (lattice spacing `spacing`); `commitments` hold per
    /// criterion the sample at which every molecule's committed state
    /// last changed. The displacements are differences of unwrapped
    /// lattice points, exact until the one conversion to Angstrom.
    pub fn add(
        &mut self,
        bin: usize,
        origin: &Snapshot,
        now: &Snapshot,
        commitments: &[Commitment],
        spacing: [f64; 3],
    ) {
        let t0 = origin.sample;
        let angstrom = |a: [i128; 3], b: [i128; 3], scale: f64| -> [f64; 3] {
            std::array::from_fn(|k| (a[k] - b[k]) as f64 * scale * spacing[k])
        };
        for (sums, &(k, _)) in self.sums[bin].iter_mut().zip(&self.criteria) {
            let since = commitments[k].since();
            for (i, &label) in origin.labels[k].iter().enumerate() {
                if since[i] > t0 {
                    continue;
                }
                if label == MONOMER {
                    let (a, b) = (unwrapped(now.lattice[i]), unwrapped(origin.lattice[i]));
                    sums[0] += norm2(angstrom(a, b, 1.0));
                    sums[1] += 1.0;
                } else if label < NEITHER && label as usize > i && since[label as usize] <= t0 {
                    let p = label as usize;
                    let a = doubled_centre(&now.lattice, i, p);
                    let b = doubled_centre(&origin.lattice, i, p);
                    sums[2] += norm2(angstrom(a, b, 0.5));
                    sums[3] += 1.0;
                }
            }
        }
    }

    /// One row per lag `(bin, lag, correlations)` of `lags`: `time_fs`
    /// (`interval` fs per sample), `correlations` (the time origins), then
    /// per criterion `<criterion>_msd_monomer_A2` (NaN without a
    /// contribution), `<criterion>_monomers` (the contributions per time
    /// origin) and the same for the dimers.
    pub fn table(&self, lags: &[(usize, usize, f64)], interval: f64) -> Table {
        let mut names = vec!["time_fs".to_string(), "correlations".to_string()];
        for (_, criterion) in &self.criteria {
            let p = criterion.prefix();
            for state in ["monomer", "dimer"] {
                names.push(format!("{p}_msd_{state}_A2"));
                names.push(format!("{p}_{state}s"));
            }
        }
        let mut table = Table::new(&names, &["correlations"]);
        for &(bin, lag, n) in lags {
            let mut row = vec![lag as f64 * interval, n];
            for s in &self.sums[bin] {
                for (msd, count) in [(s[0], s[1]), (s[2], s[3])] {
                    row.push(if count > 0.0 { msd / count } else { f64::NAN });
                    row.push(count / n);
                }
            }
            table.push_row(&row);
        }
        table
    }
}
