//! The mean squared displacements of the monomers and of the dimer
//! centres of mass of box 1, counted only while they stay in their state
//! (the `kick_diffusion` table, `docs/kick/dimer-sampling.md`; lionanalysis
//! `TMSD` with `OldMemberEscape1 0 0 0 UR` and `NewMemberEscape1 -1 0 -1
//! UR`). A particle in its state at the time origin contributes to a lag
//! while its (committed) state has not changed since; afterwards it drops
//! out of that origin.

use super::states::{MONOMER, NEITHER};
use super::{KickMethod, Snapshot};
use crate::io::table::Table;
use crate::system::{Fixed, norm2};

/// The unwrapped lattice point of a lattice point and its image counts:
/// the image count above the `Fixed::BITS` bits of the lattice point, so
/// the difference of two is exact over any number of box crossings.
fn unwrapped((q, image): ([Fixed; 3], [isize; 3])) -> [i128; 3] {
    std::array::from_fn(|k| ((image[k] as i128) << Fixed::BITS) + q[k] as i128)
}

/// The sums of the state-gated displacements per bin of the correlator.
pub struct Diffusion {
    /// The methods with whole-particle states (Hard, StableStates) and
    /// their index in `Methods`.
    methods: Vec<(usize, KickMethod)>,
    /// Per bin, per method: the summed squared displacements and the
    /// contributions of the monomers, then of the dimers.
    sums: Vec<Vec<[f64; 4]>>,
}

impl Diffusion {
    /// The displacements of the Hard and StableStates methods of
    /// `methods` over `bins` bins.
    pub fn new(methods: &[KickMethod], bins: usize) -> Diffusion {
        let methods: Vec<(usize, KickMethod)> = methods
            .iter()
            .copied()
            .enumerate()
            .filter(|(_, m)| *m != KickMethod::Coordination)
            .collect();
        Diffusion {
            sums: vec![vec![[0.0; 4]; methods.len()]; bins],
            methods,
        }
    }

    /// Correlate the time origin `origin` with the current sample `now`
    /// into `bin` (lattice spacing `spacing`); `since` holds per method
    /// the sample at which every particle's (committed) state last
    /// changed. The displacements are differences of unwrapped lattice
    /// points, exact until the one conversion to Angstrom.
    pub fn add(
        &mut self,
        bin: usize,
        origin: &Snapshot,
        now: &Snapshot,
        since: &[Vec<usize>],
        spacing: [f64; 3],
    ) {
        let t0 = origin.sample;
        // Twice the centre of mass of the dimer of `i` and `p` in lattice
        // units: `2 u_i` plus the minimum image of the bond, whole across the
        // boundary.
        let com2 = |l: &[([Fixed; 3], [isize; 3])], i: usize, p: usize| -> [i128; 3] {
            let u = unwrapped(l[i]);
            std::array::from_fn(|k| 2 * u[k] + (l[p].0[k].wrapping_sub(l[i].0[k]) as isize) as i128)
        };
        let angstrom = |a: [i128; 3], b: [i128; 3], scale: f64| -> [f64; 3] {
            std::array::from_fn(|k| (a[k] - b[k]) as f64 * scale * spacing[k])
        };
        for (sums, &(k, _)) in self.sums[bin].iter_mut().zip(&self.methods) {
            let since = &since[k];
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
                    let (a, b) = (com2(&now.lattice, i, p), com2(&origin.lattice, i, p));
                    sums[2] += norm2(angstrom(a, b, 0.5));
                    sums[3] += 1.0;
                }
            }
        }
    }

    /// One row per lag `(bin, lag, correlations)` of `lags`: `time_fs`
    /// (`interval` fs per sample), `correlations` (the time origins), then
    /// per method `<method>_msd_monomer_A2` (NaN without a contribution),
    /// `<method>_monomers` (the contributions per time origin) and the
    /// same for the dimers.
    pub fn table(&self, lags: &[(usize, usize, f64)], interval: f64) -> Table {
        let mut names = vec!["time_fs".to_string(), "correlations".to_string()];
        for (_, m) in &self.methods {
            let p = m.prefix();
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
