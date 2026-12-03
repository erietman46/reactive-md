//! The distribution of the bond lengths of box 1 (the
//! `cluster_bond_lengths` table, `docs/cluster-sampling.md`): a histogram of
//! the core-core distances of the bonded pairs over `[0, BondCutoff)`.

use crate::io::table::Table;

/// The histogram of the bond lengths.
pub struct BondLengths {
    /// The bin width in Angstrom.
    width: f64,
    /// Per bin: the bonds counted.
    counts: Vec<f64>,
}

impl BondLengths {
    /// `bins` bins over `[0, cutoff)` Angstrom.
    pub fn new(cutoff: f64, bins: usize) -> BondLengths {
        BondLengths {
            width: cutoff / bins as f64,
            counts: vec![0.0; bins],
        }
    }

    /// Count a bond of length `r` (below the cut-off).
    pub fn add(&mut self, r: f64) {
        // `r / width` can round up to the bin count just below the
        // cut-off: that bond belongs to the last bin.
        let bin = ((r / self.width) as usize).min(self.counts.len() - 1);
        self.counts[bin] += 1.0;
    }

    /// One row per bin: `r_A` (the bin centre), `bonds` (counted over the
    /// stage) and `probability_density_per_A` (the bonds over all bonds
    /// and the bin width; 0 without a bond).
    pub fn table(&self) -> Table {
        let total: f64 = self.counts.iter().sum();
        let mut table = Table::new(&["r_A", "bonds", "probability_density_per_A"], &["bonds"]);
        for (k, &count) in self.counts.iter().enumerate() {
            let density = if total > 0.0 {
                count / (total * self.width)
            } else {
                0.0
            };
            table.push_row(&[(k as f64 + 0.5) * self.width, count, density]);
        }
        table
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_bond_lands_in_its_bin_and_the_density_integrates_to_one() {
        let mut lengths = BondLengths::new(2.5, 5);
        for r in [0.1, 2.2, 2.3, 2.499_999_999_999_999_6] {
            lengths.add(r);
        }
        let table = lengths.table();
        assert_eq!(table.columns[0], [0.25, 0.75, 1.25, 1.75, 2.25]);
        assert_eq!(table.columns[1], [1.0, 0.0, 0.0, 0.0, 3.0]);
        let integral: f64 = table.columns[2].iter().map(|p| p * 0.5).sum();
        assert!((integral - 1.0).abs() < 1e-15);
    }
}
