//! The density histogram of every box (from `FORTRAN_SMIT_VLUGT/Source/sample.f`,
//! with bins for densities in 1/Angstrom^3): the volume moves (NPT, Gibbs)
//! make the density fluctuate.

use crate::io::table::Table;
use crate::system::Ensemble;

/// The number of bins and their width in 1/Angstrom^3: 0 to 0.05.
pub const BINS: usize = 2000;
pub const BIN_WIDTH: f64 = 2.5e-5;

/// The density histogram of every box.
pub struct DensityHistogram {
    counts: Vec<Vec<f64>>,
    samples: f64,
}

impl DensityHistogram {
    pub fn new(ens: &Ensemble) -> DensityHistogram {
        DensityHistogram {
            counts: vec![vec![0.0; BINS]; ens.nbox()],
            samples: 0.0,
        }
    }

    pub fn sample(&mut self, ens: &mut Ensemble) {
        self.samples += 1.0;
        for (counts, sys) in self.counts.iter_mut().zip(&ens.systems) {
            let bin = (sys.density() / BIN_WIDTH) as usize;
            if bin < BINS {
                counts[bin] += 1.0;
            }
        }
    }

    /// One row per bin: `density_per_A3` (the bin centre) and
    /// `probability_box<k>` per box.
    pub fn table(&self, ens: &Ensemble) -> Table {
        let mut names = vec!["density_per_A3".to_string()];
        names.extend((1..=ens.nbox()).map(|b| format!("probability_box{b}")));
        let mut table = Table::new(&names, &[]);
        let n = self.samples.max(1.0);
        for i in 0..BINS {
            let mut row = vec![(i as f64 + 0.5) * BIN_WIDTH];
            row.extend(self.counts.iter().map(|c| c[i] / n));
            table.push_row(&row);
        }
        table
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{ensemble, lj};

    #[test]
    fn every_box_bins_its_density() {
        let mut ens = ensemble(&[lj()], &[&[4], &[2]], 8.0, 2.0, 1);
        let mut h = DensityHistogram::new(&ens);
        h.sample(&mut ens);
        let t = h.table(&ens);
        assert_eq!(
            t.names,
            ["density_per_A3", "probability_box1", "probability_box2"]
        );
        assert_eq!(t.rows(), BINS);
        for (column, density) in [(1, 4.0 / 512.0), (2, 2.0 / 512.0)] {
            let bin = (density / BIN_WIDTH) as usize;
            assert_eq!(t.columns[column][bin], 1.0);
            assert_eq!(t.columns[column].iter().sum::<f64>(), 1.0);
        }
    }
}
