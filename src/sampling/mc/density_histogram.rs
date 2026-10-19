//! The density histogram of every box (from `FORTRAN_SMIT_VLUGT/Source/sample.f`,
//! with bins for mass densities in kg/m^3): the volume moves (NPT, Gibbs)
//! make the density fluctuate.

use crate::io::table::Table;
use crate::sampling::Sampler;
use crate::system::Ensemble;

/// The number of bins: 0 to 5000 kg/m^3.
pub const DENSITY_BINS: usize = 2000;
/// The width of a bin in kg/m^3.
pub const BIN_WIDTH: f64 = 2.5;

/// The density histogram of every box.
pub struct DensityHistogram {
    counts: Vec<Vec<f64>>,
    samples: f64,
}

impl DensityHistogram {
    /// An empty histogram for every box of `ens`.
    pub fn new(ens: &Ensemble) -> DensityHistogram {
        DensityHistogram {
            counts: vec![vec![0.0; DENSITY_BINS]; ens.nbox()],
            samples: 0.0,
        }
    }

    /// One row per bin: `density_kg_per_m3` (the bin centre) and
    /// `probability_box<k>` per box.
    pub fn table(&self, ens: &Ensemble) -> Table {
        let mut names = vec!["density_kg_per_m3".to_string()];
        names.extend((1..=ens.nbox()).map(|b| format!("probability_box{b}")));
        let mut table = Table::new(&names, &[]);
        let n = self.samples;
        for i in 0..DENSITY_BINS {
            let mut row = vec![(i as f64 + 0.5) * BIN_WIDTH];
            row.extend(self.counts.iter().map(|c| c[i] / n));
            table.push_row(&row);
        }
        table
    }
}

impl Sampler for DensityHistogram {
    /// Bin the density of every box. A density beyond the last bin
    /// (5000 kg/m^3, denser than any liquid of the supported fluids)
    /// counts as a sample but in no bin.
    fn sample(&mut self, ens: &mut Ensemble) {
        let weight = ens.sample_weight();
        self.samples += weight;
        for (counts, sys) in self.counts.iter_mut().zip(&ens.systems) {
            let bin = (sys.density() / BIN_WIDTH) as usize;
            if bin < DENSITY_BINS {
                counts[bin] += weight;
            }
        }
    }

    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("density_histogram", self.table(ens))]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{ensemble, lj};

    #[test]
    fn weights_below_one_still_give_probabilities() {
        // One sample of weight exp(-2) (a CFC weight): its bin holds
        // probability 1.
        let ens = ensemble(&[lj()], &[&[4]], 8.0, 2.0, 1);
        let mut h = DensityHistogram::new(&ens);
        let weight = (-2.0f64).exp();
        h.counts[0][10] = weight;
        h.samples = weight;
        assert_eq!(h.table(&ens).columns[1][10], 1.0);
    }

    #[test]
    fn every_box_bins_its_density() {
        let mut ens = ensemble(&[lj()], &[&[4], &[2]], 8.0, 2.0, 1);
        let mut h = DensityHistogram::new(&ens);
        h.sample(&mut ens);
        let t = h.table(&ens);
        assert_eq!(
            t.names,
            ["density_kg_per_m3", "probability_box1", "probability_box2"]
        );
        assert_eq!(t.rows(), DENSITY_BINS);
        for (column, amu_per_a3) in [(1, 4.0 / 512.0), (2, 2.0 / 512.0)] {
            let density = crate::units::amu_per_a3_to_kg_per_m3(amu_per_a3);
            let bin = (density / BIN_WIDTH) as usize;
            assert_eq!(t.columns[column][bin], 1.0);
            assert_eq!(t.columns[column].iter().sum::<f64>(), 1.0);
        }
    }
}
