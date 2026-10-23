//! Port of `write_lambda_properties.f` of Brick-CFCMC: the probability
//! distribution of the fractional parameter of every fractional group
//! of the CFC moves, and the chemical potential it gives.
//!
//! - `lambda`: per group (in its box) and bin the bin's `lambda`,
//!   `bin / (bins - 1)`, the grid Brick-CFCMC writes; the visit
//!   probability (`p_biased`), the weight `W` and the unbiased
//!   probability `p` (the visits times `exp(-W)`), each normalized over
//!   the bins.
//! - `cfc`: per group (in its box) the chemical potential of the Brick
//!   manual (Eqs. 6.17, 6.84), `p(1)` and `p(0)` the unbiased
//!   probabilities of the last and the first bin (lambda_LJ near 1 and
//!   0, as in Brick), `<>` the average over the samples (reweighted by
//!   `exp(-W)`, see `Ensemble::sample_weight`): `mu_excess_K = -kT
//!   ln(p(1) / p(0))` and `mu_K = -kT ln <V / (N + 1)> + mu_excess`.

use crate::io::table::Table;
use crate::sampling::Sampler;
use crate::system::Ensemble;

/// The visits of every group's lambda bins and the box averages the
/// chemical potentials need.
pub struct LambdaProperties {
    /// Per group, per lambda bin.
    visits: Vec<Vec<f64>>,
    /// Per box and species: the weighted sums of `V / (N + 1)`.
    volume_per_molecule: Vec<Vec<f64>>,
    samples: f64,
}

impl LambdaProperties {
    /// The sampler of the fractional groups of `ens`.
    pub fn new(ens: &Ensemble) -> LambdaProperties {
        let ncomp = ens.components.len();
        LambdaProperties {
            visits: ens.fractionals.iter().map(|f| vec![0.0; f.bins]).collect(),
            volume_per_molecule: vec![vec![0.0; ncomp]; ens.nbox()],
            samples: 0.0,
        }
    }

    /// The `lambda` and `cfc` tables.
    fn lambda_and_cfc(&self, ens: &Ensemble) -> [(&'static str, Table); 2] {
        let mut lambda = Table::new(
            &[
                "fractional",
                "box",
                "bin",
                "lambda",
                "weight",
                "p_biased",
                "p",
            ],
            &["fractional", "box", "bin"],
        );
        let mut cfc = Table::new(
            &["fractional", "box", "mu_excess_K", "mu_K"],
            &["fractional", "box"],
        );
        let kt = 1.0 / ens.beta;
        for (g, f) in ens.fractionals.iter().enumerate() {
            let (b, visits) = (f.box_, &self.visits[g]);
            let unbiased: Vec<f64> = visits
                .iter()
                .zip(&f.weight)
                .map(|(v, w)| v * (-w).exp())
                .collect();
            let (total, total_unbiased): (f64, f64) = (visits.iter().sum(), unbiased.iter().sum());
            for bin in 0..f.bins {
                lambda.push_row(&[
                    (g + 1) as f64,
                    (b + 1) as f64,
                    bin as f64,
                    bin as f64 / (f.bins - 1) as f64,
                    f.weight[bin],
                    visits[bin] / total,
                    unbiased[bin] / total_unbiased,
                ]);
            }
            let mu_excess = -kt * (unbiased[f.bins - 1] / unbiased[0]).ln();
            let ideal = -kt * (self.volume_per_molecule[b][f.species] / self.samples).ln();
            cfc.push_row(&[(g + 1) as f64, (b + 1) as f64, mu_excess, ideal + mu_excess]);
        }
        [("lambda", lambda), ("cfc", cfc)]
    }
}

impl Sampler for LambdaProperties {
    /// Count the current lambda bins and add `V / (N + 1)` of every box
    /// and species.
    fn sample(&mut self, ens: &mut Ensemble) {
        for (visits, f) in self.visits.iter_mut().zip(&ens.fractionals) {
            visits[f.bin(f.lambda)] += 1.0;
        }
        let weight = ens.sample_weight();
        for (b, sys) in ens.systems.iter().enumerate() {
            let volume = sys.box_.volume();
            for s in 0..ens.components.len() {
                let n = sys.npart_of_species(s) as f64;
                self.volume_per_molecule[b][s] += weight * volume / (n + 1.0);
            }
        }
        self.samples += weight;
    }

    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        self.lambda_and_cfc(ens).into()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::table::Table;
    use crate::moves::cfc::Fractional;
    use crate::system::testing::{argon, ensemble};

    /// The column `name` of `table`.
    fn column<'a>(table: &'a Table, name: &str) -> &'a [f64] {
        let k = table.names.iter().position(|n| n == name).unwrap();
        &table.columns[k]
    }

    #[test]
    fn a_flat_distribution_has_no_excess_and_the_ideal_term_of_its_box() {
        // Ten argon molecules in 8000 A^3 at 150 K and an NVT group
        // without weights (no Wang-Landau: every sample weighs 1),
        // visiting every bin once: p is flat, so mu_excess is 0 and mu
        // is the ideal term -kT ln(V / (N + 1)).
        let mut ens = ensemble(&[argon()], &[&[10]], 20.0, 150.0, 7);
        ens.fractionals = vec![Fractional::new(0, 0, 10, 0.3, 0.0)];
        let mut sampler = LambdaProperties::new(&ens);
        for bin in 0..10 {
            ens.fractionals[0].lambda = (f64::from(bin) + 0.5) / 10.0;
            sampler.sample(&mut ens);
        }
        let [(_, lambda), (_, cfc)] = sampler.lambda_and_cfc(&ens);
        assert!(
            column(&lambda, "p")
                .iter()
                .all(|&p| (p - 0.1).abs() < 1e-12)
        );
        assert!(
            column(&lambda, "p_biased")
                .iter()
                .all(|&p| (p - 0.1).abs() < 1e-12)
        );
        assert_eq!(column(&cfc, "mu_excess_K"), [0.0]);
        let ideal = -150.0 * (8000.0_f64 / 11.0).ln();
        assert!((column(&cfc, "mu_K")[0] - ideal).abs() < 1e-9, "{ideal}");
    }
}
