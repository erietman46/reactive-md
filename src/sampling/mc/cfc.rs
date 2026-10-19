//! Port of `write_lambda_properties.f` of Brick-CFCMC: the probability
//! distribution of the fractional parameter of every fractional group
//! of the CFC moves, and the chemical potentials it gives.
//!
//! - `lambda`: per group, box, reaction step and bin the bin's
//!   `lambda`, `bin / (bins - 1)`: lambda_LJ at the bin's upper edge, the
//!   grid of Brick-CFCMC; the visit
//!   probability (`p_biased`), the weight `W` and the unbiased
//!   probability `p` (the visits times `exp(-W)`), each normalized over
//!   its (box, step) block.
//! - `cfc`: per group and box the chemical potentials of the Brick
//!   manual (Eqs. 6.17, 6.84, 6.105-6.106), `p(1)` and `p(0)` the
//!   unbiased probabilities of the last and the first bin (lambda_LJ
//!   near 1 and 0, as in Brick), `<>` the averages over the samples, the de Broglie volume
//!   taken into `LnQ` as in the `widom` table (the averages reweighted
//!   by `exp(-W)`, see `Ensemble::sample_weight`):
//!   - `NVT`, `Gibbs`: `mu_excess_K = -kT ln(p(1) / p(0))` and `mu_K =
//!     -kT ln <V / (N + 1)> + mu_excess - kT LnQ`;
//!   - `Reaction`: per side `sum_i n_i mu_i = -kT ln <prod_i V^n_i
//!     N_i! / (N_i + n_i)!> - kT sum_i n_i LnQ_i - kT ln(p_side(1) /
//!     p_side(0))` (`mu_reactants_K`, `mu_products_K`; `n_i` the
//!     molecules of the side, `N_i` the whole ones of the box: the
//!     insertion of the side's molecules, as `V / (N + 1)` for one) and
//!     `sum_nu_mu_K`, products minus reactants (0 at chemical
//!     equilibrium).

use crate::io::table::Table;
use crate::moves::cfc::FractionalKind;
use crate::sampling::Sampler;
use crate::system::Ensemble;

/// Whether a species of stoichiometric coefficient `nu` is a molecule of
/// reaction step `step`: the reactants (`nu < 0`) at step 0, the
/// products (`nu > 0`) at step 1.
fn on_side(step: usize, nu: i32) -> bool {
    if step == 0 { nu < 0 } else { nu > 0 }
}

/// The visits of every group's states and the box averages the
/// chemical potentials need.
pub struct LambdaProperties {
    /// Per group, per (box, step, bin) index of `Fractional::index`.
    visits: Vec<Vec<f64>>,
    /// Per box and species: the weighted sums of `V / (N + 1)`.
    volume_per_molecule: Vec<Vec<f64>>,
    /// Per group, per reaction side: the sums of `prod_i V^n_i N_i! /
    /// (N_i + n_i)!` (reaction groups).
    insertion: Vec<[f64; 2]>,
    samples: f64,
}

impl LambdaProperties {
    /// The sampler of the fractional groups of `ens`.
    pub fn new(ens: &Ensemble) -> LambdaProperties {
        let ncomp = ens.components.len();
        LambdaProperties {
            visits: ens
                .fractionals
                .iter()
                .map(|f| vec![0.0; f.weight.len()])
                .collect(),
            volume_per_molecule: vec![vec![0.0; ncomp]; ens.nbox()],
            insertion: vec![[0.0; 2]; ens.fractionals.len()],
            samples: 0.0,
        }
    }

    /// The unbiased probabilities of block (box `b`, step `step`) of
    /// group `g`, normalized over the block.
    fn unbiased(&self, ens: &Ensemble, g: usize, b: usize, step: usize) -> Vec<f64> {
        let f = &ens.fractionals[g];
        let p: Vec<f64> = (0..f.bins)
            .map(|bin| {
                let i = f.index(b, step, bin);
                self.visits[g][i] * (-f.weight[i]).exp()
            })
            .collect();
        let sum: f64 = p.iter().sum();
        p.into_iter().map(|x| x / sum).collect()
    }

    /// The `lambda` and `cfc` tables.
    fn lambda_and_cfc(&self, ens: &Ensemble) -> [(&'static str, Table); 2] {
        let mut lambda = Table::new(
            &[
                "fractional",
                "box",
                "step",
                "bin",
                "lambda",
                "weight",
                "p_biased",
                "p",
            ],
            &["fractional", "box", "step", "bin"],
        );
        let mut cfc = Table::new(
            &[
                "fractional",
                "box",
                "mu_excess_K",
                "mu_K",
                "mu_reactants_K",
                "mu_products_K",
                "sum_nu_mu_K",
            ],
            &["fractional", "box"],
        );
        let kt = 1.0 / ens.beta;
        let n = self.samples;
        for (g, f) in ens.fractionals.iter().enumerate() {
            let blocks = f.blocks(ens.nbox());
            let mut excess = vec![[f64::NAN; 2]; ens.nbox()];
            for &(b, step) in &blocks {
                let p = self.unbiased(ens, g, b, step);
                let visits: f64 = (0..f.bins)
                    .map(|bin| self.visits[g][f.index(b, step, bin)])
                    .sum();
                for (bin, &p_bin) in p.iter().enumerate() {
                    let i = f.index(b, step, bin);
                    lambda.push_row(&[
                        (g + 1) as f64,
                        (b + 1) as f64,
                        step as f64,
                        bin as f64,
                        bin as f64 / (f.bins - 1) as f64,
                        f.weight[i],
                        self.visits[g][i] / visits,
                        p_bin,
                    ]);
                }
                excess[b][step] = -kt * (p[f.bins - 1] / p[0]).ln();
            }
            match f.kind {
                FractionalKind::Nvt(s) | FractionalKind::Gibbs(s) => {
                    for &(b, _) in &blocks {
                        let ideal = -kt * (self.volume_per_molecule[b][s] / n).ln();
                        let mu_excess = excess[b][0];
                        cfc.push_row(&[
                            (g + 1) as f64,
                            (b + 1) as f64,
                            mu_excess,
                            ideal + mu_excess - kt * ens.ln_q[s],
                            f64::NAN,
                            f64::NAN,
                            f64::NAN,
                        ]);
                    }
                }
                FractionalKind::Reaction(r) => {
                    let b = f.box_;
                    let side = |step: usize| -> f64 {
                        let ln_q: f64 = ens.reactions[r]
                            .stoichiometry
                            .iter()
                            .enumerate()
                            .filter(|&(_, &nu)| on_side(step, nu))
                            .map(|(s, &nu)| f64::from(nu.unsigned_abs()) * ens.ln_q[s])
                            .sum();
                        -kt * (self.insertion[g][step] / n).ln() - kt * ln_q + excess[b][step]
                    };
                    let (reactants, products) = (side(0), side(1));
                    cfc.push_row(&[
                        (g + 1) as f64,
                        (b + 1) as f64,
                        f64::NAN,
                        f64::NAN,
                        reactants,
                        products,
                        products - reactants,
                    ]);
                }
            }
        }
        [("lambda", lambda), ("cfc", cfc)]
    }
}

impl Sampler for LambdaProperties {
    /// Count the current lambda bins and add the insertion terms of the
    /// chemical potentials.
    fn sample(&mut self, ens: &mut Ensemble) {
        for (visits, f) in self.visits.iter_mut().zip(&ens.fractionals) {
            visits[f.index(f.box_, f.step, f.bin(f.lambda))] += 1.0;
        }
        let weight = ens.sample_weight();
        for (b, sys) in ens.systems.iter().enumerate() {
            let volume = sys.box_.volume();
            for s in 0..ens.components.len() {
                let n = sys.npart_of_species(s) as f64;
                self.volume_per_molecule[b][s] += weight * volume / (n + 1.0);
            }
        }
        for (insertion, f) in self.insertion.iter_mut().zip(&ens.fractionals) {
            if let FractionalKind::Reaction(r) = f.kind {
                let sys = &ens.systems[f.box_];
                let volume = sys.box_.volume();
                for (step, sum) in insertion.iter_mut().enumerate() {
                    let mut product = 1.0;
                    for (s, &nu) in ens.reactions[r].stoichiometry.iter().enumerate() {
                        if on_side(step, nu) {
                            let n = sys.npart_of_species(s) as f64;
                            for k in 1..=nu.unsigned_abs() {
                                product *= volume / (n + f64::from(k));
                            }
                        }
                    }
                    *sum += weight * product;
                }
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
    use crate::moves::TrialMove;
    use crate::moves::cfc::Fractional;
    use crate::moves::reaction::Reaction;
    use crate::system::testing::{argon, ensemble, xenon};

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
        ens.fractionals = vec![Fractional::new(FractionalKind::Nvt(0), 0, 10, 0.3, 0.0)];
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

    #[test]
    fn a_flat_reaction_group_has_the_insertion_terms_of_its_sides() {
        // 2 Ar <-> Xe with 4 argon and 2 xenon molecules in 8000 A^3 at
        // 150 K, LnQ 0.5 and -1: a flat distribution at both steps, so
        // each side is its insertion term -kT ln(prod V^n N! / (N + n)!)
        // minus kT sum n LnQ.
        let mut ens = ensemble(&[argon(), xenon()], &[&[4, 2]], 20.0, 150.0, 7);
        ens.reactions = vec![Reaction {
            stoichiometry: vec![-2, 1],
            trial: TrialMove::new(0.0, 0.0),
        }];
        ens.ln_q = vec![0.5, -1.0];
        ens.fractionals = vec![Fractional::new(
            FractionalKind::Reaction(0),
            0,
            10,
            0.3,
            0.0,
        )];
        let mut sampler = LambdaProperties::new(&ens);
        for step in 0..2 {
            ens.fractionals[0].step = step;
            for bin in 0..10 {
                ens.fractionals[0].lambda = (f64::from(bin) + 0.5) / 10.0;
                sampler.sample(&mut ens);
            }
        }
        let [_, (_, cfc)] = sampler.lambda_and_cfc(&ens);
        let kt = 150.0;
        let reactants = -kt * (8000.0_f64 / 5.0 * 8000.0 / 6.0).ln() - kt * 2.0 * 0.5;
        let products = -kt * (8000.0_f64 / 3.0).ln() + kt;
        let close = |a: f64, b: f64| (a - b).abs() < 1e-9 * b.abs();
        assert!(close(column(&cfc, "mu_reactants_K")[0], reactants));
        assert!(close(column(&cfc, "mu_products_K")[0], products));
        assert!(close(column(&cfc, "sum_nu_mu_K")[0], products - reactants));
    }
}
