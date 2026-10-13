//! Port of the chemical potential of `FORTRAN_SMIT_VLUGT/Source/sample.f`:
//! Widom test insertions of every component into every box. A box gets as
//! many insertions of a species per sample as the species has particles
//! over all boxes (the FORTRAN `Do I=1,Npart`).

use crate::io::table::Table;
use crate::neighbors::WalkMode;
use crate::sampling::blocks::{Blocks, mean_and_error};
use crate::system::Ensemble;

/// The block sums of the Widom insertions, per box. The values of a
/// sample: the volume, then per species `V / (N_s + 1) exp(-beta U)`
/// summed over its insertions, the number of insertions and the particle
/// count of the species (the ideal-gas part).
pub struct Widom {
    blocks: Vec<Blocks>,
}

impl Widom {
    pub fn new(ens: &Ensemble) -> Widom {
        Widom {
            blocks: (0..ens.nbox())
                .map(|_| Blocks::new(1 + 3 * ens.components.len()))
                .collect(),
        }
    }

    pub fn sample(&mut self, ens: &mut Ensemble) {
        let weight = ens.sample_weight();
        for b in 0..ens.nbox() {
            let delta = ens.systems[b].translation.max_step;
            ens.systems[b].ensure_neighbor_list(delta);
            let mut values = vec![ens.systems[b].box_.volume()];
            for s in 0..ens.components.len() {
                let mut weights = 0.0;
                let inserts: usize = ens.systems.iter().map(|sys| sys.npart_of_species(s)).sum();
                let (_, tail) = ens.systems[b].tail_change_one(s, 1.0);
                for _ in 0..inserts {
                    let bl = ens.systems[b].box_.length();
                    let position = [
                        ens.random() * bl[0],
                        ens.random() * bl[1],
                        ens.random() * bl[2],
                    ];
                    let sys = &mut ens.systems[b];
                    let (_, u) = sys.epart(position, None, s, WalkMode::Auto);
                    let (dcoord, _) = sys.coordination_trial_insert(position);
                    sys.coordination_restore();
                    weights += sys.box_.volume() / (sys.npart_of_species(s) + 1) as f64
                        * (-ens.beta * (u + dcoord + tail)).exp();
                }
                values.extend([
                    weights,
                    inserts as f64,
                    ens.systems[b].npart_of_species(s) as f64,
                ]);
            }
            self.blocks[b].add_weighted(&values, weight);
        }
    }

    /// Two rows per box, `statistic` `mean` (the stage) and `std` (its
    /// standard error over the blocks): `box`, then per component
    /// `mu_<name>_K` (the chemical potential: ideal plus excess minus
    /// `kT LnQ`), `mu_excess_<name>_K` and `mu_ideal_<name>_K`, then per
    /// reaction `sum_nu_mu_reaction<r>_K`, `sum_i nu_i mu_i` (0 at
    /// chemical equilibrium).
    pub fn table(&self, ens: &Ensemble) -> Table {
        let mut names = vec!["box".to_string()];
        for c in &ens.components {
            for part in ["mu", "mu_excess", "mu_ideal"] {
                names.push(format!("{part}_{}_K", c.name));
            }
        }
        for r in 1..=ens.reactions.len() {
            names.push(format!("sum_nu_mu_reaction{r}_K"));
        }
        let mut table = Table::new(&names, &["box"]).labelled("statistic");
        let kt = 1.0 / ens.beta;
        for (b, blocks) in self.blocks.iter().enumerate() {
            let (mean, error) = mean_and_error(blocks, |_, sums| {
                let volume = sums[0];
                let mut values: Vec<f64> = sums[1..]
                    .chunks(3)
                    .zip(&ens.ln_q)
                    .flat_map(|(species, ln_q)| {
                        let [weights, insertions, npart] = [species[0], species[1], species[2]];
                        let mu = -kt * (weights / insertions).ln();
                        let ideal = kt * (npart / volume).ln();
                        [mu - kt * ln_q, mu - ideal, ideal]
                    })
                    .collect();
                for reaction in &ens.reactions {
                    let sum = reaction
                        .stoichiometry
                        .iter()
                        .enumerate()
                        .map(|(s, &nu)| f64::from(nu) * values[3 * s])
                        .sum();
                    values.push(sum);
                }
                values
            });
            let id = (b + 1) as f64;
            table.push_labelled_row("mean", &[&[id], mean.as_slice()].concat());
            table.push_labelled_row("std", &[&[id], error.as_slice()].concat());
        }
        table
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{argon, ensemble, lj, xenon};

    #[test]
    fn every_species_gets_its_ensemble_count_of_insertions_in_every_box() {
        let mut ens = ensemble(&[argon(), xenon()], &[&[3, 1], &[2, 0]], 20.0, 200.0, 3);
        let mut w = Widom::new(&ens);
        w.sample(&mut ens);
        // Per box: volume, then weights, insertions and count per species.
        for blocks in &w.blocks {
            let sums = blocks.total().1;
            assert_eq!((sums[2], sums[5]), (5.0, 1.0), "insertions");
            assert!([sums[1], sums[4]].iter().all(|x| x.is_finite() && *x > 0.0));
        }
        let t = w.table(&ens);
        assert_eq!(t.names.len(), 1 + 2 * 3);
        assert_eq!(t.names[1], "mu_Ar_K");
        assert_eq!(t.rows(), 4, "a mean and a std row per box");
    }

    #[test]
    fn an_ideal_gas_has_only_the_finite_size_excess() {
        // Hot and dilute: exp(-beta U) ~ 1, so mu = -kT ln(V / (N + 1))
        // and the excess is kT ln((N + 1) / N).
        let mut ens = ensemble(&[lj()], &[&[8]], 50.0, 1.0e6, 3);
        let mut w = Widom::new(&ens);
        for _ in 0..50 {
            w.sample(&mut ens);
        }
        let t = w.table(&ens);
        let excess = t.columns[2][0];
        let expected = (9.0f64 / 8.0).ln() / ens.beta;
        assert!(
            (excess - expected).abs() < 1e-3 * expected,
            "excess {excess} vs {expected}"
        );
    }
}
