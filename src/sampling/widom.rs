//! Port of the chemical potential of `FORTRAN_SMIT_VLUGT/Source/sample.f`:
//! Widom test insertions of every component into every box. A box gets as
//! many insertions of a species per sample as the species has particles
//! over all boxes (the FORTRAN `Do I=1,Npart`).

use crate::io::table::Table;
use crate::neighbors::WalkMode;
use crate::system::Ensemble;

/// The running sums of the Widom insertions, per box and species.
pub struct Widom {
    /// `V / (N_s + 1) exp(-beta U)` summed over the insertions.
    weights: Vec<Vec<f64>>,
    insertions: Vec<Vec<f64>>,
    /// The particle count of the species and the volume, summed over the
    /// samples (the ideal-gas part).
    npart: Vec<Vec<f64>>,
    volume: Vec<f64>,
    samples: f64,
}

impl Widom {
    pub fn new(ens: &Ensemble) -> Widom {
        let zeros = vec![vec![0.0; ens.components.len()]; ens.nbox()];
        Widom {
            weights: zeros.clone(),
            insertions: zeros.clone(),
            npart: zeros,
            volume: vec![0.0; ens.nbox()],
            samples: 0.0,
        }
    }

    pub fn sample(&mut self, ens: &mut Ensemble) {
        self.samples += 1.0;
        for b in 0..ens.nbox() {
            let delta = ens.systems[b].translation.max_step;
            ens.systems[b].ensure_neighbor_list(delta);
            self.volume[b] += ens.systems[b].box_.volume();
            for s in 0..ens.components.len() {
                self.npart[b][s] += ens.systems[b].npart_of_species(s) as f64;
                let inserts: usize = ens.systems.iter().map(|sys| sys.npart_of_species(s)).sum();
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
                    let weight = sys.box_.volume() / (sys.npart_of_species(s) + 1) as f64
                        * (-ens.beta * (u + dcoord)).exp();
                    self.weights[b][s] += weight;
                    self.insertions[b][s] += 1.0;
                }
            }
        }
    }

    /// One row per box: `box`, then per component `mu_<name>_K` (the
    /// chemical potential), `mu_excess_<name>_K` and `mu_ideal_<name>_K`.
    pub fn table(&self, ens: &Ensemble) -> Table {
        let mut names = vec!["box".to_string()];
        for c in &ens.components {
            for part in ["mu", "mu_excess", "mu_ideal"] {
                names.push(format!("{part}_{}_K", c.name));
            }
        }
        let mut table = Table::new(&names, &["box"]);
        let n = self.samples.max(1.0);
        for b in 0..ens.nbox() {
            let mut row = vec![(b + 1) as f64];
            for s in 0..ens.components.len() {
                let mu = -(self.weights[b][s] / self.insertions[b][s]).ln() / ens.beta;
                let ideal = ((self.npart[b][s] / n) / (self.volume[b] / n)).ln() / ens.beta;
                row.extend([mu, mu - ideal, ideal]);
            }
            table.push_row(&row);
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
        assert_eq!(w.insertions, [[5.0, 1.0], [5.0, 1.0]]);
        assert!(
            w.weights
                .iter()
                .flatten()
                .all(|x| x.is_finite() && *x > 0.0)
        );
        let t = w.table(&ens);
        assert_eq!(t.names.len(), 1 + 2 * 3);
        assert_eq!(t.names[1], "mu_Ar_K");
        assert_eq!(t.rows(), 2);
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
