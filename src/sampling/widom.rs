//! Port of the chemical potential of `FORTRAN_SMIT_VLUGT/Source/sample.f`:
//! Widom test insertions of every component into every box. A box gets as
//! many insertions of a species per sample as the species has particles
//! over all boxes (the FORTRAN `Do I=1,Npart`).
//!
//! With `N` the particles of the species in the box and `dU` the energy
//! of a test particle, the weight of an insertion is `exp(-beta dU)`
//! and every sample has weight 1 (Brick's `Myweight = exp(-W)` without a
//! fractional molecule). The chemical potential takes these weights of
//! Brick-CFCMC (the ideal part of its CFC chemical potential,
//! `finish_simulation.f`, and the insertions of
//! `chemicalpotential_insertion.f`), in NVT, NPT and Gibbs alike:
//!
//! ```text
//! mu_ideal  = kT ln < N / V >
//! mu_excess = -kT ln < exp(-beta dU) >
//! mu        = mu_ideal + mu_excess
//! ```
//!
//! An ideal gas has no excess; a box that never holds the species has
//! `mu_ideal = mu = -inf`, as in Brick.

use crate::io::table::Table;
use crate::neighbors::WalkMode;
use crate::sampling::Sampler;
use crate::sampling::blocks::{Blocks, box_statistics_table};
use crate::system::Ensemble;

/// The block sums of the Widom insertions, per box. The values of a
/// sample, per species and summed over its insertions: the weights
/// `exp(-beta dU)`, the number of insertions and `N_s / V` (the
/// ideal-gas part).
pub struct Widom {
    blocks: Vec<Blocks>,
}

impl Widom {
    /// The block averages of every box of `ens`.
    pub fn new(ens: &Ensemble) -> Widom {
        Widom {
            blocks: (0..ens.nbox())
                .map(|_| Blocks::new(3 * ens.components.len()))
                .collect(),
        }
    }

    /// Two rows per box, `statistic` `mean` (the stage) and `std` (its
    /// standard error over the blocks): `box`, then per component
    /// `mu_<name>_K` (the chemical potential: ideal plus excess),
    /// `mu_excess_<name>_K` and `mu_ideal_<name>_K`.
    pub fn table(&self, ens: &Ensemble) -> Table {
        let mut names = vec!["box".to_string()];
        for c in &ens.components {
            for part in ["mu", "mu_excess", "mu_ideal"] {
                names.push(format!("{part}_{}_K", c.name));
            }
        }
        let kt = 1.0 / ens.beta;
        box_statistics_table(&names, &self.blocks, |_, sums| {
            sums.chunks(3)
                .flat_map(|species| {
                    let [weights, insertions, densities] = [species[0], species[1], species[2]];
                    let excess = -kt * (weights / insertions).ln();
                    // The insertions per sample are the same all run, so
                    // this is the sample mean of N / V.
                    let ideal = kt * (densities / insertions).ln();
                    [ideal + excess, excess, ideal]
                })
                .collect()
        })
    }
}

impl Sampler for Widom {
    /// Test-insert into every box as many molecules of each component
    /// as the run holds of it (over all boxes) and add the mean
    /// insertion weights.
    fn sample(&mut self, ens: &mut Ensemble) {
        for b in 0..ens.nbox() {
            // The radius of the moves' lists: no rebuild for a radius of
            // its own.
            let delta = ens.systems[b].list_delta();
            ens.systems[b].ensure_neighbor_list(delta);
            let mut values = Vec::with_capacity(3 * ens.components.len());
            for s in 0..ens.components.len() {
                let mut weights = 0.0;
                let inserts: usize = ens.systems.iter().map(|sys| sys.npart_of_species(s)).sum();
                let (_, tail) = ens.systems[b].tail_change_one(s, 1.0);
                // The trial insertions are never kept, so the density of the
                // species in the box holds for all of them.
                let density =
                    ens.systems[b].npart_of_species(s) as f64 / ens.systems[b].box_.volume();
                for _ in 0..inserts {
                    let position = ens.random_position(b);
                    let sys = &mut ens.systems[b];
                    let (_, u) = sys.epart(position, None, s, WalkMode::Auto);
                    let (dcoord, _) = sys.coordination_trial_insert(position);
                    sys.coordination_finish(false);
                    weights += (-ens.beta * (u + dcoord + tail)).exp();
                }
                values.extend([weights, inserts as f64, inserts as f64 * density]);
            }
            self.blocks[b].add(&values);
        }
    }

    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("widom", self.table(ens))]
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
        // Per box and species: weights, insertions and densities.
        for blocks in &w.blocks {
            let sums = blocks.total().1;
            assert_eq!((sums[1], sums[4]), (5.0, 1.0), "insertions");
            assert!([sums[0], sums[3]].iter().all(|x| x.is_finite() && *x > 0.0));
        }
        let t = w.table(&ens);
        assert_eq!(t.names.len(), 1 + 2 * 3);
        assert_eq!(t.names[1], "mu_Ar_K");
        assert_eq!(t.rows(), 4, "a mean and a std row per box");
        // Box 2 holds no xenon: an excess, but no ideal part (Brick: ln 0).
        assert!(t.columns[5][2].is_finite(), "{t:?}");
        assert_eq!(
            (t.columns[4][2], t.columns[6][2]),
            (f64::NEG_INFINITY, f64::NEG_INFINITY)
        );
    }

    #[test]
    fn an_ideal_gas_has_no_excess_as_its_boxes_trade_particles() {
        // Hot and dilute: exp(-beta U) ~ 1, so the excess vanishes and
        // mu = mu_ideal = kT ln < N / V >, also when the count of a box
        // changes between samples (Gibbs) and when a box is empty.
        // Half the samples hold 4 and 0 particles, half 1 and 3.
        let (v, kt) = (50.0f64.powi(3), 1.0e6);
        let mut a = ensemble(&[lj()], &[&[4], &[0]], 50.0, kt, 3);
        let mut b = ensemble(&[lj()], &[&[1], &[3]], 50.0, kt, 4);
        let mut w = Widom::new(&a);
        for _ in 0..50 {
            w.sample(&mut a);
            w.sample(&mut b);
        }
        let t = w.table(&a);
        for (row, n) in [(0, [4.0, 1.0]), (2, [0.0, 3.0])] {
            let ideal = kt * f64::midpoint(n[0] / v, n[1] / v).ln();
            let (mu, excess) = (t.columns[1][row], t.columns[2][row]);
            assert!((t.columns[3][row] - ideal).abs() < 1e-9 * kt, "row {row}");
            assert!(excess.abs() < 1e-4 * kt, "row {row}: excess {excess}");
            assert!((mu - ideal - excess).abs() < 1e-9 * kt, "row {row}");
        }
    }

    #[test]
    fn widom_insertions_give_the_excess_chemical_potential_of_a_dilute_gas() {
        // To second order in the density, `beta mu_ex = 2 B2 rho + 3/2
        // B3 rho^2` (from `beta A_ex / N = B2 rho + B3 rho^2 / 2`;
        // McQuarrie, Ch. 12), over the code's own Lennard-Jones energy at
        // T* = 2, rho* = 0.04.
        use crate::system::testing::{jitter, virial_coefficients};
        use rand_mt::Mt;
        let (temp, rho, npart) = (2.0, 0.04, 200);
        let pair = ensemble(&[lj()], &[&[0]], 10.0, temp, 1);
        let u = |r: f64| {
            pair.systems[0]
                .pair_potentials
                .pair(0, 0)
                .virial_energy(r * r)
                .1
        };
        let (b2, b3) = virial_coefficients(&u, 1.0 / temp, 2.5);
        let n = npart as f64;
        let expected = temp * (2.0 * b2 * rho + 1.5 * b3 * rho * rho);

        let box_len = (n / rho).cbrt();
        let mut ens = ensemble(&[lj()], &[&[npart]], box_len, temp, 5);
        jitter(&mut ens, &mut Mt::new(2), box_len);
        ens.systems[0].translation.max_step = 2.0;
        let mut w = Widom::new(&ens);
        for cycle in 0..3_000 {
            for _ in 0..npart {
                ens.translation();
            }
            if cycle >= 200 && cycle % 5 == 0 {
                w.sample(&mut ens);
            }
        }
        // Within three standard errors of the blocks (eight seeds average
        // within 0.2% of the expansion; B2 alone is 9% off).
        let t = w.table(&ens);
        let (excess, error) = (t.columns[2][0], t.columns[2][1]);
        assert!(
            (excess - expected).abs() < 3.0 * error,
            "mu_ex {excess} +- {error} K vs {expected} K"
        );
    }
}
