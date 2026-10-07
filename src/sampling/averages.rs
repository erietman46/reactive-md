//! Port of `FORTRAN_SMIT_VLUGT/Source/sample.f`: sample simple averages.
//!
//! The FORTRAN subroutine `Sample(Ic, Iensemble)` uses a `Save`d block of
//! static state; here that state lives in the [`Sampler`] struct. The `Ic`
//! selector maps onto methods:
//!
//! - `Ic = 1` -> [`Sampler::reset`]
//! - `Ic = 2` -> [`Sampler::sample`]
//! - `Ic = 3` -> [`Sampler::sample_mu`]
//! - `Ic = 4` -> [`Sampler::write`]

use crate::io::table::Table;
use crate::neighbors::WalkMode;
use crate::simulation::report;
use crate::system::Ensemble;
use crate::units;
use std::io::Write;

/// `Parameter (Maxbin = 2000)`
pub const MAXBIN: usize = 2000;
/// `Parameter (Delta = 0.001d0)` (bin size of the density histogram)
pub const DELTA: f64 = 0.001;
/// `Parameter (Idelta = 1.0d0/Delta)`
pub const IDELTA: f64 = 1.0 / DELTA;

/// Accumulators for the simple averages (the `Save`d variables of sample.f).
/// All running sums are in the internal units: energies in Kelvin,
/// volumes in cubic Angstrom, pressures in `Kelvin / Angstrom^3`.
pub struct Sampler {
    /// Running sums, `av1[k][j]` with `k`: 0 = E, 1 = P, 2 = Rho, 3 = V,
    /// 4 = N, and `j` the system (FORTRAN `Av1(5,2)`).
    av1: [[f64; 2]; 5],
    /// Number of samples (FORTRAN `Av2`).
    av2: f64,
    /// Per-species particle-count sums, `avn[s][j]`: species, system.
    /// The partial densities of a mixture (a single component reduces to
    /// `av1[4]`).
    avn: Vec<[f64; 2]>,
    /// Widom insertion sums, `avmu1[s][j]`: species, system
    /// (FORTRAN `Avmu1(2)`).
    avmu1: Vec<[f64; 2]>,
    /// Number of Widom insertions, `avmu2[s][j]`: species, system
    /// (FORTRAN `Avmu2(2)`).
    avmu2: Vec<[f64; 2]>,
    /// Density histogram (FORTRAN `Avrho1(Maxbin,2)`).
    avrho1: [[f64; MAXBIN]; 2],
    /// Number of density samples (FORTRAN `Avrho2`).
    avrho2: f64,
}

impl Sampler {
    /// A sampler for `n_species` components.
    // The density histogram (MAXBIN bins) lives on the stack by design.
    #[allow(clippy::large_stack_arrays)]
    pub fn new(n_species: usize) -> Sampler {
        Sampler {
            av1: [[0.0; 2]; 5],
            av2: 0.0,
            avn: vec![[0.0; 2]; n_species],
            avmu1: vec![[0.0; 2]; n_species],
            avmu2: vec![[0.0; 2]; n_species],
            avrho1: [[0.0; MAXBIN]; 2],
            avrho2: 0.0,
        }
    }

    /// `Ic = 1`: set counters to zero.
    // The density histogram (MAXBIN bins) lives on the stack by design.
    #[allow(clippy::large_stack_arrays)]
    pub fn reset(&mut self) {
        self.av2 = 0.0;
        self.avrho2 = 0.0;
        self.av1 = [[0.0; 2]; 5];
        for s in 0..self.avn.len() {
            self.avn[s] = [0.0; 2];
            self.avmu1[s] = [0.0; 2];
            self.avmu2[s] = [0.0; 2];
        }
        self.avrho1 = [[0.0; MAXBIN]; 2];
    }

    /// `Ic = 2`: sample ensemble averages.
    pub fn sample(&mut self, ens: &Ensemble, iensemble: usize) {
        self.av2 += 1.0;

        for (j, sys) in ens.systems.iter().enumerate() {
            self.av1[0][j] += sys.etotal;
            if iensemble != 3 {
                self.av1[1][j] += sys.npart() as f64 / (ens.beta * sys.box_.volume())
                    + (sys.vtotal + sys.vcoord) / (3.0 * sys.box_.volume());
            }
            self.av1[2][j] += sys.density();
            self.av1[3][j] += sys.box_.volume();
            self.av1[4][j] += sys.npart() as f64;
            for s in 0..self.avn.len() {
                self.avn[s][j] += sys.npart_of_species(s) as f64;
            }
        }
    }

    /// `Ic = 3`: sample the chemical potential (Widom insertions) and,
    /// for the NpT and Gibbs ensembles, the density distribution.
    pub fn sample_mu(&mut self, ens: &mut Ensemble, iensemble: usize) {
        // Sample chemical potential; in a mixture every species gets its
        // own chemical potential from insertions of that species. Like
        // the FORTRAN `Do I=1,Npart` per box, the number of insertions of
        // a species per box is its count over the whole ensemble (the
        // single-component case is exactly `Do I=1,Npart`).
        if iensemble != 3 {
            let nb = if iensemble == 4 { 2 } else { 1 };
            for j in 0..nb {
                // The insertion probes test arbitrary positions: they
                // are served by the cell grid of the Verlet list (see
                // `crate::neighbors`), which is ensured once per box here.
                let delta = ens.systems[j].max_displacement();
                ens.systems[j].ensure_neighbor_list(delta);
                for s in 0..ens.components.len() {
                    let ns: usize = ens.systems.iter().map(|sys| sys.npart_of_species(s)).sum();
                    for _ in 0..ns {
                        let bl = ens.systems[j].box_.length();
                        let position = [ens.random() * bl, ens.random() * bl, ens.random() * bl];

                        let (_vir, up) = ens.systems[j].epart(position, None, s, WalkMode::Auto);
                        // The coordination penalty of the test particle
                        // (Kick potentials, 0 otherwise); never committed.
                        let (dcoord, _) = ens.systems[j].coordination_trial_insert(position);
                        ens.systems[j].coordination_restore();
                        let up = up + dcoord;

                        self.avmu1[s][j] += ens.systems[j].box_.volume()
                            / ((ens.systems[j].npart_of_species(s) + 1) as f64)
                            * (-ens.beta * up).exp();
                        self.avmu2[s][j] += 1.0;
                    }
                }
            }
        }

        // Sample density distribution.
        if iensemble == 4 || iensemble == 2 {
            self.avrho2 += 1.0;

            for (j, sys) in ens.systems.iter().enumerate() {
                let rho = sys.density();
                let i = (IDELTA * rho) as usize;
                if i < MAXBIN {
                    self.avrho1[j][i] += 1.0;
                }
            }
        }
    }

    /// The `<Mu>` rows of the table: one triplet per species. A single
    /// component keeps the unlabelled FORTRAN format; a mixture labels
    /// each row with the component name, e.g. `<Mu>[Ar] (Widom)`.
    fn write_mu_rows(&self, ens: &Ensemble, nbox: usize, table: &mut report::BoxTable) {
        let single = ens.components.len() == 1;
        for (s, comp) in ens.components.iter().enumerate() {
            let tag = if single {
                String::new()
            } else {
                format!("[{}]", comp.name)
            };
            // The ideal-gas part uses the partial density of the species.
            let mu_ig = |j: usize| {
                ((self.avn[s][j] / self.av2) / (self.av1[3][j] / self.av2)).ln() / ens.beta
            };
            let mu = |j: usize| -(self.avmu1[s][j] / self.avmu2[s][j]).ln() / ens.beta;
            let per_box = |get: &dyn Fn(usize) -> f64| (0..nbox).map(get).collect::<Vec<f64>>();
            table.row(
                &format!("<Mu>{tag} (Widom)"),
                "K",
                &per_box(&mu),
                "Widom-insertion chemical potential",
            );
            table.row(
                &format!("<Mu>{tag}_Excess (Widom)"),
                "K",
                &per_box(&|j| mu(j) - mu_ig(j)),
                "excess part of the chemical potential",
            );
            table.row(
                &format!("<Mu>{tag}_IG"),
                "K",
                &per_box(&mu_ig),
                "ideal-gas part of the chemical potential",
            );
        }
    }

    /// `Ic = 4`: write the averages to `out` (the density histogram of
    /// the NpT and Gibbs ensembles is [`Sampler::rho_table`]): the
    /// per-box table of [`crate::simulation::report::BoxTable`] - a
    /// header row, then one aligned row per quantity. The NVT ensemble
    /// has no pressure and no chemical potential; box 2 exists only in
    /// the Gibbs ensemble.
    pub fn write(&self, ens: &Ensemble, iensemble: usize, out: &mut dyn Write) {
        let av2 = self.av2;
        // Box 2 only in the Gibbs ensemble (`iensemble == 4`); the NVT
        // ensemble (`iensemble == 3`) has no pressure and chemical potential.
        let nbox = if iensemble == 4 { 2 } else { 1 };
        let per_box = |get: &dyn Fn(usize) -> f64| (0..nbox).map(get).collect::<Vec<f64>>();
        let mut table = report::BoxTable::new(nbox);
        table.row(
            "<E>",
            "K",
            &per_box(&|b| self.av1[0][b] / av2),
            "mean total energy",
        );
        if iensemble != 3 {
            table.row(
                "<P>",
                "Pa",
                &per_box(&|b| units::kelvin_per_a3_to_pressure_pa(self.av1[1][b] / av2)),
                "mean pressure",
            );
        }
        table.row(
            "<Rho>",
            "A^-3",
            &per_box(&|b| self.av1[2][b] / av2),
            "mean number density",
        );
        table.row(
            "<V>",
            "A^3",
            &per_box(&|b| self.av1[3][b] / av2),
            "mean volume",
        );
        table.row(
            "<N>",
            "",
            &per_box(&|b| self.av1[4][b] / av2),
            "mean particle count",
        );
        if iensemble != 3 {
            self.write_mu_rows(ens, nbox, &mut table);
        }
        table.write(out);
    }

    /// The density histogram of the NpT and Gibbs ensembles: the bin
    /// centre and the probability of each box (`p` for a single box,
    /// `p_box1`/`p_box2` for Gibbs), one row per bin.
    pub fn rho_table(&self, ens: &Ensemble) -> Table {
        let nbox = ens.nbox();
        let mut table = if nbox == 2 {
            Table::new(&["rho[A^-3]", "p_box1", "p_box2"])
        } else {
            Table::new(&["rho[A^-3]", "p"])
        };
        let mut row = vec![0.0; 1 + nbox];
        for i in 0..MAXBIN {
            row[0] = (i as f64 + 0.5) * DELTA;
            for j in 0..nbox {
                row[1 + j] = self.avrho1[j][i] / self.avrho2;
            }
            table.push_row(&row);
        }
        table
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble, test_mixture_ensemble};

    #[test]
    fn reset_zeroes_all_counters() {
        let mut s = Sampler::new(1);
        let ens = test_ensemble(4, 8.0, 1.0, 1);
        s.sample(&ens, 1);
        s.sample_mu(&mut test_ensemble(4, 8.0, 1.0, 1), 2);
        s.reset();
        s.write(&ens, 2, &mut std::io::sink());
        s.rho_table(&ens);
        // Nothing panicked and the counters are zero again.
        assert_eq!(s.av2, 0.0);
        assert_eq!(s.avrho2, 0.0);
        assert_eq!(s.av1, [[0.0; 2]; 5]);
    }

    #[test]
    fn sample_accumulates_ensemble_averages() {
        let mut s = Sampler::new(1);
        let ens = test_ensemble(4, 8.0, 2.0, 1);
        let e = [ens.systems[0].etotal, 0.0];
        for k in 1..=10 {
            s.sample(&ens, 1);
            assert_eq!(s.av2, f64::from(k));
        }
        assert!((s.av1[0][0] - 10.0 * e[0]).abs() < 1e-12);
        assert_eq!(s.av1[4][0], 40.0);
        let p = 4.0 / (ens.beta * 512.0) + ens.systems[0].vtotal / (3.0 * 512.0);
        assert!((s.av1[1][0] - 10.0 * p).abs() < 1e-12);
        assert!((s.av1[2][0] - 10.0 * 4.0 / 512.0).abs() < 1e-12);
        assert!((s.av1[3][0] - 10.0 * 512.0).abs() < 1e-12);
    }

    #[test]
    fn pressure_is_not_sampled_in_muvt() {
        let mut s = Sampler::new(1);
        let ens = test_ensemble(4, 8.0, 2.0, 1);
        s.sample(&ens, 3);
        assert_eq!(s.av1[1][0], 0.0);
        assert_eq!(s.av1[1][1], 0.0);
    }

    #[test]
    fn widom_sampling_inserts_npart_times() {
        let mut s = Sampler::new(1);
        let mut ens = test_ensemble(3, 8.0, 2.0, 1);
        s.sample_mu(&mut ens, 1);
        assert_eq!(s.avmu2[0][0], 3.0);
        assert_eq!(s.avmu2[0][1], 0.0);
        assert!(s.avmu1[0][0] > 0.0);
        assert!(s.avmu1[0][0].is_finite());
    }

    #[test]
    fn widom_sampling_in_gibbs_samples_both_boxes() {
        let mut s = Sampler::new(1);
        let mut ens = test_gibbs_ensemble(3, 3, 8.0, 2.0, 1);
        s.sample_mu(&mut ens, 4);
        // One insertion attempt per particle, per box.
        assert_eq!(s.avmu2[0][0], 6.0);
        assert_eq!(s.avmu2[0][1], 6.0);
    }

    #[test]
    fn widom_sampling_in_a_mixture_is_per_species() {
        // 3 Ar + 1 Xe: each species gets its own insertions, as many as
        // its ensemble count per box (the FORTRAN Do I=1,Npart rule).
        let mut s = Sampler::new(2);
        let mut ens = test_mixture_ensemble(&[(3, 1)], 8.0, 2.0, 3);
        s.sample_mu(&mut ens, 1);
        assert_eq!(s.avmu2[0][0], 3.0);
        assert_eq!(s.avmu2[1][0], 1.0);
        assert_eq!(s.avmu2[0][1], 0.0);
        assert_eq!(s.avmu2[1][1], 0.0);
    }

    #[test]
    fn density_histogram_bins_the_density() {
        let mut s = Sampler::new(1);
        let mut ens = test_ensemble(4, 8.0, 2.0, 1);
        s.sample_mu(&mut ens, 2);
        assert_eq!(s.avrho2, 1.0);
        let rho = 4.0 / 512.0;
        let bin = (IDELTA * rho) as usize;
        assert_eq!(s.avrho1[0][bin], 1.0);
        // All other bins empty.
        let total: f64 = s.avrho1[0].iter().sum();
        assert_eq!(total, 1.0);
    }

    #[test]
    fn write_reports_the_averages() {
        let mut s = Sampler::new(1);
        let mut ens = test_ensemble(4, 8.0, 2.0, 1);
        for _ in 0..5 {
            s.sample(&ens, 1);
            s.sample_mu(&mut ens, 1);
        }
        let mut out = Vec::new();
        s.write(&ens, 1, &mut out);
        let text = String::from_utf8(out).unwrap();
        // One aligned table row per quantity, one value per box
        // (iensemble 1: one box, with the pressure and the chemical
        // potential).
        assert!(text.contains("Quantity"));
        assert!(text.contains("Box 1"));
        assert!(text.contains("<E>"));
        assert!(text.contains("<P>"));
        assert!(text.contains("<Mu> (Widom)"));
        // A single-box table has no Box 2 column and one value per row.
        assert!(!text.contains("Box 2"));
        let e = text.lines().find(|l| l.starts_with("<E>")).unwrap();
        let values: Vec<f64> = e
            .split_whitespace()
            .filter_map(|t| t.parse().ok())
            .collect();
        assert_eq!(values.len(), 1, "a single-box row holds one value: {e}");
    }

    #[test]
    fn write_gibbs_reports_both_boxes_and_rho_histogram() {
        let mut s = Sampler::new(1);
        let mut ens = test_gibbs_ensemble(4, 4, 8.0, 2.0, 1);
        s.sample(&ens, 4);
        s.sample_mu(&mut ens, 4);
        let mut out = Vec::new();
        let mut rho = Vec::new();
        s.write(&ens, 4, &mut out);
        s.rho_table(&ens).write_csv(&mut rho).unwrap();
        let text = String::from_utf8(out).unwrap();
        // Both boxes side by side: one row, one value per box, and the
        // header names them.
        assert!(text.contains("Box 2"));
        for row in ["<E>", "<P>", "<Rho>"] {
            let line = text.lines().find(|l| l.starts_with(row)).unwrap();
            let values: Vec<f64> = line
                .split_whitespace()
                .filter_map(|t| t.parse().ok())
                .collect();
            assert_eq!(values.len(), 2, "Gibbs must report both boxes: {line}");
        }
        let rho_text = String::from_utf8(rho).unwrap();
        let mut all = rho_text.lines();
        assert_eq!(all.next(), Some("rho_A^-3,p_box1,p_box2"));
        let lines: Vec<&str> = all.collect();
        assert_eq!(lines.len(), MAXBIN);
        // First bin center is 0.5*Delta.
        let first: f64 = lines[0].split(',').next().unwrap().parse().unwrap();
        assert_eq!(first, 0.5 * DELTA);
        // The sampled density 4/512 = 0.0078125 lands in bin 7 (0.007..0.008).
        let fields: Vec<f64> = lines[7].split(',').map(|t| t.parse().unwrap()).collect();
        assert_eq!(fields[0], 7.5e-3);
        assert_eq!(fields[1], 1.0);
    }
}
