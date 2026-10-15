//! Port of the averages of `FORTRAN_SMIT_VLUGT/Source/sample.f`: the mean
//! energy, virial, pressure, density, volume and particle counts of
//! every box (and the mean coordination number of a Kick run), with
//! their standard errors from the block averages
//! ([`crate::sampling::blocks`]).

use crate::io::table::Table;
use crate::sampling::Sampler;
use crate::sampling::blocks::{Blocks, box_statistics_table};
use crate::system::Ensemble;
use crate::units;

/// The position of the pressure among the values of a sample (in
/// `Kelvin / Angstrom^3`, converted to Pascal in the table).
const PRESSURE: usize = 2;
/// The position of the particle count among the values of a sample.
const NPART: usize = 5;
/// The position of the summed coordination numbers of a Kick run.
const COORDINATION: usize = 6;

/// The block averages of every box.
pub struct Averages {
    /// Per box: energy, virial, pressure, density, volume, particles,
    /// then (Kick) the summed coordination numbers, then (molecular dynamics) kinetic energy and temperature, then the
    /// particles per species of a mixture.
    blocks: Vec<Blocks>,
    /// Whether the run is molecular dynamics (the kinetic energy and
    /// the temperature are averages of it).
    md: bool,
    /// Whether the run has a coordination penalty (a Kick potential).
    coordination: bool,
    mixture: bool,
}

impl Averages {
    /// The block averages of every box of `ens`.
    pub fn new(ens: &Ensemble) -> Averages {
        let mixture = ens.components.len() > 1;
        let coordination = ens.systems[0].coordination.is_some();
        let len = 6
            + usize::from(coordination)
            + if ens.md { 2 } else { 0 }
            + if mixture { ens.components.len() } else { 0 };
        Averages {
            blocks: (0..ens.nbox()).map(|_| Blocks::new(len)).collect(),
            md: ens.md,
            coordination,
            mixture,
        }
    }

    /// Two rows per box, `statistic` `mean` (the average over the stage)
    /// and `std` (its standard error over the blocks): `box`, `energy_K`,
    /// `virial_K`, `pressure_Pa`, `density_kg_per_m3`, `volume_A3`,
    /// `particles`, then (Kick) `coordination` (the summed coordination
    /// numbers over the summed particle counts: the mean per particle,
    /// 0 for a box that stayed empty), then (molecular dynamics) `kinetic_energy_K` and
    /// `temperature_K`, and `particles_<name>` per component of a mixture.
    pub fn table(&self, ens: &Ensemble) -> Table {
        let mut names: Vec<String> = [
            "box",
            "energy_K",
            "virial_K",
            "pressure_Pa",
            "density_kg_per_m3",
            "volume_A3",
            "particles",
        ]
        .map(String::from)
        .into();
        if self.coordination {
            names.push("coordination".to_string());
        }
        if self.md {
            names.extend(["kinetic_energy_K", "temperature_K"].map(String::from));
        }
        if self.mixture {
            names.extend(
                ens.components
                    .iter()
                    .map(|c| format!("particles_{}", c.name)),
            );
        }
        box_statistics_table(&names, &self.blocks, |n, sums| {
            let mut values: Vec<f64> = sums.iter().map(|s| s / n).collect();
            values[PRESSURE] = units::kelvin_per_a3_to_pressure_pa(values[PRESSURE]);
            if self.coordination {
                values[COORDINATION] = if sums[NPART] > 0.0 {
                    sums[COORDINATION] / sums[NPART]
                } else {
                    0.0
                };
            }
            values
        })
    }
}

impl Sampler for Averages {
    /// Add the current state of every box, weighted by the CFC sample
    /// weight.
    fn sample(&mut self, ens: &mut Ensemble) {
        let weight = ens.sample_weight();
        for (sys, blocks) in ens.systems.iter().zip(&mut self.blocks) {
            let mut values = vec![
                sys.etotal,
                sys.virial(),
                ens.pressure(sys),
                sys.density(),
                sys.box_.volume(),
                sys.npart() as f64,
            ];
            if self.coordination {
                values.push(sys.mean_coordination() * sys.npart() as f64);
            }
            if ens.md {
                values.extend([sys.kinetic_energy(), sys.temperature()]);
            }
            if self.mixture {
                values.extend((0..ens.components.len()).map(|s| sys.npart_of_species(s) as f64));
            }
            blocks.add_weighted(&values, weight);
        }
    }

    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("averages", self.table(ens))]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{argon, ensemble, lj, xenon};

    #[test]
    fn the_table_holds_the_mean_and_its_error_of_every_box() {
        let mut ens = ensemble(&[lj()], &[&[4], &[2]], 8.0, 2.0, 1);
        let mut a = Averages::new(&ens);
        for _ in 0..10 {
            a.sample(&mut ens);
        }
        let t = a.table(&ens);
        assert_eq!(
            t.names,
            [
                "box",
                "energy_K",
                "virial_K",
                "pressure_Pa",
                "density_kg_per_m3",
                "volume_A3",
                "particles"
            ]
        );
        // Per box a mean row and a std row.
        let labels = &t.labels.as_ref().unwrap().1;
        assert_eq!(
            (t.labels.as_ref().unwrap().0.as_str(), labels.as_slice()),
            (
                "statistic",
                ["mean", "std", "mean", "std"].map(String::from).as_slice()
            )
        );
        assert_eq!(t.columns[0], [1.0, 1.0, 2.0, 2.0]);
        assert!((t.columns[1][0] - ens.systems[0].etotal).abs() < 1e-12);
        assert!((t.columns[2][0] - ens.systems[0].virial()).abs() < 1e-12);
        let p = units::kelvin_per_a3_to_pressure_pa(ens.systems[1].pressure(ens.beta));
        assert!((t.columns[3][2] - p).abs() < 1e-9 * p.abs());
        let density = [4.0 / 512.0, 2.0 / 512.0].map(units::amu_per_a3_to_kg_per_m3);
        assert_eq!((t.columns[4][0], t.columns[4][2]), (density[0], density[1]));
        assert_eq!((t.columns[5][0], t.columns[5][2]), (512.0, 512.0));
        assert_eq!((t.columns[6][0], t.columns[6][2]), (4.0, 2.0));
        // An unchanging state has no spread over its blocks.
        for column in &t.columns[1..] {
            assert!(column[1].abs() < 1e-9 * column[0].abs().max(1.0));
            assert!(column[3].abs() < 1e-9 * column[2].abs().max(1.0));
        }
    }

    #[test]
    fn mixtures_add_the_count_of_every_species() {
        let mut ens = ensemble(&[argon(), xenon()], &[&[3, 1]], 20.0, 200.0, 1);
        let mut a = Averages::new(&ens);
        a.sample(&mut ens);
        let t = a.table(&ens);
        assert_eq!(&t.names[7..], ["particles_Ar", "particles_Xe"]);
        assert_eq!((t.columns[7][0], t.columns[8][0]), (3.0, 1.0));
    }

    #[test]
    fn kick_runs_average_the_coordination_per_particle() {
        use crate::system::testing::kick_morse;
        let mut ens = ensemble(&[kick_morse(300.0)], &[&[4], &[0]], 18.0, 300.0, 1);
        let mut a = Averages::new(&ens);
        for i in 0..ens.systems[0].npart() {
            ens.systems[0].particles.get_mut(i).set_cn_old(1.0);
        }
        a.sample(&mut ens);
        ens.systems[0].particles.truncate(2);
        for i in 0..ens.systems[0].npart() {
            ens.systems[0].particles.get_mut(i).set_cn_old(0.5);
        }
        a.sample(&mut ens);
        let t = a.table(&ens);
        assert_eq!(t.names[7], "coordination");
        // Weighted by the particles: (4 * 1 + 2 * 0.5) / (4 + 2).
        assert!((t.columns[7][0] - 5.0 / 6.0).abs() < 1e-12);
        assert_eq!(t.columns[7][2], 0.0, "an empty box");
    }

    #[test]
    fn a_dilute_gas_follows_the_virial_expansion() {
        // To second order in the density `rho` the gas has `beta P / rho
        // = 1 + B2 rho + B3 rho^2`, and from the free energy `beta A_ex /
        // N = B2 rho + B3 rho^2 / 2` the excess energy `U / N = rho dB2 /
        // dbeta + rho^2 / 2 dB3 / dbeta` (McQuarrie, Ch. 12), all over
        // the code's own pair energy: Lennard-Jones truncated and shifted
        // at 2.5 sigma, so the pressure route has no impulsive term at the
        // cut-off. Reduced units: T* = 2, rho* = 0.04, 200 particles, NVT
        // translations. Each particle of the canonical box has `N - 1`
        // partners, so the pair density is `rho (N - 1) / N`. The
        // tolerances are about three standard errors of the run (B2 rho
        // alone misses the pressure by 10%).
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
        let beta = 1.0 / temp;
        let (b2, b3) = virial_coefficients(&u, beta, 2.5);
        let db = 1e-4 * beta;
        let (b2p, b3p) = virial_coefficients(&u, beta + db, 2.5);
        let (b2m, b3m) = virial_coefficients(&u, beta - db, 2.5);
        let pairs = rho * (npart - 1) as f64 / npart as f64;
        let energy_exact =
            pairs * (b2p - b2m) / (2.0 * db) + pairs * pairs / 2.0 * (b3p - b3m) / (2.0 * db);
        let compress_exact = b2 * pairs + b3 * pairs * pairs;

        let box_len = (npart as f64 / rho).cbrt();
        let mut ens = ensemble(&[lj()], &[&[npart]], box_len, temp, 5);
        jitter(&mut ens, &mut Mt::new(2), box_len);
        ens.systems[0].translation.max_step = 2.0;
        let (mut energy, mut compress, mut samples) = (0.0, 0.0, 0.0);
        for cycle in 0..6_000 {
            for _ in 0..npart {
                ens.translation();
            }
            if cycle >= 500 {
                let sys = &ens.systems[0];
                energy += sys.etotal / npart as f64;
                compress += ens.beta * sys.pressure(ens.beta) / rho - 1.0;
                samples += 1.0;
            }
        }
        let (energy, compress) = (energy / samples, compress / samples);
        assert!(
            (energy / energy_exact - 1.0).abs() < 0.015,
            "U/N {energy} vs {energy_exact}"
        );
        assert!(
            (compress / compress_exact - 1.0).abs() < 0.08,
            "Z - 1 {compress} vs {compress_exact}"
        );
    }
}
