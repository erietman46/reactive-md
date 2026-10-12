//! Port of the averages of `FORTRAN_SMIT_VLUGT/Source/sample.f`: the mean
//! energy, virial, pressure, density, volume and particle counts of
//! every box.

use crate::io::table::Table;
use crate::system::Ensemble;
use crate::units;

/// The quantities summed per box (internal units).
const ENERGY: usize = 0;
const VIRIAL: usize = 1;
const PRESSURE: usize = 2;
const DENSITY: usize = 3;
const VOLUME: usize = 4;
const NPART: usize = 5;
const KINETIC: usize = 6;
const TEMPERATURE: usize = 7;

/// The running sums of the averages.
pub struct Averages {
    samples: f64,
    /// Per box: energy, virial, pressure, density, volume, particles,
    /// kinetic energy and temperature (the last two molecular dynamics).
    sums: Vec<[f64; 8]>,
    /// Whether the run is molecular dynamics (the kinetic energy and
    /// the temperature are averages of it).
    md: bool,
    /// Per box and species: particles.
    species: Vec<Vec<f64>>,
}

impl Averages {
    pub fn new(ens: &Ensemble) -> Averages {
        Averages {
            samples: 0.0,
            sums: vec![[0.0; 8]; ens.nbox()],
            md: ens.md,
            species: vec![vec![0.0; ens.components.len()]; ens.nbox()],
        }
    }

    pub fn sample(&mut self, ens: &mut Ensemble) {
        self.samples += 1.0;
        for (sys, (sums, species)) in ens
            .systems
            .iter()
            .zip(self.sums.iter_mut().zip(&mut self.species))
        {
            sums[ENERGY] += sys.etotal;
            sums[VIRIAL] += sys.virial();
            sums[PRESSURE] += if ens.md {
                sys.md_pressure()
            } else {
                sys.pressure(ens.beta)
            };
            sums[DENSITY] += sys.density();
            sums[VOLUME] += sys.box_.volume();
            sums[NPART] += sys.npart() as f64;
            if ens.md {
                sums[KINETIC] += sys.ekin();
                sums[TEMPERATURE] += sys.temperature();
            }
            for (s, sum) in species.iter_mut().enumerate() {
                *sum += sys.npart_of_species(s) as f64;
            }
        }
    }

    /// One row per box: `box`, `energy_K`, `virial_K`, `pressure_Pa`,
    /// `density_kg_per_m3`, `volume_A3`, `npart`, then (molecular
    /// dynamics) `kinetic_energy_K` and `temperature_K`, and
    /// `npart_<name>` per component of a mixture.
    pub fn table(&self, ens: &Ensemble) -> Table {
        let mixture = ens.components.len() > 1;
        let mut names: Vec<String> = [
            "box",
            "energy_K",
            "virial_K",
            "pressure_Pa",
            "density_kg_per_m3",
            "volume_A3",
            "npart",
        ]
        .iter()
        .map(ToString::to_string)
        .collect();
        if self.md {
            names.extend(
                ["kinetic_energy_K", "temperature_K"]
                    .iter()
                    .map(ToString::to_string),
            );
        }
        if mixture {
            names.extend(ens.components.iter().map(|c| format!("npart_{}", c.name)));
        }
        let mut table = Table::new(&names, &["box"]);
        let n = self.samples.max(1.0);
        for (b, (sums, species)) in self.sums.iter().zip(&self.species).enumerate() {
            let mut row = vec![
                (b + 1) as f64,
                sums[ENERGY] / n,
                sums[VIRIAL] / n,
                units::kelvin_per_a3_to_pressure_pa(sums[PRESSURE] / n),
                sums[DENSITY] / n,
                sums[VOLUME] / n,
                sums[NPART] / n,
            ];
            if self.md {
                row.push(sums[KINETIC] / n);
                row.push(sums[TEMPERATURE] / n);
            }
            if mixture {
                row.extend(species.iter().map(|s| s / n));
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
    fn the_table_holds_the_mean_of_every_box() {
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
                "npart"
            ]
        );
        assert_eq!(t.columns[0], [1.0, 2.0]);
        assert!((t.columns[1][0] - ens.systems[0].etotal).abs() < 1e-12);
        assert!((t.columns[2][0] - ens.systems[0].virial()).abs() < 1e-12);
        let p = units::kelvin_per_a3_to_pressure_pa(ens.systems[1].pressure(ens.beta));
        assert!((t.columns[3][1] - p).abs() < 1e-9 * p.abs());
        assert_eq!(
            t.columns[4],
            [4.0 / 512.0, 2.0 / 512.0].map(units::amu_per_a3_to_kg_per_m3)
        );
        assert_eq!(t.columns[5], [512.0, 512.0]);
        assert_eq!(t.columns[6], [4.0, 2.0]);
    }

    #[test]
    fn mixtures_add_the_count_of_every_species() {
        let mut ens = ensemble(&[argon(), xenon()], &[&[3, 1]], 20.0, 200.0, 1);
        let mut a = Averages::new(&ens);
        a.sample(&mut ens);
        let t = a.table(&ens);
        assert_eq!(&t.names[7..], ["npart_Ar", "npart_Xe"]);
        assert_eq!((t.columns[7][0], t.columns[8][0]), (3.0, 1.0));
    }
}
