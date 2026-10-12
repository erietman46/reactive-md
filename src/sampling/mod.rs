//! The sampling methods. Every one has the same shape: `new(&Ensemble)`
//! at the start of the production cycles, `sample(&mut self, &mut
//! Ensemble)` once every `<Name>Frequency` production cycles (default
//! every cycle), and `table(&self, &Ensemble)` at the end - one row per
//! box (averages, Widom) or per bin (histograms), written as
//! `<name>.csv` and the `<name>` group of `output.h5`.
//!
//! | Sampler            | Input switch, frequency | Table               | FORTRAN |
//! |--------------------|-------------------------|---------------------|---------|
//! | [`Averages`]       | always, `AveragesFrequency` | `averages`      | `sample.f` |
//! | [`Widom`]          | `WriteWidom`, `WidomFrequency` | `widom`      | `sample.f` |
//! | [`Radial`]         | `WriteRadial`, `RadialFrequency`; `WriteRadialLong`, `RadialLongFrequency` | `radial`, `radial_long` | `sample_radial.f` |
//! | [`DensityHistogram`] | `WriteDensityHistogram`, `DensityHistogramFrequency` | `density_histogram` | `sample.f` |
//!
//! [`nemd`] is reverse non-equilibrium molecular dynamics (`Nemd`): it
//! drives a flux through the box in every production time step and
//! samples the profile it builds - the `nemd_profile` and `nemd`
//! tables, the shear viscosity or the thermal conductivity.

pub mod averages;
pub mod density_histogram;
pub mod nemd;
pub mod radial;
pub mod widom;

pub use averages::Averages;
pub use density_histogram::DensityHistogram;
pub use radial::{Radial, RadialRange};
pub use widom::Widom;

use crate::input::SimulationInput;
use crate::io::table::Table;
use crate::system::Ensemble;

/// A sampler and its frequency in production cycles.
struct Every<T> {
    sampler: T,
    frequency: usize,
}

impl<T> Every<T> {
    fn new(sampler: T, frequency: usize) -> Every<T> {
        Every { sampler, frequency }
    }

    /// Whether the sampler samples at production cycle `cycle`.
    fn due(&self, cycle: usize) -> bool {
        cycle.is_multiple_of(self.frequency)
    }
}

/// The samplers of a run: the averages and every `Write...` switched on.
pub struct Samplers {
    averages: Every<Averages>,
    widom: Option<Every<Widom>>,
    radial: Option<Every<Radial>>,
    radial_long: Option<Every<Radial>>,
    density_histogram: Option<Every<DensityHistogram>>,
}

impl Samplers {
    pub fn new(input: &SimulationInput, ens: &Ensemble) -> Samplers {
        Samplers {
            averages: Every::new(Averages::new(ens), input.averages_frequency),
            widom: input
                .write_widom
                .then(|| Every::new(Widom::new(ens), input.widom_frequency)),
            radial: input.write_radial.then(|| {
                Every::new(
                    Radial::new(ens, RadialRange::Cutoff),
                    input.radial_frequency,
                )
            }),
            radial_long: input.write_radial_long.then(|| {
                Every::new(
                    Radial::new(ens, RadialRange::HalfBox),
                    input.radial_long_frequency,
                )
            }),
            density_histogram: input.write_density_histogram.then(|| {
                Every::new(
                    DensityHistogram::new(ens),
                    input.density_histogram_frequency,
                )
            }),
        }
    }

    /// Sample with every sampler due at production cycle `cycle`
    /// (1-based); the run calls it in the production cycles only.
    pub fn sample(&mut self, ens: &mut Ensemble, cycle: usize) {
        if self.averages.due(cycle) {
            self.averages.sampler.sample(ens);
        }
        if let Some(s) = self.widom.as_mut().filter(|s| s.due(cycle)) {
            s.sampler.sample(ens);
        }
        if let Some(s) = self.radial.as_mut().filter(|s| s.due(cycle)) {
            s.sampler.sample(ens);
        }
        if let Some(s) = self.radial_long.as_mut().filter(|s| s.due(cycle)) {
            s.sampler.sample(ens);
        }
        if let Some(s) = self.density_histogram.as_mut().filter(|s| s.due(cycle)) {
            s.sampler.sample(ens);
        }
    }

    /// The tables, named as their files.
    pub fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        let mut tables = vec![("averages", self.averages.sampler.table(ens))];
        if let Some(s) = &self.widom {
            tables.push(("widom", s.sampler.table(ens)));
        }
        if let Some(s) = &self.radial {
            tables.push(("radial", s.sampler.table(ens)));
        }
        if let Some(s) = &self.radial_long {
            tables.push(("radial_long", s.sampler.table(ens)));
        }
        if let Some(s) = &self.density_histogram {
            tables.push(("density_histogram", s.sampler.table(ens)));
        }
        tables
    }
}

#[cfg(test)]
mod tests {
    use super::Every;

    #[test]
    fn a_sampler_is_due_every_frequency_production_cycles() {
        let every = Every::new((), 3);
        let due: Vec<usize> = (1..=10).filter(|&c| every.due(c)).collect();
        assert_eq!(due, [3, 6, 9]);
        let always = Every::new((), 1);
        assert!((1..=10).all(|c| always.due(c)));
    }
}
