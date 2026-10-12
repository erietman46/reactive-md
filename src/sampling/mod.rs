//! The sampling methods. Every one has the same shape: `new(&Ensemble)`
//! at the start of the run, `sample(&mut self, &mut Ensemble)` once
//! every `<Name>Frequency` cycles of its stage (default every cycle),
//! and `table(&self, &Ensemble)` at the end - one row per box (averages,
//! Widom) or per bin (histograms). The equilibration and the production
//! each sample on their own, written as `<name>.equilibration.csv` and
//! `<name>.production.csv` (the `<stage>/<name>` groups of `output.h5`).
//!
//! | Sampler            | Input switch, frequency | Table               | FORTRAN |
//! |--------------------|-------------------------|---------------------|---------|
//! | [`Averages`]       | always, `AveragesFrequency` | `averages`      | `sample.f` |
//! | [`Widom`]          | `WriteWidom`, `WidomFrequency` | `widom`      | `sample.f` |
//! | [`Radial`]         | `WriteRadial`, `RadialFrequency`; `WriteRadialLong`, `RadialLongFrequency` | `radial`, `radial_long` | `sample_radial.f` |
//! | [`DensityHistogram`] | `WriteDensityHistogram`, `DensityHistogramFrequency` | `density_histogram` | `sample.f` |
//!
//! [`nemd`] is reverse non-equilibrium molecular dynamics (`Nemd`): it
//! drives a flux through the box in every time step and samples the
//! profile it builds - the `nemd_profile` and `nemd` tables, the shear
//! viscosity or the thermal conductivity.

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

/// A sampler and its frequency in the cycles of its stage.
struct Every<T> {
    sampler: T,
    frequency: usize,
}

impl<T> Every<T> {
    fn new(sampler: T, frequency: usize) -> Every<T> {
        Every { sampler, frequency }
    }

    /// Whether the sampler samples at cycle `cycle` of its stage.
    fn due(&self, cycle: usize) -> bool {
        cycle.is_multiple_of(self.frequency)
    }
}

/// The samplers of a stage: the averages and every `Write...` switched
/// on, each only when the stage reaches its frequency (a sampler that
/// would never sample writes no table).
pub struct Samplers {
    stage: &'static str,
    averages: Option<Every<Averages>>,
    widom: Option<Every<Widom>>,
    radial: Option<Every<Radial>>,
    radial_long: Option<Every<Radial>>,
    density_histogram: Option<Every<DensityHistogram>>,
}

impl Samplers {
    /// The samplers of `stage` (`equilibration` or `production`), a
    /// stage of `cycles` cycles.
    pub fn new(
        input: &SimulationInput,
        ens: &Ensemble,
        stage: &'static str,
        cycles: usize,
    ) -> Samplers {
        let on = |switch: bool, frequency: usize| switch && frequency <= cycles;
        Samplers {
            stage,
            averages: on(true, input.averages_frequency)
                .then(|| Every::new(Averages::new(ens), input.averages_frequency)),
            widom: on(input.write_widom, input.widom_frequency)
                .then(|| Every::new(Widom::new(ens), input.widom_frequency)),
            radial: on(input.write_radial, input.radial_frequency).then(|| {
                Every::new(
                    Radial::new(ens, RadialRange::Cutoff),
                    input.radial_frequency,
                )
            }),
            radial_long: on(input.write_radial_long, input.radial_long_frequency).then(|| {
                Every::new(
                    Radial::new(ens, RadialRange::HalfBox),
                    input.radial_long_frequency,
                )
            }),
            density_histogram: on(
                input.write_density_histogram,
                input.density_histogram_frequency,
            )
            .then(|| {
                Every::new(
                    DensityHistogram::new(ens),
                    input.density_histogram_frequency,
                )
            }),
        }
    }

    /// Sample with every sampler due at cycle `cycle` (1-based) of the
    /// stage.
    pub fn sample(&mut self, ens: &mut Ensemble, cycle: usize) {
        if let Some(s) = self.averages.as_mut().filter(|s| s.due(cycle)) {
            s.sampler.sample(ens);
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

    /// The tables, by path `<stage>/<name>`.
    pub fn tables(&self, ens: &Ensemble) -> Vec<(String, Table)> {
        let mut tables = Vec::new();
        if let Some(s) = &self.averages {
            tables.push(("averages", s.sampler.table(ens)));
        }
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
            .into_iter()
            .map(|(name, table)| (format!("{}/{name}", self.stage), table))
            .collect()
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
