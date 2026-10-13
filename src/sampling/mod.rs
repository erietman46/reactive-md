//! The sampling methods. The ones in this module apply to every run,
//! Monte Carlo and molecular dynamics alike, since they only look at the
//! configuration; [`mc`] holds those of Monte Carlo runs only, [`nemd`]
//! and [`emd`] the non-equilibrium and equilibrium molecular dynamics
//! methods. Every sampler has the same shape: `new(&Ensemble)`
//! at the start of the run, `sample(&mut self, &mut Ensemble)` once
//! every `<Name>Frequency` cycles of its stage (default every cycle),
//! and `table(&self, &Ensemble)` at the end - a `mean` and a `std` row
//! per box (averages, Widom: the block averages of [`blocks`]) or one
//! row per bin (histograms). The equilibration and the production
//! each sample on their own, written as `<name>.equilibration.csv` and
//! `<name>.production.csv` (the `<stage>/<name>` groups of `output.h5`).
//!
//! | Sampler            | Input switch, frequency | Table               | FORTRAN |
//! |--------------------|-------------------------|---------------------|---------|
//! | [`Averages`]       | always, `AveragesFrequency` | `averages`      | `sample.f` |
//! | [`Widom`]          | `WriteWidom`, `WidomFrequency` | `widom`      | `sample.f` |
//! | [`Radial`]         | `WriteRadial`, `RadialFrequency`; `WriteRadialLong`, `RadialLongFrequency` | `radial`, `radial_long` | `sample_radial.f` |
//! | [`mc::DensityHistogram`] | `WriteDensityHistogram`, `DensityHistogramFrequency` | `density_histogram` | `sample.f` |
//! | [`mc::CfcSampler`] | a `CFC` block, `AveragesFrequency` | `lambda`, `cfc` | Brick `write_lambda_properties.f` |
//! | [`emd::Diffusion`] | `WriteDiffusion`, `DiffusionFrequency` (`OrderNBlocks`, `OrderNBlockElements`) | `diffusion` | OCTP `fix ordern` |
//!
//! [`nemd`] is reverse non-equilibrium molecular dynamics (`Nemd`): it
//! drives a flux through the box in every time step and samples the
//! profile it builds - the `nemd_profile` and `nemd` tables, the shear
//! viscosity or the thermal conductivity.

pub mod averages;
pub mod blocks;
pub mod emd;
pub mod mc;
pub mod nemd;
pub mod radial;
pub mod widom;

pub use averages::Averages;
pub use mc::{CfcSampler, DensityHistogram};
pub use radial::{Radial, RadialRange};
pub use widom::Widom;

use crate::input::SimulationInput;
use crate::io::table::Table;
use crate::system::Ensemble;

/// A sampler, its frequency in the cycles of its stage and the number
/// of times it sampled.
struct Every<T> {
    sampler: T,
    frequency: usize,
    samples: usize,
}

impl<T> Every<T> {
    fn new(sampler: T, frequency: usize) -> Every<T> {
        Every {
            sampler,
            frequency,
            samples: 0,
        }
    }

    /// The sampler when it samples at cycle `cycle` of its stage,
    /// counting the sample.
    fn due(&mut self, cycle: usize) -> Option<&mut T> {
        cycle.is_multiple_of(self.frequency).then(|| {
            self.samples += 1;
            &mut self.sampler
        })
    }

    /// The sampler when it sampled at least once (a run stopped early
    /// can end a stage before a sampler's first sample).
    fn sampled(&self) -> Option<&T> {
        (self.samples > 0).then_some(&self.sampler)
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
    cfc: Option<Every<CfcSampler>>,
    diffusion: Option<Every<emd::Diffusion>>,
}

impl Samplers {
    /// The samplers of `stage` (`equilibration` or `production`), a
    /// stage of `cycles` cycles (molecular dynamics: of the stage's time
    /// step).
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
            cfc: on(!ens.fractionals.is_empty(), input.averages_frequency)
                .then(|| Every::new(CfcSampler::new(ens), input.averages_frequency)),
            diffusion: on(input.write_diffusion, input.diffusion_frequency).then(|| {
                let dt_prod = input.time_step.unwrap_or_default();
                let dt = if stage == "equilibration" {
                    input.equilibration_time_step.unwrap_or(dt_prod)
                } else {
                    dt_prod
                };
                Every::new(
                    emd::Diffusion::new(
                        ens,
                        input.order_n_blocks,
                        input.order_n_block_elements,
                        dt * input.diffusion_frequency as f64,
                    ),
                    input.diffusion_frequency,
                )
            }),
        }
    }

    /// Sample with every sampler due at cycle `cycle` (1-based) of the
    /// stage.
    pub fn sample(&mut self, ens: &mut Ensemble, cycle: usize) {
        if let Some(s) = self.averages.as_mut().and_then(|s| s.due(cycle)) {
            s.sample(ens);
        }
        if let Some(s) = self.widom.as_mut().and_then(|s| s.due(cycle)) {
            s.sample(ens);
        }
        if let Some(s) = self.radial.as_mut().and_then(|s| s.due(cycle)) {
            s.sample(ens);
        }
        if let Some(s) = self.radial_long.as_mut().and_then(|s| s.due(cycle)) {
            s.sample(ens);
        }
        if let Some(s) = self.density_histogram.as_mut().and_then(|s| s.due(cycle)) {
            s.sample(ens);
        }
        if let Some(s) = self.cfc.as_mut().and_then(|s| s.due(cycle)) {
            s.sample(ens);
        }
        if let Some(s) = self.diffusion.as_mut().and_then(|s| s.due(cycle)) {
            s.sample(ens);
        }
    }

    /// The tables of the samplers that sampled, by path `<stage>/<name>`.
    pub fn tables(&self, ens: &Ensemble) -> Vec<(String, Table)> {
        let mut tables = Vec::new();
        if let Some(s) = self.averages.as_ref().and_then(Every::sampled) {
            tables.push(("averages", s.table(ens)));
        }
        if let Some(s) = self.widom.as_ref().and_then(Every::sampled) {
            tables.push(("widom", s.table(ens)));
        }
        if let Some(s) = self.radial.as_ref().and_then(Every::sampled) {
            tables.push(("radial", s.table(ens)));
        }
        if let Some(s) = self.radial_long.as_ref().and_then(Every::sampled) {
            tables.push(("radial_long", s.table(ens)));
        }
        if let Some(s) = self.density_histogram.as_ref().and_then(Every::sampled) {
            tables.push(("density_histogram", s.table(ens)));
        }
        if let Some(s) = self.cfc.as_ref().and_then(Every::sampled) {
            tables.extend(s.tables(ens));
        }
        if let Some(s) = self.diffusion.as_ref().and_then(Every::sampled) {
            tables.push(("diffusion", s.table()));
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
        let mut every = Every::new((), 3);
        assert!(
            every.sampled().is_none(),
            "no table before the first sample"
        );
        let due: Vec<usize> = (1..=10).filter(|&c| every.due(c).is_some()).collect();
        assert_eq!(due, [3, 6, 9]);
        assert_eq!(every.samples, 3);
        assert!(every.sampled().is_some());
        let mut always = Every::new((), 1);
        assert!((1..=10).all(|c| always.due(c).is_some()));
    }
}
