//! The sampling methods. The ones in this module apply to every run,
//! Monte Carlo and molecular dynamics alike, since they only look at the
//! configuration; [`mc`] holds those of Monte Carlo runs only, [`nemd`]
//! and [`emd`] the non-equilibrium and equilibrium molecular dynamics
//! methods. Every sampler is built at the start of its stage and is a
//! [`Sampler`]: `sample` once every `Frequency` cycles of its stage (its
//! block of `Sampling`, default every cycle), `tables` at the end - a
//! `mean` and a `std` row per box (averages, Widom: the block averages
//! of [`blocks`]), one row per bin (histograms) or one per time lag
//! (diffusion). The equilibration and the production
//! each sample on their own, written as `<name>.equilibration.csv` and
//! `<name>.production.csv` (the `<stage>/<name>` groups of `output.h5`).
//!
//! | Sampler            | `Sampling` block | Table               | FORTRAN |
//! |--------------------|------------------|---------------------|---------|
//! | [`Averages`]       | always, `Averages` | `averages`        | `sample.f` |
//! | [`Widom`]          | `Widom`          | `widom`             | `sample.f` |
//! | [`Radial`]         | `Radial`, `RadialLong` | `radial`, `radial_long` | `sample_radial.f` |
//! | [`DensityHistogram`] | `DensityHistogram` | `density_histogram` | `sample.f` |
//! | [`LambdaProperties`] | a `CFC` block, at the `Averages` frequency | `lambda`, `cfc` | Brick `write_lambda_properties.f` |
//! | [`Diffusion`]      | `Diffusion` (`OrderNBlocks`, `OrderNBlockElements`) | `diffusion` | OCTP `fix ordern` |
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
pub use emd::Diffusion;
pub use mc::{DensityHistogram, LambdaProperties};
pub use radial::{Radial, RadialRange};
pub use widom::Widom;

use crate::input::SimulationInput;
use crate::io::table::Table;
use crate::simulation::Stage;
use crate::system::Ensemble;

/// A sampler of a stage.
pub trait Sampler {
    /// Sample the current state.
    fn sample(&mut self, ens: &mut Ensemble);
    /// The tables `(name, table)` at the end of the stage.
    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)>;
}

impl Sampler for Averages {
    fn sample(&mut self, ens: &mut Ensemble) {
        Averages::sample(self, ens);
    }
    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("averages", self.table(ens))]
    }
}

impl Sampler for Widom {
    fn sample(&mut self, ens: &mut Ensemble) {
        Widom::sample(self, ens);
    }
    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("widom", self.table(ens))]
    }
}

impl Sampler for Radial {
    fn sample(&mut self, ens: &mut Ensemble) {
        Radial::sample(self, ens);
    }
    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        let name = match self.range() {
            RadialRange::Cutoff => "radial",
            RadialRange::HalfBox => "radial_long",
        };
        vec![(name, self.table(ens))]
    }
}

impl Sampler for DensityHistogram {
    fn sample(&mut self, ens: &mut Ensemble) {
        DensityHistogram::sample(self, ens);
    }
    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("density_histogram", self.table(ens))]
    }
}

impl Sampler for LambdaProperties {
    fn sample(&mut self, ens: &mut Ensemble) {
        LambdaProperties::sample(self, ens);
    }
    fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        LambdaProperties::tables(self, ens).into()
    }
}

impl Sampler for Diffusion {
    fn sample(&mut self, ens: &mut Ensemble) {
        Diffusion::sample(self, ens);
    }
    fn tables(&self, _ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("diffusion", self.table())]
    }
}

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
/// would never sample writes no table), in a fixed order (the Widom
/// insertions draw random numbers).
pub struct Samplers {
    stage: Stage,
    samplers: Vec<Every<Box<dyn Sampler>>>,
}

impl Samplers {
    /// The samplers of `stage`, a stage of `cycles` cycles (molecular
    /// dynamics: of the stage's time step).
    ///
    /// # Panics
    ///
    /// On a diffusion sampler without the `MolecularDynamics` block
    /// (validation rejects it).
    pub fn new(input: &SimulationInput, ens: &Ensemble, stage: Stage, cycles: usize) -> Samplers {
        let mut samplers: Vec<Every<Box<dyn Sampler>>> = Vec::new();
        let sampling = &input.sampling;
        let mut add = |frequency: Option<usize>, make: &dyn Fn() -> Box<dyn Sampler>| {
            if let Some(frequency) = frequency.filter(|&f| f <= cycles) {
                samplers.push(Every::new(make(), frequency));
            }
        };
        add(Some(sampling.averages.frequency), &|| {
            Box::new(Averages::new(ens))
        });
        add(sampling.widom.map(|w| w.frequency), &|| {
            Box::new(Widom::new(ens))
        });
        add(sampling.radial.map(|r| r.frequency), &|| {
            Box::new(Radial::new(ens, RadialRange::Cutoff))
        });
        add(sampling.radial_long.map(|r| r.frequency), &|| {
            Box::new(Radial::new(ens, RadialRange::HalfBox))
        });
        add(sampling.density_histogram.map(|d| d.frequency), &|| {
            Box::new(DensityHistogram::new(ens))
        });
        add(
            (!ens.fractionals.is_empty()).then_some(sampling.averages.frequency),
            &|| Box::new(LambdaProperties::new(ens)),
        );
        if let Some(diffusion) = sampling.diffusion {
            add(Some(diffusion.frequency), &|| {
                // Validation keeps the diffusion to molecular dynamics.
                let md = input
                    .molecular_dynamics
                    .as_ref()
                    .expect("a molecular dynamics run has its block");
                let dt = match stage {
                    Stage::Equilibration => md.equilibration_dt(),
                    Stage::Production => md.time_step,
                };
                Box::new(Diffusion::new(
                    ens,
                    diffusion.order_n_blocks,
                    diffusion.order_n_block_elements,
                    dt * diffusion.frequency as f64,
                ))
            });
        }
        Samplers { stage, samplers }
    }

    /// Sample with every sampler due at cycle `cycle` (1-based) of the
    /// stage.
    pub fn sample(&mut self, ens: &mut Ensemble, cycle: usize) {
        for every in &mut self.samplers {
            if let Some(s) = every.due(cycle) {
                s.sample(ens);
            }
        }
    }

    /// The tables of the samplers that sampled, by path `<stage>/<name>`.
    pub fn tables(&self, ens: &Ensemble) -> Vec<(String, Table)> {
        self.samplers
            .iter()
            .filter_map(Every::sampled)
            .flat_map(|s| s.tables(ens))
            .map(|(name, table)| (format!("{}/{name}", self.stage.name()), table))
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
