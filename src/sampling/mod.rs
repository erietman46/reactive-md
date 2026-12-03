//! The sampling methods. The ones in this module apply to every run,
//! Monte Carlo and molecular dynamics alike, since they only look at the
//! configuration; [`mc`] holds those of Monte Carlo runs only, [`nemd`]
//! and [`emd`] the non-equilibrium and equilibrium molecular dynamics
//! methods, [`clusters`] the bonded clusters of any potential, [`kick`]
//! the monomer and dimer samplers of the Kick potentials. Every sampler is built at the start of its stage and is a
//! [`Sampler`]: `sample` once every `Frequency` cycles of its stage (its
//! block of `Sampling`, default every cycle), `tables` at the end - a
//! `mean` and a `std` row per box (averages, Widom: the block averages
//! of [`blocks`]), one row per bin (histograms) or one per time lag
//! (diffusion, velocity autocorrelation, viscosity, thermal
//! conductivity). The equilibration and the production
//! each sample on their own, written as `<name>.equilibration.csv` and
//! `<name>.production.csv` (the `<stage>/<name>` groups of `output.h5`).
//!
//! | Sampler            | `Sampling` block | Table               | FORTRAN |
//! |--------------------|------------------|---------------------|---------|
//! | [`Averages`]       | always, `Averages` | `averages`        | `sample.f` |
//! | [`Widom`]          | `Widom`          | `widom`             | `sample.f` |
//! | [`Radial`]         | `Radial`, `RadialLong` | `radial`, `radial_long` | `sample_radial.f` |
//! | [`DensityHistogram`] | `DensityHistogram` | `density_histogram` | `sample.f` |
//! | [`Diffusion`]      | `Diffusion` (`OrderNBlocks`, `OrderNBlockElements`) | `diffusion` | OCTP `fix ordern` |
//! | [`VelocityAutocorrelation`] | `VelocityAutocorrelation` (`MaxLag`, `OriginInterval`) | `velocity_autocorrelation` | |
//! | [`Viscosity`]      | `Viscosity` (`OrderNBlocks`, `OrderNBlockElements`) | `viscosity` | RASPA |
//! | [`ThermalConductivity`] | `ThermalConductivity` (`OrderNBlocks`, `OrderNBlockElements`) | `thermal_conductivity` | |
//! | [`KickStates`]     | `KickStates` (Kick potentials) | `kick_states` | lionanalysis |
//! | [`Clusters`]       | `Clusters`       | `clusters`, `cluster_bond_lengths` | lionanalysis |
//!
//! [`nemd`] is reverse non-equilibrium molecular dynamics (`Nemd`): it
//! drives a flux through the box in every time step and samples the
//! profile it builds - the `nemd_profile` and `nemd` tables, the shear
//! viscosity or the thermal conductivity.

pub mod averages;
pub mod blocks;
pub mod clusters;
pub mod emd;
pub mod kick;
pub mod mc;
pub mod nemd;
pub mod radial;
pub mod widom;

pub use averages::Averages;
pub use clusters::Clusters;
pub use emd::{Diffusion, ThermalConductivity, VelocityAutocorrelation, Viscosity};
pub use kick::KickStates;
pub use mc::DensityHistogram;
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
    /// The warnings about the stage's results, printed at the end of the
    /// run (none by default).
    fn warnings(&self) -> Vec<String> {
        Vec::new()
    }
}

/// A sampler, its frequency in the cycles of its stage and the number
/// of times it sampled (the samplers of [`Samplers`], and the clusters
/// sampler of a run of rigid molecules).
pub(crate) struct Every<T> {
    sampler: T,
    frequency: usize,
    samples: usize,
}

impl<T> Every<T> {
    pub(crate) fn new(sampler: T, frequency: usize) -> Every<T> {
        Every {
            sampler,
            frequency,
            samples: 0,
        }
    }

    /// Whether the sampler samples at cycle `cycle` of its stage.
    pub(crate) fn is_due(&self, cycle: usize) -> bool {
        cycle.is_multiple_of(self.frequency)
    }

    /// The sampler when it samples at cycle `cycle` of its stage,
    /// counting the sample.
    pub(crate) fn due(&mut self, cycle: usize) -> Option<&mut T> {
        self.is_due(cycle).then(|| {
            self.samples += 1;
            &mut self.sampler
        })
    }

    /// The sampler when it sampled at least once (a run stopped early
    /// can end a stage before a sampler's first sample).
    pub(crate) fn sampled(&self) -> Option<&T> {
        (self.samples > 0).then_some(&self.sampler)
    }
}

/// The samplers of a stage: the averages and every `Sampling` block
/// present, each only when the stage reaches its frequency (a sampler that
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
    /// On a sampler of time correlations without the
    /// `MolecularDynamics` block (validation rejects it).
    pub fn new(input: &SimulationInput, ens: &Ensemble, stage: Stage, cycles: usize) -> Samplers {
        let mut samplers: Vec<Every<Box<dyn Sampler>>> = Vec::new();
        let sampling = &input.sampling;
        // The time step of the stage; validation keeps the time
        // correlations to molecular dynamics.
        let dt = || stage.time_step(input.md());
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
        if let Some(diffusion) = sampling.diffusion {
            add(Some(diffusion.frequency), &|| {
                Box::new(Diffusion::new(
                    ens,
                    diffusion.order_n_blocks,
                    diffusion.order_n_block_elements,
                    dt() * diffusion.frequency as f64,
                ))
            });
        }
        if let Some(vacf) = sampling.velocity_autocorrelation {
            add(Some(vacf.frequency), &|| {
                Box::new(VelocityAutocorrelation::new(
                    ens,
                    vacf.max_lag,
                    vacf.origin_interval,
                    dt() * vacf.frequency as f64,
                ))
            });
        }
        if let Some(viscosity) = sampling.viscosity {
            add(Some(viscosity.frequency), &|| {
                Box::new(Viscosity::new(
                    ens.systems[0].box_.volume(),
                    viscosity.order_n_blocks,
                    viscosity.order_n_block_elements,
                    dt() * viscosity.frequency as f64,
                ))
            });
        }
        if let Some(conductivity) = sampling.thermal_conductivity {
            add(Some(conductivity.frequency), &|| {
                Box::new(ThermalConductivity::new(
                    ens.systems[0].box_.volume(),
                    conductivity.order_n_blocks,
                    conductivity.order_n_block_elements,
                    dt() * conductivity.frequency as f64,
                ))
            });
        }
        if let Some(states) = &sampling.kick_states {
            add(Some(states.frequency), &|| {
                let interval = states
                    .time_correlations()
                    .then(|| dt() * states.frequency as f64);
                Box::new(KickStates::new(ens, states, interval))
            });
        }
        if let Some(clusters) = &sampling.clusters {
            add(Some(clusters.frequency), &|| {
                let interval = clusters
                    .time_correlations()
                    .then(|| dt() * clusters.frequency as f64);
                Box::new(Clusters::new(ens, clusters, interval))
            });
        }
        Samplers { stage, samplers }
    }

    /// Whether a sampler samples at cycle `cycle` (1-based) of the stage.
    pub fn due(&self, cycle: usize) -> bool {
        self.samplers.iter().any(|every| every.is_due(cycle))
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

    /// The warnings of the samplers that sampled, each after its stage
    /// path.
    pub fn warnings(&self) -> Vec<String> {
        self.samplers
            .iter()
            .filter_map(Every::sampled)
            .flat_map(|s| s.warnings())
            .map(|w| format!("{}: {w}", self.stage.name()))
            .collect()
    }

    /// The tables of the samplers that sampled, by path `<stage>/<name>`.
    pub fn tables(&self, ens: &Ensemble) -> Vec<(String, Table)> {
        self.samplers
            .iter()
            .filter_map(Every::sampled)
            .flat_map(|s| s.tables(ens))
            .map(|(name, table)| (self.stage.path(name), table))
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
