//! The sampling methods. Every one has the same shape: `new(&Ensemble)`
//! at the start of the production cycles, `sample(&mut self, &mut
//! Ensemble)` once every `SampleFrequency` cycles, and `table(&self,
//! &Ensemble)` at the end - one row per box (averages, Widom) or per bin
//! (histograms), written as `<name>.csv` and the `<name>` group of
//! `output.h5`.
//!
//! | Sampler            | Input switch            | Table               | FORTRAN |
//! |--------------------|-------------------------|---------------------|---------|
//! | [`Averages`]       | always                  | `averages`          | `sample.f` |
//! | [`Widom`]          | `WriteWidom`            | `widom`             | `sample.f` |
//! | [`Radial`]         | `WriteRadial`, `WriteRadialLong` | `radial`, `radial_long` | `sample_radial.f` |
//! | [`DensityHistogram`] | `WriteDensityHistogram` | `density_histogram` | `sample.f` |

pub mod averages;
pub mod density_histogram;
pub mod radial;
pub mod widom;

pub use averages::Averages;
pub use density_histogram::DensityHistogram;
pub use radial::{Radial, RadialRange};
pub use widom::Widom;

use crate::input::SimulationInput;
use crate::io::table::Table;
use crate::system::Ensemble;

/// The samplers of a run: the averages and every `Write...` switched on.
pub struct Samplers {
    averages: Averages,
    widom: Option<Widom>,
    radial: Option<Radial>,
    radial_long: Option<Radial>,
    density_histogram: Option<DensityHistogram>,
}

impl Samplers {
    pub fn new(input: &SimulationInput, ens: &Ensemble) -> Samplers {
        Samplers {
            averages: Averages::new(ens),
            widom: input.write_widom.then(|| Widom::new(ens)),
            radial: input
                .write_radial
                .then(|| Radial::new(ens, RadialRange::Cutoff)),
            radial_long: input
                .write_radial_long
                .then(|| Radial::new(ens, RadialRange::HalfBox)),
            density_histogram: input
                .write_density_histogram
                .then(|| DensityHistogram::new(ens)),
        }
    }

    pub fn sample(&mut self, ens: &mut Ensemble) {
        self.averages.sample(ens);
        if let Some(s) = &mut self.widom {
            s.sample(ens);
        }
        if let Some(s) = &mut self.radial {
            s.sample(ens);
        }
        if let Some(s) = &mut self.radial_long {
            s.sample(ens);
        }
        if let Some(s) = &mut self.density_histogram {
            s.sample(ens);
        }
    }

    /// The tables, named as their files.
    pub fn tables(&self, ens: &Ensemble) -> Vec<(&'static str, Table)> {
        let mut tables = vec![("averages", self.averages.table(ens))];
        if let Some(s) = &self.widom {
            tables.push(("widom", s.table(ens)));
        }
        if let Some(s) = &self.radial {
            tables.push(("radial", s.table(ens)));
        }
        if let Some(s) = &self.radial_long {
            tables.push(("radial_long", s.table(ens)));
        }
        if let Some(s) = &self.density_histogram {
            tables.push(("density_histogram", s.table(ens)));
        }
        tables
    }
}
