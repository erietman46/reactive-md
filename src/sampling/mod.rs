//! The observables sampled during a run: the ensemble averages with the
//! Widom chemical potential (`averages.rs`, FORTRAN `sample.f`) and the
//! radial distribution function (`radial.rs`, FORTRAN `sample_radial.f`).

pub mod averages;
pub mod radial;

pub use averages::Sampler;
pub use radial::RadialSampler;
