//! The observables sampled during a run: the ensemble averages with the
//! Widom chemical potential (`averages.rs`, FORTRAN `sample.f`) and the
//! radial distribution function (FORTRAN `sample_radial.f`) in two
//! ranges, both opt-in input options: `radial.rs` the cut-off range
//! (`WriteRadial`, valid in every ensemble - the cut-off does not depend
//! on the box - served by the Verlet list / cell grid), `radial_long.rs`
//! the full range up to half the box (`WriteRadialLong`, the fixed-box
//! ensembles only).

pub mod averages;
pub mod radial;
pub mod radial_long;

pub use averages::Sampler;
pub use radial::RadialSampler;
pub use radial_long::RadialLongSampler;
