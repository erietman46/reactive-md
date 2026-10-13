//! The samplers of Monte Carlo runs only: they need a configuration
//! the molecular dynamics of this code does not produce.
//!
//! - [`DensityHistogram`]: the density of every box, which only the
//!   volume moves of NPT and Gibbs change;
//! - [`LambdaProperties`]: the lambda histograms and the reweighted averages
//!   of the fractional groups of the CFC moves.

pub mod cfc;
pub mod density_histogram;

pub use cfc::LambdaProperties;
pub use density_histogram::DensityHistogram;
