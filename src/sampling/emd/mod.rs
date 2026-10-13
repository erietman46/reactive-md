//! Equilibrium molecular dynamics sampling: the methods that measure
//! from the time evolution of an unperturbed (NVE or NVT) run.
//!
//! - [`order_n`]: the multiple-window order-n correlator the methods
//!   share;
//! - [`Diffusion`]: the mean squared displacements of self-diffusion
//!   and of the Onsager coefficients (`Sampling.Diffusion`).

pub mod diffusion;
pub mod order_n;

pub use diffusion::Diffusion;
