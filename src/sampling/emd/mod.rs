//! Equilibrium molecular dynamics sampling: the methods that measure
//! from the time evolution of an unperturbed (NVE or NVT) run.
//!
//! - [`order_n`]: the multiple-window order-n correlator the methods
//!   share;
//! - [`Diffusion`]: the mean squared displacements of self-diffusion
//!   and of the Onsager coefficients (`Sampling.Diffusion`);
//! - [`Viscosity`]: the shear viscosity from the Helfand moments of the
//!   pressure tensor (`Sampling.Viscosity`).

pub mod diffusion;
pub mod order_n;
pub mod viscosity;

pub use diffusion::Diffusion;
pub use viscosity::Viscosity;
