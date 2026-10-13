//! The energies and the forces: one particle (`epart.rs`), a whole box
//! (`etot.rs`) and the forces of a whole box (`forces.rs`, molecular
//! dynamics), all pair kernels over the walks of `crate::neighbors`;
//! `fractional.rs` the scaled interactions of the CFC fractional
//! molecules.

pub mod epart;
pub mod etot;
pub mod forces;
pub mod fractional;
