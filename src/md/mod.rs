//! Molecular dynamics: the NVE velocity-Verlet integrator
//! (`verlet.rs`) - one time step per cycle, the forces from
//! `crate::energy::forces`, the neighbor lists tracking the drift of
//! every particle.

pub mod verlet;
