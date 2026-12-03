//! Molecular dynamics: the NVE velocity-Verlet time step
//! (`nve_verlet.rs`) - the forces from `crate::energy::forces`, the
//! neighbor lists tracking the drift of every particle - the SVR
//! thermostat that turns it into NVT (`nvt_svr.rs`) and the kinetic
//! quantities of a box (`kinetic.rs`). A molecular dynamics run takes
//! one time step per cycle; the hybrid MC move takes `1..=N` of them
//! per trial.
//!
//! The rigid two-site molecules (a core and a patch at a fixed
//! distance) have their own path beside the point particles: their
//! state (`molecules.rs`) and their constrained time step (RATTLE,
//! `rattle.rs`), with the site forces from a force pass the caller
//! supplies; `kinetic.rs` and `nvt_svr.rs` serve them too.

pub mod kinetic;
#[cfg(test)]
pub(crate) mod molecule_testing;
pub mod molecules;
pub mod nve_verlet;
pub mod nvt_svr;
pub mod rattle;

pub use molecules::{MoleculeStore, SiteForces, SiteModel};
pub use rattle::RattleStep;
