//! Reduced-unit molecular dynamics and Monte Carlo of the single-bond
//! patchy Lennard-Jones monomers with the C2 double-well bond, for the
//! reactive-transport research pipeline (`pipeline/`).
//!
//! Units: `sigma_0 = epsilon_0 = m = k_B = 1`, `tau = sigma_0 (m /
//! epsilon_0)^(1/2)`. A monomer is two point sites of mass `m/2`: A (the
//! Lennard-Jones centre) and B (the dummy site of the patch) at the
//! constrained distance 1 (moment of inertia 1/4). The dynamics uses only
//! Cartesian site positions, velocities, forces and constraint forces:
//! velocity Verlet with exact RATTLE ([`integrator`]); there is no separate
//! orientation or rotational integrator.
//!
//! | module | content |
//! |---|---|
//! | [`potential`] | the pair energy and the four site forces |
//! | [`state`] | site positions and velocities in a periodic box |
//! | [`neighbors`] | the Verlet list of A sites (cell list) |
//! | [`forces`] | the force pass, virials, per-pair records |
//! | [`integrator`] | velocity Verlet + RATTLE, Langevin preparation, constraint forces |
//! | [`observables`] | pressure tensors (site and molecular), energy currents |
//! | [`analysis`] | bonds, clusters, g(R), angular and homogeneity diagnostics |
//! | [`kinetics`] | committed events, barrier crossings, intermittent bond correlation |
//! | [`correlate`] | multiple-tau, order-n MSD, VACF (restartable) |
//! | [`output`] | binary series, atomic JSON checkpoints |
//! | [`config`] | the run configuration |
//! | [`run`] | the MD driver |
//! | [`mc`] | the Monte Carlo driver (with AVBMC) |
//! | [`timestep`] | the time-step validation scan |

// Numeric kernels index several arrays with one loop variable, the force
// step takes the whole simulation context, and physics names (`ma`/`mb`,
// `r1`/`r2`) are deliberately alike; panics are internal invariants
// (`expect` on values the same function just produced).
#![allow(
    clippy::needless_range_loop,
    clippy::similar_names,
    clippy::too_many_arguments,
    clippy::missing_panics_doc
)]

pub mod analysis;
pub mod config;
pub mod correlate;
pub mod forces;
pub mod integrator;
pub mod kinetics;
pub mod mc;
pub mod neighbors;
pub mod observables;
pub mod output;
pub mod potential;
pub mod run;
pub mod state;
pub mod timestep;

#[cfg(test)]
mod tests;
