//! Monte Carlo in the NpT, NVT, muVT, and Gibbs ensembles: a Rust port of
//! the FORTRAN code in `FORTRAN_SMIT_VLUGT/`. The modules are grouped by concern;
//! each file header names the FORTRAN source it ports. The only
//! deliberate difference is the random number generator, which uses
//! MT19937 from the `rand_mt` crate through the `rand` crate (the FORTRAN
//! code uses its own `randomnumber.f` / `ran_uniform.f`).
//!
//! | Module        | Concern                                              |
//! |---------------|------------------------------------------------------|
//! | `simulation`  | the driver: setup, cycle loop, report, initial configuration |
//! | `input`       | reading and validating `input.json`                  |
//! | `system`      | the simulation state: Ensemble, System, Particle, ... |
//! | `potentials`  | the pair potentials (Lennard-Jones, Wang-Frenkel)    |
//! | `coordination`| the coordination penalty of the Kick potentials      |
//! | `energy`      | epart, etot: full scans and the list/grid probes     |
//! | `neighbors`   | building and maintaining the Verlet list, cell grid  |
//! | `moves`       | the trial moves, their acceptance rules, Metropolis  |
//! | `sampling`    | ensemble averages, Widom mu, g(r)                    |
//! | `io`          | coordinate files, CSV/HDF5 tables                    |
//! | `random`      | random integers and uniform draws (MT19937)          |
//! | `units`       | the unit system and reduced units                    |

// Exact float comparisons are the norm in the tests (bit-identical checks,
// reference values); in src/ each deliberate site carries a local `#[allow]`.
#![cfg_attr(test, allow(clippy::float_cmp))]
// The README (usage, outputs, units, testing, benchmarking) and the input
// reference INPUT.md (generated from input.schema.json) land on the
// rustdoc landing page too, so `cargo doc` + a local static server of
// target/doc gives the same front page as crates.io / docs.rs: the
// prose docs next to the API reference.
#![doc = include_str!("../README.md")]
#![doc = include_str!("../INPUT.md")]

pub mod coordination;
pub mod energy;
pub mod input;
pub mod io;
pub mod moves;
pub mod neighbors;
pub mod potentials;
pub mod random;
pub mod sampling;
pub mod simulation;
pub mod system;
pub mod units;
