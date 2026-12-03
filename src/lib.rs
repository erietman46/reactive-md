//! Monte Carlo in the NVT, NPT and Gibbs ensembles
//! and NVE and NVT molecular dynamics: a Rust port of the FORTRAN code of
//! Smit and Vlugt (each file header names the FORTRAN source it ports; the
//! sources left the repository in November 2026, see docs/development.md), with the
//! MT19937 random numbers of `rand_mt` by default (`RandomGenerator`).
//!
//! | Module         | Concern                                                    |
//! |----------------|------------------------------------------------------------|
//! | `simulation`   | the run: setup, cycles, report; the initial configuration; the run of rigid molecules |
//! | `input`        | `input.json`: the keys, the validation, the settings       |
//! | `system`       | the state: Ensemble, System, Particle; the test fixtures   |
//! | `potentials`   | the pair potentials and their kernels                      |
//! | `coordination` | the coordination penalty of the Kick potentials            |
//! | `neighbors`    | the Verlet lists, the cell grid and every pair walk        |
//! | `energy`       | the energies of one particle and of a box, the forces (MD) |
//! | `md`           | molecular dynamics: the NVE velocity-Verlet step, the SVR thermostat (NVT), the kinetic quantities; the rigid two-site molecules, their RATTLE step, their anchor force pass and their pressures |
//! | `moves`        | the trial moves (with the hybrid MC/MD move), the Metropolis test |
//! | `sampling`     | the averages, Widom and radial histograms; `mc`: density histograms; `emd`: the order-n diffusion MSDs and shear viscosity; `nemd`: reverse NEMD (Müller-Plathe viscosity and thermal conductivity, eHEX and eHEX/a); `kick`: the Kick monomer and dimer samplers |
//! | `io`           | coordinate files, tables, the output files, the restart from `output.h5` |
//! | `random`       | random integers, uniform and Gaussian draws                |
//! | `units`        | the unit system and its conversions                        |

#![forbid(unsafe_code)]
// Exact float comparisons are the norm in the tests; in src/ each
// deliberate site carries a local `#[allow]`.
#![cfg_attr(test, allow(clippy::float_cmp))]
// The README is the front page of `cargo doc`.
#![doc = include_str!("../README.md")]

pub mod coordination;
pub mod energy;
pub mod input;
pub mod io;
pub mod md;
pub mod moves;
pub mod neighbors;
pub mod potentials;
pub mod random;
pub mod sampling;
pub mod simulation;
pub mod system;
pub mod units;
