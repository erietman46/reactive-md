//! Monte Carlo in the NpT, NVT, muVT, and Gibbs ensembles: a Rust port of
//! the FORTRAN code in `FORTRAN/`. Each module mirrors one FORTRAN source
//! file; the only deliberate difference is the random number generator,
//! which uses MT19937 from the `rand_mt` crate through the `rand` crate
//! (the FORTRAN code uses its own `randomnumber.f` / `ran_uniform.f`).

pub mod system;
pub mod accept;
pub mod selectint;
pub mod epart;
pub mod etot;
pub mod moves;
pub mod swap;
pub mod volume;
pub mod init;
pub mod fortran_io;
pub mod sample;
pub mod sample_radial;
