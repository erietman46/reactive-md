//! The energies: one particle against all others (`epart.rs`, FORTRAN
//! `epart.f`) and the whole box (`etot.rs`, FORTRAN `etot.f`). Each file
//! holds the exact full scan (the port of the FORTRAN routine) and the
//! fast versions the hot loops use, which read the neighbor list and the
//! cell grid maintained by `crate::neighbors` - `epart_list`,
//! `epart_cells`, `epart_grid` and `etot_list` - with the tests that
//! check them against the full scans.

pub mod epart;
pub mod etot;
