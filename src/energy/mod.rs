//! The energies: one particle against all others (`epart.rs`, FORTRAN
//! `epart.f`) and the whole box (`etot.rs`, FORTRAN `etot.f`). One
//! function per quantity (`System::epart`, `System::etot`), each over
//! the shared walk of `crate::neighbors::walk`: its `WalkMode` flag
//! runs the dynamic level selection (the Verlet list / the cell grid,
//! the hot loops) or forces the exact full scan (the port of the
//! FORTRAN routine, the audit path) - with the tests that check every
//! level against the full scan.

pub mod epart;
pub mod etot;
