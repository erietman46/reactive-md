//! Shared workload builders for the benchmarks and the integration tests
//! (`tests/memory.rs`, `tests/performance.rs` include this file with
//! `#[path]`): argon at liquid density, as in `examples/*.json`.

// Every user takes a subset of the builders.
#![allow(dead_code)]

use mc::potentials::ForceField;
use mc::system::{Component, Ensemble, Particle};

/// The first `npart` points of a simple cubic lattice in a box of edge
/// `box_len` (Angstrom).
pub fn lattice(npart: usize, box_len: f64) -> Vec<[f64; 3]> {
    let n = (npart as f64).cbrt().ceil() as usize;
    let step = box_len / n as f64;
    let mut positions = Vec::new();
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                if positions.len() < npart {
                    positions.push([
                        (ix as f64 + 0.5) * step,
                        (iy as f64 + 0.5) * step,
                        (iz as f64 + 0.5) * step,
                    ]);
                }
            }
        }
    }
    positions
}

/// An argon-like ensemble (as in `examples/*.json`) with `nper_box`
/// particles on a lattice in each of its `nbox` boxes. The box edge
/// scales with the particle count so the density stays that of
/// `examples/nvt.json` (256 particles in 23.4 A).
pub fn argon_ensemble(nbox: usize, nper_box: usize) -> Ensemble {
    argon_ensemble_in(23.4 * (nper_box as f64 / 256.0).cbrt(), nbox, nper_box)
}

/// An argon-like ensemble with `nper_box` particles on a lattice in each
/// of its `nbox` cubic boxes of edge `box_len`.
pub fn argon_ensemble_in(box_len: f64, nbox: usize, nper_box: usize) -> Ensemble {
    let component = Component {
        name: "Ar".to_string(),
        mass: 39.948,
        force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
    };
    let lengths: Vec<f64> = (0..nbox).map(|_| box_len).collect();
    let mut ens = Ensemble::new(&lengths, 87.3, 42, std::slice::from_ref(&component));
    for sys in &mut ens.systems {
        for position in lattice(nper_box, box_len) {
            sys.add_particle(Particle::new(
                "Ar",
                position,
                component.force_field.clone(),
                0,
            ));
        }
    }
    ens
}
