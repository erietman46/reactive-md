//! Test fixtures shared by the unit tests of the whole crate: small
//! ensembles on a simple cubic lattice.

use super::{Component, Ensemble, Particle};
use crate::potentials::ForceField;
use rand::RngExt;
use rand_mt::Mt;

/// The first `npart` points of a simple cubic lattice in a box of
/// edge `box_len`.
fn lattice(npart: usize, box_len: f64) -> Vec<[f64; 3]> {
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

/// A single-box ensemble with `npart` particles on a simple cubic
/// lattice, box of edge `box_len`, temperature `temp`, RNG `seed`.
pub fn test_ensemble(npart: usize, box_len: f64, temp: f64, seed: u32) -> Ensemble {
    let mut e = Ensemble::new(&[box_len], temp, seed, &[Component::new("LJ")]);
    for position in lattice(npart, box_len) {
        let particle = e.components[0].make_particle(position, 0);
        e.systems[0].add_particle(particle);
    }
    e
}

/// A two-box (Gibbs) ensemble with `n0` particles in box 0 and `n1`
/// particles in box 1, both boxes of edge `box_len`, temperature
/// `temp`, RNG `seed`.
pub fn test_gibbs_ensemble(
    n0: usize,
    n1: usize,
    box_len: f64,
    temp: f64,
    seed: u32,
) -> Ensemble {
    let mut e = Ensemble::new(&[box_len, box_len], temp, seed, &[Component::new("LJ")]);
    for position in lattice(n0, box_len) {
        let particle = e.components[0].make_particle(position, 0);
        e.systems[0].add_particle(particle);
    }
    for position in lattice(n1, box_len) {
        let particle = e.components[0].make_particle(position, 0);
        e.systems[1].add_particle(particle);
    }
    e
}

/// A two-species (argon/xenon-like LJ) ensemble with `per_box[b]`
/// giving the (Ar, Xe) counts in box `b`: the mixture test setup.
pub fn test_mixture_ensemble(
    per_box: &[(usize, usize)],
    box_len: f64,
    temp: f64,
    seed: u32,
) -> Ensemble {
    let ar = Component {
        name: "Ar".to_string(),
        mass: 39.948,
        force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
    };
    let xe = Component {
        name: "Xe".to_string(),
        mass: 131.29,
        force_field: ForceField::lennard_jones(229.0, 4.1, 8.5),
    };
    let lengths: Vec<f64> = (0..per_box.len()).map(|_| box_len).collect();
    let mut e = Ensemble::new(&lengths, temp, seed, &[ar, xe]);
    for (b, &(nar, nxe)) in per_box.iter().enumerate() {
        // Both species share one lattice: the first `nar` points are
        // argon, the next `nxe` xenon (no overlapping pairs).
        let positions = lattice(nar + nxe, box_len);
        for (species, count) in [(0usize, nar), (1usize, nxe)] {
            for &position in &positions[if species == 0 { 0 } else { nar }..][..count] {
                let particle = e.components[species].make_particle(position, species);
                e.systems[b].add_particle(particle);
            }
        }
    }
    e
}

/// The liquid-argon box edge of `npart` particles at the density of
/// `examples/nvt.json` (256 particles in 23.4 A).
pub fn liquid_box(npart: usize) -> f64 {
    23.4 * (npart as f64 / 256.0).cbrt()
}

/// An argon-like ensemble (as in `examples/*.json`) with `npart`
/// particles on a lattice in a cubic box of edge `box_len`.
pub fn argon(npart: usize, box_len: f64) -> Ensemble {
    let component = Component {
        name: "Ar".to_string(),
        mass: 39.948,
        force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
    };
    let mut ens = Ensemble::new(&[box_len], 87.3, 42, &[component.clone()]);
    let n = (npart as f64).cbrt().ceil() as usize;
    let step = box_len / n as f64;
    let mut i = 0;
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                if i < npart {
                    let position = [
                        (ix as f64 + 0.5) * step,
                        (iy as f64 + 0.5) * step,
                        (iz as f64 + 0.5) * step,
                    ];
                    ens.systems[0]
                        .add_particle(Particle::new("Ar", position, component.force_field, 0));
                    i += 1;
                }
            }
        }
    }
    ens
}

/// Jitter every position with the given seeded RNG (positions stay
/// inside the box).
pub fn jitter(ens: &mut Ensemble, rng: &mut Mt, amp: f64) {
    let bl = ens.systems[0].box_.length();
    for p in &mut ens.systems[0].particles {
        for c in &mut p.position {
            *c = (*c + (rng.random::<f64>() - 0.5) * amp).rem_euclid(bl);
        }
    }
}
