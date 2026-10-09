//! Test fixtures shared by the unit tests of the whole crate: small
//! ensembles on a simple cubic lattice.

use super::{Component, Ensemble};
use crate::neighbors::WalkMode;
use crate::potentials::ForceField;
use rand::RngExt;
use rand_mt::Mt;

/// The first `npart` points of a simple cubic lattice in a box of
/// edge `box_len`.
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

/// The pure Lennard-Jones fluid of the FORTRAN code (unit mass, epsilon
/// and sigma; cut-off 2.5).
pub fn lj() -> Component {
    Component {
        name: "LJ".to_string(),
        mass: 1.0,
        force_field: ForceField::default(),
    }
}

/// A single-box ensemble with `npart` particles on a simple cubic
/// lattice, box of edge `box_len`, temperature `temp`, RNG `seed`.
pub fn test_ensemble(npart: usize, box_len: f64, temp: f64, seed: u32) -> Ensemble {
    let mut e = Ensemble::new(&[box_len], temp, seed, &[lj()]);
    for position in lattice(npart, box_len) {
        let particle = e.components[0].make_particle(position, 0);
        e.systems[0].add_particle(particle);
    }
    e
}

/// A two-box (Gibbs) ensemble with `n0` particles in box 0 and `n1`
/// particles in box 1, both boxes of edge `box_len`, temperature
/// `temp`, RNG `seed`.
pub fn test_gibbs_ensemble(n0: usize, n1: usize, box_len: f64, temp: f64, seed: u32) -> Ensemble {
    let mut e = Ensemble::new(&[box_len, box_len], temp, seed, &[lj()]);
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
    let mut ens = Ensemble::new(&[box_len], 87.3, 42, std::slice::from_ref(&component));
    for position in lattice(npart, box_len) {
        ens.systems[0].add_particle(component.make_particle(position, 0));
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

/// A Kick component (KickMorse with the explorer page's geometry; bond
/// well 1.7 A, barrier 2.6 A, dispersion well 3.5 A, but a short
/// dispersion tail: cut-off 3.98 A, so small boxes work) with energies of
/// the order of `kt`, so bonds form and break at temperature `kt`: bond
/// depth 2 kt, barrier 0.7 kt, dispersion depth 0.2 kt, coordination
/// strength 3 kt; the switch runs from 1.8 A to 2.8 A.
pub fn kick_component(kt: f64) -> Component {
    kick_component_ranged(kt, 1.2)
}

/// [`kick_component`] with the dispersion cut-off at `cutoff_ratio`
/// times its sigma (1.2 there: cut-off 3.98 A; 2.5: 7.42 A).
pub fn kick_component_ranged(kt: f64, cutoff_ratio: f64) -> Component {
    use crate::coordination::CoordinationPenalty;
    use crate::potentials::{Kick, KickBond, WangFrenkel};
    let kick = Kick::new(
        KickBond::Morse { beta: 2.5 },
        1.7,
        2.0 * kt,
        2.6,
        0.7 * kt,
        None,
        WangFrenkel::with_minimum_at(3.5, 0.2 * kt, cutoff_ratio),
        CoordinationPenalty {
            lambda: 3.0 * kt,
            cutoff: 2.8,
            width: 1.0,
            delta: 0.05,
        },
    )
    .unwrap();
    Component {
        name: "K".to_string(),
        mass: 46.0,
        force_field: ForceField::Kick(Box::new(kick)),
    }
}

/// An ensemble of [`kick_component`] particles at temperature `temp`:
/// `counts[b]` particles on a lattice in box `b` of edge `box_len`, with
/// the running energy (pair + coordination) and counts initialized.
pub fn test_kick_ensemble(counts: &[usize], box_len: f64, temp: f64, seed: u32) -> Ensemble {
    test_kick_ensemble_of(kick_component(temp), counts, box_len, temp, seed)
}

/// [`test_kick_ensemble`] of the given Kick `component`.
pub fn test_kick_ensemble_of(
    component: Component,
    counts: &[usize],
    box_len: f64,
    temp: f64,
    seed: u32,
) -> Ensemble {
    let lengths: Vec<f64> = counts.iter().map(|_| box_len).collect();
    let mut e = Ensemble::new(&lengths, temp, seed, &[component]);
    for (b, &n) in counts.iter().enumerate() {
        for position in lattice(n, box_len) {
            let particle = e.components[0].make_particle(position, 0);
            e.systems[b].add_particle(particle);
        }
        e.systems[b].reset_energy();
    }
    e
}

/// Check the running energy and virial of every box against a full
/// recomputation (pair energy plus, for a Kick potential, the coordination
/// penalty of a full count), to the relative tolerance `tol`.
pub fn check_running_energy(ens: &Ensemble, tol: f64, what: &str) {
    for sys in &ens.systems {
        let (v, u) = sys.etot(1.0, WalkMode::FullScan);
        let e = u + sys.coordination_energy(&sys.coordination_counts());
        assert!(
            (sys.etotal - e).abs() < tol * (1.0 + e.abs()),
            "{what}, box {}: running energy {} vs full {e}",
            sys.id,
            sys.etotal
        );
        assert!(
            (sys.vtotal - v).abs() < tol * (1.0 + v.abs()),
            "{what}, box {}: running virial {} vs full {v}",
            sys.id,
            sys.vtotal
        );
    }
}

/// Check the running state of every box of a Kick ensemble against a full
/// recomputation: energy and virial, coordination numbers, and no trial
/// counts left over.
pub fn check_kick_running_state(ens: &Ensemble, what: &str) {
    check_running_energy(ens, 1e-7, what);
    for sys in &ens.systems {
        let counts = sys.coordination_counts();
        for (i, (p, n)) in sys.particles.iter().zip(&counts).enumerate() {
            assert!(
                (p.cn_old - n).abs() < 1e-9,
                "{what}, box {}: particle {i} n {} vs {n}",
                sys.id,
                p.cn_old
            );
            assert_eq!(p.cn_new, p.cn_old, "{what}: a trial count was left over");
        }
        assert_eq!(sys.cn_touched, [] as [usize; 0]);
    }
}
