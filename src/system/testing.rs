//! The test fixtures of the unit tests, the integration tests and the
//! benchmarks: components, ensembles on a lattice, and the checks of the
//! running state.

use super::{Component, Ensemble};
use crate::coordination::CoordinationPenalty;
use crate::neighbors::WalkMode;
use crate::potentials::{ForceField, Kick, KickBond, WangFrenkel};
use rand::RngExt;
use rand_mt::Mt;

/// The first `npart` points of a simple cubic lattice in a box of edge
/// `box_len`.
pub fn lattice(npart: usize, box_len: f64) -> Vec<[f64; 3]> {
    let n = (npart as f64).cbrt().ceil() as usize;
    let step = box_len / n as f64;
    let at = |i: usize| (i as f64 + 0.5) * step;
    (0..n * n * n)
        .take(npart)
        .map(|k| [at(k / (n * n)), at(k / n % n), at(k % n)])
        .collect()
}

/// A component `name` of mass `mass` amu with `force_field`.
pub fn component(name: &str, mass: f64, force_field: ForceField) -> Component {
    Component {
        name: name.to_string(),
        mass,
        force_field,
    }
}

/// The Lennard-Jones fluid of the FORTRAN code: unit mass, epsilon and
/// sigma, cut-off 2.5.
pub fn lj() -> Component {
    component("LJ", 1.0, ForceField::default())
}

/// Argon with the Wang-Frenkel potential (cut-off 6 A).
pub fn wf_argon() -> Component {
    component("WF", 39.948, ForceField::wang_frenkel(119.8, 3.405, 6.0))
}

/// `dU/dr` at `r` of the pair energy `energy(r^2)`: the central
/// difference with step `1e-6 r`.
pub fn du_dr(energy: impl Fn(f64) -> f64, r: f64) -> f64 {
    let h = 1e-6 * r;
    (energy((r + h) * (r + h)) - energy((r - h) * (r - h))) / (2.0 * h)
}

/// Argon (as in `examples/`).
pub fn argon() -> Component {
    component("Ar", 39.948, ForceField::lennard_jones(119.8, 3.405, 8.5))
}

/// `c` (Lennard-Jones) truncated with the tail corrections.
///
/// # Panics
///
/// If `c` is not Lennard-Jones.
pub fn with_tail(mut c: Component) -> Component {
    let ForceField::LennardJones(lj) = &mut c.force_field else {
        panic!("tail corrections need Lennard-Jones")
    };
    lj.tail = true;
    c
}

/// A xenon-like partner of [`argon`] for mixtures.
pub fn xenon() -> Component {
    component("Xe", 131.29, ForceField::lennard_jones(229.0, 4.1, 8.5))
}

/// A Kick component with energies of the order of `kt` (bonds form and
/// break at temperature `kt`): bond well 2 kt at 1.7 A, barrier 0.7 kt at
/// 2.6 A, dispersion well 0.2 kt at 3.5 A with cut-off `cutoff_ratio`
/// sigma, coordination strength 3 kt, switch from 1.8 A to 2.8 A.
///
/// # Panics
///
/// If the parameters make no valid Kick potential.
pub fn kick(bond: KickBond, kt: f64, cutoff_ratio: f64) -> Component {
    let kick = Kick::new(
        bond,
        1.7,
        2.0 * kt,
        2.6,
        0.7 * kt,
        None,
        WangFrenkel::with_minimum_at(0.2 * kt, 3.5, cutoff_ratio),
        CoordinationPenalty {
            strength: 3.0 * kt,
            switch_cutoff: 2.8,
            switch_width: 1.0,
            penalty_width: 0.05,
        },
    )
    .expect("a valid Kick potential");
    component("K", 46.0, ForceField::Kick(Box::new(kick)))
}

/// [`kick`] with a Morse bond and a short dispersion tail (cut-off 3.98 A).
pub fn kick_morse(kt: f64) -> Component {
    kick(KickBond::Morse { beta: 2.5 }, kt, 1.2)
}

/// [`kick`] with a Wang-Frenkel bond and a short dispersion tail.
pub fn kick_wf(kt: f64) -> Component {
    kick(KickBond::WangFrenkel { cutoff_ratio: 2.0 }, kt, 1.2)
}

/// Every potential with a short cut-off (at most 6 A) and a temperature
/// where its moves are accepted and rejected: `(name, component,
/// temperature)`.
pub fn all_potentials() -> Vec<(&'static str, Component, f64)> {
    vec![
        (
            "LennardJones",
            component("LJ", 39.948, ForceField::lennard_jones(119.8, 3.405, 6.0)),
            150.0,
        ),
        ("WangFrenkel", wf_argon(), 150.0),
        ("KickMorse", kick_morse(300.0), 300.0),
        ("KickWF", kick_wf(300.0), 300.0),
    ]
}

/// An ensemble of cubic boxes of edge `box_len` at temperature `temp`
/// and RNG `seed`: `counts[b][s]` particles of species `s` on one lattice
/// in box `b`, the running energy started from full scans.
pub fn ensemble(
    components: &[Component],
    counts: &[&[usize]],
    box_len: f64,
    temp: f64,
    seed: u32,
) -> Ensemble {
    let mut ens = Ensemble::new(&vec![[box_len; 3]; counts.len()], temp, seed, components);
    for (b, per_species) in counts.iter().enumerate() {
        let mut sites = lattice(per_species.iter().sum(), box_len).into_iter();
        for (species, &n) in per_species.iter().enumerate() {
            for position in sites.by_ref().take(n) {
                let particle = ens.components[species].make_particle(position, species);
                ens.systems[b].add_particle(particle);
            }
        }
        ens.systems[b].reset_energy();
    }
    ens
}

/// The liquid-argon box edge of `npart` particles (256 in 23.4 A, as in
/// `examples/nvt.json`).
pub fn liquid_box(npart: usize) -> f64 {
    23.4 * (npart as f64 / 256.0).cbrt()
}

/// Move every position of box 1 by up to `amp / 2` per axis.
pub fn jitter(ens: &mut Ensemble, rng: &mut Mt, amp: f64) {
    let bl = ens.systems[0].box_.length();
    for i in 0..ens.systems[0].npart() {
        let mut p = ens.systems[0].particles.get_mut(i);
        let mut x = p.position();
        for (c, bl) in x.iter_mut().zip(bl) {
            *c = (*c + (rng.random::<f64>() - 0.5) * amp).rem_euclid(bl);
        }
        p.set_position(x);
    }
    ens.systems[0].invalidate_neighbor_list();
    ens.systems[0].reset_energy();
}

/// The integral of `f` over `[a, b]` by the midpoint rule.
pub fn midpoint_integral(f: &mut dyn FnMut(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 6000;
    let h = (b - a) / f64::from(n);
    (0..n).map(|i| f(a + (f64::from(i) + 0.5) * h)).sum::<f64>() * h
}

/// Check the running state of every box against full recomputations:
/// energy and virial to the relative tolerance `tol`, and the
/// coordination counts with no trial count left over.
///
/// # Panics
///
/// On the first mismatch.
pub fn check_running_state(ens: &Ensemble, tol: f64, what: &str) {
    for sys in &ens.systems {
        let (v, e) = sys.energy_full_scan();
        let b = sys.id;
        assert!(
            (sys.etotal - e).abs() < tol * (1.0 + e.abs()),
            "{what}, box {b}: running energy {} vs full {e}",
            sys.etotal
        );
        assert!(
            (sys.vtotal - v).abs() < tol * (1.0 + v.abs()),
            "{what}, box {b}: running virial {} vs full {v}",
            sys.vtotal
        );
        let counts = sys.coordination_counts(WalkMode::FullScan, 1.0);
        for (i, (p, n)) in sys.particles.iter().zip(&counts).enumerate() {
            assert!(
                (p.cn_old() - n).abs() < 1e-9,
                "{what}, box {b}: particle {i} n {} vs {n}",
                p.cn_old()
            );
            assert_eq!(
                p.cn_new(),
                p.cn_old(),
                "{what}: a trial count was left over"
            );
        }
        assert!(sys.cn_touched.is_empty(), "{what}: trial counts left over");
    }
}
