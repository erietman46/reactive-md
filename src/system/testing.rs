//! The test fixtures of the unit tests, the integration tests and the
//! benchmarks: components, ensembles on a lattice, and the checks of the
//! running state.

use super::{Component, Ensemble, fixed_distance2};
use crate::coordination::{CoordinationPenalty, PenaltyGate, SwitchVariable};
use crate::neighbors::WalkMode;
use crate::potentials::{ForceField, Kick, KickBond, WangFrenkel};
use rand::RngExt;
use rand_mt::Mt;

/// A path `mc_<pid>_<name>` in the temporary directory, removed (a file
/// or a directory) when dropped, also when the test fails.
pub struct TempPath(String);

impl TempPath {
    /// The path of `name`, without the leftover of an earlier run.
    pub fn new(name: &str) -> TempPath {
        let path = std::env::temp_dir().join(format!("mc_{}_{name}", std::process::id()));
        let path = TempPath(path.to_string_lossy().into_owned());
        path.remove();
        path
    }

    /// The path `name` inside this one (a directory).
    pub fn join(&self, name: &str) -> std::path::PathBuf {
        std::path::Path::new(&self.0).join(name)
    }

    fn remove(&self) {
        let _ = std::fs::remove_file(&self.0);
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

impl std::ops::Deref for TempPath {
    type Target = str;
    fn deref(&self) -> &str {
        &self.0
    }
}

impl AsRef<std::path::Path> for TempPath {
    fn as_ref(&self) -> &std::path::Path {
        std::path::Path::new(&self.0)
    }
}

impl Drop for TempPath {
    fn drop(&mut self) {
        self.remove();
    }
}

/// Merge `patch` into `value`: objects key by key, arrays element by
/// element, everything else replaced.
pub fn merge(value: &mut serde_json::Value, patch: &serde_json::Value) {
    match (value, patch) {
        (serde_json::Value::Object(v), serde_json::Value::Object(p)) => {
            for (k, x) in p {
                merge(v.entry(k.clone()).or_insert(serde_json::Value::Null), x);
            }
        }
        (serde_json::Value::Array(v), serde_json::Value::Array(p)) => {
            for (i, x) in p.iter().enumerate() {
                if i < v.len() {
                    merge(&mut v[i], x);
                } else {
                    v.push(x.clone());
                }
            }
        }
        (v, p) => *v = p.clone(),
    }
}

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
/// sigma, coordination strength 3 kt, switch from 1.8 A to 2.8 A; the
/// tanh gate and the switch in r.
///
/// # Panics
///
/// If the parameters make no valid Kick potential.
pub fn kick(bond: KickBond, kt: f64, cutoff_ratio: f64) -> Component {
    kick_with(bond, kt, cutoff_ratio, PenaltyGate::Tanh, SwitchVariable::R)
}

/// [`kick`] with the coordination penalty's `gate` and `switch_variable`.
///
/// # Panics
///
/// If the parameters make no valid Kick potential.
pub fn kick_with(
    bond: KickBond,
    kt: f64,
    cutoff_ratio: f64,
    gate: PenaltyGate,
    switch_variable: SwitchVariable,
) -> Component {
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
            gate,
            switch_variable,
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

/// KickQuintic with the smoothstep gate and the switch in r^2 (no square
/// root anywhere), otherwise [`kick`] with a short dispersion tail.
pub fn kick_quintic(kt: f64) -> Component {
    kick_with(
        KickBond::Quintic,
        kt,
        1.2,
        PenaltyGate::Smoothstep,
        SwitchVariable::R2,
    )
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
        ("KickQuintic", kick_quintic(300.0), 300.0),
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

/// Assert `|a - b| <= tol (1 + |b|)`: relative to `b` for large values,
/// absolute near zero.
///
/// # Panics
///
/// When the values differ by more.
#[track_caller]
pub fn assert_close(a: f64, b: f64, tol: f64, what: &str) {
    assert!(
        (a - b).abs() <= tol * (1.0 + b.abs()),
        "{what}: {a} vs {b} (tolerance {tol})"
    );
}

/// Detailed balance of a move on the simplest interacting system: two
/// particles of `component` in a periodic cubic box of edge `box_len` at
/// temperature `temp`. Their minimum-image distance `r` is distributed
/// as `P(r) ~ r^2 exp(-beta U(r))` (`U` the full energy of the pair: the
/// pair potential plus any coordination penalty), so the fraction of the
/// samples with `r < far` that lie below `near` is the ratio of the
/// integrals of `r^2 exp(-beta U(r))` over `[0, near]` and `[0, far]`,
/// taken here over the code's own energies. `prepare` sets the move up
/// (its weight and step), `step` makes one trial; `steps` trials are
/// sampled after 10 000 discarded ones.
///
/// # Panics
///
/// When the sampled fraction lies more than 0.02 from the exact one.
pub fn assert_pair_distribution(
    component: &Component,
    box_len: f64,
    temp: f64,
    (near, far): (f64, f64),
    steps: usize,
    prepare: impl FnOnce(&mut Ensemble),
    mut step: impl FnMut(&mut Ensemble),
) {
    let mut pair = ensemble(std::slice::from_ref(component), &[&[2]], box_len, temp, 1);
    let mut weight = |r: f64| {
        let sys = &mut pair.systems[0];
        sys.particles.get_mut(0).set_position([0.5, 0.5, 0.5]);
        sys.particles.get_mut(1).set_position([0.5 + r, 0.5, 0.5]);
        sys.invalidate_neighbor_list();
        r * r * (-pair.beta * sys.energy_full_scan().1).exp()
    };
    let exact =
        midpoint_integral(&mut weight, 0.0, near) / midpoint_integral(&mut weight, 0.0, far);
    assert!(exact > 0.05 && exact < 0.95, "{exact}");

    let mut s = ensemble(std::slice::from_ref(component), &[&[2]], box_len, temp, 7);
    prepare(&mut s);
    let (mut inside, mut total) = (0.0, 0.0);
    for trial in 0..10_000 + steps {
        step(&mut s);
        if trial >= 10_000 {
            let p = &s.systems[0].particles;
            let r = fixed_distance2(p.get(0).fixed(), p.get(1).fixed(), p.spacing()).sqrt();
            if r < far {
                total += 1.0;
                if r < near {
                    inside += 1.0;
                }
            }
        }
    }
    assert!(
        (inside / total - exact).abs() < 0.02,
        "{}: sampled {} exact {exact}",
        component.name,
        inside / total
    );
}

/// The second and third virial coefficients `(B2, B3)` of the pair
/// energy `u` (zero beyond `rc`) at `beta`, from the Mayer function
/// `f = exp(-beta u) - 1`: `B2 = -2 pi int f r^2 dr` and, in bipolar
/// coordinates, `B3 = -(8 pi^2 / 3) int int int f(r) f(s) f(t) r s t`
/// over the triangles `|r - s| <= t <= r + s` (McQuarrie, Statistical
/// Mechanics, Ch. 12). The `t` integral is a cumulative sum of `f t`
/// on a fine grid, read off by linear interpolation.
pub fn virial_coefficients(u: &dyn Fn(f64) -> f64, beta: f64, rc: f64) -> (f64, f64) {
    use std::f64::consts::PI;
    let f = |r: f64| (-beta * u(r)).exp() - 1.0;
    let fine: usize = 20_000;
    let hf = rc / fine as f64;
    let mut cumulative = vec![0.0; fine + 1];
    for k in 0..fine {
        let t = (k as f64 + 0.5) * hf;
        cumulative[k + 1] = cumulative[k] + f(t) * t * hf;
    }
    let ft = |t: f64| {
        let x = (t.min(rc) / hf).min(fine as f64 - 1e-9);
        let k = x as usize;
        cumulative[k] + (x - k as f64) * (cumulative[k + 1] - cumulative[k])
    };
    let n: usize = 500;
    let h = rc / n as f64;
    let grid: Vec<(f64, f64)> = (0..n)
        .map(|k| {
            let r = (k as f64 + 0.5) * h;
            (r, f(r) * r)
        })
        .collect();
    let b2 = -2.0 * PI * grid.iter().map(|&(r, fr)| fr * r).sum::<f64>() * h;
    let mut triple = 0.0;
    for &(r, fr) in &grid {
        for &(s, fs) in &grid {
            triple += fr * fs * (ft(r + s) - ft((r - s).abs()));
        }
    }
    (b2, -(8.0 * PI * PI / 3.0) * triple * h * h)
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
            // The trial count must be an exact copy, so compare the bits.
            assert_eq!(
                p.cn_new().to_bits(),
                p.cn_old().to_bits(),
                "{what}: a trial count was left over"
            );
        }
        assert!(sys.cn_touched.is_empty(), "{what}: trial counts left over");
        // The coordination virial against that of the committed counts
        // (checked above): kept by the force passes of molecular
        // dynamics; Monte Carlo moves leave it to the observed cycles
        // (`Ensemble::refresh_coordination_virials`).
        if sys.md_skin.is_some() {
            let w = sys.coordination_virial();
            assert!(
                (sys.vcoord - w).abs() < tol * (1.0 + w.abs()),
                "{what}, box {b}: running coordination virial {} vs {w}",
                sys.vcoord
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::virial_coefficients;

    #[test]
    fn the_third_virial_coefficient_of_hard_spheres() {
        // f = -1 inside sigma: B2 = 2 pi sigma^3 / 3, B3 = 5 pi^2 sigma^6 / 18.
        let hard = |r: f64| if r < 1.0 { f64::INFINITY } else { 0.0 };
        let (b2, b3) = virial_coefficients(&hard, 1.0, 1.0);
        let pi = std::f64::consts::PI;
        assert!((b2 / (2.0 * pi / 3.0) - 1.0).abs() < 1e-4, "{b2}");
        assert!((b3 / (5.0 * pi * pi / 18.0) - 1.0).abs() < 1e-3, "{b3}");
    }
}
