use super::*;
use rand::RngExt;
use rand_mt::Mt;

/// Four virtual-site positions: centre `i`, centre `j`, anchor `i`,
/// anchor `j`.
type Sites = [[f64; 3]; 4];

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add_scaled(a: [f64; 3], c: f64, b: [f64; 3]) -> [f64; 3] {
    [a[0] + c * b[0], a[1] + c * b[1], a[2] + c * b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    scale(1.0 / norm2(v).sqrt(), v)
}

fn unit_vector(a: usize) -> [f64; 3] {
    let mut e = [0.0; 3];
    e[a] = 1.0;
    e
}

/// The largest magnitude of `values`, at least 1.
fn largest<'a>(values: impl IntoIterator<Item = &'a f64>) -> f64 {
    values.into_iter().fold(1.0, |m, v| m.max(v.abs()))
}

fn assert_all_close(got: &[f64], want: &[f64], tol: f64, what: &str) {
    assert_eq!(got.len(), want.len(), "{what}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() <= tol, "{what}: {got:?} vs {want:?}");
    }
}

const TAILS: [AnchorTail; 3] = [
    AnchorTail::Truncated,
    AnchorTail::Shifted,
    AnchorTail::ShiftedForce,
];

/// A toy model of the generator (`k_BT = epsilon`, D = 4 kT, B = 4 kT),
/// reduced units: the anchor offset is tiny and the on-axis bond
/// minimum sits at 0.05 sigma.
pub(crate) fn toy_reduced() -> KickAnchoredParams {
    KickAnchoredParams {
        sigma: 1.0,
        epsilon: 1.0,
        anchor_offset: 0.000_118_794_947_067_765_28,
        bond_depth: 26.644_910_958_747_445,
        bond_length: 0.050_005_291_627_380_835,
        barrier_length: 0.765_878_765_415_982,
        barrier_energy: 2.501_911_483_306_222_4,
        cutoff: 2.5,
        tail: AnchorTail::ShiftedForce,
    }
}

fn models() -> [(&'static str, KickAnchoredParams); 2] {
    [
        ("NO2", KickAnchoredParams::no2_reduced()),
        ("toy", toy_reduced()),
    ]
}

fn kernel(p: KickAnchoredParams, tail: AnchorTail) -> KickAnchored {
    KickAnchored::new(KickAnchoredParams { tail, ..p }).unwrap()
}

fn sites(k: &KickAnchored, origin: [f64; 3], r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> Sites {
    let r_j = add_scaled(origin, 1.0, r);
    [
        origin,
        r_j,
        add_scaled(origin, k.anchor_offset(), e_i),
        add_scaled(r_j, k.anchor_offset(), e_j),
    ]
}

fn energy_of(k: &KickAnchored, x: &Sites) -> f64 {
    k.energy_sites(sub(x[1], x[0]), sub(x[3], x[2]))
}

fn pair_of(k: &KickAnchored, x: &Sites) -> AnchorPair {
    k.forces_virial_energy_sites(sub(x[1], x[0]), sub(x[3], x[2]))
}

fn site_forces(p: &AnchorPair) -> [[f64; 3]; 4] {
    [
        p.f_core,
        scale(-1.0, p.f_core),
        p.f_patch,
        scale(-1.0, p.f_patch),
    ]
}

/// The facing pair along x at the centre distance `r` (`s = R - 2d`).
fn facing(k: &KickAnchored, r: f64) -> Sites {
    sites(
        k,
        [0.0; 3],
        [r, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
    )
}

/// A pair at the centre distance `r` along x, both rods tilted by
/// `angle` from facing.
fn tilted(k: &KickAnchored, r: f64, angle: f64) -> Sites {
    let (s, c) = angle.sin_cos();
    sites(
        k,
        [0.3, -0.7, 1.1],
        [r, 0.0, 0.0],
        [c, s, 0.0],
        [-c, 0.0, s],
    )
}

/// The named configurations of the force tests, in reduced units: every
/// branch of `U_axis` met by the anchors, the plain-LJ region and the
/// cut-off.
fn configurations(k: &KickAnchored) -> Vec<(String, Sites)> {
    let p = k.params();
    let mut out = Vec::new();
    // The on-axis branches of a strongly bonded, a barrier and an outer
    // pair, facing and a little tilted (the misalignment penalty grows
    // like u_LJ' d theta^2, so the tilts are small).
    let rb = p.bond_length.max(0.4);
    for (name, r) in [
        ("bonded", rb),
        ("between minimum and barrier", 0.5 * (rb + p.barrier_length)),
        ("at the barrier node", p.barrier_length),
        ("outer quintic", 0.5 * (p.barrier_length + LJ_MINIMUM)),
        ("just inside s_c", LJ_MINIMUM - 1e-4),
    ] {
        out.push((format!("facing, {name}"), facing(k, r)));
        for angle in [1e-3, 0.02, 0.3] {
            out.push((format!("tilt {angle}, {name}"), tilted(k, r, angle)));
        }
    }
    let tilt = unit([1.0, 0.4, -0.2]);
    let back = unit([-0.9, 0.3, 0.5]);
    out.push((
        "plain LJ region".to_string(),
        sites(k, [0.1; 3], [1.0, 0.9, 0.4], tilt, back),
    ));
    out.push((
        "just inside r_c".to_string(),
        sites(k, [0.1; 3], [p.cutoff - 1e-3, 0.0, 0.0], tilt, back),
    ));
    out
}

/// Asserts the 12 site-force components against central differences of
/// the energy, each site moved on its own.
fn assert_forces_match_finite_differences(k: &KickAnchored, what: &str, x: &Sites, h: f64) {
    let forces = site_forces(&pair_of(k, x));
    let minus_gradient: [[f64; 3]; 4] = std::array::from_fn(|site| {
        std::array::from_fn(|axis| {
            let moved = |d: f64| {
                let mut y = *x;
                y[site][axis] += d;
                energy_of(k, &y)
            };
            -(moved(h) - moved(-h)) / (2.0 * h)
        })
    });
    let tol = 1e-5 * largest(forces.as_flattened());
    assert_all_close(
        forces.as_flattened(),
        minus_gradient.as_flattened(),
        tol,
        what,
    );
}

#[test]
fn the_no2_constants_are_those_of_the_model_description() {
    let p = KickAnchoredParams::no2_reduced();
    let k = KickAnchored::new(p).unwrap();
    let [kb, kh, kf] = k.curvatures();
    assert!((kb - 14_206.5).abs() < 1.0, "kappa_b {kb}");
    assert!((kh - 5.040).abs() < 1e-3, "kappa_h {kh}");
    assert!((kf - 11.339_289).abs() < 1e-5, "kappa_f {kf}");
    assert!((k.wall_prefactor() - 136.48).abs() < 0.01);
    // E_h = E_h^min + 0.1 epsilon (Table 1 gives 4 digits).
    let eh_min = p.barrier_energy_min();
    assert!((eh_min + 0.8434).abs() < 1e-4, "E_h^min {eh_min}");
    assert!((p.barrier_energy - eh_min - 0.1).abs() < 1e-4);
    assert!((p.anchor_reach() - 1.065_30).abs() < 1e-5);
    // U_axis''(r_b) = 4 r_b^2 kappa_b = 2.36e4 epsilon / sigma^2.
    let h = 1e-5;
    let curvature = (k.axis(p.bond_length + h).0 - 2.0 * k.axis(p.bond_length).0
        + k.axis(p.bond_length - h).0)
        / (h * h);
    assert!((curvature / 2.363e4 - 1.0).abs() < 1e-3, "{curvature}");
    // In Kelvin: 61.43 kJ/mol bond depth, -1.62 kJ/mol barrier node.
    let si = KickAnchoredParams::no2_baseline();
    let kj_per_mol = 8.314_462_618e-3;
    assert!((si.bond_depth * kj_per_mol - 61.43).abs() < 0.01);
    assert!((si.barrier_energy * kj_per_mol + 1.62).abs() < 0.01);
    assert!((si.anchor_offset - 0.1065).abs() < 1e-4);
}

#[test]
fn the_axis_profile_passes_its_nodes_flat_and_is_c2() {
    for (name, p) in models() {
        let k = KickAnchored::new(p).unwrap();
        let rm = LJ_MINIMUM;
        let nodes = [
            (p.bond_length, -p.bond_depth),
            (p.barrier_length, p.barrier_energy),
            (rm, -1.0),
        ];
        for (r, e) in nodes {
            let (u, du) = k.axis(r);
            assert!((u - e).abs() < 1e-9 * (1.0 + e.abs()), "{name}: U({r}) {u}");
            assert!(du.abs() < 1e-7 * k.curvatures()[0], "{name}: U'({r}) {du}");
            // Value, slope and curvature continuous across the node: the
            // one-sided second derivative at the node, second order, from
            // the analytic slopes (the curvature jumps by 1e4 across the
            // H1 interval, so a first-order difference is far too coarse).
            let h = 5e-6 * r;
            let side = |sign: f64| {
                let g1 = k.axis(r + sign * h).1;
                let g2 = k.axis(r + sign * 2.0 * h).1;
                sign * (4.0 * g1 - g2 - 3.0 * du) / (2.0 * h)
            };
            let (left, right) = (side(-1.0), side(1.0));
            assert!(
                (left - right).abs() < 0.01 * left.abs().max(right.abs()).max(1.0),
                "{name}: U'' at {r}: {left} vs {right}"
            );
        }
        // Monotone between the nodes: no extremum but the three.
        let samples = 20_000;
        let lo = 0.6 * p.bond_length;
        let mut previous = k.axis(lo).1;
        for n in 1..=samples {
            let r = lo + (1.6 - lo) * f64::from(n) / f64::from(samples);
            let slope = k.axis(r).1;
            let is_node = nodes.iter().any(|&(x, _)| (r - x).abs() < 2e-4);
            if !is_node {
                assert!(
                    previous * slope >= 0.0 || previous.abs() < 1e-6 || slope.abs() < 1e-6,
                    "{name}: extra extremum near {r}"
                );
            }
            previous = slope;
        }
        // Beyond the LJ minimum: plain LJ.
        for r in [1.13_f64, 1.5, 2.2] {
            let x = r.powi(-6);
            assert!((k.axis(r).0 - 4.0 * (x * x - x)).abs() < 1e-14);
        }
    }
}

#[test]
fn facing_anchors_feel_the_axis_profile_and_w_ends_at_s_c() {
    for (name, p) in models() {
        let k = kernel(p, AnchorTail::Truncated);
        for r in [0.45, p.barrier_length, 0.9, 1.1, 1.3, 2.0] {
            let u = energy_of(&k, &facing(&k, r));
            let want = k.axis(r).0;
            assert!((u - want).abs() < 1e-9 * (1.0 + want.abs()), "{name}: {r}");
        }
        let sc = k.anchor_reach();
        assert_eq!(k.bond_correction(sc), (0.0, 0.0));
        let (w, dw) = k.bond_correction(sc * (1.0 - 1e-9));
        assert!(w.abs() < 1e-12 && dw.abs() < 1e-6, "{name}: {w} {dw}");
        // The bond minimum is -delta up to the tail shifts, and up to the
        // rounding of u_LJ(r_b) - u_LJ(r_b) in U = u_LJ(R) + w(s): 2e16 at
        // the toy's r_b = 0.05 sigma, a pair distance no state reaches.
        let shifted = kernel(p, AnchorTail::ShiftedForce);
        let rounding = 1e-15 * 4.0 * p.epsilon * (p.sigma / p.bond_length).powi(12);
        assert!(
            (shifted.bond_minimum() + p.bond_depth).abs() < 0.02 * p.bond_depth + rounding,
            "{name}: {}",
            shifted.bond_minimum()
        );
    }
}

#[test]
fn site_forces_are_minus_the_energy_gradient() {
    for (name, p) in models() {
        for tail in TAILS {
            let k = kernel(p, tail);
            for (what, x) in configurations(&k) {
                // The toy model's misalignment force is ~1e6: a smaller
                // step for it.
                let h = if name == "toy" { 1e-8 } else { 1e-6 };
                assert_forces_match_finite_differences(
                    &k,
                    &format!("{name} {tail:?}, {what}"),
                    &x,
                    h,
                );
            }
        }
    }
    // The same in Angstrom and Kelvin.
    let k = KickAnchored::no2_baseline();
    let reduced = KickAnchored::new(KickAnchoredParams::no2_reduced()).unwrap();
    for (what, x) in configurations(&reduced) {
        let x = x.map(|v| scale(NO2_SIGMA, v));
        assert_forces_match_finite_differences(&k, &format!("NO2 SI, {what}"), &x, 1e-6);
    }
}

#[test]
fn the_pair_is_plain_lennard_jones_beyond_the_lj_minimum() {
    let mut rng = Mt::new(7);
    for (name, base) in models() {
        for tail in TAILS {
            let p = KickAnchoredParams { tail, ..base };
            let k = KickAnchored::new(p).unwrap();
            let lj = |r: f64| 4.0 * (r.powi(-12) - r.powi(-6));
            let dlj_rc = 24.0 / p.cutoff * (p.cutoff.powi(-6) - 2.0 * p.cutoff.powi(-12));
            for _ in 0..200 {
                let r = LJ_MINIMUM + rng.random::<f64>() * (p.cutoff - LJ_MINIMUM);
                let pair = k.forces_virial_energy(
                    scale(r, random_unit(&mut rng)),
                    random_unit(&mut rng),
                    random_unit(&mut rng),
                );
                let expect = lj(r)
                    - match tail {
                        AnchorTail::Truncated => 0.0,
                        AnchorTail::Shifted => lj(p.cutoff),
                        AnchorTail::ShiftedForce => lj(p.cutoff) + (r - p.cutoff) * dlj_rc,
                    };
                assert!(
                    (pair.upot - expect).abs() < 1e-10,
                    "{name} {tail:?} R = {r}"
                );
                assert_eq!(pair.f_patch, [0.0; 3]);
            }
        }
    }
}

#[test]
fn tail_treatments_are_continuous_as_promised_at_the_cut_off() {
    for tail in TAILS {
        let k = kernel(KickAnchoredParams::no2_reduced(), tail);
        let at = |r: f64| k.forces_virial_energy([r, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0]);
        let (inside, outside) = (at(k.cutoff() * (1.0 - 1e-12)), at(k.cutoff()));
        assert_eq!(outside, AnchorPair::default(), "{tail:?}");
        let (energy_continuous, force_continuous) = match tail {
            AnchorTail::Truncated => (false, false),
            AnchorTail::Shifted => (true, false),
            AnchorTail::ShiftedForce => (true, true),
        };
        assert_eq!(inside.upot.abs() < 1e-10, energy_continuous, "{tail:?}");
        assert_eq!(inside.f_core[0].abs() < 1e-10, force_continuous, "{tail:?}");
    }
}

#[test]
fn net_force_and_torque_vanish() {
    for (name, p) in models() {
        let k = kernel(p, AnchorTail::ShiftedForce);
        for (what, x) in configurations(&k) {
            let forces = site_forces(&pair_of(&k, &x));
            let mut net = [0.0; 3];
            let mut torque = [0.0; 3];
            for (xs, f) in x.iter().zip(forces) {
                net = add_scaled(net, 1.0, f);
                torque = add_scaled(torque, 1.0, cross(*xs, f));
            }
            let tol = 1e-12 * largest(forces.as_flattened());
            assert_all_close(&net, &[0.0; 3], tol, &format!("{name} {what}: force"));
            assert_all_close(&torque, &[0.0; 3], tol, &format!("{name} {what}: torque"));
        }
    }
}

#[test]
fn the_virial_is_the_site_sum_and_the_affine_deformation_derivative() {
    let h = 1e-7;
    for tail in TAILS {
        let k = kernel(KickAnchoredParams::no2_reduced(), tail);
        for (what, x) in configurations(&k) {
            let what = format!("{tail:?}, {what}");
            let pair = pair_of(&k, &x);
            let w = pair.virial;
            let size = largest(w.as_flattened());
            let transposed: [[f64; 3]; 3] = std::array::from_fn(|a| w.map(|row| row[a]));
            assert_eq!(transposed, w, "{what}: symmetric");
            let trace = w[0][0] + w[1][1] + w[2][2];
            assert_all_close(&[trace], &[pair.vir], 1e-12 * size, &what);
            let forces = site_forces(&pair);
            let site_sum: [[f64; 3]; 3] = std::array::from_fn(|a| {
                std::array::from_fn(|b| x.iter().zip(&forces).map(|(xs, f)| xs[a] * f[b]).sum())
            });
            let w_flat = w.as_flattened();
            assert_all_close(site_sum.as_flattened(), w_flat, 1e-10 * size, &what);
            let deformation_derivative: [[f64; 3]; 3] = std::array::from_fn(|b| {
                std::array::from_fn(|a| {
                    let deformed =
                        |d: f64| energy_of(&k, &x.map(|v| add_scaled(v, d * v[b], unit_vector(a))));
                    -(deformed(h) - deformed(-h)) / (2.0 * h)
                })
            });
            let fd = deformation_derivative.as_flattened();
            assert_all_close(fd, w_flat, 1e-5 * size, &format!("{what}: deformation"));
        }
    }
}

#[test]
fn the_kernel_rejects_what_cannot_be_built() {
    let base = KickAnchoredParams::no2_reduced();
    let rejected = |p: KickAnchoredParams, needle: &str| {
        let e = KickAnchored::new(p).unwrap_err();
        assert!(
            e.starts_with("Error KickAnchored !!! ") && e.contains(needle),
            "{e}"
        );
    };
    rejected(
        KickAnchoredParams {
            anchor_offset: f64::NAN,
            ..base
        },
        "anchor_offset must be a finite number",
    );
    rejected(
        KickAnchoredParams { sigma: 0.0, ..base },
        "sigma must be positive",
    );
    rejected(
        KickAnchoredParams {
            bond_depth: -1.0,
            ..base
        },
        "bond_depth must be positive",
    );
    rejected(
        KickAnchoredParams {
            barrier_length: 0.6,
            ..base
        },
        "bond_length < barrier_length",
    );
    rejected(
        KickAnchoredParams {
            barrier_length: 1.2,
            ..base
        },
        "bond_length < barrier_length",
    );
    rejected(
        KickAnchoredParams {
            barrier_energy: -0.9,
            ..base
        },
        "KickQuintic bound",
    );
    rejected(
        KickAnchoredParams {
            anchor_offset: 0.6,
            ..base
        },
        "anchor_offset",
    );
    rejected(
        KickAnchoredParams {
            cutoff: 1.1,
            ..base
        },
        "cutoff",
    );
    assert_eq!(
        KickAnchored::no2_baseline().tail(),
        AnchorTail::ShiftedForce
    );
}

fn random_unit(rng: &mut Mt) -> [f64; 3] {
    loop {
        let v: [f64; 3] = std::array::from_fn(|_| 2.0 * rng.random::<f64>() - 1.0);
        let n2 = norm2(v);
        if n2 > 1e-4 && n2 <= 1.0 {
            return scale(1.0 / n2.sqrt(), v);
        }
    }
}

/// A deliberately naive reference in reduced units: the formulas of the
/// model description term by term (the Hermite form of `H_i`, square
/// roots everywhere, no fast path).
mod reference {
    use super::super::{KickAnchoredParams, LJ_MINIMUM};

    fn u_lj(r: f64) -> f64 {
        4.0 * (r.powi(-12) - r.powi(-6))
    }

    fn smooth(t: f64) -> f64 {
        t.powi(3) * (10.0 - 15.0 * t + 6.0 * t * t)
    }

    pub fn u_axis(p: &KickAnchoredParams, eh_min: f64, r: f64) -> f64 {
        let rm = LJ_MINIMUM;
        let _ = eh_min;
        let kf = (156.0 * rm.powi(-14) - 42.0 * rm.powi(-8)) * 4.0 / (4.0 * rm * rm);
        let (x1, x2, x3) = (p.bond_length.powi(2), p.barrier_length.powi(2), rm * rm);
        let (l1, l2) = (x2 - x1, x3 - x2);
        let kb = 10.0 * (p.barrier_energy + p.bond_depth) / (l1 * l1);
        let kh = (4.0 / 9.0 * kf).min(kb);
        let a = kb * p.bond_length.powi(4) / 18.0;
        let hermite = |x: f64, xi: f64, l: f64, ei: f64, ej: f64, q0: f64, q1: f64| {
            let t = (x - xi) / l;
            ei + (ej - ei) * smooth(t)
                + 0.5 * q0 * t * t * (1.0 - t).powi(3)
                + 0.5 * q1 * t.powi(3) * (1.0 - t).powi(2)
        };
        let x = r * r;
        if r <= p.bond_length {
            -p.bond_depth + a * ((p.bond_length / r).powi(6) - 1.0).powi(2)
        } else if r < p.barrier_length {
            hermite(
                x,
                x1,
                l1,
                -p.bond_depth,
                p.barrier_energy,
                kb * l1 * l1,
                -kh * l1 * l1,
            )
        } else if r < rm {
            hermite(
                x,
                x2,
                l2,
                p.barrier_energy,
                -1.0,
                -kh * l2 * l2,
                kf * l2 * l2,
            )
        } else {
            u_lj(r)
        }
    }

    /// `U(R, s)`, no tail.
    pub fn energy(p: &KickAnchoredParams, r: f64, s: f64) -> f64 {
        let d = p.anchor_offset;
        let w = if s + 2.0 * d < LJ_MINIMUM {
            u_axis(p, 0.0, s + 2.0 * d) - u_lj(s + 2.0 * d)
        } else {
            0.0
        };
        u_lj(r) + w
    }
}

#[test]
fn the_kernel_matches_a_naive_reference_everywhere() {
    let mut rng = Mt::new(2024);
    for (name, p) in models() {
        let k = kernel(p, AnchorTail::Truncated);
        let mut bonded = 0;
        for n in 0..4000 {
            let axis = random_unit(&mut rng);
            let r = 0.4 + rng.random::<f64>() * 1.2;
            let (e_i, e_j) = if n % 2 == 0 {
                (random_unit(&mut rng), random_unit(&mut rng))
            } else {
                let tilt = 0.05 * rng.random::<f64>();
                (
                    unit(add_scaled(axis, tilt, random_unit(&mut rng))),
                    unit(add_scaled(scale(-1.0, axis), tilt, random_unit(&mut rng))),
                )
            };
            let r_vec = scale(r, axis);
            let s_vec = k.anchor_displacement(r_vec, e_i, e_j);
            let s = norm2(s_vec).sqrt();
            if s + 2.0 * p.anchor_offset < p.barrier_length {
                bonded += 1;
            }
            let want = reference::energy(&p, r, s);
            let got = k.energy(r_vec, e_i, e_j);
            // The misalignment penalty is a difference of LJ terms of up
            // to ~1e5: an absolute tolerance relative to them.
            let tol = 1e-11 * (1.0 + 4.0 * r.powi(-12));
            assert!(
                (got - want).abs() < tol,
                "{name} R = {r}, s = {s}: {got} vs {want}"
            );
        }
        assert!(bonded > 100, "{name}: {bonded}");
    }
}
