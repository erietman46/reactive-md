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

/// The toy model of the tests (D = 4, B = 3 k_BT*).
pub(crate) fn toy_reduced() -> KickAnchoredParams {
    KickAnchoredParams::toy_reduced(4.0, 3.0).unwrap()
}

/// NO2 and three toys: the middle, the weakest and the deepest well.
fn models() -> [(&'static str, KickAnchoredParams); 4] {
    [
        ("NO2", KickAnchoredParams::no2_reduced()),
        ("toy D=4,B=3", toy_reduced()),
        (
            "toy D=1,B=1",
            KickAnchoredParams::toy_reduced(1.0, 1.0).unwrap(),
        ),
        (
            "toy D=10,B=10",
            KickAnchoredParams::toy_reduced(10.0, 10.0).unwrap(),
        ),
    ]
}

#[allow(clippy::large_types_passed_by_value)]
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
    // On-axis pairs across the profile: the core, the first interval,
    // the minimum, between knots, on a knot, the rise, the closing
    // interval; facing and a little tilted (the misalignment penalty
    // grows like u_LJ' d theta^2, so the tilts are small).
    let (r_min, _) = k.axis_minimum();
    let sigma = p.sigma;
    for (name, r) in [
        ("core", 0.149 * sigma),
        ("first interval", 0.155 * sigma),
        ("at the minimum", r_min),
        ("between knots", r_min + 0.0037 * sigma),
        ("on a knot", 0.7 * sigma),
        ("rise", 0.85 * sigma),
        ("closing interval", 1.115 * sigma),
        ("just inside s_c", (LJ_MINIMUM - 1e-4) * sigma),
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
    // Table 1: the core, the minimum, s_c.
    let [e0, a, power] = k.core();
    assert!((e0 / 1.5644e8 - 1.0).abs() < 1e-4, "E0 {e0}");
    assert!((a / 1.5645e8 - 1.0).abs() < 1e-3, "A {a}");
    assert!((power - 12.001).abs() < 1e-3, "p {power}");
    let (r_min, u_min) = k.axis_minimum();
    assert!((r_min - 0.6104).abs() < 5e-4, "r_min {r_min}");
    assert!((u_min + 29.087).abs() < 2e-3, "U_min {u_min}");
    assert!(k.axis_maximum().is_none(), "NO2 rises monotonically");
    assert!((p.anchor_reach() - 1.010_68).abs() < 1e-5);
    // U_axis'' at the minimum: 1.89e3 epsilon / sigma^2.
    let h = 1e-5;
    let curvature = (k.axis(r_min + h).0 - 2.0 * k.axis(r_min).0 + k.axis(r_min - h).0) / (h * h);
    assert!((curvature / 1.89e3 - 1.0).abs() < 1e-2, "{curvature}");
    // In SI: the minimum -63.40 kJ/mol, d = 0.2083 A, s_c = 3.7668 A.
    let si = KickAnchored::no2_baseline();
    let kj_per_mol = 8.314_462_618e-3;
    assert!((si.axis_minimum().1 * kj_per_mol + 63.40).abs() < 0.01);
    assert!((si.anchor_offset() - 0.2083).abs() < 1e-4);
    assert!((si.anchor_reach() - 3.7668).abs() < 1e-4);
}

/// The one-sided second derivative of `U_axis` at `r` from the analytic
/// slopes, second order.
fn side_curvature(k: &KickAnchored, r: f64, sign: f64, h: f64) -> f64 {
    let du = k.axis(r).1;
    let g1 = k.axis(r + sign * h).1;
    let g2 = k.axis(r + sign * 2.0 * h).1;
    sign * (4.0 * g1 - g2 - 3.0 * du) / (2.0 * h)
}

#[test]
fn the_axis_profile_passes_its_knots_and_is_c2() {
    for (name, p) in models() {
        let k = KickAnchored::new(p).unwrap();
        for i in 0..=AXIS_KNOTS {
            let r = AxisProfile::knot_position(i);
            let [u, du, d2u] = if i < AXIS_KNOTS {
                p.axis.knots[i]
            } else {
                AxisProfile::closing_knot()
            };
            let (got, slope) = k.axis(r);
            assert!(
                (got - u).abs() <= 1e-9 * (1.0 + u.abs()),
                "{name}: U(r_{i}) {got} vs {u}"
            );
            assert!(
                (slope - du).abs() <= 1e-8 * (1.0 + du.abs()),
                "{name}: U'(r_{i}) {slope} vs {du}"
            );
            // The curvature continuous across the knot (the core below
            // r_0, plain LJ beyond r_m).
            let h = 1e-6 * r;
            let (left, right) = (
                side_curvature(&k, r, -1.0, h),
                side_curvature(&k, r, 1.0, h),
            );
            let scale = d2u.abs().max(1.0);
            assert!(
                (left - d2u).abs() < 1e-3 * scale && (right - d2u).abs() < 1e-3 * scale,
                "{name}: U''(r_{i}) {left} | {right} vs {d2u}"
            );
        }
        // Beyond the LJ minimum: plain LJ.
        for r in [1.13_f64, 1.5, 2.2] {
            let x = r.powi(-6);
            assert!((k.axis(r).0 - 4.0 * (x * x - x)).abs() < 1e-14);
        }
        // The core rises steeply below r0.
        assert!(k.axis(0.1).0 > k.axis(0.15).0 && k.axis(0.1).1 < 0.0);
    }
}

#[test]
fn the_toy_table_holds_190_models_with_the_tabulated_extrema() {
    let toys = AxisProfile::toy_models();
    assert_eq!(toys.len(), 190);
    let text = include_str!("../../../models/controlled_barrier/toy_observables.json");
    let json: serde_json::Value = serde_json::from_str(text).unwrap();
    let observed = json["models"].as_array().unwrap();
    assert_eq!(observed.len(), 190);
    let mut worst = [0.0; 4];
    for m in observed {
        let (d, b) = (m["D"].as_f64().unwrap(), m["B"].as_f64().unwrap());
        let k = KickAnchored::new(KickAnchoredParams::toy_reduced(d, b).unwrap()).unwrap();
        let (r_min, u_min) = k.axis_minimum();
        let what = format!("D = {d}, B = {b}");
        let (r_max, u_max) = k.axis_maximum().expect("every toy has an on-axis maximum");
        let deviations = [
            (r_min - m["Umin_r"].as_f64().unwrap()).abs(),
            (u_min - m["Umin_E"].as_f64().unwrap()).abs(),
            (r_max - m["Umax_r"].as_f64().unwrap()).abs(),
            (u_max - m["Umax_E"].as_f64().unwrap()).abs(),
        ];
        for (w, x) in worst.iter_mut().zip(deviations) {
            *w = f64::max(*w, x);
        }
        // The generator locates the extrema on a grid of about 1e-4
        // sigma: the positions agree to it, the energies (flat there)
        // much better.
        let tolerances = [2e-4, 5e-5, 2e-4, 5e-5];
        assert!(
            deviations.iter().zip(tolerances).all(|(x, t)| *x < t),
            "{what}: {deviations:?}"
        );
    }
    eprintln!("worst |r_min|, |U_min|, |r_max|, |U_max| deviations: {worst:?}");
    assert!(AxisProfile::toy(4.5, 3.0).is_ok());
    assert!(
        AxisProfile::toy(4.25, 3.0)
            .unwrap_err()
            .contains("No tabulated toy model")
    );
    let (no2, d, rc) = AxisProfile::named("NO2").unwrap();
    assert_eq!(
        (no2, d, rc),
        (AxisProfile::no2(), NO2_ANCHOR_OFFSET, NO2_BOND_CUTOFF)
    );
    let (toy, d, rc) = AxisProfile::named(" D=4, B=3 ").unwrap();
    assert_eq!(
        (toy, d, rc),
        (
            AxisProfile::toy(4.0, 3.0).unwrap(),
            TOY_ANCHOR_OFFSET,
            TOY_BOND_CUTOFF
        )
    );
    assert!(
        AxisProfile::named("D=4")
            .unwrap_err()
            .contains("Unknown AxisModel")
    );
}

#[test]
fn facing_anchors_feel_the_axis_profile_and_w_ends_at_s_c() {
    for (name, p) in models() {
        let k = kernel(p, AnchorTail::Truncated);
        for r in [0.3, 0.45, 0.61, 0.78, 0.9, 1.1, 1.3, 2.0] {
            let u = energy_of(&k, &facing(&k, r));
            let want = k.axis(r).0;
            // u_LJ(R) + w(s) loses the rounding of the cancelling LJ terms.
            let rounding = 1e-14 * 4.0 * r.powi(-12);
            assert!(
                (u - want).abs() < 1e-10 * (1.0 + want.abs()) + rounding,
                "{name}: {r}"
            );
        }
        let sc = k.anchor_reach();
        assert_eq!(k.bond_correction(sc), (0.0, 0.0));
        let (w, dw) = k.bond_correction(sc * (1.0 - 1e-9));
        assert!(w.abs() < 1e-12 && dw.abs() < 1e-6, "{name}: {w} {dw}");
        let shifted = kernel(p, AnchorTail::ShiftedForce);
        let depth = k.axis_minimum().1;
        assert!(
            (shifted.bond_minimum() - depth).abs() < 0.02 * depth.abs(),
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
                let h = 1e-6;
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
            anchor_offset: -0.1,
            ..base
        },
        "must not be negative",
    );
    let mut bad = base;
    bad.axis.knots[40][2] = f64::INFINITY;
    rejected(bad, "knot 40");
    let mut flat = base;
    flat.axis.knots[0][1] = 1.0;
    rejected(flat, "core");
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
/// model description term by term (a linear search for the interval, the
/// Bernstein form of eq. 4, square roots everywhere, no fast path).
mod reference {
    use super::super::{AXIS_KNOTS, AxisProfile, KickAnchoredParams, LJ_MINIMUM};

    fn u_lj(r: f64) -> f64 {
        4.0 * (r.powi(-12) - r.powi(-6))
    }

    pub fn u_axis(p: &KickAnchoredParams, r: f64) -> f64 {
        if r >= LJ_MINIMUM {
            return u_lj(r);
        }
        let r0 = AxisProfile::knot_position(0);
        if r < r0 {
            let [e0, slope, curvature] = p.axis.knots[0];
            let power = -r0 * curvature / slope - 1.0;
            let a = -r0 * slope / power;
            return e0 + a * ((r0 / r).powf(power) - 1.0);
        }
        let knot = |k: usize| {
            if k < AXIS_KNOTS {
                p.axis.knots[k]
            } else {
                AxisProfile::closing_knot()
            }
        };
        let mut i = 0;
        while i + 1 < AXIS_KNOTS && AxisProfile::knot_position(i + 1) <= r {
            i += 1;
        }
        let (ri, rj) = (
            AxisProfile::knot_position(i),
            AxisProfile::knot_position(i + 1),
        );
        let h = rj - ri;
        let t = (r - ri) / h;
        let ([u0, d0, c0], [u1, d1, c1]) = (knot(i), knot(i + 1));
        let c = [
            u0,
            u0 + h * d0 / 5.0,
            u0 + 2.0 * h * d0 / 5.0 + h * h * c0 / 20.0,
            u1 - 2.0 * h * d1 / 5.0 + h * h * c1 / 20.0,
            u1 - h * d1 / 5.0,
            u1,
        ];
        let binomial = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
        (0..6)
            .map(|j| binomial[j] * t.powi(j as i32) * (1.0 - t).powi(5 - j as i32) * c[j])
            .sum()
    }

    /// `U(R, s)`, no tail.
    pub fn energy(p: &KickAnchoredParams, r: f64, s: f64) -> f64 {
        let d = p.anchor_offset;
        let w = if s + 2.0 * d < LJ_MINIMUM {
            u_axis(p, s + 2.0 * d) - u_lj(s + 2.0 * d)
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
            let r = 0.3 + rng.random::<f64>() * 1.3;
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
            if s + 2.0 * p.anchor_offset < 0.78 {
                bonded += 1;
            }
            let want = reference::energy(&p, r, s);
            let got = k.energy(r_vec, e_i, e_j);
            // The misalignment penalty is a difference of LJ terms of up
            // to ~1e7: an absolute tolerance relative to them.
            let tol = 1e-11 * (1.0 + 4.0 * r.powi(-12) + want.abs());
            assert!(
                (got - want).abs() < tol,
                "{name} R = {r}, s = {s}: {got} vs {want}"
            );
        }
        assert!(bonded > 100, "{name}: {bonded}");
    }
}

#[test]
fn the_axis_profile_of_the_kernel_matches_the_reference_on_a_fine_grid() {
    for (name, p) in models() {
        let k = KickAnchored::new(p).unwrap();
        for n in 0..=20_000 {
            let r = 0.1 + 1.1 * f64::from(n) / 20_000.0;
            let (got, want) = (k.axis(r).0, reference::u_axis(&p, r));
            assert!(
                (got - want).abs() < 1e-9 * (1.0 + want.abs()),
                "{name}: U_axis({r}) {got} vs {want}"
            );
        }
    }
}
