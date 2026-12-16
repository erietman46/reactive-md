use super::*;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256PlusPlus;

use crate::random::uniform;

fn model() -> Model {
    // the default model of Tasks 3 and 4 (D = 3, dW = 7)
    Model::new(ModelParams::new(9.244_413_891_1, -0.090_044_491_5)).unwrap()
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let n = dot(v, v).sqrt();
    v.map(|x| x / n)
}

fn rand_unit(rng: &mut Xoshiro256PlusPlus) -> [f64; 3] {
    loop {
        let v = [
            2.0 * uniform(rng) - 1.0,
            2.0 * uniform(rng) - 1.0,
            2.0 * uniform(rng) - 1.0,
        ];
        if dot(v, v) < 1.0 && dot(v, v) > 1e-3 {
            return unit(v);
        }
    }
}

/// The energy of the four sites.
fn energy_sites(m: &Model, s: &[[f64; 3]; 4]) -> f64 {
    let r = std::array::from_fn(|k| s[2][k] - s[0][k]);
    let d1 = std::array::from_fn(|k| s[1][k] - s[0][k]);
    let d2 = std::array::from_fn(|k| s[3][k] - s[2][k]);
    m.energy(r, d1, d2)
}

fn forces_sites(m: &Model, s: &[[f64; 3]; 4]) -> PairForces {
    let r = std::array::from_fn(|k| s[2][k] - s[0][k]);
    let d1 = std::array::from_fn(|k| s[1][k] - s[0][k]);
    let d2 = std::array::from_fn(|k| s[3][k] - s[2][k]);
    m.pair(r, d1, d2)
}

/// Four sites: 1A at o, 1B = 1A + n1, 2A = o + R, 2B = 2A + n2.
fn sites(r: [f64; 3], n1: [f64; 3], n2: [f64; 3]) -> [[f64; 3]; 4] {
    let o = [3.7, -2.1, 5.3];
    let a2 = [o[0] + r[0], o[1] + r[1], o[2] + r[2]];
    [
        o,
        [o[0] + n1[0], o[1] + n1[1], o[2] + n1[2]],
        a2,
        [a2[0] + n2[0], a2[1] + n2[1], a2[2] + n2[2]],
    ]
}

/// Five-point central differences of the energy.
fn fd_forces(m: &Model, s: &[[f64; 3]; 4], h: f64) -> [[f64; 3]; 4] {
    let mut out = [[0.0; 3]; 4];
    for a in 0..4 {
        for k in 0..3 {
            let e = |x: f64| {
                let mut t = *s;
                t[a][k] += x;
                energy_sites(m, &t)
            };
            out[a][k] = -(-e(2.0 * h) + 8.0 * e(h) - 8.0 * e(-h) + e(-2.0 * h)) / (12.0 * h);
        }
    }
    out
}

/// A pair with both patches at the given cosines.
fn with_cosines(r: f64, xi1: f64, xi2: f64, rng: &mut Xoshiro256PlusPlus) -> [[f64; 3]; 4] {
    let e = rand_unit(rng);
    let perp = |rng: &mut Xoshiro256PlusPlus| {
        let p = rand_unit(rng);
        let a = dot(p, e);
        unit([p[0] - a * e[0], p[1] - a * e[1], p[2] - a * e[2]])
    };
    let p1 = perp(rng);
    let p2 = perp(rng);
    let s1 = (1.0 - xi1 * xi1).max(0.0).sqrt();
    let s2 = (1.0 - xi2 * xi2).max(0.0).sqrt();
    let n1 = std::array::from_fn(|k| xi1 * e[k] + s1 * p1[k]);
    let n2 = std::array::from_fn(|k| -xi2 * e[k] + s2 * p2[k]);
    sites(e.map(|x| r * x), n1, n2)
}

#[test]
fn forces_are_minus_the_gradient_everywhere() {
    let m = model();
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(7);
    let (ci, co) = (m.cos_in, m.cos_out);
    let mid = 0.5 * (ci + co);
    let mut worst = 0.0_f64;
    let rs = [
        0.56, 0.59, 0.6, 0.62, 0.7, 0.8, 0.85, 0.87, 0.95, 1.05, 1.12, 1.2, 1.6, 2.2, 2.45,
    ];
    let xis = [1.0, ci + 1e-3, ci - 1e-3, mid, co + 1e-3, 0.95, 0.5, -0.3];
    for &r in &rs {
        for &x1 in &xis {
            for &x2 in &xis {
                let s = with_cosines(r, x1, x2, &mut rng);
                let f = forces_sites(&m, &s);
                let fd = fd_forces(&m, &s, 1e-5);
                let scale = 1.0
                    + [f.f1a, f.f1b, f.f2a, f.f2b]
                        .iter()
                        .flatten()
                        .fold(0.0_f64, |a, x| a.max(x.abs()));
                for (got, want) in [f.f1a, f.f1b, f.f2a, f.f2b].iter().zip(fd.iter()) {
                    for k in 0..3 {
                        let err = (got[k] - want[k]).abs() / scale;
                        worst = worst.max(err);
                        assert!(err < 2e-7, "r {r} xi {x1} {x2}: {got:?} vs {want:?}");
                    }
                }
                // the four forces sum to zero, and the torque about any point vanishes
                let tot: [f64; 3] =
                    std::array::from_fn(|k| f.f1a[k] + f.f1b[k] + f.f2a[k] + f.f2b[k]);
                assert!(tot.iter().all(|x| x.abs() < 1e-11 * scale), "{tot:?}");
                let torque = [f.f1a, f.f1b, f.f2a, f.f2b].iter().zip(s.iter()).fold(
                    [0.0; 3],
                    |acc, (f, r)| {
                        let t = crate::rattle::state::cross(*r, *f);
                        [acc[0] + t[0], acc[1] + t[1], acc[2] + t[2]]
                    },
                );
                assert!(
                    torque.iter().all(|x| x.abs() < 1e-10 * scale),
                    "torque {torque:?}"
                );
                // the B forces are perpendicular to the bonds
                let d1: [f64; 3] = std::array::from_fn(|k| s[1][k] - s[0][k]);
                let d2: [f64; 3] = std::array::from_fn(|k| s[3][k] - s[2][k]);
                assert!(dot(f.f1b, d1).abs() < 1e-12 * scale);
                assert!(dot(f.f2b, d2).abs() < 1e-12 * scale);
            }
        }
    }
    assert!(worst < 2e-7);
}

#[test]
fn random_pairs_in_the_switch_match_finite_differences() {
    let m = model();
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(11);
    for _ in 0..2000 {
        let r = 0.55 + uniform(&mut rng) * (m.r_0 - 0.55);
        let x1 = m.cos_out + uniform(&mut rng) * (m.cos_in - m.cos_out);
        let x2 = m.cos_out + uniform(&mut rng) * (m.cos_in - m.cos_out);
        let s = with_cosines(r, x1, x2, &mut rng);
        let f = forces_sites(&m, &s);
        let fd = fd_forces(&m, &s, 1e-6);
        let scale = 1.0
            + [f.f1a, f.f1b, f.f2a, f.f2b]
                .iter()
                .flatten()
                .fold(0.0_f64, |a, x| a.max(x.abs()));
        for (got, want) in [f.f1a, f.f1b, f.f2a, f.f2b].iter().zip(fd.iter()) {
            for k in 0..3 {
                assert!((got[k] - want[k]).abs() < 1e-7 * scale, "{got:?} {want:?}");
            }
        }
    }
}

#[test]
fn energy_is_invariant_under_translation_rotation_and_relabeling() {
    let m = model();
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(3);
    for _ in 0..500 {
        let r = 0.55 + uniform(&mut rng) * 2.0;
        let s = with_cosines(
            r,
            0.85 + 0.15 * uniform(&mut rng),
            0.85 + 0.15 * uniform(&mut rng),
            &mut rng,
        );
        let e = energy_sites(&m, &s);
        let shift = [10.0 * uniform(&mut rng), -5.0, 2.0];
        let moved = s.map(|p| [p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]]);
        assert!((energy_sites(&m, &moved) - e).abs() <= 1e-10 * (1.0 + e.abs()));
        // rotation about z by 0.7 rad
        let (sn, cs) = 0.7_f64.sin_cos();
        let rot = s.map(|p| [cs * p[0] - sn * p[1], sn * p[0] + cs * p[1], p[2]]);
        assert!((energy_sites(&m, &rot) - e).abs() <= 1e-9 * (1.0 + e.abs()));
        // exchanging the particles
        let swapped = [s[2], s[3], s[0], s[1]];
        assert!((energy_sites(&m, &swapped) - e).abs() <= 1e-12 * (1.0 + e.abs()));
    }
}

#[test]
fn the_test_configurations_of_tasks_3_and_4() {
    let m = model();
    let x = [1.0, 0.0, 0.0];
    let mx = [-1.0, 0.0, 0.0];
    // facing: the on-axis profile is Ub
    for r in [0.55, 0.6, 0.7, 0.85, 1.0, 1.2, 2.0] {
        let s = sites(x.map(|v| r * v), x, mx);
        let (ub, _) = m.bond(r);
        assert!(
            (energy_sites(&m, &s) - ub).abs() < 1e-12 * (1.0 + ub.abs()),
            "facing r {r}"
        );
    }
    // at the bond, G1 G2 = 1 exactly and U = Ub exactly
    let s = sites([0.6, 0.0, 0.0], x, mx);
    assert_eq!(energy_sites(&m, &s), m.bond(0.6).0);
    // tilted (Tasks 3 and 4: xi1 = 0.8962, xi2 = 0.8800)
    let e = unit([1.0, 0.3, -0.2]);
    let n1 = unit([0.90, -0.15, -0.30]);
    let n2 = unit([-0.65, -0.65, 0.10]);
    let xi1 = dot(n1, e);
    let xi2 = -dot(n2, e);
    assert!(
        (xi1 - 0.8962).abs() < 5e-5 && (xi2 - 0.8800).abs() < 5e-5,
        "{xi1} {xi2}"
    );
    // outward-facing and parallel: plain LJ, no B forces
    for (n1, n2) in [
        (mx, x),
        ([0.0, 1.0, 0.0], [0.0, 1.0, 0.0]),
        (x, x),
        (unit([1.0, 1.0, 0.0]), unit([1.0, 1.0, 0.0])),
    ] {
        for r in [0.9, 1.1, 1.5] {
            let s = sites(x.map(|v| r * v), n1, n2);
            let f = forces_sites(&m, &s);
            let (u0, _) = m.core(r);
            assert!((f.u - u0).abs() < 1e-12 * (1.0 + u0.abs()));
            assert_eq!(f.f1b, [0.0; 3]);
            assert_eq!(f.f2b, [0.0; 3]);
        }
    }
    // the values quoted in Tasks 3 and 4
    assert!((m.core(0.6).0 - 1752.0).abs() < 1.0);
    assert!((m.bond(0.5).0 - 27.2).abs() < 0.05, "{}", m.bond(0.5).0);
    assert!((m.core(0.5).0 - 1.6e4).abs() < 0.05e4);
    assert!((m.u_0 + 0.98368).abs() < 1e-5);
    assert!((m.alpha1 - 12.62).abs() < 0.01 && (m.alpha2 - 4.75).abs() < 0.01);
}

#[test]
fn smoothness_at_the_boundaries_and_the_cutoff_step() {
    let m = model();
    let p = m.params;
    for r0 in [p.r_b, p.r_h, m.r_0] {
        let h = 1e-7;
        let (a, da) = m.bond(r0 - h);
        let (b, db) = m.bond(r0 + h);
        assert!((a - b).abs() < 1e-5, "value jump at {r0}");
        assert!(
            (da - db).abs() < 1e-3 * (1.0 + da.abs()),
            "slope jump at {r0}: {da} {db}"
        );
        // curvature continuity: the third derivative jumps (by up to ~3e4,
        // Table 2 of Tasks 3 and 4), so the curvature difference across the
        // boundary must vanish linearly with the offset
        let c = |x: f64| (m.bond(x + 1e-7).1 - m.bond(x - 1e-7).1) / 2e-7;
        let jump = |off: f64| (c(r0 - off) - c(r0 + off)).abs();
        let (j1, j2) = (jump(1e-3), jump(1e-4));
        assert!(j2 < 0.2 * j1 + 1e-3, "curvature jump at {r0}: {j1} {j2}");
        assert!(j2 < 1e5 * 2e-4, "curvature jump at {r0}: {j2}");
    }
    // the cutoff: the energy is continuous, the force drops from 0.039 to 0
    let (u, du) = m.core(p.r_c - 1e-12);
    assert!(u.abs() < 1e-9);
    assert!((du - 0.039).abs() < 1e-3, "{du}");
    assert_eq!(m.core(p.r_c), (0.0, 0.0));
    // switching function edges
    for xi in [m.cos_out, m.cos_in] {
        let (g1, h1, d1) = m.switch(xi - 1e-9);
        let (g2, h2, d2) = m.switch(xi + 1e-9);
        assert!((g1 - g2).abs() < 1e-12 && (h1 - h2).abs() < 1e-12 && (d1 - d2).abs() < 1e-6);
    }
    let (g, h, _) = m.switch(1.0);
    assert_eq!((g, h), (1.0, 0.0));
}

#[test]
fn the_nonreactive_limit_is_plain_lj() {
    let mut p = ModelParams::new(9.244, -0.09);
    p.nonreactive = true;
    let m = Model::new(p).unwrap();
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(5);
    for _ in 0..500 {
        let r = 0.8 + 1.8 * uniform(&mut rng);
        let s = with_cosines(
            r,
            0.9 + 0.1 * uniform(&mut rng),
            0.9 + 0.1 * uniform(&mut rng),
            &mut rng,
        );
        let f = forces_sites(&m, &s);
        let (u0, _) = m.core(r);
        assert!((f.u - u0).abs() < 1e-12 * (1.0 + u0.abs()));
        assert!(f.f1b.iter().chain(&f.f2b).all(|x| x.abs() < 1e-12));
    }
}

#[test]
fn the_complement_form_is_stable_near_full_alignment() {
    // With xi -> 1 the complement 1 - G1 G2 is built from positive terms:
    // the energy at the bond tends smoothly to Ub as the patches align.
    let m = model();
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(9);
    let r = 0.6;
    let (ub, _) = m.bond(r);
    let (u0, _) = m.core(r);
    let t = m.cos_in - 1e-9;
    let s = with_cosines(r, t, 1.0, &mut rng);
    let u = energy_sites(&m, &s);
    // H(t) = S(tiny) ~ 10 tiny^3: the excess is (1 - G) (U0 - Ub), tiny and positive
    let x = 1e-9 / (m.cos_in - m.cos_out);
    let expect = ub + (10.0 * x * x * x) * (u0 - ub);
    assert!((u - expect).abs() < 1e-12 * ub.abs(), "{u} vs {expect}");
}

#[test]
fn bad_parameters_are_refused() {
    assert!(Model::new(ModelParams::new(9.0, -5.0)).is_err()); // u_h below u_0
    assert!(Model::new(ModelParams::new(9.0, -0.98)).is_err()); // alpha_2 >= 20
    let mut p = ModelParams::new(9.0, 0.0);
    p.theta_in_deg = 31.0;
    assert!(Model::new(p).is_err());
}
