use super::*;

fn unit(v: [f64; 3]) -> [f64; 3] {
    let n = norm2(v).sqrt();
    v.map(|x| x / n)
}

fn reduced(well: f64, barrier: f64) -> PatchyLj {
    PatchyLj::new(PatchyLjParams::model_reduced(well, barrier).unwrap()).unwrap()
}

/// The energy at `r`, `e_i`, `e_j` displaced by `h` along `axis` of the
/// variable `which` (0: R, 1: e_i, 2: e_j).
fn shifted(k: &PatchyLj, v: [[f64; 3]; 3], which: usize, axis: usize, h: f64) -> f64 {
    let mut w = v;
    w[which][axis] += h;
    k.energy(w[0], w[1], w[2])
}

/// The model of the note's Fortran listing: `w_1 = -3`, `Delta W = 7`.
#[test]
fn the_table_holds_the_16_models() {
    let all = PatchyModel::all();
    assert_eq!(all.len(), 16);
    let m = PatchyModel::named("W1=-3, DW=7").unwrap();
    assert_eq!((m.well, m.barrier), (-3.0, 7.0));
    assert_eq!((m.bond_epsilon, m.barrier_energy), (9.2444, -0.09));
    assert_eq!(
        PatchyModel::named("w1=-10,dW=6.5").unwrap().bond_epsilon,
        16.2445
    );
    assert!(PatchyModel::named("W1=-3,DW=10").is_err());
    assert!(PatchyModel::named("D=4,B=3").is_err());
    assert!(PatchyModel::named("W1=-3").is_err());
    // The curvatures of Table 2 (alpha_1, alpha_2), two decimals.
    let table = [
        ((-2.0, 6.5), (13.47, 10.86)),
        ((-3.0, 7.0), (12.62, 4.75)),
        ((-4.0, 9.0), (10.53, 1.46)),
        ((-10.0, 8.0), (11.83, 2.23)),
    ];
    for ((w1, dw), (a1, a2)) in table {
        let (x1, x2) = reduced(w1, dw).alphas();
        assert!(
            (x1 - a1).abs() < 6e-3 && (x2 - a2).abs() < 6e-3,
            "{x1} {x2}"
        );
    }
    for m in all {
        let k = PatchyLj::new(m.params()).unwrap();
        let (a1, a2) = k.alphas();
        assert!(a1 < 14.0 && a2 < 14.0, "{m:?}");
    }
}

/// The PMF of every model at `k_B T = epsilon` has the inner minimum
/// `w_1` near `r_b` and the barrier `Delta W = w(r_bar) - w(r_0)` of
/// Table 2 (the targets, hit within 1e-4 by the rounded parameters).
#[test]
fn the_pmf_reproduces_table_2() {
    for m in PatchyModel::all() {
        let k = PatchyLj::new(m.params()).unwrap();
        let scan = |a: f64, b: f64| {
            (0..=1500)
                .map(|i| {
                    let r = a + (b - a) * f64::from(i) / 1500.0;
                    (r, k.pmf(r, 1.0))
                })
                .collect::<Vec<_>>()
        };
        let well = scan(0.55, 0.7)
            .into_iter()
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap();
        let top = scan(0.75, 1.0)
            .into_iter()
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap();
        let w0 = k.pmf(k.bond_reach(), 1.0);
        assert!((w0 - (-1.0 - 4.0 * (2.5f64.powi(-12) - 2.5f64.powi(-6)))).abs() < 1e-12);
        assert!((well.1 - m.well).abs() < 1e-4, "{m:?}: w_1 {}", well.1);
        assert!(
            (top.1 - w0 - m.barrier).abs() < 1e-4,
            "{m:?}: dW {}",
            top.1 - w0
        );
        assert!(
            (well.0 - m.inner_minimum).abs() < 2e-4,
            "{m:?}: r_1 {}",
            well.0
        );
        assert!(
            (top.0 - m.barrier_top).abs() < 2e-4,
            "{m:?}: r_bar {}",
            top.0
        );
    }
}

/// `K` of three models against an independent quadrature (numpy,
/// 48-point Gauss-Legendre over the switch, Simpson in `r`).
#[test]
fn the_association_constant_matches_an_independent_quadrature() {
    for ((w1, dw), want) in [
        ((-3.0, 7.0), 2.692_059),
        ((-2.0, 6.5), 1.065_775),
        ((-10.0, 9.0), 2_166.092),
    ] {
        let k = reduced(w1, dw).association_constant(1.0);
        assert!((k / want - 1.0).abs() < 1e-5, "{w1} {dw}: K {k} vs {want}");
    }
    // Scaled: K in sigma^3 times the length cubed, the temperature in
    // units of epsilon.
    let scaled = PatchyLj::model(-3.0, 7.0).unwrap();
    let k = scaled.association_constant(MODEL_EPSILON) / MODEL_SIGMA.powi(3);
    assert!((k / 2.692_059 - 1.0).abs() < 1e-5);
}

#[test]
fn facing_patches_feel_the_double_well() {
    let k = reduced(-3.0, 7.0);
    let p = *k.params();
    let face = |r: f64| k.energy([r, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
    let shift = 4.0 * (2.5f64.powi(-12) - 2.5f64.powi(-6));
    let lj = |r: f64| 4.0 * (r.powi(-12) - r.powi(-6)) - shift;
    assert!((face(p.bond_distance) + p.bond_epsilon).abs() < 1e-12);
    assert!((face(p.barrier_distance) - p.barrier_energy).abs() < 1e-12);
    assert_eq!(k.bond_minimum(), face(p.bond_distance));
    // Turned away: plain LJ.
    for r in [0.6, 0.85, 1.0] {
        let away = k.energy([r, 0.0, 0.0], [-1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        assert!((away - lj(r)).abs() < 1e-10 * (1.0 + lj(r).abs()));
    }
    // At and beyond the bond reach: plain LJ, whatever the orientations.
    for r in [k.bond_reach(), 1.3, 2.0] {
        assert!((face(r) - lj(r)).abs() < 1e-12);
    }
    // The truncated and shifted core: zero at the cut-off.
    assert!(face(2.5 - 1e-9).abs() < 1e-8);
    assert_eq!(face(2.5), 0.0);
}

/// Value, slope and curvature of `U_b` are continuous at `r_b`, `r_h`
/// and `r_0`, and the slope is the derivative of the value.
#[test]
fn the_double_well_is_c2() {
    for (w1, dw) in [(-3.0, 7.0), (-2.0, 6.5), (-10.0, 9.0)] {
        let k = reduced(w1, dw);
        let p = *k.params();
        let curvature =
            |r: f64, h: f64| (k.bond_potential(r + h).1 - k.bond_potential(r - h).1) / (2.0 * h);
        let kb = 72.0 * p.bond_epsilon / (p.bond_distance * p.bond_distance);
        for r in [p.bond_distance, p.barrier_distance, k.bond_reach()] {
            let (l, r_) = (k.bond_potential(r - 1e-9), k.bond_potential(r + 1e-9));
            assert!((l.0 - r_.0).abs() < 1e-7, "value at {r}");
            assert!((l.1 - r_.1).abs() < 1e-5, "slope at {r}");
            let (cl, cr) = (curvature(r - 1e-5, 1e-6), curvature(r + 1e-5, 1e-6));
            assert!((cl - cr).abs() < 1e-3 * kb, "curvature at {r}: {cl} {cr}");
        }
        // The extrema: slope 0 at r_b, r_h, r_0; curvatures k_b, 0, k_0.
        let r0 = k.bond_reach();
        assert!(k.bond_potential(p.bond_distance).1.abs() < 1e-9);
        assert!(k.bond_potential(p.barrier_distance).1.abs() < 1e-9);
        assert!(k.bond_potential(r0 - 1e-12).1.abs() < 1e-9);
        assert!((curvature(p.bond_distance + 1e-4, 1e-6) / kb - 1.0).abs() < 1e-2);
        assert!(curvature(p.barrier_distance, 1e-6).abs() < 1e-3 * kb);
        assert!((curvature(r0 - 1e-6, 2e-7) / (72.0 / (r0 * r0)) - 1.0).abs() < 1e-2);
        for i in 1..400 {
            let r = 0.5 + 0.7 * f64::from(i) / 400.0;
            let h = 1e-7;
            let fd = (k.bond_potential(r + h).0 - k.bond_potential(r - h).0) / (2.0 * h);
            let an = k.bond_potential(r).1;
            assert!((fd - an).abs() < 1e-5 * (1.0 + an.abs()), "{r}: {fd} {an}");
        }
        // Monotonic between the extrema.
        let mut last = k.bond_potential(p.bond_distance).0;
        for i in 1..=200 {
            let r = p.bond_distance + (p.barrier_distance - p.bond_distance) * f64::from(i) / 200.0;
            let u = k.bond_potential(r).0;
            assert!(u > last);
            last = u;
        }
        for i in 1..=200 {
            let r = p.barrier_distance + (r0 - p.barrier_distance) * f64::from(i) / 200.0;
            let u = k.bond_potential(r).0;
            assert!(u < last);
            last = u;
        }
    }
}

#[allow(clippy::needless_range_loop)]
#[test]
fn the_forces_are_the_gradients_of_the_energy() {
    let mut rng_state = 12345u64;
    let mut next = || {
        rng_state = rng_state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (rng_state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
    };
    for (w1, dw, tail) in [
        (-3.0, 7.0, CoreTail::Shifted),
        (-10.0, 9.0, CoreTail::ShiftedForce),
        (-2.0, 6.5, CoreTail::Truncated),
    ] {
        let k = PatchyLj::new(PatchyLjParams {
            tail,
            ..PatchyLjParams::model_reduced(w1, dw).unwrap()
        })
        .unwrap();
        let mut tested = 0;
        for _ in 0..6000 {
            let dist = 0.55 + 0.6 * (next() + 0.5);
            let n = unit([next(), next(), next()]);
            let r = n.map(|x| dist * x);
            // Patches near the bond direction, so the bond term acts.
            let e_i = unit(std::array::from_fn(|q| n[q] + 0.8 * next()));
            let e_j = unit(std::array::from_fn(|q| -n[q] + 0.8 * next()));
            let p = k.pair(r, e_i, e_j);
            if !p.bonded {
                continue;
            }
            tested += 1;
            let v = [r, e_i, e_j];
            let h = 1e-7;
            for axis in 0..3 {
                let grad = |which| {
                    (shifted(&k, v, which, axis, h) - shifted(&k, v, which, axis, -h)) / (2.0 * h)
                };
                let scale = 1.0 + p.upot.abs() + norm2(p.f_patch).sqrt();
                // Force on centre i = dU/dR.
                let f_centre = p.u_r_over_r * r[axis] + p.f_patch[axis];
                assert!(
                    (f_centre - grad(0)).abs() < 1e-5 * scale,
                    "{f_centre} {}",
                    grad(0)
                );
                assert!((p.t_i[axis] + grad(1)).abs() < 1e-5 * scale);
                assert!((p.t_j[axis] + grad(2)).abs() < 1e-5 * scale);
            }
            // The same energy, up to the rounding of the cosines in the
            // steep switch times the core wall.
            let core = 4.0 * (dist.powi(-12) - dist.powi(-6));
            let scale = 1.0 + p.upot.abs() + core.abs();
            assert!((p.upot - k.energy(r, e_i, e_j)).abs() < 1e-11 * scale);
            let g = k.generalized_forces(r, e_i, e_j);
            assert_eq!(g.upot, p.upot);
            // Rotational invariance: R (x) (-G) + n_i (x) t_i + n_j (x)
            // t_j is symmetric, so the net torque of the pair on the two
            // monomers and their orbit is zero.
            let gp = p.f_patch;
            let w = |a: usize, b: usize| -r[a] * gp[b] + e_i[a] * p.t_i[b] + e_j[a] * p.t_j[b];
            for a in 0..3 {
                for b in 0..3 {
                    let scale = 1.0 + w(a, b).abs() + w(b, a).abs();
                    assert!((w(a, b) - w(b, a)).abs() < 1e-9 * scale, "{a}{b}");
                }
            }
        }
        assert!(tested > 300, "{tested} bonded pairs");
    }
}

#[test]
fn the_energy_is_continuous_at_the_patch_edges() {
    let k = reduced(-3.0, 7.0);
    let p = *k.params();
    let deg = std::f64::consts::PI / 180.0;
    for r in [p.bond_distance, p.barrier_distance, 1.0] {
        for theta in [p.patch_angle + p.patch_width, p.patch_angle - p.patch_width] {
            let at = |t: f64| {
                k.energy(
                    [r, 0.0, 0.0],
                    [(t * deg).cos(), (t * deg).sin(), 0.0],
                    [-1.0, 0.0, 0.0],
                )
            };
            assert!((at(theta - 1e-7) - at(theta + 1e-7)).abs() < 1e-6);
        }
    }
}

/// With `theta_out = 30` degrees no patch faces two partners: in the
/// equilateral triangle of side `r_b` with every patch on the bisector
/// of its corner (30 degrees off both bonds) every pair is plain LJ, far
/// above a dimer; in an open V of two bonds the partners sit `r_b` apart,
/// deep in their wall.
#[test]
fn no_trimers_at_a_patch_of_30_degrees() {
    let k = reduced(-10.0, 6.5);
    let rb = k.params().bond_distance;
    assert_eq!(k.patch_switch((30.0f64).to_radians().cos()).0, 0.0);
    let s = 3f64.sqrt() / 2.0;
    let pos = [[0.0, 0.0, 0.0], [rb, 0.0, 0.0], [rb / 2.0, rb * s, 0.0]];
    let centroid = [rb / 2.0, rb * s / 3.0, 0.0];
    let patch = |i: usize| unit(std::array::from_fn(|q| centroid[q] - pos[i][q]));
    let mut total = 0.0;
    for (i, j) in [(0, 1), (1, 2), (0, 2)] {
        let r = std::array::from_fn(|q| pos[j][q] - pos[i][q]);
        assert_eq!(k.bond_weight(r, patch(i), patch(j)), 0.0);
        total += k.energy(r, patch(i), patch(j));
    }
    assert!(total > 3000.0, "{total}");
    // The open V: the partners j, k of i within 30 degrees of its patch
    // are at most r_b apart.
    let lj = k.energy([rb, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
    assert!(lj > 1700.0, "{lj}");
}

#[test]
fn the_parameters_are_checked() {
    let good = PatchyLjParams::model_reduced(-3.0, 7.0).unwrap();
    for (bad, why) in [
        (
            PatchyLjParams {
                bond_epsilon: -1.0,
                ..good
            },
            "bond_epsilon must be positive",
        ),
        (
            PatchyLjParams {
                cutoff: 1.0,
                ..good
            },
            "must lie beyond the core minimum",
        ),
        (
            PatchyLjParams {
                patch_angle: 178.0,
                ..good
            },
            "below 180 degrees",
        ),
        (
            PatchyLjParams {
                barrier_energy: f64::NAN,
                ..good
            },
            "finite",
        ),
        (
            PatchyLjParams {
                barrier_distance: 1.2,
                ..good
            },
            "r_b < r_h < r_0",
        ),
        (
            PatchyLjParams {
                bond_distance: 0.9,
                ..good
            },
            "r_b < r_h < r_0",
        ),
        (
            PatchyLjParams {
                barrier_energy: -2.0,
                ..good
            },
            "must lie above",
        ),
        (
            // A barrier just above the core minimum: the outer slope
            // overshoots.
            PatchyLjParams {
                barrier_energy: -0.8,
                ..good
            },
            "not monotonic",
        ),
    ] {
        let e = PatchyLj::new(bad).unwrap_err();
        assert!(
            e.starts_with("Error PatchyLJ !!!") && e.contains(why),
            "{e}"
        );
    }
}

#[test]
fn the_scaled_model_is_the_reduced_one_in_units() {
    let k = PatchyLj::model(-3.0, 7.0).unwrap();
    let red = reduced(-3.0, 7.0);
    for r in [0.58, 0.6, 0.7, 0.85, 1.0, 1.5] {
        let e =
            |k: &PatchyLj, s: f64| k.energy([r * s, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        let want = e(&red, 1.0) * MODEL_EPSILON;
        assert!((e(&k, MODEL_SIGMA) - want).abs() < 1e-9 * (1.0 + want.abs()));
    }
    assert_eq!(k.bond_cutoff(), 0.8366 * MODEL_SIGMA);
}

/// The constant-K family of `models/patchy_lj/K5/family.csv` (solved by
/// `scripts/patchylj_model.py family`, numpy) checked with the Rust
/// quadrature: every member, for both tails it was solved for, has `K` =
/// 5 sigma^3 within the bond criterion `r_bar` and the barrier `Delta W`
/// of its row at `k_B T = epsilon`.
#[test]
fn the_k5_family_has_k_5_and_its_barriers() {
    let table = include_str!("../../../models/patchy_lj/K5/family.csv");
    let mut lines = table.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    let col = |name: &str| header.iter().position(|&h| h == name).unwrap();
    let mut members = 0;
    for line in lines {
        let f: Vec<&str> = line.split(',').collect();
        let num = |name: &str| f[col(name)].parse::<f64>().unwrap();
        let tail = match f[col("tail")] {
            "Shifted" => CoreTail::Shifted,
            "ShiftedForce" => CoreTail::ShiftedForce,
            "Truncated" => CoreTail::Truncated,
            other => panic!("tail {other}"),
        };
        let params = PatchyLjParams {
            bond_epsilon: num("eps_b"),
            barrier_energy: num("u_h"),
            bond_distance: num("r_b"),
            barrier_distance: num("r_h"),
            patch_angle: num("theta_max_deg"),
            patch_width: num("dtheta_deg"),
            bond_cutoff: num("r_bar"),
            tail,
            ..PatchyLjParams::model_reduced(-3.0, 7.0).unwrap()
        };
        let k = PatchyLj::new(params).unwrap();
        let kn = k.association_constant(1.0);
        assert!((kn / 5.0 - 1.0).abs() < 2e-5, "{line}: K {kn}");
        let w0 = k.pmf(k.bond_reach(), 1.0);
        let top = (0..=2000)
            .map(|i| k.pmf(0.75 + 0.25 * f64::from(i) / 2000.0, 1.0))
            .fold(f64::NEG_INFINITY, f64::max);
        let dw = num("DW_target");
        assert!((top - w0 - dw).abs() < 1e-4, "{line}: dW {}", top - w0);
        members += 1;
    }
    assert_eq!(members, 10, "five barriers for each of two tails");
}

/// The four site forces of the two-site form (centre `A` and dummy site
/// `B` at unit distance, as in the note's drawing) are the gradients of
/// the energy with respect to the site positions, sum to zero and exert
/// no torque; across the patch switch, in the well and at the barrier.
#[test]
fn the_site_forces_are_the_gradients_of_the_site_energy() {
    let k = reduced(-3.0, 7.0);
    let energy = |s: &[[f64; 3]; 4]| {
        let d_i = std::array::from_fn(|q| s[1][q] - s[0][q]);
        let d_j = std::array::from_fn(|q| s[3][q] - s[2][q]);
        let r = std::array::from_fn(|q| s[2][q] - s[0][q]);
        k.energy(r, unit(d_i), unit(d_j))
    };
    let mut checked = 0;
    for (dist, tilt_i, tilt_j) in [
        (0.6, 0.1_f64, 0.2_f64),
        (0.62, 0.45, 0.1),
        (0.7, 0.47, 0.5),
        (0.84, 0.2, 0.48),
        (1.0, 0.3, 0.46),
    ] {
        let a_i = [0.1, -0.2, 0.3];
        let a_j = [a_i[0] + dist, a_i[1] + 0.01, a_i[2] - 0.02];
        let b_i = [
            a_i[0] + tilt_i.cos(),
            a_i[1] + tilt_i.sin() * 0.6,
            a_i[2] + tilt_i.sin() * 0.8,
        ];
        let n_i = unit([b_i[0] - a_i[0], b_i[1] - a_i[1], b_i[2] - a_i[2]]);
        let b_i = [a_i[0] + n_i[0], a_i[1] + n_i[1], a_i[2] + n_i[2]];
        let n_j = unit([-tilt_j.cos(), -tilt_j.sin() * 0.8, tilt_j.sin() * 0.6]);
        let b_j = [a_j[0] + n_j[0], a_j[1] + n_j[1], a_j[2] + n_j[2]];
        let sites = [a_i, b_i, a_j, b_j];
        let r = std::array::from_fn(|q| a_j[q] - a_i[q]);
        let d_i = std::array::from_fn(|q| b_i[q] - a_i[q]);
        let d_j = std::array::from_fn(|q| b_j[q] - a_j[q]);
        let p = k.site_forces(r, d_i, d_j);
        assert!((p.upot - energy(&sites)).abs() <= 1e-12 * (1.0 + p.upot.abs()));
        let forces = [p.f_ai, p.f_bi, p.f_aj, p.f_bj];
        let scale = 1.0 + forces.iter().map(|f| norm2(*f).sqrt()).fold(0.0, f64::max);
        let h = 1e-6;
        for (site, f) in forces.iter().enumerate() {
            for axis in 0..3 {
                let mut up = sites;
                up[site][axis] += h;
                let mut down = sites;
                down[site][axis] -= h;
                let fd = -(energy(&up) - energy(&down)) / (2.0 * h);
                assert!(
                    (fd - f[axis]).abs() <= 1e-5 * scale,
                    "R = {dist}, site {site}, axis {axis}: {fd} against {}",
                    f[axis]
                );
            }
        }
        let net: [f64; 3] = std::array::from_fn(|q| forces.iter().map(|f| f[q]).sum());
        assert!(norm2(net).sqrt() <= 1e-9 * scale);
        let torque: [f64; 3] = sites.iter().zip(&forces).fold([0.0; 3], |t, (x, f)| {
            [
                t[0] + x[1] * f[2] - x[2] * f[1],
                t[1] + x[2] * f[0] - x[0] * f[2],
                t[2] + x[0] * f[1] - x[1] * f[0],
            ]
        });
        assert!(
            norm2(torque).sqrt() <= 1e-9 * scale,
            "R = {dist}: torque {torque:?}"
        );
        if norm2(p.f_bi) + norm2(p.f_bj) > 0.0 {
            checked += 1;
        }
    }
    assert!(
        checked >= 3,
        "the angular forces were exercised only {checked} times"
    );
}
