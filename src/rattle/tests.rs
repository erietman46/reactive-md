//! Tests of the RATTLE dynamics, the currents, the correlators and the
//! Monte Carlo of `rattle`.

use rand::SeedableRng;
use rand_xoshiro::Xoshiro256PlusPlus;

use super::correlate::{MultiTau, OrderN};
use super::forces::{Forces, compute};
use super::integrator::{Thermostat, constraint_forces, init_velocities, step, temperature};
use super::neighbors::NeighborList;
use super::observables::{currents, energy_moment, internal_moment};
use super::potential::{Model, ModelParams};
use super::state::{Mechanics, State, cross, dot, sub};
use crate::random::{standard_normal, uniform};

fn model() -> Model {
    Model::new(ModelParams::new(9.244_413_891_1, -0.090_044_491_5)).unwrap()
}

fn rng(seed: u64) -> Xoshiro256PlusPlus {
    Xoshiro256PlusPlus::seed_from_u64(seed)
}

/// A bonded dimer (R = 0.6, facing along x, slightly tilted) in a big box at T = 1.
fn dimer(seed: u64) -> State {
    let mut s = State::new(30.0, Mechanics::default());
    s.push([15.0, 15.0, 15.0], [1.0, 0.05, 0.0]);
    s.push([15.6, 15.0, 15.0], [-1.0, 0.0, 0.08]);
    init_velocities(&mut s, 1.0, &mut rng(seed));
    s
}

/// A compact cluster of monomers in the middle of a big box (no image interacts).
fn cluster(n: usize, seed: u64) -> State {
    let mut r = rng(seed);
    let mut s = State::new(40.0, Mechanics::default());
    let mut placed: Vec<[f64; 3]> = Vec::new();
    while placed.len() < n {
        let p = [
            18.0 + 4.0 * uniform(&mut r),
            18.0 + 4.0 * uniform(&mut r),
            18.0 + 4.0 * uniform(&mut r),
        ];
        if placed
            .iter()
            .all(|q| dot(sub(*q, p), sub(*q, p)) > 1.1 * 1.1)
        {
            placed.push(p);
            s.push(p, super::run::random_unit(&mut r));
        }
    }
    init_velocities(&mut s, 1.0, &mut r);
    s
}

struct Sim {
    s: State,
    f: Forces,
    list: NeighborList,
    m: Model,
}

impl Sim {
    fn new(s: State) -> Sim {
        let m = model();
        let mut list = NeighborList::new(m.params.r_c, 0.3);
        list.build(&s);
        let mut f = Forces::new(s.len());
        compute(&s, &m, &list, &mut f, true);
        Sim { s, f, list, m }
    }
    fn step(&mut self, dt: f64, detail: bool) {
        step(
            &mut self.s,
            &mut self.f,
            &self.m,
            &mut self.list,
            dt,
            Thermostat::None,
            &mut rng(0),
            detail,
        )
        .unwrap();
    }
    fn energy(&self) -> f64 {
        let (a, b) = self.s.kinetic_energies();
        self.f.energy + a + b
    }
}

#[test]
fn a_free_monomer_rotates_rigidly_and_conserves_everything() {
    let mut s = State::new(20.0, Mechanics::default());
    s.push([3.0, 4.0, 5.0], [0.0, 0.0, 1.0]);
    s.vel_a[0] = [0.3, -0.1, 0.2 - 1.5];
    s.vel_b[0] = [0.3 + 1.0, -0.1, 0.2 + 1.5];
    // make it consistent: relative velocity perpendicular to d
    s.vel_a[0][2] = 0.2;
    s.vel_b[0][2] = 0.2;
    let mut sim = Sim::new(s);
    let e0 = sim.energy();
    let p0 = sim.s.momentum();
    let l0 = sim.s.angular_momentum();
    for _ in 0..20_000 {
        sim.step(1e-3, false);
    }
    assert!((sim.energy() - e0).abs() < 1e-12 * e0);
    let p = sim.s.momentum();
    let l = sim.s.angular_momentum();
    for k in 0..3 {
        assert!((p[k] - p0[k]).abs() < 1e-14);
        assert!((l[k] - l0[k]).abs() < 1e-11, "{l:?} {l0:?}");
    }
    let (cp, cv) = sim.s.constraint_errors();
    assert!(cp < 1e-14 && cv < 1e-14, "{cp} {cv}");
    // the instantaneous constraint force of a free rotor is centripetal: -mu |u|^2 d
    let g = constraint_forces(&sim.s, &sim.f);
    let u = sub(sim.s.vel_b[0], sim.s.vel_a[0]);
    let want = sim.s.bond[0].map(|x| -0.25 * dot(u, u) * x);
    for k in 0..3 {
        assert!((g[0][k] - want[k]).abs() < 1e-12);
    }
}

#[test]
fn the_dimer_energy_error_is_second_order_and_the_bond_holds() {
    let errs: Vec<f64> = [4e-4, 2e-4, 1e-4]
        .iter()
        .map(|&dt| {
            let mut sim = Sim::new(dimer(1));
            let e0 = sim.energy();
            let mut worst = 0.0_f64;
            let n = (2.0 / dt) as usize;
            for _ in 0..n {
                sim.step(dt, false);
                worst = worst.max((sim.energy() - e0).abs());
            }
            let r = dot(sim.s.separation(0, 1), sim.s.separation(0, 1)).sqrt();
            assert!(r < 0.75, "the bond broke: R = {r}");
            worst
        })
        .collect();
    for w in errs.windows(2) {
        let ratio = w[0] / w[1];
        assert!(ratio > 3.0 && ratio < 5.0, "ratio {ratio} ({errs:?})");
    }
}

#[test]
fn an_isolated_cluster_conserves_momentum_and_angular_momentum() {
    let mut sim = Sim::new(cluster(12, 4));
    let p0 = sim.s.momentum();
    let l0 = sim.s.angular_momentum();
    let e0 = sim.energy();
    for _ in 0..20_000 {
        sim.step(1e-4, false);
    }
    let p = sim.s.momentum();
    let l = sim.s.angular_momentum();
    let scale = 1.0 + dot(l0, l0).sqrt();
    for k in 0..3 {
        assert!((p[k] - p0[k]).abs() < 1e-12, "{p:?}");
        assert!((l[k] - l0[k]).abs() < 1e-10 * scale, "{l:?} {l0:?}");
    }
    assert!(
        (sim.energy() - e0).abs() < 1e-3 * sim.s.len() as f64,
        "{} {}",
        sim.energy(),
        e0
    );
}

#[test]
fn reversed_velocities_retrace_the_path() {
    let mut sim = Sim::new(cluster(8, 5));
    let start: Vec<[f64; 3]> = (0..sim.s.len()).map(|i| sim.s.a_unwrapped(i)).collect();
    for _ in 0..3000 {
        sim.step(2e-4, false);
    }
    for i in 0..sim.s.len() {
        sim.s.vel_a[i] = sim.s.vel_a[i].map(|x| -x);
        sim.s.vel_b[i] = sim.s.vel_b[i].map(|x| -x);
    }
    for _ in 0..3000 {
        sim.step(2e-4, false);
    }
    for (i, p) in start.iter().enumerate() {
        let q = sim.s.a_unwrapped(i);
        for k in 0..3 {
            assert!((q[k] - p[k]).abs() < 1e-7, "{i}: {q:?} vs {p:?}");
        }
    }
}

#[test]
fn the_energy_current_is_the_rate_of_the_energy_moment() {
    // J = d/dt sum_i X_i e_i, checked by central differences along an
    // isolated (non-wrapping) trajectory with close encounters.
    let mut sim = Sim::new(cluster(10, 6));
    let dt = 2e-5;
    for _ in 0..2000 {
        sim.step(dt, true);
    }
    let mut checked = 0;
    for _ in 0..40 {
        let m0 = energy_moment(&sim.s, &sim.f);
        sim.step(dt, true);
        let c = currents(&sim.s, &sim.f);
        sim.step(dt, true);
        let m2 = energy_moment(&sim.s, &sim.f);
        for k in 0..3 {
            let fd = (m2[k] - m0[k]) / (2.0 * dt);
            let scale = 1.0 + c.j_vir[k].abs() + c.j_kin[k].abs();
            assert!(
                (fd - c.j[k]).abs() < 2e-5 * scale,
                "axis {k}: fd {fd} vs J {}",
                c.j[k]
            );
        }
        checked += 1;
        for _ in 0..50 {
            sim.step(dt, true);
        }
    }
    assert_eq!(checked, 40);
}

#[test]
fn site_and_molecular_pressure_differ_by_a_time_derivative() {
    // P_site V - P_mol V = d/dt sum_s m_s (r_s - X)(v_s - V), exactly.
    let mut sim = Sim::new(cluster(10, 8));
    let dt = 5e-6;
    for _ in 0..2000 {
        sim.step(dt, true);
    }
    for _ in 0..20 {
        let a = internal_moment(&sim.s);
        sim.step(dt, true);
        let c = currents(&sim.s, &sim.f);
        sim.step(dt, true);
        let b = internal_moment(&sim.s);
        for k in 0..9 {
            let fd = (b[k] - a[k]) / (2.0 * dt);
            let diff = c.pv_site[k] - c.pv_mol[k];
            assert!(
                (fd - diff).abs() < 1e-5 * (1.0 + diff.abs()),
                "component {k}: {fd} vs {diff}"
            );
        }
        for _ in 0..400 {
            sim.step(dt, true);
        }
    }
}

#[test]
fn langevin_gives_equipartition_and_the_constraints_hold() {
    // A dilute gas thermostatted at T = 1: translation and rotation equilibrate.
    let mut r = rng(12);
    let mut s = State::new(24.0, Mechanics::default());
    for i in 0..216 {
        let (x, y, z) = (i / 36, (i / 6) % 6, i % 6);
        s.push(
            [
                4.0 * f64::from(x) + 2.0,
                4.0 * f64::from(y) + 2.0,
                4.0 * f64::from(z) + 2.0,
            ],
            super::run::random_unit(&mut r),
        );
    }
    init_velocities(&mut s, 3.0, &mut r);
    let m = model();
    let mut list = NeighborList::new(m.params.r_c, 0.3);
    list.build(&s);
    let mut f = Forces::new(s.len());
    compute(&s, &m, &list, &mut f, false);
    let th = Thermostat::Langevin {
        gamma: 5.0,
        temperature: 1.0,
    };
    for _ in 0..4000 {
        step(&mut s, &mut f, &m, &mut list, 1e-3, th, &mut r, false).unwrap();
    }
    let (mut tt, mut tr, mut k) = (0.0, 0.0, 0.0);
    for _ in 0..20_000 {
        step(&mut s, &mut f, &m, &mut list, 1e-3, th, &mut r, false).unwrap();
        let (a, b) = s.kinetic_energies();
        tt += 2.0 * a / (3.0 * s.len() as f64);
        tr += b / s.len() as f64;
        k += 1.0;
    }
    let (tt, tr) = (tt / k, tr / k);
    assert!((tt - 1.0).abs() < 0.02, "T_trans {tt}");
    assert!((tr - 1.0).abs() < 0.02, "T_rot {tr}");
    let (cp, cv) = s.constraint_errors();
    assert!(cp < 1e-13 && cv < 1e-13);
    assert!((temperature(&s, false) - 1.0).abs() < 0.2);
}

#[test]
fn multitau_matches_the_direct_autocorrelation() {
    // An AR(1) process with known correlation phi^k.
    let mut r = rng(2);
    let phi: f64 = 0.95;
    let mut x = 0.0;
    let mut mt = MultiTau::new(1, vec![(0, 0)], 16, 2, 10, 1.0);
    let n = 400_000;
    for _ in 0..n {
        x = phi * x + (1.0 - phi * phi).sqrt() * standard_normal(&mut r);
        mt.add(&[x]);
    }
    let (lags, vals) = mt.result();
    for (lag, v) in lags.iter().zip(&vals) {
        if *lag <= 15.0 {
            let want = phi.powf(*lag);
            assert!((v[0] - want).abs() < 0.02, "lag {lag}: {} vs {want}", v[0]);
        }
    }
    // the trapezoid integral over the lags agrees with the exact integral of
    // the interpolated correlation phi^t, 1/ln(1/phi) = 19.50 (to the
    // statistical error of the long-lag tail)
    let mut integral = 0.0;
    let mut exact = 0.0;
    for w in 0..lags.len() - 1 {
        if lags[w + 1] > 200.0 {
            break;
        }
        integral += 0.5 * (vals[w][0] + vals[w + 1][0]) * (lags[w + 1] - lags[w]);
        exact += 0.5 * (phi.powf(lags[w]) + phi.powf(lags[w + 1])) * (lags[w + 1] - lags[w]);
    }
    assert!(
        (integral - exact).abs() < 0.1 * exact,
        "{integral} vs {exact}"
    );
}

#[test]
fn order_n_msd_is_exact_for_ballistic_motion() {
    let mut on = OrderN::new(10, 4, 0.5);
    let v = [[1.0, 2.0, -1.0], [0.0, 0.5, 0.0]];
    for k in 0..5000 {
        let t = 0.5 * f64::from(k);
        let x: Vec<[f64; 3]> = v.iter().map(|u| u.map(|c| c * t)).collect();
        on.add(&x);
    }
    let v2 = f64::midpoint(6.0, 0.25);
    for (lag, msd, _, _) in on.result() {
        assert!(
            (msd - v2 * lag * lag).abs() < 1e-9 * (1.0 + msd),
            "{lag} {msd}"
        );
    }
}

#[test]
fn shake_and_the_velocity_constraint_are_exact_with_unequal_masses() {
    let mech = Mechanics {
        m_a: 0.7,
        m_b: 0.3,
        l: 1.0,
    };
    let mut s = State::new(30.0, mech);
    s.push([10.0, 10.0, 10.0], [1.0, 0.0, 0.0]);
    s.push([10.6, 10.0, 10.0], [-1.0, 0.0, 0.0]);
    init_velocities(&mut s, 1.0, &mut rng(3));
    let m = model();
    let mut list = NeighborList::new(m.params.r_c, 0.3);
    list.build(&s);
    let mut f = Forces::new(2);
    compute(&s, &m, &list, &mut f, false);
    let p0 = s.momentum();
    for _ in 0..5000 {
        step(
            &mut s,
            &mut f,
            &m,
            &mut list,
            2e-4,
            Thermostat::None,
            &mut rng(0),
            false,
        )
        .unwrap();
    }
    let (cp, cv) = s.constraint_errors();
    assert!(cp < 1e-14 && cv < 1e-13, "{cp} {cv}");
    let p = s.momentum();
    for k in 0..3 {
        assert!((p[k] - p0[k]).abs() < 1e-13);
    }
    let _ = cross(p, p0);
}

#[test]
fn neighbor_list_matches_all_pairs() {
    let mut r = rng(21);
    let mut s = State::new(15.0, Mechanics::default());
    for _ in 0..300 {
        let p = [
            15.0 * uniform(&mut r),
            15.0 * uniform(&mut r),
            15.0 * uniform(&mut r),
        ];
        s.push(p, super::run::random_unit(&mut r));
    }
    let mut list = NeighborList::new(2.5, 0.3);
    list.build(&s);
    let mut want = Vec::new();
    for i in 0..300 {
        for j in i + 1..300 {
            let d = s.separation(i, j);
            if dot(d, d) < 2.8 * 2.8 {
                want.push((i as u32, j as u32));
            }
        }
    }
    let mut got = list.pairs.clone();
    got.sort_unstable();
    assert_eq!(got, want);
}

#[test]
fn two_monomer_monte_carlo_gives_the_exact_bonded_probability() {
    // Two monomers in V: P(R < r_t) = 2K / (V - 2 B2) with K, B2 of the
    // quadrature (pipeline/models/database.json, model D4_dW7).
    let dir = std::env::temp_dir().join(format!("rattle_mc_two_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let k = 6.916_203_749;
    let b2 = -11.091;
    let rt = 0.837_246;
    let l: f64 = 6.0;
    let cfg_json = serde_json::json!({
        "id": "two", "model": {"eps_b": 10.244_423_031_7, "u_h": -0.089_525_336_1},
        "n": 2, "density": 2.0 / l.powi(3), "seed": 3,
        "mc": {"equilibration_cycles": 2000, "production_cycles": 600_000, "sample_every": 1,
               "structure_every": 0, "bond_cutoffs": [rt], "primary": 0,
               "probabilities": [0.3, 0.1, 0.1, 0.5]}
    });
    let cfg: super::config::RunConfig = serde_json::from_value(cfg_json).unwrap();
    let code = super::mc::run_mc(&cfg, &dir, &crate::simulation::status::Stop::new()).unwrap();
    assert_eq!(code, 0);
    let raw = std::fs::read(dir.join("mc_samples.bin")).unwrap();
    let vals: Vec<f64> = raw
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect();
    let ncol = 3 + 1 + 8 + 1;
    let rows = vals.len() / ncol;
    let bonded: f64 = (0..rows).map(|r| vals[r * ncol + 3]).sum::<f64>() / rows as f64;
    let want = 2.0 * k / (l.powi(3) - 2.0 * b2);
    // binomial error with correlated samples: allow 6 %
    assert!(
        (bonded - want).abs() < 0.06 * want,
        "P = {bonded} vs {want}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn point_particles_are_a_conservative_lennard_jones_gas() {
    // The monatomic benchmark mode (m_b = 0, nonreactive model): energy and
    // momentum are conserved, the temperature counts 3N - 3 degrees of
    // freedom, there is no rotational energy and J = d/dt sum X e still holds.
    let mut p = ModelParams::new(9.244_413_891_1, -0.090_044_491_5);
    p.nonreactive = true;
    let m = Model::new(p).unwrap();
    let mech = Mechanics {
        m_a: 1.0,
        m_b: 0.0,
        l: 1.0,
    };
    let mut r = rng(31);
    let mut s = State::new(40.0, mech);
    let mut placed: Vec<[f64; 3]> = Vec::new();
    while placed.len() < 12 {
        let q = [
            18.0 + 4.0 * uniform(&mut r),
            18.0 + 4.0 * uniform(&mut r),
            18.0 + 4.0 * uniform(&mut r),
        ];
        if placed.iter().all(|x| dot(sub(*x, q), sub(*x, q)) > 1.0) {
            placed.push(q);
            s.push(q, super::run::random_unit(&mut r));
        }
    }
    init_velocities(&mut s, 1.0, &mut r);
    assert!((temperature(&s, true) - 1.0).abs() < 1e-12);
    let mut list = NeighborList::new(m.params.r_c, 0.3);
    list.build(&s);
    let mut f = Forces::new(s.len());
    compute(&s, &m, &list, &mut f, true);
    let e = |s: &State, f: &Forces| {
        let (a, b) = s.kinetic_energies();
        assert!(b.abs() < 1e-14, "rotational energy {b}");
        f.energy + a
    };
    let e0 = e(&s, &f);
    let dt = 1e-3;
    let mut worst: f64 = 0.0;
    for k in 0..4000 {
        if k % 500 == 0 {
            let m0 = energy_moment(&s, &f);
            let h = 1e-5;
            step(
                &mut s,
                &mut f,
                &m,
                &mut list,
                h,
                Thermostat::None,
                &mut rng(0),
                true,
            )
            .unwrap();
            let c = currents(&s, &f);
            step(
                &mut s,
                &mut f,
                &m,
                &mut list,
                h,
                Thermostat::None,
                &mut rng(0),
                true,
            )
            .unwrap();
            let m2 = energy_moment(&s, &f);
            for q in 0..3 {
                let fd = (m2[q] - m0[q]) / (2.0 * h);
                assert!(
                    (fd - c.j[q]).abs() < 1e-4 * (1.0 + c.j[q].abs()),
                    "J {fd} vs {}",
                    c.j[q]
                );
                assert!(c.constraint_virial.abs() < 1e-14);
            }
        }
        step(
            &mut s,
            &mut f,
            &m,
            &mut list,
            dt,
            Thermostat::None,
            &mut rng(0),
            true,
        )
        .unwrap();
        worst = worst.max((e(&s, &f) - e0).abs());
        for i in 0..s.len() {
            assert_eq!(s.vel_b[i], s.vel_a[i]);
        }
    }
    assert!(worst < 2e-3, "energy error {worst}");
    let p = s.momentum();
    assert!(dot(p, p).sqrt() < 1e-12);
}

#[test]
fn an_interrupted_time_step_scan_resumes_to_the_same_result() {
    use super::timestep::{ScanConfig, ScanRun, Scenario, scan};
    let cfg = ScanConfig {
        model: ModelParams::new(9.244_413_891_1, -0.090_044_491_5),
        model_id: "D3_dW7".into(),
        dts: vec![1e-3, 2e-3],
        scenarios: vec![Scenario::Dimer, Scenario::MonomerMonomer],
        replicas: 2,
        duration: 0.5,
        fluid_duration: 0.0,
        fluid_state: None,
        temperature: 1.0,
        seed: 11,
        surfaces: [0.70, 0.8366, 1.30],
        samples: 50,
    };
    let dir = std::env::temp_dir().join(format!("rattle_scan_resume_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let partial = dir.join("timestep_results.partial.jsonl");
    let _ = std::fs::remove_file(&partial);
    let strip = |runs: &[ScanRun]| -> Vec<serde_json::Value> {
        runs.iter()
            .map(|r| {
                let mut v = serde_json::to_value(r).unwrap();
                v.as_object_mut().unwrap().remove("wall_seconds");
                v
            })
            .collect()
    };
    let whole = scan(&cfg, &dir, None).unwrap();
    assert_eq!(whole.len(), 8);
    // a scan killed after three sub-runs, in the middle of writing the fourth
    let first = scan(&cfg, &dir, Some(&partial)).unwrap();
    assert_eq!(strip(&first), strip(&whole));
    let text = std::fs::read_to_string(&partial).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 9, "the configuration and one line per sub-run");
    let cut = format!(
        "{}\n{}\n",
        lines[..4].join("\n"),
        &lines[4][..lines[4].len() / 2]
    );
    std::fs::write(&partial, cut).unwrap();
    let resumed = scan(&cfg, &dir, Some(&partial)).unwrap();
    assert_eq!(strip(&resumed), strip(&whole), "resumed = uninterrupted");
    for k in 0..3 {
        assert_eq!(
            resumed[k].wall_seconds.to_bits(),
            first[k].wall_seconds.to_bits(),
            "sub-run {k} taken from the file"
        );
    }
    // the partial file of another configuration is not used
    let mut other = cfg.clone();
    other.seed = 12;
    let again = scan(&other, &dir, Some(&partial)).unwrap();
    assert_ne!(strip(&again), strip(&whole));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn an_extended_monte_carlo_production_equals_a_longer_run() {
    // A finished run whose production is lengthened continues its Markov
    // chain: samples and final state equal those of a run started with the
    // longer production. Any other change of the configuration is refused.
    let base = std::env::temp_dir().join(format!("rattle_mc_extend_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&base);
    let cfg = |production: u64, seed: u64| -> super::config::RunConfig {
        serde_json::from_value(serde_json::json!({
            "id": "ext", "model": {"eps_b": 9.244_413_891_1, "u_h": -0.090_044_491_5},
            "n": 64, "density": 0.02, "seed": seed,
            "mc": {"equilibration_cycles": 100, "production_cycles": production, "sample_every": 1,
                   "structure_every": 5, "bond_cutoffs": [0.8366], "primary": 0,
                   "probabilities": [0.4, 0.2, 0.2, 0.2]}
        }))
        .unwrap()
    };
    let stop = crate::simulation::status::Stop::new();
    let (short, long) = (base.join("short"), base.join("long"));
    assert_eq!(super::mc::run_mc(&cfg(300, 5), &short, &stop).unwrap(), 0);
    assert_eq!(
        super::mc::run_mc(&cfg(700, 5), &short, &stop).unwrap(),
        0,
        "extension"
    );
    assert_eq!(super::mc::run_mc(&cfg(700, 5), &long, &stop).unwrap(), 0);
    for f in ["mc_samples.bin", "state.json"] {
        let (a, b) = (
            std::fs::read(short.join(f)).unwrap(),
            std::fs::read(long.join(f)).unwrap(),
        );
        assert!(!a.is_empty() && a == b, "{f} differs");
    }
    let structure = |d: &std::path::Path| -> serde_json::Value {
        let v: serde_json::Value =
            serde_json::from_slice(&std::fs::read(d.join("mc_results.json")).unwrap()).unwrap();
        v["structure"].clone()
    };
    assert_eq!(structure(&short), structure(&long));
    // a shorter production or another seed is not an extension
    assert!(super::mc::run_mc(&cfg(500, 5), &short, &stop).is_err());
    assert!(super::mc::run_mc(&cfg(900, 6), &short, &stop).is_err());
    let _ = std::fs::remove_dir_all(&base);
}

#[test]
fn an_md_run_stopped_and_killed_mid_production_resumes_bit_for_bit() {
    // The cluster runs are cut by wall-time limits and occasionally killed:
    // a clean stop writes a checkpoint at the stop; a kill leaves series rows
    // written after the last checkpoint, which the restart discards. Either
    // way every series (including the running integrals G_* of the stress,
    // the Helfand moments) equals that of an uninterrupted run.
    let base = std::env::temp_dir().join(format!("rattle_md_restart_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&base);
    let cfg = |wall: f64, every: u64| -> super::config::RunConfig {
        serde_json::from_value(serde_json::json!({
            "id": "rs", "model_id": "D2_dW6.5",
            "model": {"eps_b": 9.236_929_430_277_716, "u_h": -0.592_168_878_365_363_8, "r_b": 0.6, "r_h": 0.85,
                      "r_c": 2.5, "theta_in_deg": 24.0, "theta_out_deg": 30.0},
            "mechanics": {"m_a": 0.5, "m_b": 0.5, "l": 1.0}, "n": 64, "density": 0.05, "temperature": 1.0,
            "seed": 3, "dt": 0.0002, "skin": 0.3, "init": {"from": "lattice"},
            "stages": [
                {"name": "prep", "kind": {"type": "langevin", "gamma": 1.0}, "time": 0.4, "sample": false,
                 "rescale_at_start": false},
                {"name": "prod", "kind": {"type": "nve"}, "time": 2.0, "sample": true, "rescale_at_start": false}],
            "sampling": {"bond_cutoffs": [0.835_774_741_120_062, 0.9], "primary": 0, "thermo_every": 50,
                         "currents_every": 5, "series_every": 4, "bonds_every": 50, "kinetics_every": 5,
                         "structure_every": 500, "diffusion_every": 100},
            "checkpoint": {"every_steps": every, "every_seconds": 0.0, "max_wall_seconds": wall}
        }))
        .unwrap()
    };
    let stop = crate::simulation::status::Stop::new();
    let (whole, stopped, killed) = (
        base.join("whole"),
        base.join("stopped"),
        base.join("killed"),
    );
    assert_eq!(
        super::run::run_md(&cfg(0.0, 3000), &whole, &stop).unwrap(),
        0
    );
    // stopped by the wall-time limit every 1000 steps: 12 segments
    let mut segments = 0;
    loop {
        segments += 1;
        match super::run::run_md(&cfg(1e-9, 3000), &stopped, &stop).unwrap() {
            0 => break,
            2 => assert!(segments < 100),
            c => panic!("exit {c}"),
        }
    }
    assert!(segments > 5, "{segments} segments");
    // killed: stopped once, then rows appended after the checkpoint (written before the kill)
    assert_eq!(
        super::run::run_md(&cfg(1e-9, 3000), &killed, &stop).unwrap(),
        2
    );
    for f in ["thermo.bin", "currents.bin", "bonds.bin"] {
        let mut b = std::fs::read(killed.join(f)).unwrap();
        let extra: Vec<u8> = b.iter().rev().take(8 * 64).copied().collect();
        b.extend_from_slice(&extra);
        std::fs::write(killed.join(f), b).unwrap();
    }
    let mut k = 0;
    while super::run::run_md(&cfg(1e-9, 3000), &killed, &stop).unwrap() == 2 {
        k += 1;
        assert!(k < 100);
    }
    for dir in [&stopped, &killed] {
        for f in [
            "thermo.bin",
            "currents.bin",
            "bonds.bin",
            "events.bin",
            "state.json",
        ] {
            let (a, b) = (
                std::fs::read(dir.join(f)).unwrap(),
                std::fs::read(whole.join(f)).unwrap(),
            );
            assert!(a == b, "{} {f} differs", dir.display());
        }
    }
    let _ = std::fs::remove_dir_all(&base);
}

#[test]
fn a_longer_last_md_stage_extends_a_completed_run_exactly() {
    // A finished MD run whose last stage is lengthened continues from its
    // checkpoint (the open bond events were not censored in it): series,
    // events and final state equal those of a run planned that long. Any
    // other change of the configuration is refused.
    let base = std::env::temp_dir().join(format!("rattle_md_extend_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&base);
    let cfg = |prod: f64, seed: u64| -> super::config::RunConfig {
        serde_json::from_value(serde_json::json!({
            "id": "ext", "model_id": "D3_dW6.5",
            "model": {"eps_b": 9.236_929_430_277_716, "u_h": -0.592_168_878_365_363_8, "r_b": 0.6, "r_h": 0.85,
                      "r_c": 2.5, "theta_in_deg": 24.0, "theta_out_deg": 30.0},
            "mechanics": {"m_a": 0.5, "m_b": 0.5, "l": 1.0}, "n": 64, "density": 0.05, "temperature": 1.0,
            "seed": seed, "dt": 0.0002, "skin": 0.3, "init": {"from": "lattice"},
            "stages": [
                {"name": "prep", "kind": {"type": "langevin", "gamma": 1.0}, "time": 1.0, "sample": false,
                 "rescale_at_start": false},
                {"name": "prod", "kind": {"type": "nve"}, "time": prod, "sample": true, "rescale_at_start": false}],
            "sampling": {"bond_cutoffs": [0.835_774_741_120_062, 0.9], "primary": 0, "thermo_every": 50,
                         "currents_every": 5, "series_every": 4, "bonds_every": 50, "kinetics_every": 5,
                         "structure_every": 500, "diffusion_every": 100},
            "checkpoint": {"every_steps": 2_000_000, "every_seconds": 0.0, "max_wall_seconds": 0.0}
        }))
        .unwrap()
    };
    let stop = crate::simulation::status::Stop::new();
    let (short, long) = (base.join("short"), base.join("long"));
    assert_eq!(super::run::run_md(&cfg(2.0, 5), &short, &stop).unwrap(), 0);
    assert_eq!(
        super::run::run_md(&cfg(5.0, 5), &short, &stop).unwrap(),
        0,
        "extension"
    );
    assert_eq!(super::run::run_md(&cfg(5.0, 5), &long, &stop).unwrap(), 0);
    for f in [
        "thermo.bin",
        "currents.bin",
        "bonds.bin",
        "events.bin",
        "state.json",
    ] {
        let (a, b) = (
            std::fs::read(short.join(f)).unwrap(),
            std::fs::read(long.join(f)).unwrap(),
        );
        assert!(a == b, "{f} differs");
        assert!(!a.is_empty() || f == "events.bin", "{f} is empty");
    }
    // a shorter last stage or another seed is not an extension
    assert!(super::run::run_md(&cfg(4.0, 5), &short, &stop).is_err());
    assert!(super::run::run_md(&cfg(6.0, 6), &short, &stop).is_err());
    let _ = std::fs::remove_dir_all(&base);
}
