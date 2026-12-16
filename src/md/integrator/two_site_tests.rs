//! The two-site (LINCS) integrator against its definitions and the
//! Stage 2 validation checklist: the site forces as gradients, energy
//! conservation of second order, the momenta, the constraint, agreement
//! with the rotor as `dt -> 0`, an isolated dimer, and two monomers that
//! bond and unbond with the exact equilibrium probability.

use super::super::molecule_testing::{model_fluid, monomer, random};
use super::super::patchy_forces::PatchyForces;
use super::*;
use crate::potentials::{MODEL_EPSILON, MODEL_SIGMA, PatchyLj, PatchyLjParams};
use crate::system::displacement;

const LINCS: RigidBody = RigidBody::Lincs { iterations: 1 };

/// The site forces of the module documentation: `F+- = F / 2 +- (1 - n
/// n) t / l` for the centre force `F` and the generalized force `t`.
fn site_forces(f: [f64; 3], t: [f64; 3], n: [f64; 3], l: f64) -> [[f64; 3]; 2] {
    let t_perp = perpendicular(t, n);
    [
        add_scaled(f.map(|x| 0.5 * x), 1.0 / l, t_perp),
        add_scaled(f.map(|x| 0.5 * x), -1.0 / l, t_perp),
    ]
}

#[test]
fn the_site_forces_are_the_gradients_of_the_pair_energy() {
    // A pair inside the patch switch: the energy as a function of the
    // four site positions (c = (r+ + r-) / 2, n = (r+ - r-) / |r+ - r-|),
    // central differences against the site forces of both monomers.
    let kernel = PatchyLj::new(PatchyLjParams::model_reduced(-3.0, 7.0).unwrap()).unwrap();
    let l = 0.63;
    let tilt = |deg: f64, s: f64| {
        let a = deg.to_radians();
        unit([s * a.cos(), a.sin(), 0.3 * a.sin()])
    };
    let sites = |c: [f64; 3], n: [f64; 3]| [add_scaled(c, 0.5 * l, n), add_scaled(c, -0.5 * l, n)];
    let energy = |s: &[[f64; 3]; 4]| {
        let ci = add_scaled(s[0], 1.0, s[1]).map(|x| 0.5 * x);
        let cj = add_scaled(s[2], 1.0, s[3]).map(|x| 0.5 * x);
        let ni = unit(add_scaled(s[0], -1.0, s[1]));
        let nj = unit(add_scaled(s[2], -1.0, s[3]));
        kernel.energy(add_scaled(cj, -1.0, ci), ni, nj)
    };
    for (r, angle_i, angle_j) in [(0.62, 26.0, 25.0), (0.8, 27.5, 10.0), (1.0, 5.0, 28.0)] {
        let (ci, cj) = ([0.0; 3], [r, 0.0, 0.0]);
        let (ni, nj) = (tilt(angle_i, 1.0), tilt(angle_j, -1.0));
        let [a, b] = sites(ci, ni);
        let [c, d] = sites(cj, nj);
        let s0 = [a, b, c, d];
        let g = kernel.generalized_forces(add_scaled(cj, -1.0, ci), ni, nj);
        let [fa, fb] = site_forces(g.f, g.t_i, ni, l);
        let [fc, fd] = site_forces(g.f.map(|x| -x), g.t_j, nj, l);
        let analytic = [fa, fb, fc, fd];
        let scale = analytic
            .iter()
            .flatten()
            .fold(1.0, |m: f64, x| m.max(x.abs()));
        let h = 1e-6;
        for site in 0..4 {
            for k in 0..3 {
                let (mut up, mut down) = (s0, s0);
                up[site][k] += h;
                down[site][k] -= h;
                let numeric = -(energy(&up) - energy(&down)) / (2.0 * h);
                assert!(
                    (numeric - analytic[site][k]).abs() < 1e-6 * scale,
                    "r {r}, site {site}, axis {k}: {numeric} vs {}",
                    analytic[site][k]
                );
            }
        }
        // The sum is the centre force, the torque about the centre n x t.
        let torque = add_scaled(
            cross(ni.map(|x| 0.5 * l * x), fa),
            1.0,
            cross(ni.map(|x| -0.5 * l * x), fb),
        );
        let want = cross(ni, g.t_i);
        assert!((0..3).all(|k| (torque[k] - want[k]).abs() < 1e-9 * scale));
    }
}

/// 256 model monomers at `density`, 300 K, brought there by 0.4 ps of
/// SVR dynamics of the two-site integrator.
fn two_site_fluid(density: f64, seed: u32) -> (MoleculeStore, PatchyForces) {
    let (mut store, mut forces) = model_fluid(256, density, 300.0, seed);
    store.set_rigid_body(LINCS);
    let mut rng = random(seed + 1);
    for _ in 0..1000 {
        store.md_step(0.4, &mut forces.force_field());
        store.svr_step(300.0, 50.0, 0.4, &mut rng);
    }
    (store, forces)
}

/// The standard deviation of the total energy per monomer of NVE runs of
/// `duration` fs from `start` at every time step of `steps`, after
/// asserting no drift beyond it, zero momentum and the constraint.
fn energy_spreads(start: &(MoleculeStore, PatchyForces), duration: f64, steps: &[f64]) -> Vec<f64> {
    let n = start.0.len() as f64;
    steps
        .iter()
        .map(|&dt| {
            let (mut store, mut forces) = start.clone();
            let count = (duration / dt) as usize;
            let mut energies = Vec::with_capacity(count);
            let (mut momentum, mut residual) = (0.0_f64, 0.0_f64);
            for _ in 0..count {
                let step = store.md_step(dt, &mut forces.force_field());
                energies.push((step.potential_energy + store.kinetic_energy()) / n);
                momentum = store
                    .total_momentum()
                    .iter()
                    .fold(momentum, |m, x| m.max(x.abs()));
                residual = residual.max(store.constraint_residual());
            }
            let mean = energies.iter().sum::<f64>() / energies.len() as f64;
            let spread = (energies.iter().map(|e| (e - mean).powi(2)).sum::<f64>()
                / energies.len() as f64)
                .sqrt();
            let half = energies.len() / 2;
            let drift = energies[half..].iter().sum::<f64>() / (energies.len() - half) as f64
                - energies[..half].iter().sum::<f64>() / half as f64;
            eprintln!(
                "LINCS dt {dt} fs: energy std {spread:.3e} K/monomer, drift {drift:.3e}, |P| {momentum:.1e}, constraint {residual:.1e}"
            );
            assert!(drift.abs() < 3.0 * spread + 1e-3, "dt {dt}: drift {drift}");
            assert!(momentum < 1e-9, "dt {dt}: momentum {momentum}");
            assert!(residual < 1e-12, "dt {dt}: constraint {residual}");
            spread
        })
        .collect()
}

#[test]
fn lincs_conserves_energy_to_second_order_and_the_momentum_exactly() {
    // The dense fluid (rho* = 0.4), 2 ps of NVE at 0.1, 0.2 and 0.4 fs:
    // each doubling of the step quadruples the energy scatter.
    let spreads = energy_spreads(&two_site_fluid(0.4, 31), 2000.0, &[0.1, 0.2, 0.4]);
    for pair in spreads.windows(2) {
        let ratio = pair[1] / pair[0];
        assert!((2.8..5.5).contains(&ratio), "{spreads:?}");
    }
}

#[test]
fn a_dilute_periodic_gas_stays_stable() {
    // rho* = 0.01 (the Stage 1 densities), 20 ps of NVE at 0.4 fs: no
    // drift beyond the scatter, the momentum zero, the constraint held.
    let spreads = energy_spreads(&two_site_fluid(0.01, 41), 20_000.0, &[0.4]);
    assert!(spreads[0] < 0.05, "{spreads:?}");
}

/// A bonded dimer (facing patches at `r_b`) and two free monomers near it
/// in a box of 60 A, with the velocities of 262 K.
fn small_cluster(seed: u32) -> (MoleculeStore, PatchyForces) {
    let kernel = PatchyLj::model(-3.0, 7.0).unwrap();
    let rb = 0.6 * MODEL_SIGMA;
    let mut store = MoleculeStore::new([60.0; 3], vec![monomer()]);
    store.push([30.0, 30.0, 30.0], [1.0, 0.05, 0.0], 0);
    store.push([30.0 + rb, 30.0, 30.0], [-1.0, 0.0, 0.05], 0);
    store.push([30.0, 34.5, 30.5], [0.0, -1.0, 0.0], 0);
    store.push([33.0, 26.0, 29.0], [0.3, 1.0, 0.2], 0);
    store.init_velocities(MODEL_EPSILON, &mut random(seed));
    let mut forces = PatchyForces::new(kernel, 2.0);
    store.compute_forces(&mut forces.force_field());
    (store, forces)
}

#[test]
fn lincs_and_the_rotor_agree_as_the_step_shrinks() {
    // The same start integrated for 200 fs by both schemes: the largest
    // difference of the orientations falls as dt^2.
    let start = small_cluster(51);
    let difference = |dt: f64| {
        let (mut rotor, mut forces_r) = start.clone();
        let (mut sites, mut forces_s) = start.clone();
        sites.set_rigid_body(LINCS);
        for _ in 0..(200.0 / dt) as usize {
            rotor.md_step(dt, &mut forces_r.force_field());
            sites.md_step(dt, &mut forces_s.force_field());
        }
        (0..rotor.len())
            .flat_map(|i| {
                let (a, b) = (rotor.orientation(i), sites.orientation(i));
                (0..3).map(move |k| (a[k] - b[k]).abs())
            })
            .fold(0.0, f64::max)
    };
    let d: Vec<f64> = [0.4, 0.2, 0.1].iter().map(|&dt| difference(dt)).collect();
    eprintln!("rotor - LINCS, largest orientation difference after 200 fs: {d:?}");
    assert!(d[0] > 1e-9, "the schemes differ at a finite step: {d:?}");
    for pair in d.windows(2) {
        let ratio = pair[0] / pair[1];
        assert!((3.0..5.5).contains(&ratio), "{d:?}");
    }
}

#[test]
fn an_isolated_cluster_keeps_its_momentum_and_angular_momentum() {
    // Without periodic images in play the pair forces and torques
    // conserve the total angular momentum; LINCS keeps it to rounding.
    let (mut store, mut forces) = small_cluster(61);
    store.set_rigid_body(LINCS);
    let (p0, l0) = (store.total_momentum(), store.total_angular_momentum());
    let scale = l0.iter().fold(1e-3, |m: f64, x| m.max(x.abs()));
    for _ in 0..5000 {
        store.md_step(0.4, &mut forces.force_field());
    }
    let (p1, l1) = (store.total_momentum(), store.total_angular_momentum());
    for k in 0..3 {
        assert!((p1[k] - p0[k]).abs() < 1e-12, "momentum {p0:?} -> {p1:?}");
        assert!(
            (l1[k] - l0[k]).abs() < 1e-9 * scale,
            "angular momentum {l0:?} -> {l1:?}"
        );
    }
}

#[test]
fn an_isolated_dimer_stays_bonded_and_its_energy_error_is_second_order() {
    // A bonded dimer alone (the two free monomers taken away), 100 ps of
    // NVE: it vibrates in the inner well and never passes the barrier top
    // r_bar. Its patch angles reach 24.4 deg, inside the 3 deg switch to
    // theta_max = 27 deg, where the angular force is steepest: that, not
    // the bond stretch, sets the energy error, which falls as dt^2 (the
    // rotor shows the same errors).
    let (cluster, _) = small_cluster(71);
    let kernel = PatchyLj::model(-3.0, 7.0).unwrap();
    let r_bar = kernel.bond_cutoff();
    let run = |dt: f64| {
        let mut store = MoleculeStore::new([60.0; 3], vec![monomer()]);
        for i in 0..2 {
            store.push(cluster.core_position(i), cluster.orientation(i), 0);
            store.set_velocities(i, cluster.velocities[i], cluster.angular_velocities[i]);
        }
        store.set_rigid_body(LINCS);
        let mut forces = PatchyForces::new(kernel, 2.0);
        let e0 = store.compute_forces(&mut forces.force_field()) + store.kinetic_energy();
        let (mut largest_r, mut largest_de) = (0.0_f64, 0.0_f64);
        for _ in 0..(100_000.0 / dt) as usize {
            let step = store.md_step(dt, &mut forces.force_field());
            largest_r = largest_r.max(norm2(store.core_displacement(0, 1)).sqrt());
            largest_de =
                largest_de.max((step.potential_energy + store.kinetic_energy() - e0).abs());
        }
        eprintln!(
            "isolated dimer, dt {dt} fs: largest R {largest_r:.4} A (r_bar {r_bar:.4}), largest |dE| {largest_de:.2e} K"
        );
        assert!(largest_r < r_bar, "the dimer broke: R {largest_r}");
        largest_de
    };
    let (coarse, fine) = (run(0.4), run(0.2));
    assert!(coarse < 0.2 * MODEL_EPSILON, "{coarse} K");
    assert!((3.0..6.0).contains(&(coarse / fine)), "{coarse} {fine}");
}

/// A weak bond of a wide patch cut at 1.5 sigma (the fixture of the
/// Monte Carlo tests): at `0.7 epsilon` two molecules in a 12 A box are
/// bonded a good part of the time, and the bond forms and breaks often.
fn weak_params() -> PatchyLjParams {
    PatchyLjParams {
        cutoff: 1.5 * MODEL_SIGMA,
        patch_angle: 65.0,
        patch_width: 10.0,
        bond_epsilon: 4.0 * MODEL_EPSILON,
        barrier_energy: -0.4 * MODEL_EPSILON,
        ..PatchyLjParams::model(-3.0, 7.0).unwrap()
    }
}

/// The exact probability that two molecules in a cubic box of edge
/// `box_len` are within `r_c` of each other (every interacting pair in
/// the minimum image): `int_0^R_c 4 pi r^2 e^(-w/kT) dr / Z`, `Z = V - 4
/// pi r_cut^3 / 3 + int_0^r_cut 4 pi r^2 e^(-w/kT) dr` with the PMF `w`.
fn exact_bonded_probability(kernel: &PatchyLj, temperature: f64, box_len: f64) -> f64 {
    let integral = |b: f64| {
        let (a, panels) = (0.3 * MODEL_SIGMA, 20_000);
        let h = (b - a) / f64::from(panels);
        (0..=panels)
            .map(|i| {
                let r = a + f64::from(i) * h;
                let w = if i == 0 || i == panels {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * 4.0
                    * std::f64::consts::PI
                    * r
                    * r
                    * (-kernel.pmf(r, temperature) / temperature).exp()
            })
            .sum::<f64>()
            * h
            / 3.0
    };
    let rc = kernel.cutoff();
    let z = box_len.powi(3) - 4.0 / 3.0 * std::f64::consts::PI * rc.powi(3) + integral(rc);
    integral(kernel.bond_cutoff()) / z
}

#[test]
fn two_monomers_bond_and_unbond_with_the_exact_probability() {
    // Two monomers of the weak bond in a 12 A box under SVR dynamics with
    // the two-site integrator: they associate and dissociate many times,
    // and the time they spend bonded is the exact equilibrium
    // probability (canonical sampling of the configurations).
    let params = weak_params();
    let kernel = PatchyLj::new(params).unwrap();
    let temperature = 0.7 * MODEL_EPSILON;
    let box_len = 12.0;
    let exact = exact_bonded_probability(&kernel, temperature, box_len);
    let r_c = kernel.bond_cutoff();
    let reach = kernel.bond_reach();
    let mut store = MoleculeStore::new([box_len; 3], vec![monomer()]);
    store.push([2.0, 2.0, 2.0], [1.0, 0.0, 0.0], 0);
    store.push([8.0, 8.0, 8.0], [0.0, 1.0, 0.0], 0);
    let mut rng = random(81);
    store.init_velocities(temperature, &mut rng);
    store.set_rigid_body(LINCS);
    let mut forces = PatchyForces::new(kernel, 2.0);
    store.compute_forces(&mut forces.force_field());
    let (blocks, per_block) = (20, 400_000);
    let (mut bonded, mut associations, mut dissociations) = (Vec::new(), 0, 0);
    // The state of the pair: bonded (R < R_c) or apart (R > r_0); the
    // shell in between keeps the last state (no recrossing counts).
    let mut was_bonded = false;
    for _ in 0..blocks {
        let mut inside = 0_usize;
        for _ in 0..per_block {
            store.md_step(0.5, &mut forces.force_field());
            store.svr_step(temperature, 100.0, 0.5, &mut rng);
            let r = norm2(displacement(
                store.core_position(1),
                store.core_position(0),
                store.length(),
            ))
            .sqrt();
            if r < r_c {
                inside += 1;
                if !was_bonded {
                    associations += 1;
                    was_bonded = true;
                }
            } else if r > reach && was_bonded {
                dissociations += 1;
                was_bonded = false;
            }
        }
        bonded.push(inside as f64 / f64::from(per_block));
    }
    let n = bonded.len() as f64;
    let mean = bonded.iter().sum::<f64>() / n;
    let error = (bonded.iter().map(|b| (b - mean).powi(2)).sum::<f64>() / (n - 1.0) / n).sqrt();
    eprintln!(
        "two monomers, 4 ns: bonded {mean:.4} +- {error:.4} (exact {exact:.4}); {associations} associations, {dissociations} dissociations"
    );
    assert!(associations >= 20 && dissociations >= 20);
    assert!(
        (mean - exact).abs() < 4.0 * error + 2e-3,
        "bonded {mean} +- {error}, exact {exact}"
    );
}

#[test]
fn without_corrections_lincs_stretches_by_order_dt_squared() {
    // With no correction for the rotational lengthening the projection
    // leaves |d| = (l^2 + (dt v_perp)^2)^(1/2): a relative stretch of
    // order dt^2 (renormalized afterwards); one correction removes it.
    let (start, forces) = two_site_fluid(0.4, 91);
    let stretch = |iterations: u32, dt: f64| {
        let (mut store, mut forces) = (start.clone(), forces.clone());
        store.set_rigid_body(RigidBody::Lincs { iterations });
        store.md_step(dt, &mut forces.force_field());
        store.constraint_residual()
    };
    let (a, b) = (stretch(0, 0.4), stretch(0, 0.8));
    assert!(a > 1e-9 && (3.5..4.5).contains(&(b / a)), "{a} {b}");
    assert!(stretch(1, 0.8) < 1e-14);
}
