//! The core-and-dummy monomer (the note's drawing): the Lennard-Jones
//! centre `A` and a dummy site `B = A + l n`, each of mass `m / 2`, so the
//! centre of mass is `A + (l / 2) n` and `I = m l^2 / 4`. Both integrators
//! against an explicit velocity Verlet of the two sites with exact
//! RATTLE, the conservation laws, the virial about the centres of mass
//! and the agreement of the rotor with LINCS.

use super::super::molecule_testing::{model_fluid, monomer, random};
use super::super::patchy_forces::PatchyForces;
use super::*;
use crate::md::MonomerModel;
use crate::potentials::{CoreTail, MODEL_EPSILON, MODEL_SIGMA, PatchyLj, PatchyLjParams};
use crate::units;

const LINCS: RigidBody = RigidBody::Lincs { iterations: 1 };

/// The core-and-dummy monomer of the model: `l = sigma`.
fn core_and_dummy() -> MonomerModel {
    MonomerModel::core_and_dummy(monomer().mass, MODEL_SIGMA)
}

/// The molecules of `store` (positions of the Lennard-Jones centres,
/// orientations, centre-of-mass and angular velocities) as monomers of
/// `model` in a store of the same box.
fn with_model(store: &MoleculeStore, model: MonomerModel) -> MoleculeStore {
    let mut out = MoleculeStore::new(store.length(), vec![model]);
    for i in 0..store.len() {
        out.push(store.core_unwrapped(i), store.orientation(i), 0);
        out.set_velocities(
            i,
            store.centre_of_mass_velocity(i),
            store.angular_velocity(i),
        );
    }
    out
}

/// `e` turned by `degrees` towards `side` (any vector not along `e`).
fn tilted(e: [f64; 3], side: [f64; 3], degrees: f64) -> [f64; 3] {
    let side = unit(perpendicular(side, e));
    add_scaled(e, degrees.to_radians().tan(), side)
}

/// A bonded dimer at `r_b` with both patches tilted into the angular
/// switch (24-30 degrees, where the angular forces act) and two free
/// monomers near it, core-and-dummy monomers in a box of 60 A with the
/// velocities of 262 K and the forces of the model `(-3, 7)`.
fn core_cluster(seed: u32) -> (MoleculeStore, PatchyForces) {
    let rb = 0.6 * MODEL_SIGMA;
    let mut store = MoleculeStore::new([60.0; 3], vec![core_and_dummy()]);
    store.push(
        [30.0, 30.0, 30.0],
        tilted([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 25.5),
        0,
    );
    store.push(
        [30.0 + rb, 30.0, 30.0],
        tilted([-1.0, 0.0, 0.0], [0.0, 0.2, 1.0], 25.0),
        0,
    );
    store.push([30.0, 34.5, 30.5], [0.0, -1.0, 0.0], 0);
    store.push([33.0, 26.0, 29.0], [0.3, 1.0, 0.2], 0);
    store.init_velocities(MODEL_EPSILON, &mut random(seed));
    let mut forces = PatchyForces::new(PatchyLj::model(-3.0, 7.0).unwrap(), 2.0);
    store.compute_forces(&mut forces.force_field());
    (store, forces)
}

/// The two sites of every monomer as point masses: positions and
/// velocities of `A` (the Lennard-Jones centre) and `B`.
struct Sites {
    a: Vec<[f64; 3]>,
    b: Vec<[f64; 3]>,
    va: Vec<[f64; 3]>,
    vb: Vec<[f64; 3]>,
}

impl Sites {
    /// The sites of `store`: `B = A + l n`, `v_A = V - h dn/dt`, `v_B = V
    /// + h dn/dt` with `h = l / 2`.
    fn of(store: &MoleculeStore) -> Sites {
        let mut s = Sites {
            a: vec![],
            b: vec![],
            va: vec![],
            vb: vec![],
        };
        for i in 0..store.len() {
            let h = store.core_offset(i);
            let a = store.core_unwrapped(i);
            let n = store.orientation(i);
            let v = store.centre_of_mass_velocity(i);
            let rate = cross(store.angular_velocity(i), n);
            s.a.push(a);
            s.b.push(add_scaled(a, 2.0 * h, n));
            s.va.push(add_scaled(v, -h, rate));
            s.vb.push(add_scaled(v, h, rate));
        }
        s
    }

    /// The site forces of every pair (the sites far from the walls of the
    /// box: no images).
    fn forces(&self, kernel: &PatchyLj) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let n = self.a.len();
        let (mut fa, mut fb) = (vec![[0.0; 3]; n], vec![[0.0; 3]; n]);
        for i in 0..n {
            for j in i + 1..n {
                let p = kernel.site_forces(
                    add_scaled(self.a[j], -1.0, self.a[i]),
                    add_scaled(self.b[i], -1.0, self.a[i]),
                    add_scaled(self.b[j], -1.0, self.a[j]),
                );
                fa[i] = add_scaled(fa[i], 1.0, p.f_ai);
                fb[i] = add_scaled(fb[i], 1.0, p.f_bi);
                fa[j] = add_scaled(fa[j], 1.0, p.f_aj);
                fb[j] = add_scaled(fb[j], 1.0, p.f_bj);
            }
        }
        (fa, fb)
    }

    /// One step of velocity Verlet of the sites (mass `m / 2` each) with
    /// RATTLE: SHAKE solved exactly along the old bond, then the bond
    /// velocity taken off, both split equally between the sites.
    fn step(&mut self, kernel: &PatchyLj, dt: f64, accel: f64, l: f64) {
        let kick = |s: &mut Sites| {
            let (fa, fb) = s.forces(kernel);
            for i in 0..s.a.len() {
                s.va[i] = add_scaled(s.va[i], 0.5 * dt * accel, fa[i]);
                s.vb[i] = add_scaled(s.vb[i], 0.5 * dt * accel, fb[i]);
            }
        };
        kick(self);
        for i in 0..self.a.len() {
            let n = unit(add_scaled(self.b[i], -1.0, self.a[i]));
            let a = add_scaled(self.a[i], dt, self.va[i]);
            let b = add_scaled(self.b[i], dt, self.vb[i]);
            let d = add_scaled(b, -1.0, a);
            let nd = dot(n, d);
            let mu = nd - (l * l - norm2(d) + nd * nd).sqrt();
            self.a[i] = add_scaled(a, 0.5 * mu, n);
            self.b[i] = add_scaled(b, -0.5 * mu, n);
            self.va[i] = add_scaled(self.va[i], 0.5 * mu / dt, n);
            self.vb[i] = add_scaled(self.vb[i], -0.5 * mu / dt, n);
        }
        kick(self);
        for i in 0..self.a.len() {
            let n = unit(add_scaled(self.b[i], -1.0, self.a[i]));
            let stretch = dot(add_scaled(self.vb[i], -1.0, self.va[i]), n);
            self.va[i] = add_scaled(self.va[i], 0.5 * stretch, n);
            self.vb[i] = add_scaled(self.vb[i], -0.5 * stretch, n);
        }
    }
}

#[test]
fn the_core_and_dummy_model_puts_the_centre_of_mass_half_way_to_the_dummy() {
    let model = core_and_dummy();
    assert!((model.core_offset - 0.5 * MODEL_SIGMA).abs() < 1e-12);
    assert!((model.site_distance() - MODEL_SIGMA).abs() < 1e-12);
    let inertia = 0.25 * model.mass * MODEL_SIGMA * MODEL_SIGMA;
    assert!((model.moment_of_inertia - inertia).abs() < 1e-12 * inertia);
    let (store, _) = core_cluster(1);
    let x = store.centre_of_mass_unwrapped(0);
    let want = add_scaled(
        store.core_unwrapped(0),
        0.5 * MODEL_SIGMA,
        store.orientation(0),
    );
    assert!((0..3).all(|k| (x[k] - want[k]).abs() < 1e-12));
}

#[test]
fn lincs_of_the_core_and_dummy_is_velocity_verlet_of_its_two_sites() {
    // 100 fs at 0.4 fs: the store (centre of mass, orientation, the
    // orientation force t - h F) and the explicit two-site scheme with
    // the site forces of the kernel take the same steps to rounding.
    let (mut store, mut forces) = core_cluster(11);
    store.set_rigid_body(LINCS);
    let kernel = PatchyLj::model(-3.0, 7.0).unwrap();
    let mut sites = Sites::of(&store);
    let accel = units::acceleration(1.0, 0.5 * store.model(0).mass);
    let (dt, l) = (0.4, MODEL_SIGMA);
    for _ in 0..250 {
        store.md_step(dt, &mut forces.force_field());
        sites.step(&kernel, dt, accel, l);
    }
    let mut largest = 0.0_f64;
    for i in 0..store.len() {
        let n = unit(add_scaled(sites.b[i], -1.0, sites.a[i]));
        let v = add_scaled(sites.va[i], 1.0, sites.vb[i]).map(|x| 0.5 * x);
        let w = cross(n, add_scaled(sites.vb[i], -1.0, sites.va[i])).map(|x| x / l);
        let (a, m, vs, ws) = (
            store.core_unwrapped(i),
            store.orientation(i),
            store.centre_of_mass_velocity(i),
            store.angular_velocity(i),
        );
        for k in 0..3 {
            largest = largest
                .max((a[k] - sites.a[i][k]).abs())
                .max((m[k] - n[k]).abs())
                .max((vs[k] - v[k]).abs() * dt)
                .max((ws[k] - w[k]).abs() * dt);
        }
    }
    eprintln!("store vs explicit sites after 100 fs: largest difference {largest:.2e}");
    assert!(largest < 1e-8, "{largest}");
}

#[test]
fn an_isolated_core_and_dummy_cluster_keeps_its_momenta() {
    // The angular momentum about the origin of the centres of mass is
    // conserved by both integrators (to rounding by LINCS, and by the
    // rotor, whose kicks and flights are exact flows), and so is the
    // momentum.
    for rigid in [RigidBody::Rotor, LINCS] {
        let (mut store, mut forces) = core_cluster(21);
        store.set_rigid_body(rigid);
        let (p0, l0) = (store.total_momentum(), store.total_angular_momentum());
        let scale = l0.iter().fold(1e-3, |m: f64, x| m.max(x.abs()));
        for _ in 0..5000 {
            store.md_step(0.4, &mut forces.force_field());
        }
        let (p1, l1) = (store.total_momentum(), store.total_angular_momentum());
        for k in 0..3 {
            assert!(
                (p1[k] - p0[k]).abs() < 1e-12,
                "{rigid:?}: momentum {p0:?} -> {p1:?}"
            );
            assert!(
                (l1[k] - l0[k]).abs() < 1e-9 * scale,
                "{rigid:?}: angular momentum {l0:?} -> {l1:?}"
            );
        }
    }
}

#[test]
fn the_rotor_and_lincs_agree_with_the_core_on_a_site() {
    // The same start for 200 fs by both schemes: the largest difference
    // of the orientations falls as dt^2.
    let start = core_cluster(31);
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
    eprintln!("core and dummy, rotor - LINCS after 200 fs: {d:?}");
    assert!(d[0] > 1e-9, "the schemes differ at a finite step: {d:?}");
    for pair in d.windows(2) {
        let ratio = pair[0] / pair[1];
        assert!((3.0..5.5).contains(&ratio), "{d:?}");
    }
}

#[test]
fn both_integrators_conserve_the_energy_of_the_core_and_dummy_fluid_to_second_order() {
    // 256 core-and-dummy monomers at rho* = 0.4 and 300 K (0.4 ps of SVR
    // dynamics), then 2 ps of NVE at 0.1, 0.2 and 0.4 fs: each doubling of
    // the step quadruples the energy scatter, without drift. The core is
    // shifted-force here: the force jump of the shifted tail of the models
    // at r_c adds an error of first order per crossing (the cores move
    // faster with the offset, by h w, so it shows sooner), which would
    // hide the order of the integrators.
    for rigid in [RigidBody::Rotor, LINCS] {
        let (fluid, _) = model_fluid(256, 0.4, 300.0, 41);
        let mut store = with_model(&fluid, core_and_dummy());
        store.set_rigid_body(rigid);
        let params = PatchyLjParams {
            tail: CoreTail::ShiftedForce,
            ..PatchyLjParams::model(-3.0, 7.0).unwrap()
        };
        let mut forces = PatchyForces::new(PatchyLj::new(params).unwrap(), 2.0);
        store.compute_forces(&mut forces.force_field());
        let mut rng = random(42);
        for _ in 0..1000 {
            store.md_step(0.4, &mut forces.force_field());
            store.svr_step(300.0, 50.0, 0.4, &mut rng);
        }
        let n = store.len() as f64;
        let spreads: Vec<f64> = [0.1, 0.2, 0.4]
            .iter()
            .map(|&dt| {
                let (mut store, mut forces) = (store.clone(), forces.clone());
                let count = (2000.0 / dt) as usize;
                let mut energies = Vec::with_capacity(count);
                let mut momentum = 0.0_f64;
                for _ in 0..count {
                    let step = store.md_step(dt, &mut forces.force_field());
                    energies.push((step.potential_energy + store.kinetic_energy()) / n);
                    momentum = store
                        .total_momentum()
                        .iter()
                        .fold(momentum, |m, x| m.max(x.abs()));
                }
                let mean = energies.iter().sum::<f64>() / energies.len() as f64;
                let spread = (energies.iter().map(|e| (e - mean).powi(2)).sum::<f64>()
                    / energies.len() as f64)
                    .sqrt();
                let half = energies.len() / 2;
                let drift = energies[half..].iter().sum::<f64>()
                    / (energies.len() - half) as f64
                    - energies[..half].iter().sum::<f64>() / half as f64;
                eprintln!(
                    "core and dummy, {rigid:?}, dt {dt} fs: energy std {spread:.3e} K/monomer, drift {drift:.3e}, |P| {momentum:.1e}"
                );
                assert!(drift.abs() < 3.0 * spread + 1e-3, "dt {dt}: drift {drift}");
                assert!(momentum < 1e-9, "dt {dt}: momentum {momentum}");
                spread
            })
            .collect();
        for pair in spreads.windows(2) {
            let ratio = pair[1] / pair[0];
            assert!((2.8..5.5).contains(&ratio), "{rigid:?}: {spreads:?}");
        }
    }
}

#[test]
fn the_molecular_virial_is_taken_about_the_centres_of_mass() {
    // W_mol = sum_i x_i ⊗ F_i with the centres of mass x_i = A_i + h n_i,
    // and its trace is -dU/dlambda when the centres of mass are scaled by
    // 1 + lambda at fixed orientations (an isolated cluster: no images).
    // The offset term is what moves the reference point from A to x.
    let (store, forces) = core_cluster(51);
    let virials = forces.virials(&store);
    let f = &store.forces().centre;
    let mut brute = [[0.0; 3]; 3];
    for (i, f_i) in f.iter().enumerate() {
        let x = store.centre_of_mass_unwrapped(i);
        for k in 0..3 {
            for m in 0..3 {
                brute[k][m] += x[k] * f_i[m];
            }
        }
    }
    let scale = brute.iter().flatten().fold(1.0, |m: f64, x| m.max(x.abs()));
    for k in 0..3 {
        for m in 0..3 {
            assert!(
                (virials.molecular[k][m] - brute[k][m]).abs() < 1e-9 * scale,
                "{k}{m}: {:?} vs {brute:?}",
                virials.molecular
            );
        }
    }
    let offset = virials
        .offset
        .iter()
        .flatten()
        .fold(0.0, |m: f64, x| m.max(x.abs()));
    assert!(
        offset > 1e-3 * scale,
        "the offset term is in play: {offset}"
    );
    let energy = |lambda: f64| {
        let mut scaled = MoleculeStore::new(store.length(), vec![core_and_dummy()]);
        for i in 0..store.len() {
            let x = store
                .centre_of_mass_unwrapped(i)
                .map(|x| (1.0 + lambda) * x);
            let n = store.orientation(i);
            scaled.push(add_scaled(x, -store.core_offset(i), n), n, 0);
        }
        forces.full_scan(&scaled).0
    };
    let h = 1e-7;
    let numeric = -(energy(h) - energy(-h)) / (2.0 * h);
    let trace = (0..3).map(|k| virials.molecular[k][k]).sum::<f64>();
    eprintln!("trace W_mol {trace:.6} K, -dU/dlambda {numeric:.6} K");
    assert!(
        (trace - numeric).abs() < 1e-5 * scale,
        "{trace} vs {numeric}"
    );
}
