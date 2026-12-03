//! The anchor pair kernel (`mc::potentials::Anchor`) and its force pass
//! (`mc::md::AnchorForces`) against the independent NumPy reference of
//! `reference/anchor_reference.py` (the "independent Python/NumPy pair
//! reference" of roadmap Task 6). The script wrote the fixtures this
//! test reads, so `cargo test` needs no Python:
//!
//! - `reference/anchor_models.json`: the NO2 baseline and one toy model
//!   in Angstrom and Kelvin, shifted-force tail at 2.5 sigma;
//! - `reference/anchor_pairs.csv`: some 480 random pairs per model with
//!   0.3 sigma <= R < 2.5 sigma, in the bonded well, the switches, plain
//!   LJ and the cut-off tail beyond 2 sigma, with the energy and the
//!   four site forces;
//! - `reference/anchor_systems.json`: periodic boxes of 80-100
//!   molecules, some of them dimers and some with their patch across a
//!   box face, with the brute-force energy, site forces and virials.
//!
//! The kernel and the pass must reproduce the reference to rounding;
//! the forces must also be minus the gradient of the energy, obey
//! Newton's third law and exert no torque. The worst deviations go to
//! stderr (`cargo test --test anchor_reference -- --nocapture`).

// Exact float comparisons are intended here (Newton's third law to the
// bit, the box image of a coordinate).
#![allow(clippy::float_cmp)]

use mc::md::{AnchorForces, MoleculeStore, SiteModel, Tensor};
use mc::potentials::{Anchor, AnchorParams, AnchorTail};
use serde_json::Value;
use std::collections::BTreeMap;

/// The relative tolerance of a value against the reference.
const AGREEMENT: f64 = 1e-10;

/// The NO2 mass in amu (split equally over core and patch, as the
/// reference assumes for the centre of mass).
const MASS: f64 = 46.0055;

/// The text of the fixture `name` in `reference/`.
fn fixture(name: &str) -> String {
    let path = format!("{}/reference/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

fn number(v: &Value) -> f64 {
    v.as_f64().expect("a number")
}

fn vector(v: &Value) -> [f64; 3] {
    let v = v.as_array().expect("a vector");
    std::array::from_fn(|k| number(&v[k]))
}

fn vectors(v: &Value) -> Vec<[f64; 3]> {
    v.as_array().expect("a list").iter().map(vector).collect()
}

fn tensor(v: &Value) -> Tensor {
    let rows = vectors(v);
    std::array::from_fn(|a| rows[a])
}

/// The models of the reference by name.
fn models() -> BTreeMap<String, AnchorParams> {
    let json: Value = serde_json::from_str(&fixture("anchor_models.json")).unwrap();
    assert_eq!(json["tail"], "ShiftedForce");
    assert_eq!(number(&json["patch_mass_fraction"]), 0.5);
    let models = json["models"].as_object().expect("the models");
    models
        .iter()
        .map(|(name, p)| {
            let params = AnchorParams {
                sigma: number(&p["sigma"]),
                epsilon: number(&p["epsilon"]),
                a: number(&p["a"]),
                k0: number(&p["k0"]),
                delta: number(&p["delta"]),
                s_lo: number(&p["s_lo"]),
                s_hi: number(&p["s_hi"]),
                z_lo: number(&p["z_lo"]),
                z_hi: number(&p["z_hi"]),
                cutoff: number(&p["cutoff"]),
                tail: AnchorTail::ShiftedForce,
            };
            (name.clone(), params)
        })
        .collect()
}

/// One pair of the reference: the cores and orientations, the energy
/// and the forces on core i, patch i, core j and patch j.
struct Pair {
    model: String,
    region: String,
    r_i: [f64; 3],
    n_i: [f64; 3],
    r_j: [f64; 3],
    n_j: [f64; 3],
    energy: f64,
    forces: [[f64; 3]; 4],
}

impl Pair {
    /// The four site positions: core i, patch i, core j, patch j.
    fn sites(&self, a: f64) -> [[f64; 3]; 4] {
        [
            self.r_i,
            add(self.r_i, a, self.n_i),
            self.r_j,
            add(self.r_j, a, self.n_j),
        ]
    }
}

/// The pairs of `reference/anchor_pairs.csv`.
fn pairs() -> Vec<Pair> {
    let text = fixture("anchor_pairs.csv");
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().expect("a header").split(',').collect();
    assert_eq!(header.len(), 2 + 12 + 1 + 12, "{header:?}");
    lines
        .map(|line| {
            let fields: Vec<&str> = line.split(',').collect();
            let x: Vec<f64> = fields[2..].iter().map(|f| f.parse().unwrap()).collect();
            let v = |k: usize| [x[k], x[k + 1], x[k + 2]];
            Pair {
                model: fields[0].to_string(),
                region: fields[1].to_string(),
                r_i: v(0),
                n_i: v(3),
                r_j: v(6),
                n_j: v(9),
                energy: x[12],
                forces: [v(13), v(16), v(19), v(22)],
            }
        })
        .collect()
}

/// `x + c y`.
fn add(x: [f64; 3], c: f64, y: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|k| x[k] + c * y[k])
}

fn sub(x: [f64; 3], y: [f64; 3]) -> [f64; 3] {
    add(x, -1.0, y)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(v: [f64; 3]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// The largest absolute component of `vectors`.
fn largest<'a>(vectors: impl IntoIterator<Item = &'a [f64; 3]>) -> f64 {
    vectors
        .into_iter()
        .flatten()
        .fold(0.0, |m, x| m.max(x.abs()))
}

/// The largest absolute difference of two lists of vectors.
fn largest_difference(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    a.iter()
        .zip(b)
        .flat_map(|(x, y)| (0..3).map(move |k| (x[k] - y[k]).abs()))
        .fold(0.0, f64::max)
}

/// The kernel of the model `name`.
fn kernel(models: &BTreeMap<String, AnchorParams>, name: &str) -> Anchor {
    Anchor::new(models[name]).unwrap()
}

/// The worst value per model of a check, printed and returned.
#[derive(Default)]
struct Worst(BTreeMap<String, f64>);

impl Worst {
    fn note(&mut self, model: &str, value: f64) {
        let worst = self.0.entry(model.to_string()).or_insert(0.0);
        *worst = worst.max(value);
    }

    fn report(&self, what: &str, tolerance: f64) {
        for (model, &worst) in &self.0 {
            eprintln!("{model}: {what} {worst:.2e}");
            assert!(worst <= tolerance, "{model}: {what} {worst:e}");
        }
    }
}

#[test]
fn the_fixture_spans_every_region_of_the_kernel() {
    let models = models();
    let pairs = pairs();
    for (name, p) in &models {
        let mut counts = BTreeMap::new();
        for pair in pairs.iter().filter(|q| &q.model == name) {
            *counts.entry(pair.region.as_str()).or_insert(0) += 1;
            let r = norm(sub(pair.r_j, pair.r_i)) / p.sigma;
            assert!((0.3..2.5).contains(&r), "{name}: R = {r} sigma");
        }
        assert_eq!(counts.len(), 4, "{name}: {counts:?}");
        assert!(counts.values().all(|&n| n >= 100), "{name}: {counts:?}");
        assert!(counts.values().sum::<usize>() >= 400, "{name}: {counts:?}");
    }
}

#[test]
fn the_kernel_reproduces_the_reference_energies_and_site_forces() {
    let models = models();
    let (mut energies, mut forces, mut virials) =
        (Worst::default(), Worst::default(), Worst::default());
    for pair in pairs() {
        let p = &models[&pair.model];
        let k = kernel(&models, &pair.model);
        let r = sub(pair.r_j, pair.r_i);
        let got = k.forces_virial_energy(r, pair.n_i, pair.n_j);
        let what = format!("{} {} pair at R = {}", pair.model, pair.region, norm(r));

        // Relative to the energy, or to epsilon where it crosses zero.
        let scale = pair.energy.abs().max(p.epsilon);
        for energy in [got.upot, k.energy(r, pair.n_i, pair.n_j)] {
            let error = (energy - pair.energy).abs() / scale;
            assert!(error <= AGREEMENT, "{what}: U {energy} vs {}", pair.energy);
            energies.note(&pair.model, error);
        }

        let ours = [
            got.f_core,
            got.f_patch,
            got.f_core.map(|f| -f),
            got.f_patch.map(|f| -f),
        ];
        let scale = largest(&pair.forces).max(p.epsilon / p.sigma);
        let error = largest_difference(&ours, &pair.forces) / scale;
        assert!(error <= AGREEMENT, "{what}: {ours:?} vs {:?}", pair.forces);
        forces.note(&pair.model, error);

        // The kernel's site virial is R ⊗ f_j,core + s ⊗ f_j,patch of the
        // reference forces.
        let x = pair.sites(p.a);
        let (big_r, s) = (sub(x[2], x[0]), sub(x[3], x[1]));
        let reference: Tensor = std::array::from_fn(|a| {
            std::array::from_fn(|b| big_r[a] * pair.forces[2][b] + s[a] * pair.forces[3][b])
        });
        let error = largest_difference(&got.virial, &reference) / (scale * norm(big_r));
        assert!(error <= AGREEMENT, "{what}: virial {:?}", got.virial);
        virials.note(&pair.model, error);
    }
    energies.report("largest relative energy deviation", AGREEMENT);
    forces.report("largest relative site-force deviation", AGREEMENT);
    virials.report("largest relative site-virial deviation", AGREEMENT);
}

#[test]
fn the_site_forces_are_minus_the_gradient_of_the_energy() {
    // Fourth-order central differences of the energy in each of the 12
    // site coordinates. The step: 1e-5 sigma, small against the
    // narrowest switch (0.067 sigma) where the energy is only C2.
    let models = models();
    let mut worst = Worst::default();
    for pair in pairs() {
        let p = &models[&pair.model];
        let k = kernel(&models, &pair.model);
        let x = pair.sites(p.a);
        let energy = |y: &[[f64; 3]; 4]| k.energy_sites(sub(y[2], y[0]), sub(y[3], y[1]));
        let pass = k.forces_virial_energy_sites(sub(x[2], x[0]), sub(x[3], x[1]));
        let ours = [
            pass.f_core,
            pass.f_patch,
            pass.f_core.map(|f| -f),
            pass.f_patch.map(|f| -f),
        ];
        let h = 1e-5 * p.sigma;
        let scale = largest(&ours).max(p.epsilon / p.sigma);
        for site in 0..4 {
            for axis in 0..3 {
                let moved = |steps: f64| {
                    let mut y = x;
                    y[site][axis] += steps * h;
                    energy(&y)
                };
                let gradient =
                    (moved(-2.0) - 8.0 * moved(-1.0) + 8.0 * moved(1.0) - moved(2.0)) / (12.0 * h);
                let error = (ours[site][axis] + gradient).abs() / scale;
                assert!(
                    error < 1e-7,
                    "{} {}: site {site} axis {axis}: {} vs {}",
                    pair.model,
                    pair.region,
                    ours[site][axis],
                    -gradient
                );
                worst.note(&pair.model, error);
            }
        }
    }
    worst.report("largest relative force deviation from -dU/dx", 1e-7);
}

/// A store in a box of edge `length` with molecules of the bond `a`.
fn store(length: [f64; 3], a: f64) -> MoleculeStore {
    MoleculeStore::new(length, vec![SiteModel::equal_split(MASS, a)])
}

#[test]
fn the_force_pass_of_a_pair_obeys_newtons_third_law_and_exerts_no_torque() {
    // Every reference pair as a box of two molecules (the cores well
    // inside a 40 A box, so the minimum image is the pair itself): the
    // site forces of the pass are the reference forces, they sum to
    // zero and their torque about the origin vanishes.
    let models = models();
    let mut torques = Worst::default();
    for pair in pairs() {
        let p = &models[&pair.model];
        let mut forces = AnchorForces::new(kernel(&models, &pair.model), 2.0);
        let centre = [20.0; 3];
        let mut store = store([40.0; 3], p.a);
        store.push(add(centre, 1.0, pair.r_i), pair.n_i.map(|x| p.a * x), 0);
        store.push(add(centre, 1.0, pair.r_j), pair.n_j.map(|x| p.a * x), 0);
        store.compute_site_forces(&mut forces.force_field());
        let f = store.forces();
        let sites = [f.core[0], f.patch[0], f.core[1], f.patch[1]];
        let scale = largest(&pair.forces).max(p.epsilon / p.sigma);
        assert!(largest_difference(&sites, &pair.forces) <= AGREEMENT * scale);

        // Newton's third law, exactly: the core pair and the patch pair.
        let what = format!("{} {}", pair.model, pair.region);
        assert_eq!(add(sites[0], 1.0, sites[2]), [0.0; 3], "{what}");
        assert_eq!(add(sites[1], 1.0, sites[3]), [0.0; 3], "{what}");
        let positions = [
            store.core_unwrapped(0),
            store.patch_unwrapped(0),
            store.core_unwrapped(1),
            store.patch_unwrapped(1),
        ];
        let torque = positions
            .iter()
            .zip(&sites)
            .fold([0.0; 3], |t, (&x, &f)| add(t, 1.0, cross(x, f)));
        let error = norm(torque) / (largest(&positions) * scale);
        assert!(error < 1e-14, "{what}: torque {torque:?}");
        torques.note(&pair.model, error);
    }
    torques.report("largest torque over |x| |f|", 1e-14);
}

/// One periodic box of the reference with its brute-force sums.
struct Reference {
    model: String,
    length: [f64; 3],
    cores: Vec<[f64; 3]>,
    bonds: Vec<[f64; 3]>,
    energy: f64,
    core_forces: Vec<[f64; 3]>,
    patch_forces: Vec<[f64; 3]>,
    molecular_virial: Tensor,
    site_virial: Tensor,
}

fn systems() -> Vec<Reference> {
    let json: Value = serde_json::from_str(&fixture("anchor_systems.json")).unwrap();
    json["systems"]
        .as_array()
        .expect("the systems")
        .iter()
        .map(|s| Reference {
            model: s["model"].as_str().expect("a name").to_string(),
            length: vector(&s["box"]),
            cores: vectors(&s["cores"]),
            bonds: vectors(&s["bonds"]),
            energy: number(&s["energy"]),
            core_forces: vectors(&s["core_forces"]),
            patch_forces: vectors(&s["patch_forces"]),
            molecular_virial: tensor(&s["molecular_virial"]),
            site_virial: tensor(&s["site_virial"]),
        })
        .collect()
}

#[test]
fn the_list_pass_is_the_brute_force_reference_of_periodic_boxes() {
    // Each box as written, then translated by most of a box edge along
    // every axis (the cores wrap, the pairs meet across other faces):
    // the neighbor-list pass gives the reference energy, site forces
    // and both virials.
    let models = models();
    let mut worst = Worst::default();
    for reference in systems() {
        let p = &models[&reference.model];
        let n = reference.cores.len();
        let length = reference.length;
        for shift in [[0.0; 3], [0.61, 0.37, 0.83]] {
            let mut store = store(length, p.a);
            for (&core, &bond) in reference.cores.iter().zip(&reference.bonds) {
                let moved = std::array::from_fn(|k| core[k] + shift[k] * length[k]);
                store.push(moved, bond, 0);
            }
            let across = (0..n)
                .filter(|&i| {
                    let patch = store.patch_unwrapped(i);
                    let core = store.core_unwrapped(i);
                    (0..3).any(|k| {
                        let image = |x: f64| (x / length[k]).floor();
                        image(patch[k]) != image(core[k])
                    })
                })
                .count();
            assert!(across >= 4, "{across} molecules across a face");

            let mut forces = AnchorForces::new(kernel(&models, &reference.model), 2.0);
            let energy = store.compute_site_forces(&mut forces.force_field());
            assert!(
                forces.list_reach(&store) >= p.cutoff,
                "the pass took the list"
            );
            let virials = forces.virials(&store);
            let (full_energy, full_virials) = forces.full_scan(&store);

            let what = format!("{} box {length:?}, shift {shift:?}", reference.model);
            let energy_scale = reference.energy.abs().max(n as f64 * p.epsilon);
            for value in [energy, full_energy] {
                let error = (value - reference.energy).abs() / energy_scale;
                assert!(
                    error <= AGREEMENT,
                    "{what}: U {value} vs {}",
                    reference.energy
                );
                worst.note(&format!("{}: energy", reference.model), error);
            }
            let force_scale = largest(&reference.core_forces).max(largest(&reference.patch_forces));
            for (pass, want) in [
                (&store.forces().core, &reference.core_forces),
                (&store.forces().patch, &reference.patch_forces),
            ] {
                let error = largest_difference(pass, want) / force_scale;
                assert!(error <= AGREEMENT, "{what}: site forces off by {error:e}");
                worst.note(&format!("{}: site forces", reference.model), error);
            }
            for (name, pass, want) in [
                ("molecular", virials.molecular, reference.molecular_virial),
                (
                    "molecular",
                    full_virials.molecular,
                    reference.molecular_virial,
                ),
                ("site", virials.site, reference.site_virial),
                ("site", full_virials.site, reference.site_virial),
            ] {
                let error = largest_difference(&pass, &want) / largest(&want);
                assert!(
                    error <= AGREEMENT,
                    "{what}: {name} virial {pass:?} vs {want:?}"
                );
                worst.note(&format!("{}: {name} virial", reference.model), error);
            }
        }
    }
    worst.report("largest relative deviation", AGREEMENT);
}
