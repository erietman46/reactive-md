//! The KickAnchored pair kernel (`mc::potentials::KickAnchored`) and its
//! force pass (`mc::md::AnchorForces`) against the independent NumPy
//! reference of `reference/kick_anchored_reference.py`, written from the
//! formulas of the controlled-barrier model description (the axis
//! profile in its Bernstein form, the interval found by bisection). The
//! script wrote the fixtures this test reads, so `cargo test` needs no
//! Python:
//!
//! - `reference/kick_anchored_models.json`: the NO2 model and the toy
//!   model D = 4, B = 3 in Angstrom and Kelvin, shifted-force tail at
//!   2.5 sigma;
//! - `reference/kick_anchored_pairs.csv`: 960 random pairs in the core,
//!   the bond well, the rise (the barrier of the toy), the outer spline,
//!   plain LJ and the cut-off tail, with the energy and the forces on
//!   the four beads;
//! - `reference/kick_anchored_systems.json`: periodic boxes of 64-125
//!   rods, some of them bonded dimers and some across a box face, with
//!   the brute-force energy, bead forces and virials.
//!
//! The kernel and the pass must reproduce the reference to rounding: the
//! scale of a comparison is that of the terms that cancel (`u_LJ(R)`
//! against `w(s)` at short range, the centre force against the anchor
//! force on a bead). The worst deviations go to stderr (`cargo test
//! --test kick_anchored_reference -- --nocapture`).

use mc::md::anchor_forces::spread_onto_beads;
use mc::md::{AnchorForces, MoleculeStore, SiteModel, Tensor};
use mc::potentials::{AnchorTail, AxisProfile, KickAnchored, KickAnchoredParams};
use serde_json::Value;
use std::collections::BTreeMap;

/// The relative tolerance against the reference, on the scale of the
/// terms that cancel.
const AGREEMENT: f64 = 1e-10;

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

/// The fixture models: their kernels by name, the mass and half length
/// of the rods.
fn models() -> (BTreeMap<String, KickAnchored>, f64, f64) {
    let json: Value = serde_json::from_str(&fixture("kick_anchored_models.json")).unwrap();
    assert_eq!(json["tail"], "ShiftedForce");
    let kernels = json["models"]
        .as_object()
        .expect("the models")
        .iter()
        .map(|(name, p)| {
            let (axis, _, rc) = AxisProfile::named(p["axis_model"].as_str().unwrap()).unwrap();
            let sigma = number(&p["sigma"]);
            let params = KickAnchoredParams {
                sigma,
                epsilon: number(&p["epsilon"]),
                anchor_offset: number(&p["anchor_offset"]),
                axis,
                bond_cutoff: rc * sigma,
                cutoff: number(&p["cutoff"]),
                tail: AnchorTail::ShiftedForce,
            };
            (name.clone(), KickAnchored::new(params).unwrap())
        })
        .collect();
    (kernels, number(&json["mass"]), number(&json["half_length"]))
}

/// One pair of the reference: the centres and orientations, the energy
/// and the forces on beads A_i, B_i, A_j and B_j.
struct Pair {
    model: String,
    region: String,
    c_i: [f64; 3],
    e_i: [f64; 3],
    c_j: [f64; 3],
    e_j: [f64; 3],
    energy: f64,
    forces: [[f64; 3]; 4],
}

/// The pairs of `reference/kick_anchored_pairs.csv`.
fn pairs() -> Vec<Pair> {
    let text = fixture("kick_anchored_pairs.csv");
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
                c_i: v(0),
                e_i: v(3),
                c_j: v(6),
                e_j: v(9),
                energy: x[12],
                forces: [v(13), v(16), v(19), v(22)],
            }
        })
        .collect()
}

fn sub(x: [f64; 3], y: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|k| x[k] - y[k])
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

/// The worst value per model of a check, printed and asserted.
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
    let (kernels, _, _) = models();
    let pairs = pairs();
    for name in kernels.keys() {
        let mut regions: Vec<&str> = pairs
            .iter()
            .filter(|p| &p.model == name)
            .map(|p| p.region.as_str())
            .collect();
        regions.dedup();
        assert!(regions.len() >= 6, "{name}: {regions:?}");
        for region in ["core", "well", "rise", "outer", "lj", "tail"] {
            assert!(regions.contains(&region), "{name}: no {region}");
        }
    }
}

#[test]
fn the_kernel_reproduces_the_pair_energies_and_bead_forces() {
    let (kernels, _, half_length) = models();
    let (mut energies, mut forces) = (Worst::default(), Worst::default());
    for pair in pairs() {
        let kernel = &kernels[&pair.model];
        let r = sub(pair.c_j, pair.c_i);
        let terms = kernel.forces_virial_energy(r, pair.e_i, pair.e_j);
        // The scale of the energy: the LJ term and the bond correction it
        // cancels at short range.
        let s = kernel.anchor_displacement(r, pair.e_i, pair.e_j);
        let (w, _) = kernel.bond_correction(norm(s));
        let lj = (terms.upot - w).abs();
        let scale = lj + w.abs() + kernel.params().epsilon;
        energies.note(&pair.model, (terms.upot - pair.energy).abs() / scale);
        let lambda_a = 0.5 * (1.0 + kernel.anchor_offset() / half_length);
        let (f_a, f_b) = spread_onto_beads(terms.f_core, terms.f_patch, lambda_a);
        let mine = [f_a, f_b, f_a.map(|f| -f), f_b.map(|f| -f)];
        let scale = norm(terms.f_core) + norm(terms.f_patch) + 1.0;
        forces.note(&pair.model, largest_difference(&mine, &pair.forces) / scale);
    }
    energies.report("energy", AGREEMENT);
    forces.report("bead forces", AGREEMENT);
}

#[test]
fn the_force_pass_reproduces_the_boxes() {
    let (kernels, mass, half_length) = models();
    let json: Value = serde_json::from_str(&fixture("kick_anchored_systems.json")).unwrap();
    let systems = json["systems"].as_array().expect("the systems");
    assert_eq!(systems.len(), 3);
    for system in systems {
        let name = system["model"].as_str().unwrap();
        let kernel = kernels[name];
        let edge = number(&system["box_length"]);
        let mut store = MoleculeStore::new([edge; 3], vec![SiteModel::rod(mass, half_length)]);
        for (c, d) in vectors(&system["centres"])
            .into_iter()
            .zip(vectors(&system["rods"]))
        {
            store.push(c, d, 0);
        }
        // Both the neighbour list and the pass over all pairs.
        for skin in [2.0, 0.5] {
            let mut forces = AnchorForces::new(kernel, skin);
            let energy = store.compute_site_forces(&mut forces.force_field());
            let want = number(&system["energy"]);
            let (a, b) = (vectors(&system["forces_a"]), vectors(&system["forces_b"]));
            let scale = largest(&a).max(largest(&b));
            eprintln!(
                "{name}, {} rods, skin {skin}: energy {energy:.6e} vs {want:.6e}",
                store.len()
            );
            assert!(
                (energy - want).abs() < 1e-9 * want.abs().max(1.0),
                "{energy} vs {want}"
            );
            for (mine, want) in [(&store.forces().a, &a), (&store.forces().b, &b)] {
                let diff = largest_difference(mine, want);
                assert!(
                    diff < 1e-8 * scale,
                    "{name}: forces off by {diff} of {scale}"
                );
            }
            let virials = forces.virials(&store);
            for (mine, key) in [
                (virials.molecular, "molecular"),
                (virials.lennard_jones, "lennard_jones"),
                (virials.anchor, "anchor"),
            ] {
                let want = tensor(&system["virials"][key]);
                let scale = largest(&want);
                let diff = largest_difference(&mine, &want);
                assert!(
                    diff < 1e-8 * scale,
                    "{name}: {key} virial off by {diff} of {scale}"
                );
            }
        }
    }
}
