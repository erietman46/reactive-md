//! Criterion benchmarks of the molecular dynamics of patchy monomers
//! under the PatchyLJ model w_1 = -3, Delta W = 7 (`cargo bench --bench patchy_md`):
//! one force pass over the half list of the centres, and one time step
//! (two half kicks, the drift of the centres and the turn of the
//! orientations, the force pass with its share of the list rebuilds),
//! for 256 and 2048 monomers at rho* = 0.4 and 300 K.
//! The throughput is one element per pair of centres within the cut-off,
//! so the time per element is the time per molecule pair; the time of
//! an iteration is the time per step.

use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use mc::input::RandomGenerator;
use mc::md::{MoleculeStore, MonomerModel, PatchyForces};
use mc::neighbors::MD_SKIN;
use mc::potentials::{MODEL_SIGMA, PatchyLj};
use mc::random::Generator;

/// The reduced density `N sigma^3 / V` of the example.
const DENSITY: f64 = 0.4;
/// The time step in fs.
const DT: f64 = 0.4;

/// `count` monomers at [`DENSITY`] and 300 K, placed as a run
/// places them and relaxed by 0.5 ps of SVR dynamics, with the forces
/// of their positions.
fn fluid(count: usize) -> (MoleculeStore, PatchyForces) {
    let kernel = PatchyLj::model(-3.0, 7.0).unwrap();
    let edge = (count as f64 / DENSITY).cbrt() * MODEL_SIGMA;
    let model = MonomerModel::sphere(46.0055, MODEL_SIGMA);
    let mut store = MoleculeStore::new([edge; 3], vec![model]);
    let mut rng = Generator::new(RandomGenerator::Mt19937, 42);
    store
        .insert_random_apart(count, 0, 0.9 * MODEL_SIGMA, &mut rng)
        .expect("room for the molecules");
    store.init_velocities(300.0, &mut rng);
    let mut forces = PatchyForces::new(kernel, MD_SKIN);
    store.compute_forces(&mut forces.force_field());
    for _ in 0..1000 {
        store.md_step(DT, &mut forces.force_field());
        store.svr_step(300.0, 50.0, DT, &mut rng);
    }
    (store, forces)
}

/// The pairs of cores closer than the cut-off.
fn pairs_within_cutoff(store: &MoleculeStore, cutoff: f64) -> u64 {
    let mut pairs = 0;
    for i in 0..store.len() {
        for j in i + 1..store.len() {
            let r = store.core_displacement(i, j);
            if r.iter().map(|x| x * x).sum::<f64>() < cutoff * cutoff {
                pairs += 1;
            }
        }
    }
    pairs
}

fn patchy_md(c: &mut Criterion) {
    let mut group = c.benchmark_group("patchy_md");
    for count in [256, 2048] {
        let (mut store, mut forces) = fluid(count);
        let pairs = pairs_within_cutoff(&store, forces.kernel().cutoff());
        println!("{count} monomers: {pairs} pairs within the cut-off");
        group.throughput(Throughput::Elements(pairs));
        // The list stays valid: no core moves between the passes.
        group.bench_function(BenchmarkId::new("force_pass", count), |b| {
            b.iter(|| black_box(store.compute_forces(&mut forces.force_field())));
        });
        group.bench_function(BenchmarkId::new("md_step", count), |b| {
            b.iter(|| black_box(store.md_step(DT, &mut forces.force_field())));
        });
    }
    group.finish();
}

criterion_group!(benches, patchy_md);
criterion_main!(benches);
