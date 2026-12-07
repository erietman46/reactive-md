//! Criterion benchmarks of the KickAnchored pair kernel (`cargo bench
//! --bench anchor`): the forces with the virial and the energy alone,
//! over a fixed set of random NO2 pairs where the bond correction acts
//! (`s < s_c`) and in the plain Lennard-Jones region (`2^(1/6) sigma <=
//! R < r_c`). The
//! throughput is one element per pair, so the time per element is the
//! time per pair.

use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use mc::potentials::{KickAnchored, KickAnchoredParams, NO2_SIGMA};
use rand::RngExt;
use rand_mt::Mt;

/// The pairs per region.
const PAIRS: usize = 4096;

/// One pair: the centre displacement and the two orientations.
type Pair = ([f64; 3], [f64; 3], [f64; 3]);

fn random_unit(rng: &mut Mt) -> [f64; 3] {
    loop {
        let v: [f64; 3] = std::array::from_fn(|_| 2.0 * rng.random::<f64>() - 1.0);
        let n2 = v.iter().map(|c| c * c).sum::<f64>();
        if n2 > 1e-4 && n2 <= 1.0 {
            return v.map(|c| c / n2.sqrt());
        }
    }
}

/// `PAIRS` random pairs at centre distances in `[lo, hi)` Angstrom whose
/// anchor distance `s` passes `keep`.
fn pairs(rng: &mut Mt, lo: f64, hi: f64, keep: impl Fn(f64) -> bool) -> Vec<Pair> {
    let a = KickAnchoredParams::no2_baseline().anchor_offset;
    let mut out = Vec::with_capacity(PAIRS);
    while out.len() < PAIRS {
        let r = lo + rng.random::<f64>() * (hi - lo);
        let r_vec = random_unit(rng).map(|c| r * c);
        let (n_i, n_j) = (random_unit(rng), random_unit(rng));
        let s2: f64 = (0..3)
            .map(|k| (r_vec[k] + a * (n_j[k] - n_i[k])).powi(2))
            .sum();
        if keep(s2.sqrt()) {
            out.push((r_vec, n_i, n_j));
        }
    }
    out
}

fn anchor(c: &mut Criterion) {
    let kernel = KickAnchored::no2_baseline();
    let p = KickAnchoredParams::no2_baseline();
    let mut rng = Mt::new(42);
    let regions = [
        (
            "bond_correction",
            pairs(&mut rng, 0.6 * NO2_SIGMA, 1.2 * NO2_SIGMA, |s| {
                s < p.anchor_reach()
            }),
        ),
        (
            "plain_lj",
            pairs(&mut rng, p.plain_lj_distance(), p.cutoff, |_| true),
        ),
    ];
    let mut group = c.benchmark_group("anchor");
    group.throughput(Throughput::Elements(PAIRS as u64));
    for (region, pairs) in &regions {
        group.bench_function(BenchmarkId::new("forces", region), |b| {
            // Every output is used: the whole pair (virial tensor included)
            // goes through black_box.
            b.iter(|| {
                for &(r, n_i, n_j) in pairs {
                    black_box(kernel.forces_virial_energy(black_box(r), n_i, n_j));
                }
            });
        });
        group.bench_function(BenchmarkId::new("energy", region), |b| {
            b.iter(|| {
                pairs
                    .iter()
                    .map(|&(r, n_i, n_j)| kernel.energy(black_box(r), n_i, n_j))
                    .sum::<f64>()
            });
        });
    }
    group.finish();
}

criterion_group!(benches, anchor);
criterion_main!(benches);
