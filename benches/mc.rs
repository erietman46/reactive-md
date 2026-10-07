//! Criterion benchmarks of the performance-critical functions
//! (`cargo bench`):
//!
//! - `System::epart`: the full O(N) scan (the pre-list inner loop,
//!   still the path of the test insertions in small boxes).
//! - `epart` with `WalkMode::Auto`: the same probe gathered over the Verlet
//!   neighbor list (the inner loop of the translation moves,
//!   performance TODO item 3).
//! - `verlet-rebuild`: one full neighbor-list rebuild (the cell-grid
//!   counting sort plus the neighbor collection).
//! - `System::etot`: the total energy of a box (O(N^2) per call), the
//!   inner loop of the volume moves.
//! - `Ensemble::translation`: one translation trial (list-based,
//!   rebuilds amortized inside the sweep).
//! - a Gibbs ensemble sweep (one particle swap and one volume change).
//! - `RadialSampler::sample`: histogramming all pairs (O(N^2)).
//!
//! The workloads are argon at liquid density: 256 particles in a 23.4 A
//! box, and - at the same density - 1024 and 2048 particles in 37.145 A
//! and 46.77 A boxes (128 per box for the Gibbs ensemble).

use std::hint::black_box;

use criterion::{Criterion, criterion_group, criterion_main};
use mc::neighbors::WalkMode;
use mc::sampling::RadialSampler;
use mc::units;

mod common;

use common::argon_ensemble;

/// The benchmarked system sizes.
const SIZES: [usize; 3] = [256, 1024, 2048];

fn bench_epart(c: &mut Criterion) {
    for &n in &SIZES {
        let ens = argon_ensemble(1, n);
        c.bench_function(format!("epart/{n}-particles").as_str(), |b| {
            b.iter(|| {
                ens.systems[0].epart(
                    black_box([12.34, 5.67, 8.90]),
                    black_box(None),
                    black_box(0),
                    black_box(WalkMode::FullScan),
                )
            });
        });
    }
}

fn bench_epart_list(c: &mut Criterion) {
    for &n in &SIZES {
        let mut ens = argon_ensemble(1, n);
        ens.systems[0].ensure_neighbor_list(0.5);
        let neighbors = ens.systems[0].verlet.neighbors.len() / n;
        c.bench_function(format!("epart-list/{n}-particles").as_str(), |b| {
            b.iter(|| {
                ens.systems[0].epart(
                    black_box([12.34, 5.67, 8.90]),
                    black_box(Some(0)),
                    black_box(0),
                    black_box(WalkMode::Auto),
                )
            });
        });
        println!(
            "epart-list/{n}-particles: {neighbors} neighbors per particle (skin {} moves)",
            ens.systems[0].verlet.skin_moves
        );
    }
}

fn bench_rebuild(c: &mut Criterion) {
    for &n in &SIZES {
        let mut ens = argon_ensemble(1, n);
        ens.systems[0].ensure_neighbor_list(0.5);
        c.bench_function(format!("verlet-rebuild/{n}-particles").as_str(), |b| {
            b.iter(|| {
                ens.systems[0].invalidate_neighbor_list();
                ens.systems[0].ensure_neighbor_list(0.5);
            });
        });
    }
}

fn bench_etot(c: &mut Criterion) {
    for &n in &SIZES {
        let ens = argon_ensemble(1, n);
        c.bench_function(format!("etot/{n}-particles").as_str(), |b| {
            b.iter(|| ens.systems[0].etot(1.0, WalkMode::FullScan));
        });
    }
}

fn bench_move_sweep(c: &mut Criterion) {
    for &n in &SIZES {
        let mut ens = argon_ensemble(1, n);
        let mut av = [0.0; 2];
        c.bench_function(format!("move-sweep/{n}-particles").as_str(), |b| {
            b.iter(|| {
                for _ in 0..n {
                    ens.translation(&mut av, black_box(0.5));
                }
            });
        });
    }
}

fn bench_gibbs_sweep(c: &mut Criterion) {
    for &(nbox, nper) in &[(2usize, 128usize), (2, 512)] {
        let mut ens = argon_ensemble(nbox, nper);
        let mut av = [0.0; 2];
        let press = units::pressure_pa_to_kelvin_per_a3(1.0e5);
        c.bench_function(
            format!("gibbs-sweep/{nbox}x{nper}-particles").as_str(),
            |b| {
                b.iter(|| {
                    ens.swap_gibbs(&mut av);
                    ens.volume_gibbs(&mut av, black_box(100.0));
                    let _ = black_box(press);
                });
            },
        );
    }
}

fn bench_radial(c: &mut Criterion) {
    let ens = argon_ensemble(1, 256);
    let mut radial = RadialSampler::new();
    radial.reset(&ens);
    c.bench_function("radial-sample/256-particles", |b| {
        b.iter(|| radial.sample(&ens, WalkMode::Auto));
    });
}

criterion_group!(
    benches,
    bench_epart,
    bench_epart_list,
    bench_rebuild,
    bench_etot,
    bench_move_sweep,
    bench_gibbs_sweep,
    bench_radial
);
criterion_main!(benches);
