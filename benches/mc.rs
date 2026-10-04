//! Criterion benchmarks of the performance-critical functions
//! (`cargo bench`):
//!
//! - `System::epart`: the inner loop of the displacement and swap moves
//!   (O(N) per call).
//! - `System::etot`: the total energy of a box (O(N^2) per call), the
//!   inner loop of the volume moves.
//! - `Ensemble::move_particle`: one displacement trial.
//! - a Gibbs ensemble sweep (one particle swap and one volume change).
//! - `RadialSampler::sample`: histogramming all pairs (O(N^2)).
//!
//! The workloads are argon at liquid density: 256 particles in a 23.4 A
//! box (128 per box for the Gibbs ensemble).

use std::hint::black_box;

use criterion::{criterion_group, criterion_main, Criterion};
use mc::sample_radial::RadialSampler;
use mc::units;

mod common;

use common::argon_ensemble;

fn bench_epart(c: &mut Criterion) {
    let ens = argon_ensemble(1, 256);
    let ff = ens.component.force_field;
    c.bench_function("epart/256-particles", |b| {
        b.iter(|| {
            ens.systems[0].epart(
                black_box([12.34, 5.67, 8.90]),
                black_box(None),
                black_box(ff),
            )
        })
    });
}

fn bench_etot(c: &mut Criterion) {
    let ens = argon_ensemble(1, 256);
    c.bench_function("etot/256-particles", |b| {
        b.iter(|| ens.systems[0].etot())
    });
}

fn bench_move_sweep(c: &mut Criterion) {
    let mut ens = argon_ensemble(1, 256);
    let mut av = [0.0; 2];
    c.bench_function("move-sweep/256-particles", |b| {
        b.iter(|| {
            for _ in 0..256 {
                ens.move_particle(&mut av, black_box(0.5));
            }
        })
    });
}

fn bench_gibbs_sweep(c: &mut Criterion) {
    let mut ens = argon_ensemble(2, 128);
    let mut av = [0.0; 2];
    let press = units::pressure_pa_to_kelvin_per_a3(1.0e5);
    c.bench_function("gibbs-sweep/2x128-particles", |b| {
        b.iter(|| {
            ens.swap_gibbs(&mut av);
            ens.volume_gibbs(&mut av, black_box(100.0));
            let _ = black_box(press);
        })
    });
}

fn bench_radial(c: &mut Criterion) {
    let ens = argon_ensemble(1, 256);
    let mut radial = RadialSampler::new();
    radial.reset(&ens);
    c.bench_function("radial-sample/256-particles", |b| {
        b.iter(|| radial.sample(&ens))
    });
}

criterion_group!(
    benches,
    bench_epart,
    bench_etot,
    bench_move_sweep,
    bench_gibbs_sweep,
    bench_radial
);
criterion_main!(benches);
