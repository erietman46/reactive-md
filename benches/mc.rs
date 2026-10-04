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
use mc::system::{Component, Ensemble, ForceField, Particle};
use mc::units;

/// The first `npart` points of a simple cubic lattice in a box of edge
/// `box_len` (Angstrom).
fn lattice(npart: usize, box_len: f64) -> Vec<[f64; 3]> {
    let n = (npart as f64).cbrt().ceil() as usize;
    let step = box_len / n as f64;
    let mut positions = Vec::new();
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                if positions.len() < npart {
                    positions.push([
                        (ix as f64 + 0.5) * step,
                        (iy as f64 + 0.5) * step,
                        (iz as f64 + 0.5) * step,
                    ]);
                }
            }
        }
    }
    positions
}

/// An argon-like ensemble (as in `examples/*.json`) with `nper_box`
/// particles on a lattice in each of its `nbox` boxes.
fn argon_ensemble(nbox: usize, nper_box: usize) -> Ensemble {
    let component = Component {
        name: "Ar".to_string(),
        mass: 39.948,
        force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
    };
    let box_len = 23.4;
    let lengths: Vec<f64> = (0..nbox).map(|_| box_len).collect();
    let mut ens = Ensemble::new(&lengths, 87.3, 42, &component);
    for sys in ens.systems.iter_mut() {
        for position in lattice(nper_box, box_len) {
            sys.add_particle(Particle::new("Ar", position, component.force_field));
        }
    }
    ens
}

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
