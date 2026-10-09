//! Criterion benchmarks of every move, every sampler and the energies,
//! named `<operation>/<potential>/<particles>` (`cargo bench --bench mc`,
//! a filter selects: `cargo bench --bench mc -- translation`).
//!
//! The workloads: argon (Lennard-Jones, cut-off 8.5 A) at liquid density
//! with 1024 and 2048 particles, and 256 particles in a 40 A box (where
//! the Verlet list is on); the reactive KickMorse fluid with the same
//! counts at the density of `examples/kick-morse.json`. A sweep is one
//! trial per particle.

use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use mc::neighbors::WalkMode;
use mc::sampling::{Averages, DensityHistogram, Radial, RadialRange, Widom};
use mc::system::Ensemble;
use mc::system::testing::{argon, ensemble, kick_morse, liquid_box};

/// The particle counts.
const SIZES: [usize; 3] = [256, 1024, 2048];

/// Builds `boxes` boxes of `n` particles.
type Build = fn(usize, usize) -> Ensemble;

/// The potentials: name and builder.
fn workloads() -> Vec<(&'static str, Build)> {
    vec![
        ("lj", |n, boxes| {
            let l = if n == 256 { 40.0 } else { liquid_box(n) };
            ensemble(&[argon()], &vec![&[n][..]; boxes], l, 87.3, 42)
        }),
        ("kick", |n, boxes| {
            let l = 50.0 * (n as f64 / 256.0).cbrt();
            ensemble(&[kick_morse(300.0)], &vec![&[n][..]; boxes], l, 300.0, 42)
        }),
    ]
}

/// Benchmark `op` on every workload and size, the ensemble built once.
fn bench(c: &mut Criterion, name: &str, boxes: usize, op: impl Fn(&mut Ensemble, usize)) {
    let mut group = c.benchmark_group(name);
    group.sample_size(20);
    for (potential, build) in workloads() {
        for n in SIZES {
            let mut ens = build(n, boxes);
            for sys in &mut ens.systems {
                sys.ensure_neighbor_list(sys.translation.max_step);
            }
            group.bench_function(BenchmarkId::new(potential, n), |b| {
                b.iter(|| op(&mut ens, n));
            });
        }
    }
    group.finish();
}

fn energies(c: &mut Criterion) {
    bench(c, "epart_full_scan", 1, |ens, _| {
        let p = ens.systems[0].particles[0].position;
        black_box(ens.systems[0].epart(p, Some(0), 0, WalkMode::FullScan));
    });
    bench(c, "epart", 1, |ens, _| {
        let p = ens.systems[0].particles[0].position;
        black_box(ens.systems[0].epart(p, Some(0), 0, WalkMode::Auto));
    });
    bench(c, "etot_full_scan", 1, |ens, _| {
        black_box(ens.systems[0].etot(1.0, WalkMode::FullScan));
    });
    bench(c, "rebuild", 1, |ens, _| {
        ens.systems[0].invalidate_neighbor_list();
        ens.systems[0].ensure_neighbor_list(0.5);
    });
}

fn moves(c: &mut Criterion) {
    bench(c, "translation_sweep", 1, |ens, n| {
        for _ in 0..n {
            ens.translation();
        }
    });
    bench(c, "volume_change", 1, |ens, _| {
        ens.systems[0].volume_change.max_step = 100.0;
        ens.volume_change(0);
    });
    bench(c, "gibbs_volume_change", 2, |ens, _| {
        ens.gibbs_volume_change.max_step = 100.0;
        ens.gibbs_volume_change();
    });
    bench(c, "gibbs_swap", 2, |ens, _| ens.gibbs_swap());
    #[cfg(feature = "muvt")]
    bench(c, "insertion_removal", 1, |ens, _| {
        ens.components[0].fugacity = 1.0e-3;
        ens.insertion(0);
        ens.removal(0);
    });
}

fn sampling(c: &mut Criterion) {
    bench(c, "averages", 1, |ens, _| {
        let mut a = Averages::new(ens);
        a.sample(ens);
    });
    bench(c, "widom", 1, |ens, _| {
        let mut w = Widom::new(ens);
        w.sample(ens);
    });
    bench(c, "radial", 1, |ens, _| {
        let mut r = Radial::new(ens, RadialRange::Cutoff);
        r.sample(ens);
    });
    bench(c, "radial_long", 1, |ens, _| {
        let mut r = Radial::new(ens, RadialRange::HalfBox);
        r.sample(ens);
    });
    bench(c, "density_histogram", 1, |ens, _| {
        let mut d = DensityHistogram::new(ens);
        d.sample(ens);
    });
}

criterion_group!(benches, energies, moves, sampling);
criterion_main!(benches);
