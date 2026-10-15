//! Criterion benchmarks of the translation, volume and Gibbs moves, the
//! configuration samplers (averages, Widom, radial, density histogram;
//! not the CFC and diffusion samplers), the energies and the molecular
//! dynamics time step, named
//! `<operation>/<potential>/<particles>` (`cargo bench --bench mc`, a
//! filter selects: `cargo bench --bench mc -- translation`).
//!
//! The workloads: argon (Lennard-Jones, cut-off 8.5 A) at liquid density
//! with 1024 and 2048 particles, and 256 particles in a 40 A box (where
//! the Verlet list is on); the reactive KickMorse fluid with the same
//! counts at the density of `examples/kick-morse.json`. A sweep is one
//! trial per particle. The molecular dynamics benchmarks (the force
//! pass and one time step) run the argon workloads of Lennard-Jones and
//! Wang-Frenkel - the Kick potentials have no force kernel.

use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use mc::neighbors::WalkMode;
use mc::potentials::ForceField;
use mc::sampling::{Averages, DensityHistogram, Radial, RadialRange, Sampler, Widom};
use mc::system::testing::{argon, ensemble, kick_morse, liquid_box};
use mc::system::{Component, Ensemble};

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
        let p = ens.systems[0].particles.get(0).position();
        black_box(ens.systems[0].epart(p, Some(0), 0, WalkMode::FullScan));
    });
    bench(c, "epart", 1, |ens, _| {
        let p = ens.systems[0].particles.get(0).position();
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
}

/// Benchmark one `sample` of the sampler `make` builds on every workload
/// and size, the sampler built once outside the timed loop.
fn bench_sampler(c: &mut Criterion, name: &str, make: impl Fn(&Ensemble) -> Box<dyn Sampler>) {
    let mut group = c.benchmark_group(name);
    group.sample_size(20);
    for (potential, build) in workloads() {
        for n in SIZES {
            let mut ens = build(n, 1);
            for sys in &mut ens.systems {
                sys.ensure_neighbor_list(sys.translation.max_step);
            }
            let mut sampler = make(&ens);
            group.bench_function(BenchmarkId::new(potential, n), |b| {
                b.iter(|| sampler.sample(&mut ens));
            });
        }
    }
    group.finish();
}

fn sampling(c: &mut Criterion) {
    bench_sampler(c, "averages", |ens| Box::new(Averages::new(ens)));
    bench_sampler(c, "widom", |ens| Box::new(Widom::new(ens)));
    bench_sampler(c, "radial", |ens| {
        Box::new(Radial::new(ens, RadialRange::Cutoff))
    });
    bench_sampler(c, "radial_long", |ens| {
        Box::new(Radial::new(ens, RadialRange::HalfBox))
    });
    bench_sampler(c, "density_histogram", |ens| {
        Box::new(DensityHistogram::new(ens))
    });
}

/// The molecular dynamics workloads: the argon geometry of the `lj`
/// workload with the Lennard-Jones and the Wang-Frenkel potential (the
/// Kick potentials have no force kernel).
fn md_workloads() -> Vec<(&'static str, Component)> {
    vec![
        ("lj", argon()),
        (
            "wf",
            Component {
                name: "WF".to_string(),
                mass: 39.948,
                force_field: ForceField::wang_frenkel(119.8, 3.405, 8.5),
            },
        ),
    ]
}

/// Benchmark `op` on one system of every molecular dynamics workload
/// and size: the ensemble built once, thermal velocities, a fresh
/// neighbor list and the forces of the initial state computed.
fn md_bench(c: &mut Criterion, name: &str, op: impl Fn(&mut mc::system::System)) {
    let mut group = c.benchmark_group(name);
    group.sample_size(20);
    for (potential, component) in md_workloads() {
        for n in SIZES {
            let length = if n == 256 { 40.0 } else { liquid_box(n) };
            let mut ens = ensemble(std::slice::from_ref(&component), &[&[n]], length, 87.3, 42);
            ens.init_velocities();
            let sys = &mut ens.systems[0];
            sys.ensure_neighbor_list(0.5);
            sys.compute_forces();
            group.bench_function(BenchmarkId::new(potential, n), |b| {
                b.iter(|| {
                    op(&mut *sys);
                    black_box(sys.etotal);
                });
            });
        }
    }
    group.finish();
}

fn molecular_dynamics(c: &mut Criterion) {
    // One force pass of the whole box: the positions are not touched,
    // so the neighbor list stays fresh.
    md_bench(c, "forces", mc::system::System::compute_forces);
    // One velocity-Verlet time step of 1 fs: half kick, drift, one
    // force pass, half kick - the lists kept by the step itself.
    md_bench(c, "nve_verlet_step", |sys| sys.nve_verlet_step(1.0));
}

criterion_group!(benches, energies, moves, sampling, molecular_dynamics);
criterion_main!(benches);
