//! Criterion benchmarks of the energies, the trial moves (translation,
//! regrow, hybrid MC, volume and Gibbs moves), the configuration
//! samplers (averages, Widom, radial, density histogram; not the
//! diffusion sampler) and the molecular dynamics time steps (NVE and
//! NVT), named `<operation>/<potential>/<particles>` (`cargo bench
//! --bench mc`, a filter selects: `cargo bench --bench mc --
//! translation`).
//!
//! The workloads: argon (Lennard-Jones, cut-off 8.5 A) at liquid density
//! with 1024 and 2048 particles, and 256 particles in a 40 A box (where
//! the Verlet list is on); the reactive KickMorse fluid with the same
//! counts at the density of `examples/kick-morse.json`. A sweep is one
//! trial per particle. The hybrid move and the molecular dynamics
//! benchmarks (the force pass and the time steps) need forces: they run
//! the argon geometry with Lennard-Jones, Wang-Frenkel and Morse, and an
//! argon-xenon mixture (the kernel table of several species); the Kick
//! potentials have their own sweeps above.

use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use mc::neighbors::WalkMode;
use mc::potentials::ForceField;
use mc::sampling::{Averages, DensityHistogram, Radial, RadialRange, Sampler, Widom};
use mc::system::testing::{argon, component, ensemble, kick_morse, liquid_box, xenon};
use mc::system::{Component, Ensemble, System};
use rand_mt::Mt;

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
    bench_on(c, name, workloads(), boxes, op);
}

/// [`bench`] on the workloads `workloads`.
fn bench_on(
    c: &mut Criterion,
    name: &str,
    workloads: Vec<(&'static str, Build)>,
    boxes: usize,
    op: impl Fn(&mut Ensemble, usize),
) {
    let mut group = c.benchmark_group(name);
    group.sample_size(20);
    for (potential, build) in workloads {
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
    // The fused walk of a translation: the old and the trial position
    // of particle 0 in one pass.
    bench(c, "epart_old_new", 1, |ens, _| {
        let sys = &ens.systems[0];
        let p = sys.particles.get(0);
        let (old, species) = (p.fixed(), p.species());
        let (new, _) = sys.particles.displaced(old, [0.3, -0.2, 0.1]);
        black_box(sys.epart_old_new(old, new, 0, species));
    });
    bench(c, "etot_full_scan", 1, |ens, _| {
        black_box(ens.systems[0].etot(1.0, WalkMode::FullScan));
    });
    bench(c, "etot", 1, |ens, _| {
        black_box(ens.systems[0].etot(1.0, WalkMode::Auto));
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
    bench(c, "regrow_sweep", 1, |ens, n| {
        ens.systems[0].regrow.weight = 1.0;
        for _ in 0..n {
            ens.regrow();
        }
    });
    // One hybrid trial of 1 to 5 time steps of 5 fs (Lennard-Jones
    // argon: the move needs forces).
    let lj = workloads().into_iter().filter(|w| w.0 == "lj").collect();
    bench_on(c, "hybrid_mc", lj, 1, |ens, _| {
        let sys = &mut ens.systems[0];
        sys.hybrid_mc.max_step = 5.0;
        sys.hybrid_mc_length = mc::moves::hybrid_mc::TrajectoryLength::UpTo(5);
        ens.hybrid_mc(0);
    });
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
/// workload with the Lennard-Jones, Wang-Frenkel and Morse potentials,
/// and the argon-xenon mixture.
fn md_workloads() -> Vec<(&'static str, Vec<Component>)> {
    vec![
        ("lj", vec![argon()]),
        (
            "wf",
            vec![component(
                "WF",
                39.948,
                ForceField::wang_frenkel(119.8, 3.405, 8.5),
            )],
        ),
        (
            "morse",
            vec![component(
                "Ar",
                39.948,
                ForceField::morse(119.8, 3.822, 1.57, 8.5),
            )],
        ),
        ("ar_xe", vec![argon(), xenon()]),
    ]
}

/// Benchmark `op` on one system of every molecular dynamics workload
/// and size: the ensemble built once, thermal velocities, a fresh
/// neighbor list and the forces of the initial state computed. The
/// mixture holds one xenon per four particles.
fn md_bench(c: &mut Criterion, name: &str, mut op: impl FnMut(&mut System)) {
    let mut group = c.benchmark_group(name);
    group.sample_size(20);
    for (potential, components) in md_workloads() {
        for n in SIZES {
            let length = if n == 256 { 40.0 } else { liquid_box(n) };
            let counts = if components.len() == 2 {
                vec![n - n / 4, n / 4]
            } else {
                vec![n]
            };
            let mut ens = ensemble(&components, &[&counts], length, 87.3, 42);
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
    md_bench(c, "forces", System::compute_forces);
    // One velocity-Verlet time step of 1 fs: half kick, drift, one
    // force pass, half kick - the lists kept by the step itself.
    md_bench(c, "nve_verlet_step", |sys| sys.nve_verlet_step(1.0));
    // The NVT time step: the NVE step and the SVR thermostat at 87.3 K
    // with a time constant of 100 fs.
    let mut rng = Mt::new(1);
    md_bench(c, "nvt_svr_step", |sys| {
        sys.nve_verlet_step(1.0);
        black_box(sys.svr_step(87.3, 100.0, 1.0, &mut rng));
    });
}

criterion_group!(benches, energies, moves, sampling, molecular_dynamics);
criterion_main!(benches);
