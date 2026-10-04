//! A flamegraph of the compute time, produced by the testing setup
//! (`cargo test --test flamegraph -- --nocapture`): the hot simulation
//! loops run under the pprof sampling profiler and the flamegraph is
//! written to `target/flamegraph.svg`, ready for a browser.
//!
//! This file holds a single test on purpose: the sampling profiler is
//! process-wide, and a dedicated test binary guarantees that only the
//! simulation workload appears in the flamegraph.
//!
//! The same workload as the e2e runs, at the natural ratio of the driver:
//! one cycle is Max(20, Npart) trial moves, then the observables are
//! sampled once (averages, radial distribution, Widom insertions), plus
//! Gibbs swaps and volume moves. For a flamegraph of the full binary,
//! including input and output, run `cargo run --features profiling` (the
//! binary then writes `flamegraph.svg` at the end of the run), or
//! `cargo test --features profiling` to have the e2e flamegraph test do
//! it for you.

use std::hint::black_box;

use mc::sample::Sampler;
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

#[test]
fn flamegraph_of_the_simulation_workload() {
    let guard = pprof::ProfilerGuard::new(997).expect("cannot start the profiler !!!");

    // Two and a half seconds of simulation work, so that the ~1 kHz
    // sampler collects a few thousand samples in both the debug and the
    // release profile. The workload follows the driver at its natural
    // ratio: one cycle is Max(20, Npart) trial moves, then the
    // observables are sampled once (averages, radial distribution and
    // the Widom insertions of the chemical potential).
    {
        let mut ens = argon_ensemble(1, 256);
        let mut radial = RadialSampler::new();
        radial.reset(&ens);
        let mut sampler = Sampler::new();
        let mut gibbs = argon_ensemble(2, 128);
        let press = units::pressure_pa_to_kelvin_per_a3(1.0e5);
        let mut av = [0.0; 2];

        let start = std::time::Instant::now();
        while start.elapsed() < std::time::Duration::from_millis(2500) {
            // One NVT cycle: 256 trial moves, then the observables.
            for _ in 0..256 {
                ens.move_particle(&mut av, 0.5);
            }
            sampler.sample(&ens, 1);
            radial.sample(&ens);
            sampler.sample_mu(&mut ens, 1);

            // One Gibbs cycle: a particle swap and a volume change.
            gibbs.swap_gibbs(&mut av);
            gibbs.volume_gibbs(&mut av, 100.0);
            black_box(press);
        }
    }

    let report = guard
        .report()
        .build()
        .expect("the profiler produced no report !!!");

    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/target/flamegraph.svg");
    let mut file = std::fs::File::create(path).expect("cannot create the flamegraph !!!");
    report
        .flamegraph(&mut file)
        .expect("cannot write the flamegraph !!!");
    drop(file);

    let bytes = std::fs::metadata(path).unwrap().len();
    assert!(bytes > 1024, "the flamegraph is suspiciously small: {bytes} bytes");
    println!("\n=== flamegraph of the compute time: {path} ({bytes} bytes) ===");
}
