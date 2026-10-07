//! A flamegraph of the compute time, produced by the benchmarking setup
//! (`cargo bench --bench flamegraph`): the hot simulation loops run
//! under the pprof sampling profiler and the flamegraph is written to
//! `target/flamegraph.svg`, ready for a browser.
//!
//! This is a bench on purpose: `cargo bench` builds with the release
//! profile, so the flamegraph shows the real optimized code (line
//! tables are enabled in Cargo.toml for the profiler's symbol
//! resolution). For the debug profile use
//! `cargo bench --profile dev --bench flamegraph`.
//!
//! It is a dedicated bench binary, so only the simulation workload
//! appears in the flamegraph. The workload follows the driver at its
//! natural ratio: one cycle is Max(20, Npart) trial moves, then the
//! observables are sampled once (averages, radial distribution, Widom
//! insertions), plus Gibbs swaps and volume moves. For a flamegraph of
//! the full binary, including input and output, run
//! `cargo run --release --features profiling` (the binary then writes
//! `flamegraph.svg` at the end of the run), or
//! `cargo bench --features profiling --test e2e` to have the e2e
//! flamegraph test do it for you.

use std::hint::black_box;

use mc::neighbors::WalkMode;
use mc::sampling::RadialSampler;
use mc::sampling::Sampler;
use mc::units;

mod common;

use common::argon_ensemble;

fn main() {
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
        let mut sampler = Sampler::new(1);
        let mut gibbs = argon_ensemble(2, 128);
        let press = units::pressure_pa_to_kelvin_per_a3(1.0e5);
        let mut av = [0.0; 2];

        let start = std::time::Instant::now();
        while start.elapsed() < std::time::Duration::from_millis(2500) {
            // One NVT cycle: 256 trial moves, then the observables.
            for _ in 0..256 {
                ens.translation(&mut av, 0.5);
            }
            sampler.sample(&ens, 1);
            radial.sample(&ens, WalkMode::Auto);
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
    assert!(
        bytes > 1024,
        "the flamegraph is suspiciously small: {bytes} bytes"
    );
    println!("\n=== flamegraph of the compute time: {path} ({bytes} bytes) ===");
}
