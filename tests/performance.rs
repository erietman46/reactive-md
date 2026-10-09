//! Performance benchmarks of the hot functions, as a test
//! (`cargo test --test performance -- --nocapture`): the timings are
//! printed as a report; the assertions only guard against catastrophic
//! regressions (they run in the debug profile, so the bounds are
//! generous). For proper statistics run `cargo bench`, which benchmarks
//! the same functions with criterion.
//!
//! The workload is argon at liquid density: 256 particles in a 23.4 A
//! box (128 per box for the Gibbs ensemble).

// Exact float comparisons are intended here (reference values, bit-identical checks).
#![allow(clippy::float_cmp)]

use std::fmt::Write;
use std::hint::black_box;
use std::time::Instant;

use mc::sampling::{RadialLongSampler, RadialSampler};
use mc::units;

#[path = "../benches/common/mod.rs"]
mod common;
use common::{argon_ensemble, argon_ensemble_in};

/// Time `iters` calls of `f`, returning (seconds per call, iters).
fn time<F: FnMut()>(iters: usize, mut f: F) -> f64 {
    let start = Instant::now();
    for _ in 0..iters {
        f();
    }
    start.elapsed().as_secs_f64() / iters as f64
}

// The report reads top to bottom, one benchmark after the other.
#[allow(clippy::too_many_lines)]
#[test]
fn performance_report_of_the_hot_functions() {
    let mut report = String::new();

    // The pair energy of one particle: O(N) pair evaluations per call.
    {
        let ens = argon_ensemble(1, 256);
        let per_call = time(2000, || {
            black_box(ens.systems[0].epart(
                black_box([12.34, 5.67, 8.90]),
                None,
                0,
                mc::neighbors::WalkMode::FullScan,
            ));
        });
        let npairs = 256;
        writeln!(
            report,
            "epart  (256 particles): {:8.1} us/call  {:8.1} Mpair-evals/s",
            per_call * 1e6,
            f64::from(npairs) / per_call / 1e6
        )
        .unwrap();
        // Generous debug-profile bound: no catastrophic regression.
        assert!(per_call < 0.05, "epart took {per_call:.4} s per call");
    }

    // The same probe gathered over the Verlet neighbor list (the hot
    // path of the translation moves since performance TODO item 3).
    // The 23.4 A liquid box caps the skin to half the box volume, where
    // the list disables itself (src/neighbors), so a 40 A box is used
    // here - the box size at which the list is active.
    {
        let mut ens = argon_ensemble_in(40.0, 1, 256);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid, "the list must be active");
        let neighbors = ens.systems[0].verlet.mean_neighbors() as usize;
        let per_call = time(2000, || {
            black_box(ens.systems[0].epart(
                black_box([12.34, 5.67, 8.90]),
                black_box(Some(0)),
                0,
                mc::neighbors::WalkMode::Auto,
            ));
        });
        writeln!(
            report,
            "epart-list (256 particles, {neighbors} neighbors): {:8.1} us/call  {:8.1} Mpair-evals/s",
            per_call * 1e6,
            neighbors as f64 / per_call / 1e6
        ).unwrap();
        assert!(
            per_call < 0.05,
            "epart (auto) took {per_call:.4} s per call"
        );
    }

    // A full Verlet-list rebuild (the cell-grid counting sort plus the
    // neighbor collection).
    {
        let mut ens = argon_ensemble_in(40.0, 1, 256);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid, "the list must be active");
        let per_rebuild = time(200, || {
            ens.systems[0].invalidate_neighbor_list();
            ens.systems[0].ensure_neighbor_list(0.5);
        });
        writeln!(
            report,
            "verlet rebuild (256 particles): {:8.1} us",
            per_rebuild * 1e6
        )
        .unwrap();
        assert!(per_rebuild < 0.05, "a rebuild took {per_rebuild:.4} s");
    }

    // The total energy of a box: O(N^2)/2 pair evaluations per call.
    {
        let ens = argon_ensemble(1, 256);
        let per_call = time(20, || {
            black_box(ens.systems[0].etot(1.0, mc::neighbors::WalkMode::FullScan));
        });
        let npairs = 256 * 255 / 2;
        writeln!(
            report,
            "etot   (256 particles): {:8.1} ms/call  {:8.1} Mpair-evals/s",
            per_call * 1e3,
            f64::from(npairs) / per_call / 1e6
        )
        .unwrap();
        assert!(per_call < 5.0, "etot took {per_call:.4} s per call");
    }

    // One NVT translation sweep: 256 trial moves (through the Verlet
    // neighbor list, with amortized rebuilds).
    {
        let mut ens = argon_ensemble(1, 256);
        let mut av = [0.0; 2];
        let per_sweep = time(20, || {
            for _ in 0..256 {
                ens.translation(&mut av, black_box(0.5));
            }
        });
        writeln!(
            report,
            "move   (256 trials)  : {:8.1} ms/sweep {:8.1} us/trial",
            per_sweep * 1e3,
            per_sweep * 1e6 / 256.0
        )
        .unwrap();
        assert!(per_sweep < 30.0, "a sweep took {per_sweep:.4} s");
    }

    // One Gibbs sweep: one particle swap and one volume change.
    {
        let mut ens = argon_ensemble_in(23.4, 2, 128);
        let mut av = [0.0; 2];
        let press = units::pressure_pa_to_kelvin_per_a3(1.0e5);
        let per_sweep = time(10, || {
            ens.swap_gibbs(&mut av);
            ens.volume_gibbs(&mut av, black_box(100.0));
            black_box(press);
        });
        writeln!(
            report,
            "gibbs  (swap + volume): {:8.1} ms/sweep",
            per_sweep * 1e3
        )
        .unwrap();
        assert!(per_sweep < 60.0, "a Gibbs sweep took {per_sweep:.4} s");
    }

    // The radial distribution: the cut-off histogram from the Verlet
    // list (the accelerated default; a 40 A box keeps the list active),
    // and the long range (all pairs, the O(N^2) full scan).
    {
        let mut ens = argon_ensemble_in(40.0, 1, 256);
        let mut radial = RadialSampler::new();
        radial.reset(&ens);
        ens.systems[0].ensure_neighbor_list(0.5);
        let per_call = time(20, || {
            radial.sample(black_box(&ens), mc::neighbors::WalkMode::Auto);
        });
        writeln!(
            report,
            "radial (256 particles, list): {:8.1} ms/sample",
            per_call * 1e3
        )
        .unwrap();
        assert!(per_call < 10.0, "radial took {per_call:.4} s per sample");

        let ens = argon_ensemble(1, 256);
        let mut radial = RadialLongSampler::new();
        radial.reset(&ens);
        let per_call = time(20, || {
            radial.sample(black_box(&ens));
        });
        writeln!(
            report,
            "radial (256 particles, long): {:8.1} ms/sample",
            per_call * 1e3
        )
        .unwrap();
        assert!(
            per_call < 10.0,
            "radial long took {per_call:.4} s per sample"
        );
    }

    println!("\n=== performance report (debug profile; run `cargo bench` for statistics) ===");
    println!("{report}");
}
