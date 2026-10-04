//! Performance benchmarks of the hot functions, as a test
//! (`cargo test --test performance -- --nocapture`): the timings are
//! printed as a report; the assertions only guard against catastrophic
//! regressions (they run in the debug profile, so the bounds are
//! generous). For proper statistics run `cargo bench`, which benchmarks
//! the same functions with criterion.
//!
//! The workload is argon at liquid density: 256 particles in a 23.4 A
//! box (128 per box for the Gibbs ensemble).

use std::hint::black_box;
use std::time::Instant;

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

/// Time `iters` calls of `f`, returning (seconds per call, iters).
fn time<F: FnMut()>(iters: u32, mut f: F) -> f64 {
    let start = Instant::now();
    for _ in 0..iters {
        f();
    }
    start.elapsed().as_secs_f64() / iters as f64
}

#[test]
fn performance_report_of_the_hot_functions() {
    let mut report = String::new();

    // The pair energy of one particle: O(N) pair evaluations per call.
    {
        let ens = argon_ensemble(1, 256);
        let ff = ens.component.force_field;
        let per_call = time(2000, || {
            black_box(ens.systems[0].epart(black_box([12.34, 5.67, 8.90]), None, ff));
        });
        let npairs = 256;
        report.push_str(&format!(
            "epart  (256 particles): {:8.1} us/call  {:8.1} Mpair-evals/s\n",
            per_call * 1e6,
            npairs as f64 / per_call / 1e6
        ));
        // Generous debug-profile bound: no catastrophic regression.
        assert!(per_call < 0.05, "epart took {per_call:.4} s per call");
    }

    // The total energy of a box: O(N^2)/2 pair evaluations per call.
    {
        let ens = argon_ensemble(1, 256);
        let per_call = time(20, || {
            black_box(ens.systems[0].etot());
        });
        let npairs = 256 * 255 / 2;
        report.push_str(&format!(
            "etot   (256 particles): {:8.1} ms/call  {:8.1} Mpair-evals/s\n",
            per_call * 1e3,
            npairs as f64 / per_call / 1e6
        ));
        assert!(per_call < 5.0, "etot took {per_call:.4} s per call");
    }

    // One NVT displacement sweep: 256 trial moves.
    {
        let mut ens = argon_ensemble(1, 256);
        let mut av = [0.0; 2];
        let per_sweep = time(20, || {
            for _ in 0..256 {
                ens.move_particle(&mut av, black_box(0.5));
            }
        });
        report.push_str(&format!(
            "move   (256 trials)  : {:8.1} ms/sweep {:8.1} us/trial\n",
            per_sweep * 1e3,
            per_sweep * 1e6 / 256.0
        ));
        assert!(per_sweep < 30.0, "a sweep took {per_sweep:.4} s");
    }

    // One Gibbs sweep: one particle swap and one volume change.
    {
        let mut ens = argon_ensemble(2, 128);
        let mut av = [0.0; 2];
        let press = units::pressure_pa_to_kelvin_per_a3(1.0e5);
        let per_sweep = time(10, || {
            ens.swap_gibbs(&mut av);
            ens.volume_gibbs(&mut av, black_box(100.0));
            black_box(press);
        });
        report.push_str(&format!(
            "gibbs  (swap + volume): {:8.1} ms/sweep\n",
            per_sweep * 1e3
        ));
        assert!(per_sweep < 60.0, "a Gibbs sweep took {per_sweep:.4} s");
    }

    // The radial distribution: histogram all pairs.
    {
        let ens = argon_ensemble(1, 256);
        let mut radial = RadialSampler::new();
        radial.reset(&ens);
        let per_call = time(20, || {
            black_box(radial.sample(&ens));
        });
        report.push_str(&format!(
            "radial (256 particles): {:8.1} ms/sample\n",
            per_call * 1e3
        ));
        assert!(per_call < 10.0, "radial took {per_call:.4} s per sample");
    }

    println!("\n=== performance report (debug profile; run `cargo bench` for statistics) ===");
    println!("{report}");
}
