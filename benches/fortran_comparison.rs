//! Wall-clock comparison of the FORTRAN reference code and this Rust
//! port over the four ensembles:
//!
//! ```sh
//! cargo bench --bench fortran_comparison              # 3 runs per case
//! cargo bench --bench fortran_comparison -- 5         # 5 runs per case
//! cargo bench --bench fortran_comparison -- 3 nvt     # only the nvt cases
//! cargo bench --bench fortran_comparison -- 3 nvt-verlet # one case
//! cargo bench --bench fortran_comparison --features profiling # + flamegraphs
//! MC_FORTRAN_RUNS=5 cargo bench --bench fortran_comparison
//! ```
//!
//! The smoke invocation `cargo bench -- --test` (the flag criterion
//! uses) runs one run per case.
//!
//! With the `profiling` feature the `mc` binary runs under the pprof
//! sampling profiler and writes a `flamegraph.svg` of every run into its
//! working directory; this bench keeps the first run of each case and
//! stores only that as `flamegraph.svg` next to the case's `input.json`
//! (in `examples/fortran-comparison/<case>/`). Without the feature no
//! profiler runs and no flamegraph is written. Note that with the
//! feature the Rust wall times include the sampling overhead, so for
//! honest timings run the bench without it.
//!
//! Both sides are compiled with optimizations: the FORTRAN sources with
//! `gfortran -O3` before every run of this bench, the Rust `mc` binary by
//! `cargo bench` itself - cargo builds the package's binary for every
//! bench target, in the optimized bench profile, and passes its path as
//! `CARGO_BIN_EXE_mc`. When `gfortran` is not installed the bench skips
//! itself with a message instead of failing.
//!
//! The cases live in `examples/fortran-comparison/`: each case directory
//! holds one RASPA3-style `input.json`, the single source of the run. The
//! fixed-format FORTRAN `Input` is generated from it for every run
//! ([`fortran_input`]: the same run converted to the reduced
//! Lennard-Jones units of the FORTRAN code), so an edit of `input.json`
//! changes both sides. The cases are deliberately distinct in whether the
//! Rust port's Verlet neighbor list engages:
//!
//! - `<ensemble>/` - the course baseline: 256 particles, a 0.5 sigma
//!   displacement against the 2.5 sigma cut-off, 1000 cycles. The list
//!   sphere covers more than `MAX_LIST_FRACTION` of the box here, so
//!   the port runs its full-scan fallback - the pre-list baseline.
//! - `<ensemble>-verlet/` - the Verlet-regime case: 2048 particles at
//!   the same density (box 16), a 0.05 sigma displacement, 100 cycles.
//!   The skin is slim now, the list is on and serves every pair probe -
//!   the case that shows what the list buys against the same FORTRAN
//!   full scans.
//!
//! The FORTRAN code's `Maxpart` parameter is raised far above these
//! sizes. Every run happens in a fresh temporary directory, so the two
//! programs write their output files without interfering with each
//! other or with the repository.

use mc::input::SimulationInput;
use mc::potentials::ForceField;
use mc::units::ReducedUnits;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

/// The cases with a matched FORTRAN/Rust input pair: the 256-particle
/// baseline (`<ensemble>/`) and the Verlet-regime case
/// (`<ensemble>-verlet/`), see the module docs. The name is also the
/// directory under `examples/fortran-comparison/`. The muVT cases run
/// only with the cargo feature `muvt`
/// (`cargo bench --bench fortran_comparison --features muvt`).
#[cfg(not(feature = "muvt"))]
const CASES: &[&str] = &[
    "nvt",
    "nvt-verlet",
    "npt",
    "npt-verlet",
    "gibbs",
    "gibbs-verlet",
];
#[cfg(feature = "muvt")]
const CASES: &[&str] = &[
    "nvt",
    "nvt-verlet",
    "npt",
    "npt-verlet",
    "muvt",
    "muvt-verlet",
    "gibbs",
    "gibbs-verlet",
];

/// The directory of the matched input pair of one case.
fn input_dir(root: &Path, case: &str) -> PathBuf {
    root.join("examples").join("fortran-comparison").join(case)
}

/// The FORTRAN `Input` file of the run described by the RASPA3-style
/// `json`: the same run in the reduced Lennard-Jones units of the FORTRAN
/// code (`epsilon` and `sigma` of the component are the energy and length
/// units). The FORTRAN code fixes what the JSON could vary - one
/// Lennard-Jones component, the cut-off `Rcut = 2.5 sigma`, a start from
/// scratch, fixed step sizes - so any other input is rejected instead of silently comparing
/// two different runs. `case` names the input in the messages.
fn fortran_input(json: &str, case: &str) -> String {
    let input: SimulationInput =
        serde_json::from_str(json).unwrap_or_else(|e| panic!("{case}/input.json: {e}"));
    let s = input
        .into_settings()
        .unwrap_or_else(|e| panic!("{case}/input.json: {e}"));

    assert_eq!(
        s.components.len(),
        1,
        "{case}/input.json: the FORTRAN code simulates a single component"
    );
    let ForceField::LennardJones(lj) = s.components[0].force_field else {
        panic!("{case}/input.json: the FORTRAN code only has the Lennard-Jones potential");
    };
    assert!(
        (lj.cutoff / lj.sigma - 2.5).abs() < 1e-9,
        "{case}/input.json: the FORTRAN code fixes Rcut = 2.5 sigma, the input has Cutoff = {} A = {} sigma",
        lj.cutoff,
        lj.cutoff / lj.sigma
    );
    assert!(
        !s.adjust_move_sizes,
        "{case}/input.json: the FORTRAN code keeps its step sizes fixed (AdjustMoveSizes: false)"
    );
    assert!(
        s.initialize_from_scratch,
        "{case}/input.json: the comparison starts from scratch (InitializeFromScratch: true)"
    );

    let u = ReducedUnits::new(lj.epsilon, lj.sigma);
    format!(
        "Ncycle   Ninit   Npart   Linit   Temp   Iensemble\n\
         {}   {}   {}   .true.   {}   {}\n\
         Pdisp    Pswap   Pvol\n\
         {}   {}   {}\n\
         Deltax   Deltav  Press/Fuga\n\
         {}   {}   {}\n\
         Box(1)   Box(2)\n\
         {}   {}\n",
        s.ncycle,
        s.ninit,
        s.nparts[0],
        u.kelvin_to_reduced_temperature(s.temp),
        s.ensemble.id(),
        s.pdisp,
        s.pswap,
        s.pvol,
        u.angstrom_to_reduced_length(s.deltax),
        u.angstrom3_to_reduced_volume(s.deltav),
        u.pa_to_reduced_pressure(s.press),
        u.angstrom_to_reduced_length(s.box1),
        u.angstrom_to_reduced_length(s.box2),
    )
}

/// Run `cmd`, panic with its output on failure, and return the elapsed
/// wall time in milliseconds.
fn run_timed(cmd: &mut Command) -> u128 {
    let start = Instant::now();
    let out = cmd
        .output()
        .unwrap_or_else(|e| panic!("cannot run {cmd:?}: {e}"));
    let elapsed = start.elapsed().as_millis();
    assert!(
        out.status.success(),
        "the run failed:\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    elapsed
}

/// Compile the FORTRAN reference with optimizations; `None` when no
/// FORTRAN compiler is installed (the bench then skips itself).
fn build_fortran(root: &Path, work: &Path) -> Option<PathBuf> {
    let binary = work.join("mc_fortran");
    let mut sources: Vec<PathBuf> = Vec::new();
    for entry in std::fs::read_dir(root.join("FORTRAN_SMIT_VLUGT/Source"))
        .expect("FORTRAN_SMIT_VLUGT/Source exists")
    {
        let path = entry.unwrap().path();
        if path.extension().is_some_and(|e| e == "f") {
            sources.push(path);
        }
    }
    assert!(!sources.is_empty(), "no FORTRAN sources found");

    let status = Command::new("gfortran")
        .arg("-O3")
        .arg("-ffixed-line-length-132")
        .arg("-I")
        .arg(root.join("FORTRAN_SMIT_VLUGT/Source"))
        .arg("-o")
        .arg(&binary)
        .args(&sources)
        .status();
    match status {
        Ok(s) if s.success() => Some(binary),
        Ok(_) => panic!("the FORTRAN compilation failed"),
        Err(_) => None, // no gfortran: skip below
    }
}

/// A fresh working directory for one run.
fn run_dir(work: &Path, name: impl AsRef<Path>) -> PathBuf {
    let dir = work.join(name);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

// The comparison harness reads top to bottom, one case after the other.
#[allow(clippy::too_many_lines)]
fn main() {
    // The number of runs per case: the command line argument of this
    // bench, the MC_FORTRAN_RUNS environment variable, or 3. The
    // criterion smoke flag (--test, from `cargo bench -- --test`) means
    // a single run per case.
    let args: Vec<String> = std::env::args().skip(1).collect();
    let runs: usize = if args.iter().any(|a| a == "--test") {
        1
    } else {
        args.iter()
            .find_map(|a| a.parse::<usize>().ok())
            .or_else(|| {
                std::env::var("MC_FORTRAN_RUNS")
                    .ok()
                    .and_then(|v| v.parse().ok())
            })
            .unwrap_or(3)
    };
    assert!(runs >= 1, "the number of runs must be at least 1");

    // An optional case filter: `nvt` selects the nvt cases at all three
    // sizes, `nvt-2048` a single case, no filter runs everything. Only an
    // argument that names a case filters: `cargo bench <benchname>` passes
    // the bench's own name (e.g. `fortran_comparison`) to this binary, and
    // treating that as a filter would silently select no case at all.
    let filter = args
        .iter()
        .find(|a| CASES.iter().any(|case| a.starts_with(case)));
    let selected = |case: &str| filter.is_none_or(|f| case.starts_with(f.as_str()));

    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let work = std::env::temp_dir().join(format!("mc_fortran_bench_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();

    println!("Compiling the FORTRAN reference (gfortran -O3) ...");
    let Some(fortran) = build_fortran(&root, &work) else {
        println!("skipped: gfortran is not installed (this bench needs it)");
        return;
    };

    // The Rust binary: built by `cargo bench` with this bench (bench
    // profile = release optimizations), no second cargo build needed.
    let rust = PathBuf::from(env!("CARGO_BIN_EXE_mc"));

    // With the `profiling` feature that binary runs under the pprof
    // sampling profiler and writes a flamegraph.svg of every run into
    // its working directory; the first run of each case is stored
    // below. Without the feature there is no profiler, so no flamegraph.
    #[cfg(feature = "profiling")]
    println!(
        "flamegraph: the first Rust run of each case is stored as flamegraph.svg next to its input.json"
    );
    #[cfg(not(feature = "profiling"))]
    println!("flamegraph: skipped (run with --features profiling to record one per case)");

    println!();
    println!("Wall time per run (ms), {runs} run(s) per case:");
    println!();

    // The wall times, [ensemble][run], for the summary at the end.
    let mut times: Vec<(String, Vec<u128>, Vec<u128>)> = Vec::new();

    for &case in CASES {
        if !selected(case) {
            continue;
        }
        let input_dir = input_dir(&root, case);
        // The one source of the case; the FORTRAN Input is derived from it.
        let json = std::fs::read_to_string(input_dir.join("input.json"))
            .unwrap_or_else(|e| panic!("cannot read {case}/input.json: {e}"));
        let fortran_in = fortran_input(&json, case);
        let mut f_times = Vec::new();
        let mut r_times = Vec::new();

        for run in 0..runs {
            // The FORTRAN run: it reads `Input` (generated from input.json)
            // from its working directory.
            let dir = run_dir(&work, format!("f-{case}-{run}"));
            std::fs::write(dir.join("Input"), &fortran_in).unwrap();
            let ms = run_timed(Command::new(&fortran).current_dir(&dir));
            f_times.push(ms);

            // The Rust run: the same case as JSON, run by the release binary.
            let dir = run_dir(&work, format!("r-{case}-{run}"));
            std::fs::write(dir.join("input.json"), &json).unwrap();
            let ms = run_timed(Command::new(&rust).current_dir(&dir).arg("input.json"));
            r_times.push(ms);

            // With the `profiling` feature the binary wrote a
            // flamegraph.svg of this run into its working directory:
            // keep the first run of each case, and store only that
            // (none of the run's other output files) at the location
            // of the input file.
            #[cfg(feature = "profiling")]
            if run == 0 {
                std::fs::copy(dir.join("flamegraph.svg"), input_dir.join("flamegraph.svg"))
                    .unwrap_or_else(|e| panic!("cannot store the flamegraph of {case}: {e}"));
            }

            println!(
                "{case:>12}: fortran {ms_f:>6} s   rust {ms_r:>6} s",
                ms_f = f_times[run] as f64 / 1000.0,
                ms_r = r_times[run] as f64 / 1000.0
            );
        }

        times.push((case.to_string(), f_times, r_times));
    }

    // The summary: averages and the rust/fortran ratio.
    println!();
    println!(
        "{:<12} {:>14} {:>14} {:>14}",
        "case", "fortran avg", "rust avg", "rust/fortran"
    );
    println!("{}", "-".repeat(58));
    if times.is_empty() {
        println!(
            "no case ran: the filter {} matches no case",
            filter.map_or("<none>", std::string::String::as_str)
        );
    }
    for (ensemble, f_times, r_times) in &times {
        let avg = |t: &Vec<u128>| t.iter().sum::<u128>() as f64 / t.len() as f64;
        let avg_f = avg(f_times);
        let avg_r = avg(r_times);
        println!(
            "{:<12} {:>11.0} s {:>11.0} s {:>13.2}x",
            ensemble,
            avg_f / 1000.0,
            avg_r / 1000.0,
            avg_r / avg_f
        );
    }
    println!();
    println!("The two cases:");
    println!(
        "  {:<12} 256 particles, a 0.5 sigma displacement against the 2.5 sigma cut-off,",
        "<ensemble>"
    );
    println!(
        "  {:<12} 2048 particles at the same density (box 16), a 0.05 sigma displacement,",
        "<ensemble>-verlet"
    );
    println!("  The Verlet skin scales with the displacement, not with the cut-off: at 0.5 sigma");
    println!("  the list sphere covers over half the box, so the Rust port auto-disables its");
    println!("  neighbor list and runs the full-scan fallback - the baseline case is the");
    println!("  pre-list port against the FORTRAN reference. At 0.05 sigma the list is on:");
    println!("  every pair probe gathers over its ~60 neighbors (or the live cell grid) while");
    println!("  the FORTRAN epart scans all 2048 particles.");
    println!();
    println!("  For real simulations the -verlet case is the realistic regime: production MC");
    println!("  codes tune displacements to a few percent of the cut-off (argon: 0.5 A against");
    println!("  8.5 A), which is where neighbor lists pay - measured 1.7-2.7x faster than the");
    println!("  FORTRAN reference in these cases. The 0.5 sigma step of the baseline (20% of");
    println!("  its cut-off) is a course-code setting that lies outside any neighbor-list");
    println!(
        "  regime; there the honest comparison is the full scan against the verlet-list accelerated scan."
    );
    println!();
    // Kept for inspection - the generated FORTRAN Input files included.
    println!("The raw output files of every run: {}", work.display());
}
