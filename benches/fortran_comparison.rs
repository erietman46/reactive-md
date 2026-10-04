//! Wall-clock comparison of the FORTRAN reference code and this Rust
//! port over the four ensembles:
//!
//! ```sh
//! cargo bench --bench fortran_comparison        # 3 runs per case
//! cargo bench --bench fortran_comparison -- 5   # 5 runs per case
//! MC_FORTRAN_RUNS=5 cargo bench --bench fortran_comparison
//! ```
//!
//! The smoke invocation `cargo bench -- --test` (the flag criterion
//! uses) runs one run per case.
//!
//! Both sides are compiled with optimizations before every run of this
//! bench: the FORTRAN sources with `gfortran -O3`, the Rust `mc` binary
//! with `cargo build --release` (this bench itself is compiled in the
//! optimized bench profile by cargo). When `gfortran` is not installed
//! the bench skips itself with a message instead of failing.
//!
//! The matched input pairs live in `examples/fortran-comparison/`: each
//! ensemble directory holds the fixed-format FORTRAN `Input` and the
//! equivalent RASPA3-style `Input.json` (the same run in the RASPA3 unit
//! system; the FORTRAN code works in reduced Lennard-Jones units) - 1000
//! cycles of 256 particles each. Every run happens in a fresh temporary
//! directory, so the two programs write their output files without
//! interfering with each other or with the repository.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

/// The ensembles with a matched FORTRAN/Rust input pair.
const ENSEMBLES: [&str; 4] = ["nvt", "npt", "muvt", "gibbs"];

/// Run `cmd`, panic with its output on failure, and return the elapsed
/// wall time in milliseconds.
fn run_timed(cmd: &mut Command) -> u128 {
    let start = Instant::now();
    let out = cmd.output().unwrap_or_else(|e| panic!("cannot run {:?}: {e}", cmd));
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
    for entry in std::fs::read_dir(root.join("FORTRAN/Source")).expect("FORTRAN/Source exists") {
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
        .arg(root.join("FORTRAN/Source"))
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

/// Compile the Rust binary with optimizations (the release profile).
fn build_rust(root: &Path) -> PathBuf {
    let status = Command::new("cargo")
        .arg("build")
        .arg("--release")
        .current_dir(root)
        .status()
        .expect("cargo must be runnable");
    assert!(status.success(), "cargo build --release failed");

    let target_dir = std::env::var("CARGO_TARGET_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|_| root.join("target"));
    let binary = target_dir.join("release").join("mc");
    assert!(binary.exists(), "the release binary is missing at {binary:?}");
    binary
}

/// A fresh working directory for one run.
fn run_dir(work: &Path, name: impl AsRef<Path>) -> PathBuf {
    let dir = work.join(name);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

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
            .filter_map(|a| a.parse::<usize>().ok())
            .next()
            .or_else(|| {
                std::env::var("MC_FORTRAN_RUNS")
                    .ok()
                    .and_then(|v| v.parse().ok())
            })
            .unwrap_or(3)
    };
    assert!(runs >= 1, "the number of runs must be at least 1");

    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let work = std::env::temp_dir().join(format!("mc_fortran_bench_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();

    println!("Compiling the FORTRAN reference (gfortran -O3) ...");
    let fortran = match build_fortran(&root, &work) {
        Some(f) => f,
        None => {
            println!("skipped: gfortran is not installed (this bench needs it)");
            return;
        }
    };

    println!("Compiling the Rust binary (cargo build --release) ...");
    let rust = build_rust(&root);

    println!();
    println!("Wall time per run (ms), {runs} run(s) per case, 256 particles x 1000 cycles:");
    println!();

    // The wall times, [ensemble][run], for the summary at the end.
    let mut times: Vec<(&str, Vec<u128>, Vec<u128>)> = Vec::new();

    for ensemble in ENSEMBLES {
        let input_dir = root
            .join("examples")
            .join("fortran-comparison")
            .join(ensemble);
        let mut f_times = Vec::new();
        let mut r_times = Vec::new();

        for run in 0..runs {
            // The FORTRAN run: it reads `Input` from its working directory.
            let dir = run_dir(&work, format!("f-{ensemble}-{run}"));
            std::fs::copy(input_dir.join("Input"), dir.join("Input")).unwrap();
            let ms = run_timed(Command::new(&fortran).current_dir(&dir));
            f_times.push(ms);

            // The Rust run: the same case as JSON, run by the release binary.
            let dir = run_dir(&work, format!("r-{ensemble}-{run}"));
            std::fs::copy(input_dir.join("Input.json"), dir.join("Input.json")).unwrap();
            let ms = run_timed(Command::new(&rust).current_dir(&dir).arg("Input.json"));
            r_times.push(ms);

            println!(
                "{ensemble:>5}: fortran {ms_f:>6} ms   rust {ms_r:>6} ms",
                ms_f = f_times[run],
                ms_r = r_times[run]
            );
        }

        times.push((ensemble, f_times, r_times));
    }

    // The summary: averages and the rust/fortran ratio.
    println!();
    println!("{:<8} {:>14} {:>14} {:>14}", "ensemble", "fortran avg", "rust avg", "rust/fortran");
    println!("{}", "-".repeat(54));
    for (ensemble, f_times, r_times) in &times {
        let avg = |t: &Vec<u128>| t.iter().sum::<u128>() as f64 / t.len() as f64;
        let avg_f = avg(f_times);
        let avg_r = avg(r_times);
        println!(
            "{:<8} {:>11.0} ms {:>11.0} ms {:>13.2}x",
            ensemble,
            avg_f,
            avg_r,
            avg_r / avg_f
        );
    }
    println!();
    println!("The raw output files of every run: {}", work.display());

    let _ = std::fs::remove_dir_all(&work);
}
