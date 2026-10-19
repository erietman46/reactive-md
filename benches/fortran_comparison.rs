//! Wall-clock comparison of the FORTRAN reference code and this Rust
//! port, per accelerator level, over the three ensembles:
//!
//! ```sh
//! cargo bench --bench fortran_comparison                  # 3 runs per cell
//! cargo bench --bench fortran_comparison -- 5             # 5 runs per cell
//! cargo bench --bench fortran_comparison -- 1 nvt         # one ensemble
//! cargo bench --bench fortran_comparison --features profiling # + a flamegraph
//! MC_FORTRAN_RUNS=5 cargo bench --bench fortran_comparison
//! ```
//!
//! The smoke invocation `cargo bench -- --test` (the flag criterion
//! uses) runs one run per cell.
//!
//! # The cases and their accelerator regime
//!
//! The cases live in `examples/fortran-comparison/` - one directory
//! per ensemble (`nvt`, `npt`, `gibbs`): each holds one
//! RASPA3-style `input.json`, the single source of the run. The
//! fixed-format FORTRAN `Input` is generated from it for every run
//! ([`fortran_input`]: the same run converted to the reduced
//! Lennard-Jones units of the FORTRAN code), so an edit of
//! `input.json` changes both sides.
//!
//! All three cases run the same "Verlium" test fluid: a single
//! Lennard-Jones component (`epsilon` = 100 K, `sigma` = 3 A,
//! cut-off `Rcut = 2.5 sigma`), 512 particles per box at a reduced
//! density `rho* = 0.5` (a 30.24 A box), the reduced temperature
//! `T* = 1.5`, and a maximum displacement of `0.05 sigma` (0.15 A) -
//! a small step against the cut-off, so the Verlet list is *on* for
//! the whole run: its radius `Rlist = Rcut + 2 x skin + sqrt(3) x
//! 0.05 sigma = 3.1 sigma` covers ~12% of the box, far below the
//! `MAX_LIST_FRACTION` self-off threshold of 51%. The run length is
//! 1250 cycles (250 equilibration + 1000 production) with the step
//! sizes fixed (`AdjustMoveSizes: false`, like the FORTRAN code) and
//! `NeighborList.MaxWalkLevel: List` - the input files ship the production
//! configuration; each level below is written into a copy of it.
//!
//! # The measured levels
//!
//! Each case is timed at four settings - the FORTRAN reference and
//! this port at each accelerator level:
//!
//! - `fortran` - the reference `mc.f` (compiled `gfortran -O3`):
//!   the plain full scans, `epart` O(N) per probe and `etot` O(N^2)
//!   per volume move, FORTRAN's own movie file at its own rate.
//! - `FullScan` - the port with `NeighborList.MaxWalkLevel: FullScan`: the
//!   same plain scans everywhere (no list or grid is even built) -
//!   the apples-to-apples comparison with the FORTRAN code, the
//!   quality of the port's kernels.
//! - `Grid` - the port with `NeighborList.MaxWalkLevel: Grid`: the cell-grid
//!   stencil serves the probes and the whole-box energies; no list
//!   is filled. The chain hops of the stencil
//!   cost more per candidate than the list gather.
//! - `List` - the port with `NeighborList.MaxWalkLevel: List`: the Verlet-list
//!   gather - the full acceleration.
//!
//! The table prints the mean wall time of each cell, plus the
//! ratios that make the differences legible: `Grid/Scan` and
//! `List/Scan` - what the cell grid and the list buy over the
//! plain scan of the same binary - and `List/FORTRAN` - where the
//! accelerated port stands against the reference.
//!
//! Both sides are compiled with optimizations: the FORTRAN sources
//! with `gfortran -O3` before every run of this bench, the Rust `mc`
//! binary by `cargo bench` itself - cargo builds the package's
//! binary for every bench target, in the optimized bench profile,
//! and passes its path as `CARGO_BIN_EXE_mc`. When `gfortran` is
//! not installed the bench skips itself with a message instead of
//! failing.
//!
//! With the `profiling` feature the `mc` binary runs under the pprof
//! sampling profiler and writes a `flamegraph.svg` of every run into
//! its working directory; this bench keeps the first `List` run of
//! each case and stores only that as `flamegraph.svg` next to the
//! case's `input.json` (in `examples/fortran-comparison/<case>/`).
//! Without the feature no profiler runs and no flamegraph is
//! written. Note that with the feature the Rust wall times include
//! the sampling overhead, so for honest timings run the bench
//! without it.
//!
//! Every run happens in a fresh directory under `target/tmp/fortran_comparison`,
//! so the two programs write their output files without interfering
//! with each other or with the repository; the next bench run replaces
//! them.

use std::fmt::Write as _;

use mc::input::{EnsembleKind, SimulationInput};
use mc::neighbors::{MAX_LIST_FRACTION, VerletList};
use mc::potentials::ForceField;
use mc::units::pressure_pa_to_kelvin_per_a3;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

/// The reduced Lennard-Jones units of a fluid with well depth `epsilon`
/// (Kelvin) and size `sigma` (Angstrom): lengths in sigma, energies and
/// temperatures in epsilon, pressures in epsilon / sigma^3.
struct ReducedUnits {
    epsilon: f64,
    sigma: f64,
}

impl ReducedUnits {
    fn new(epsilon: f64, sigma: f64) -> ReducedUnits {
        ReducedUnits { epsilon, sigma }
    }

    fn angstrom_to_reduced_length(&self, length: f64) -> f64 {
        length / self.sigma
    }

    fn angstrom3_to_reduced_volume(&self, volume: f64) -> f64 {
        volume / self.sigma.powi(3)
    }

    fn kelvin_to_reduced_temperature(&self, temp: f64) -> f64 {
        temp / self.epsilon
    }

    fn pa_to_reduced_pressure(&self, pressure: f64) -> f64 {
        pressure_pa_to_kelvin_per_a3(pressure) * self.sigma.powi(3) / self.epsilon
    }
}

/// The ensembles with a matched FORTRAN/Rust input pair, see the
/// module docs. The name is also the directory under
/// `examples/fortran-comparison/`.
const CASES: &[&str] = &["nvt", "npt", "gibbs"];

/// The accelerator levels the Rust binary runs at: the `NeighborList.MaxWalkLevel`
/// written into the run's copy of the input, and the label of the
/// table column.
const LEVELS: &[&str] = &["FullScan", "Grid", "List"];

/// The directory of the matched input pair of one case.
fn input_dir(root: &Path, case: &str) -> PathBuf {
    root.join("examples").join("fortran-comparison").join(case)
}

/// The FORTRAN `Input` file of the run described by the RASPA3-style
/// `json`: the same run in the reduced Lennard-Jones units of the FORTRAN
/// code (`epsilon` and `sigma` of the component are the energy and length
/// units). The FORTRAN code fixes what the JSON could vary - one
/// Lennard-Jones component, the cut-off `Rcut = 2.5 sigma`, a start from
/// scratch, fixed step sizes - so any other input is rejected instead of
/// silently comparing two different runs. `case` names the input in the
/// messages.
fn fortran_input(json: &str, case: &str) -> String {
    let input: SimulationInput =
        serde_json::from_str(json).unwrap_or_else(|e| panic!("{case}/input.json: {e}"));
    let settings = input
        .into_settings()
        .unwrap_or_else(|e| panic!("{case}/input.json: {e}"));
    let (s, comp) = (&settings.input, &settings.input.components[0]);

    assert_eq!(
        settings.components.len(),
        1,
        "{case}/input.json: the FORTRAN code simulates a single component"
    );
    let ForceField::LennardJones(lj) = settings.components[0].force_field else {
        panic!("{case}/input.json: the FORTRAN code only has the Lennard-Jones potential");
    };
    assert!(
        (lj.cutoff / lj.sigma - 2.5).abs() < 1e-9,
        "{case}/input.json: the FORTRAN code fixes Rcut = 2.5 sigma, the input has Cutoff = {} A",
        lj.cutoff
    );
    assert!(
        s.restart_file.is_none() && !s.adjust_move_sizes(),
        "{case}/input.json: the comparison starts from scratch with fixed steps (no RestartFile, MonteCarlo.AdjustMoveSizes: false)"
    );

    // The Verlet list must be on from the start: its sphere far below the
    // self-off fraction of the box.
    let sys = &s.systems[0];
    let displacement = sys.translation.map_or(0.0, |t| t.maximum_displacement);
    let box1 = sys.box_lengths[0];
    let box2 = s.systems.get(1).map_or(box1, |b| b.box_lengths[0]);
    let (radius, _) = VerletList::policy(lj.cutoff, [box1.min(box2); 3], displacement, None);
    let fraction = (4.0 * std::f64::consts::PI / 3.0) * radius.powi(3) / box1.powi(3);
    assert!(
        fraction < MAX_LIST_FRACTION,
        "{case}/input.json: the list sphere (radius {radius:.3} A) covers {:.0}% of the box; shrink the displacement or grow the box",
        100.0 * fraction
    );

    // The FORTRAN Iensemble code and its move weights (it normalizes them
    // itself).
    let (iensemble, pswap, pvol, deltav, press) = match s.ensemble {
        EnsembleKind::Nvt => (1, 0.0, 0.0, 0.0, 0.0),
        EnsembleKind::Npt => (
            2,
            0.0,
            sys.volume_change.map_or(0.0, |v| v.probability),
            sys.volume_change.map_or(0.0, |v| v.maximum_change),
            sys.external_pressure,
        ),
        EnsembleKind::Gibbs => (
            4,
            s.gibbs_swap.map_or(0.0, |g| g.probability),
            s.gibbs_volume_change.map_or(0.0, |v| v.probability),
            s.gibbs_volume_change.map_or(0.0, |v| v.maximum_change),
            0.0,
        ),
        // Molecular dynamics has no FORTRAN case.
        EnsembleKind::Nve => unreachable!("the comparison runs MonteCarlo inputs"),
    };
    let pdisp: f64 = s
        .systems
        .iter()
        .map(|b| b.translation.map_or(0.0, |t| t.probability))
        .sum();
    let u = ReducedUnits::new(lj.epsilon, lj.sigma);
    format!(
        "Ncycle   Ninit   Npart   Linit   Temp   Iensemble\n\
         {}   {}   {}   .true.   {}   {iensemble}\n\
         Pdisp    Pswap   Pvol\n\
         {pdisp}   {pswap}   {pvol}\n\
         Deltax   Deltav  Press/Fuga\n\
         {}   {}   {}\n\
         Box(1)   Box(2)\n\
         {}   {}\n",
        // FORTRAN counts the equilibration in Ncycle, the port on top.
        s.number_of_equilibration_cycles + s.number_of_cycles,
        s.number_of_equilibration_cycles,
        comp.create_number_of_molecules,
        u.kelvin_to_reduced_temperature(s.external_temperature),
        u.angstrom_to_reduced_length(displacement),
        u.angstrom3_to_reduced_volume(deltav),
        u.pa_to_reduced_pressure(press),
        u.angstrom_to_reduced_length(box1),
        u.angstrom_to_reduced_length(box2),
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

/// One table row: the mean wall times of one case at the four
/// settings (milliseconds; the FORTRAN reference first, then one per
/// accelerator level, in the order of [`LEVELS`]).
#[derive(Debug, Default)]
struct Row {
    case: String,
    fortran: Vec<u128>,
    levels: Vec<Vec<u128>>,
}

impl Row {
    /// The mean of one cell, in seconds.
    fn mean_s(times: &[u128]) -> f64 {
        times.iter().sum::<u128>() as f64 / times.len() as f64 / 1000.0
    }

    /// The ratio `a/b`, formatted for the table.
    fn ratio(a: &[u128], b: &[u128]) -> String {
        if b.iter().sum::<u128>() == 0 {
            return "n/a".to_string();
        }
        format!("{:.2}x", Row::mean_s(a) / Row::mean_s(b))
    }
}

// The comparison harness reads top to bottom, one case after the other.
#[allow(clippy::too_many_lines)]
fn main() {
    // The number of runs per cell: the command line argument of this
    // bench, the MC_FORTRAN_RUNS environment variable, or 3. The
    // criterion smoke flag (--test, from `cargo bench -- --test`) means
    // a single run per cell.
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

    // An optional case filter: `nvt` selects the nvt case, no filter
    // runs everything. Only an argument that names a case filters:
    // `cargo bench <benchname>` passes the bench's own name (e.g.
    // `fortran_comparison`) to this binary, and treating that as a
    // filter would silently select no case at all.
    let filter = args.iter().find(|a| CASES.iter().any(|case| *a == case));
    let selected = |case: &str| filter.is_none_or(|f| case == f);

    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    // Cargo's scratch directory of the benches (`target/tmp`): the raw
    // output stays for inspection until the next run replaces it.
    let work = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("fortran_comparison");
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();

    println!("Compiling the FORTRAN reference (gfortran -O3) ...");
    let Some(fortran) = build_fortran(&root, &work) else {
        println!("skipped: gfortran is not installed (this bench needs it)");
        return;
    };

    // The Rust binary: built by `cargo bench` with this bench (bench
    // profile = release optimizations), no second cargo build needed.
    // It runs at each accelerator level through the NeighborList.MaxWalkLevel of
    // its copy of the input.
    let rust = PathBuf::from(env!("CARGO_BIN_EXE_mc"));

    // With the `profiling` feature that binary runs under the pprof
    // sampling profiler and writes a flamegraph.svg of every run into
    // its working directory; the first List run of each case is stored
    // below. Without the feature there is no profiler, so no flamegraph.
    #[cfg(feature = "profiling")]
    println!(
        "flamegraph: the first List run of each case is stored as flamegraph.svg next to its input.json"
    );
    #[cfg(not(feature = "profiling"))]
    println!("flamegraph: skipped (run with --features profiling to record one per case)");

    println!();
    println!("Wall time per run (s), {runs} run(s) per cell:");
    println!();

    // The rows of the summary table, [case][cell].
    let mut rows: Vec<Row> = Vec::new();

    for &case in CASES {
        if !selected(case) {
            continue;
        }
        let input_dir = input_dir(&root, case);
        // The one source of the case; the FORTRAN Input is derived from it.
        let json = std::fs::read_to_string(input_dir.join("input.json"))
            .unwrap_or_else(|e| panic!("cannot read {case}/input.json: {e}"));
        let fortran_in = fortran_input(&json, case);

        let mut row = Row {
            case: case.to_string(),
            fortran: Vec::new(),
            levels: vec![Vec::new(); LEVELS.len()],
        };

        for run in 0..runs {
            // The FORTRAN run: it reads `Input` (generated from input.json)
            // from its working directory.
            let dir = run_dir(&work, format!("f-{case}-{run}"));
            std::fs::write(dir.join("Input"), &fortran_in).unwrap();
            let ms = run_timed(Command::new(&fortran).current_dir(&dir));
            row.fortran.push(ms);

            // The Rust runs: the same case at every accelerator level,
            // set as the NeighborList.MaxWalkLevel of the run's copy of the input.
            for (l, &label) in LEVELS.iter().enumerate() {
                let dir = run_dir(&work, format!("r-{case}-{run}-{label}"));
                let mut level_json: serde_json::Value = serde_json::from_str(&json).unwrap();
                level_json["NeighborList"]["MaxWalkLevel"] = label.into();
                std::fs::write(dir.join("input.json"), level_json.to_string()).unwrap();
                let mut cmd = Command::new(&rust);
                cmd.current_dir(&dir).arg("input.json");
                let ms = run_timed(&mut cmd);
                row.levels[l].push(ms);

                // With the `profiling` feature the binary wrote a
                // flamegraph.svg of this run into its working directory:
                // keep the first List run of each case, and store only
                // that (none of the run's other output files) at the
                // location of the input file.
                #[cfg(feature = "profiling")]
                if run == 0 && label == "List" {
                    std::fs::copy(dir.join("flamegraph.svg"), input_dir.join("flamegraph.svg"))
                        .unwrap_or_else(|e| panic!("cannot store the flamegraph of {case}: {e}"));
                }
            }
        }

        // The per-run table of the case: one row per run, one column
        // per setting - the settings of a run side by side - and the
        // mean over the runs.
        println!("{case}:");
        let mut header = String::from("  ");
        let _ = write!(header, "{:>4}  {:>10}", "run", "fortran");
        for &label in LEVELS {
            let _ = write!(header, " {label:>10}");
        }
        println!("{header}");
        println!("  {}", "-".repeat(header.len() - 2));
        let time = |ms: u128| format!("{ms:>8.2} s", ms = ms as f64 / 1000.0);
        for run in 0..runs {
            let mut line = String::from("  ");
            let _ = write!(line, "{:>4}", run + 1);
            let _ = write!(line, "  {}", time(row.fortran[run]));
            for times in &row.levels {
                let _ = write!(line, " {}", time(times[run]));
            }
            println!("{line}");
        }
        let mut line = String::from("  ");
        let _ = write!(line, "{:>4}", "mean");
        let _ = write!(
            line,
            "  {}",
            time(row.fortran.iter().sum::<u128>() / runs as u128)
        );
        for times in &row.levels {
            let mean = times.iter().sum::<u128>() / times.len() as u128;
            let _ = write!(line, " {}", time(mean));
        }
        println!("{line}");
        println!();

        rows.push(row);
    }

    // The summary table: the mean wall time of every cell, plus the
    // ratios that make the differences legible - the accelerator
    // levels against the plain scan of the same binary (what the
    // grid and the list buy), and the list against the FORTRAN
    // reference (where the accelerated port stands).
    let width = 9;
    let mut header = String::new();
    let _ = write!(header, "{:<width$}", "case");
    let _ = write!(header, "{:>10}", "fortran");
    for &label in LEVELS {
        let _ = write!(header, "{label:>10}");
    }
    let _ = write!(header, "{:>10}", "Grid/Scan");
    let _ = write!(header, "{:>11}", "List/Scan");
    let _ = write!(header, "{:>13}", "List/FORTRAN");
    println!("Mean wall time per run (s), and the ratios:");
    println!("{header}");
    println!("{}", "-".repeat(header.len()));
    for row in &rows {
        let mut line = String::new();
        let _ = write!(line, "{:<width$}", row.case);
        let _ = write!(line, "{:>8.2} s", Row::mean_s(&row.fortran));
        for times in &row.levels {
            let _ = write!(line, "{:>8.2} s", Row::mean_s(times));
        }
        let _ = write!(line, "{:>10}", Row::ratio(&row.levels[1], &row.levels[0]));
        let _ = write!(line, "{:>11}", Row::ratio(&row.levels[2], &row.levels[0]));
        let _ = write!(line, "{:>13}", Row::ratio(&row.levels[2], &row.fortran));
        println!("{line}");
    }
    println!();
    println!("  fortran    the reference mc.f, gfortran -O3: plain full scans");
    println!("  FullScan   the port, no accelerator (no list or grid built)");
    println!("  Grid       the port, the cell-grid stencil serves the walks");
    println!("  List       the port, the Verlet-list gather");
    println!();
    println!("The raw output files of every run: {}", work.display());
}
