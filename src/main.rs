//! The `mc` binary: Monte Carlo in the NpT, NVT, muVT, and Gibbs
//! ensembles. It reads the JSON input (`input.json` in the working
//! directory, or the path given as the command line argument) and runs
//! the simulation with [`mc::simulation::run`]. `mc --schema` prints
//! the JSON schema of the input instead.
//!
//! ```sh
//! mc [path/to/input.json] [--full-scan] [--max-walk-level=LIST|GRID|FULLSCAN]
//! ```
//!
//! The walk-level flags override the input's `MaxWalkLevel` (the
//! accelerator cap of `crate::neighbors::walk`): `--full-scan` is the
//! `FullScan` cap - the plain scans everywhere, the pre-acceleration
//! behavior, with no neighbor list built at all.

use mc::input::{MaxWalkLevel, Settings, SimulationInput};
use mc::simulation::run;
#[cfg(feature = "profiling")]
use std::fs::File;

/// Load and validate the JSON input file. Without a command line argument
/// the file `input.json` in the working directory is read; `--schema`
/// prints the JSON schema of the input and exits; `--full-scan` /
/// `--max-walk-level=...` override the input's `MaxWalkLevel` (the
/// fastest accelerator level the walks may use - `FullScan` forces the
/// plain scans everywhere).
fn load_input() -> Settings {
    let mut path: Option<String> = None;
    let mut cap: Option<MaxWalkLevel> = None;
    for arg in std::env::args().skip(1) {
        if arg == "--schema" {
            print!("{}", SimulationInput::schema());
            std::process::exit(0);
        } else if arg == "--full-scan" {
            cap = Some(MaxWalkLevel::FullScan);
        } else if let Some(value) = arg.strip_prefix("--max-walk-level=") {
            cap = Some(MaxWalkLevel::from_input(value).unwrap_or_else(|| {
                panic!("Error MaxWalkLevel !!! '{value}' is none of List, Grid, FullScan")
            }));
        } else if arg.starts_with("--") {
            panic!("Error Argument !!! unknown flag '{arg}'");
        } else if path.is_none() {
            path = Some(arg);
        } else {
            panic!("Error Argument !!! only one input file can be given");
        }
    }

    let path = path.unwrap_or_else(|| "input.json".to_string());
    let text =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}"));
    let input: SimulationInput =
        serde_json::from_str(&text).unwrap_or_else(|e| panic!("Error Reading {path} !!! {e}"));
    let mut settings = input.into_settings().unwrap_or_else(|e| panic!("{e}"));

    // The command line wins over the input file.
    if let Some(cap) = cap {
        settings.max_walk_level = cap.walk_level();
    }
    settings
}

/// With the `profiling` feature the driver runs under the pprof sampling
/// profiler (`cargo run --features profiling`) and writes a flamegraph of
/// the compute time into `flamegraph.svg` when the run ends.
#[cfg(feature = "profiling")]
fn main() {
    let guard = pprof::ProfilerGuard::new(997).expect("cannot start the profiler !!!");

    run(&load_input());

    if let Ok(report) = guard.report().build() {
        let mut file = File::create("flamegraph.svg").expect("cannot create flamegraph.svg !!!");
        report
            .flamegraph(&mut file)
            .expect("cannot write the flamegraph !!!");
        println!("Flamegraph            : flamegraph.svg");
    } else {
        panic!("the profiler produced no report !!!");
    }
}

#[cfg(not(feature = "profiling"))]
fn main() {
    run(&load_input());
}
