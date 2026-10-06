//! The `mc` binary: Monte Carlo in the NpT, NVT, muVT, and Gibbs
//! ensembles. It reads the JSON input (`input.json` in the working
//! directory, or the path given as the command line argument) and runs
//! the simulation with [`mc::simulation::run`]. `mc --schema` prints the
//! JSON schema of the input instead.

use mc::input::{Settings, SimulationInput};
use mc::simulation::run;
#[cfg(feature = "profiling")]
use std::fs::File;

/// Load and validate the JSON input file. Without a command line argument
/// the file `input.json` in the working directory is read; `--schema`
/// prints the JSON schema of the input and exits.
fn load_input() -> Settings {
    if std::env::args().nth(1).as_deref() == Some("--schema") {
        print!("{}", SimulationInput::schema());
        std::process::exit(0);
    }
    let path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "input.json".to_string());
    let text =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}"));
    let input: SimulationInput =
        serde_json::from_str(&text).unwrap_or_else(|e| panic!("Error Reading {path} !!! {e}"));
    input.into_settings().unwrap_or_else(|e| panic!("{e}"))
}

/// With the `profiling` feature the driver runs under the pprof sampling
/// profiler (`cargo run --features profiling`) and writes a flamegraph of
/// the compute time to `flamegraph.svg` when the run ends.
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
