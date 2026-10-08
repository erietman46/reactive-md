//! The `mc` binary: Monte Carlo in the NpT, NVT, muVT, and Gibbs
//! ensembles. It reads the JSON input (`input.json` in the working
//! directory, or the path given as the only command line argument) and
//! runs the simulation with [`mc::simulation::run`]. Everything else is
//! set in the input file.
//!
//! ```sh
//! mc [path/to/input.json]
//! ```

use mc::input::{Settings, SimulationInput};
use mc::simulation::run;
#[cfg(feature = "profiling")]
use std::fs::File;

/// Load and validate the JSON input file: the command line argument, or
/// `input.json` in the working directory without one.
fn load_input() -> Settings {
    let mut args = std::env::args().skip(1);
    let path = args.next().unwrap_or_else(|| "input.json".to_string());
    assert!(
        args.next().is_none(),
        "Error Argument !!! the only argument is the input file"
    );
    let text =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}"));
    let input: SimulationInput =
        serde_json::from_str(&text).unwrap_or_else(|e| panic!("Error Reading {path} !!! {e}"));
    input.into_settings().unwrap_or_else(|e| panic!("{e}"))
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
