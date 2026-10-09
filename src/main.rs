//! The `mc` binary: reads the JSON input (`input.json` in the working
//! directory, or the path given as the only argument) and runs it with
//! [`mc::simulation::run`].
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
        "Error Argument !!! The only argument is the input file"
    );
    let text =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}"));
    let input: SimulationInput =
        serde_json::from_str(&text).unwrap_or_else(|e| panic!("Error Reading {path} !!! {e}"));
    input.into_settings().unwrap_or_else(|e| panic!("{e}"))
}

/// With the `profiling` feature the run is sampled by pprof and the
/// flamegraph written to `flamegraph.svg`.
#[cfg(feature = "profiling")]
fn main() {
    let guard =
        pprof::ProfilerGuard::new(997).expect("Error Profiler !!! Cannot start the profiler");

    run(&load_input());

    if let Ok(report) = guard.report().build() {
        let mut file = File::create("flamegraph.svg")
            .expect("Error Profiler !!! Cannot create flamegraph.svg");
        report
            .flamegraph(&mut file)
            .expect("Error Profiler !!! Cannot write the flamegraph");
        println!("flamegraph           : flamegraph.svg");
    } else {
        panic!("Error Profiler !!! No report");
    }
}

#[cfg(not(feature = "profiling"))]
fn main() {
    run(&load_input());
}
