//! End-to-end tests: the `mc` binary on JSON inputs. Every input is the
//! small argon NVT run [`BASE`] (108 particles, 100 cycles) or an example
//! input, changed by a JSON patch; every run must finish with a running
//! energy equal to the full recomputation and write the outputs its
//! switches ask for.

// Exact comparisons of written and re-read values.
#![allow(clippy::float_cmp)]

use serde_json::{Value, json};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

mod examples;
mod mc;
mod md;
mod nemd;
mod output;
mod restart;
mod signals;

/// Liquid argon: 108 particles in a 17.6 A box at 87.3 K.
const BASE: &str = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "NVT",
    "ExternalTemperature": 87.3,
    "RandomSeed": 42,
    "NumberOfCycles": 100,
    "NumberOfEquilibrationCycles": 20,
    "Output": { "EquilibrationSamples": {}, "ProductionSamples": {}, "Trajectory": {} },
    "Systems": [
        { "BoxLengths": [17.6, 17.6, 17.6], "Translation": { "MaximumDisplacement": 0.5 } }
    ],
    "Components": [
        { "Name": "Ar", "Mass": 39.948, "CreateNumberOfMolecules": 108,
          "ForceField": { "Potential": "LennardJones", "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5 } } }
    ]
}"#;

/// Merge `patch` into `value`: objects key by key, arrays element by
/// element, anything else replaced.
fn merge(value: &mut Value, patch: &Value) {
    match (value, patch) {
        (Value::Object(v), Value::Object(p)) => {
            for (k, x) in p {
                merge(v.entry(k.clone()).or_insert(Value::Null), x);
            }
        }
        (Value::Array(v), Value::Array(p)) => {
            for (i, x) in p.iter().enumerate() {
                if i < v.len() {
                    merge(&mut v[i], x);
                } else {
                    v.push(x.clone());
                }
            }
        }
        (v, p) => *v = p.clone(),
    }
}

/// `base` (JSON text) with `patch` merged in.
fn input(base: &str, patch: &Value) -> Value {
    let mut value: Value = serde_json::from_str(base).unwrap();
    merge(&mut value, patch);
    value
}

/// The patch of a short run: 100 production and 20 equilibration
/// cycles, seed 1.
fn short() -> Value {
    json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1 })
}

/// An example input with `patch` merged in.
fn example(name: &str, patch: &Value) -> Value {
    let file = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("examples")
        .join(name);
    input(&std::fs::read_to_string(file).unwrap(), patch)
}

/// A fresh working directory for the run `name`, in Cargo's scratch
/// directory of the integration tests (`target/tmp`).
fn workdir(name: &str) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("e2e_{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Run the binary in `dir` with `args`.
fn mc(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

/// A finished run: its directory and its stdout. The directory goes
/// with the run, unless a failing test drops it (kept to look at).
struct Run {
    dir: PathBuf,
    stdout: String,
}

impl Drop for Run {
    fn drop(&mut self) {
        if !std::thread::panicking() {
            let _ = std::fs::remove_dir_all(&self.dir);
        }
    }
}

/// Run `input` in a fresh directory `name`; it must succeed with an
/// exact running energy.
fn run(name: &str, input: &Value) -> Run {
    let dir = workdir(name);
    run_in(dir, input)
}

fn run_in(dir: PathBuf, input: &Value) -> Run {
    std::fs::write(
        dir.join("input.json"),
        serde_json::to_string_pretty(input).unwrap(),
    )
    .unwrap();
    let out = mc(&dir, &[]);
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    assert!(
        out.status.success(),
        "{}: the run failed\n{stdout}\n{}",
        dir.display(),
        String::from_utf8_lossy(&out.stderr)
    );
    let run = Run { dir, stdout };
    for diff in run
        .report_row("potential_energy_diff_percent")
        .into_iter()
        .chain(run.report_row("virial_diff_percent"))
    {
        assert!(
            diff.is_nan() || diff < 1e-6,
            "{}: running energy off by {diff}%",
            run.dir.display()
        );
    }
    run
}

/// Run `input` (JSON text) with `args`; it must fail. Returns stderr.
fn run_failing(name: &str, text: &str, args: &[&str]) -> String {
    let dir = workdir(name);
    std::fs::write(dir.join("input.json"), text).unwrap();
    let out = mc(&dir, args);
    assert!(!out.status.success(), "{name} must fail");
    let _ = std::fs::remove_dir_all(&dir);
    String::from_utf8_lossy(&out.stderr).into_owned()
}

impl Run {
    fn exists(&self, file: &str) -> bool {
        self.dir.join(file).exists()
    }

    /// Every stdout report line whose first cell is `name`, in order,
    /// split into its cells (the name first).
    fn report_lines(&self, name: &str) -> Vec<Vec<&str>> {
        self.stdout
            .lines()
            .map(|l| l.split_whitespace().collect::<Vec<_>>())
            .filter(|cells| cells.first() == Some(&name))
            .collect()
    }

    /// Every report row `name`, in order: its values (one per box; a
    /// text cell as NaN).
    fn report_rows(&self, name: &str) -> Vec<Vec<f64>> {
        self.report_lines(name)
            .iter()
            .map(|cells| {
                cells[1..]
                    .iter()
                    .map(|x| x.parse().unwrap_or(f64::NAN))
                    .collect()
            })
            .collect()
    }

    /// The values of the report row `name` (one per box; the last one
    /// printed).
    fn report_row(&self, name: &str) -> Vec<f64> {
        self.report_rows(name)
            .pop()
            .unwrap_or_else(|| panic!("no report row {name}"))
    }

    /// A CSV table: its header and its rows (a text cell as NaN).
    fn csv(&self, file: &str) -> (Vec<String>, Vec<Vec<f64>>) {
        let text = std::fs::read_to_string(self.dir.join(file)).unwrap();
        let mut lines = text.lines();
        let header = lines.next().unwrap().split(',').map(String::from).collect();
        let rows = lines
            .map(|l| {
                l.split(',')
                    .map(|x| x.parse().unwrap_or(f64::NAN))
                    .collect()
            })
            .collect();
        (header, rows)
    }

    /// Assert that the mean of `name` in the `averages.<stage>.csv` table
    /// lies within four standard errors of `target`.
    fn assert_mean_near(&self, stage: &str, name: &str, target: f64) {
        let column = self.column(&format!("averages.{stage}.csv"), name);
        let (mean, std) = (column[0], column[1]);
        assert!(
            std.is_finite() && (mean - target).abs() < 4.0 * std,
            "{stage} {name}: {mean} +/- {std} vs {target}"
        );
    }

    /// The column `name` of the CSV table `file`.
    fn column(&self, file: &str, name: &str) -> Vec<f64> {
        let (header, rows) = self.csv(file);
        let k = header
            .iter()
            .position(|h| h == name)
            .unwrap_or_else(|| panic!("{file} has no column {name}: {header:?}"));
        rows.iter().map(|row| row[k]).collect()
    }

    fn h5(&self) -> hdf5_pure::File {
        hdf5_pure::File::open(self.dir.join("output.h5")).unwrap()
    }

    /// The input record of the run: the `json` attribute of the
    /// `initial_state` group of `output.h5`.
    fn recorded_input(&self) -> Value {
        let hdf5_pure::AttrValue::String(json) =
            self.h5().group("initial_state").unwrap().attrs().unwrap()["json"].clone()
        else {
            panic!("the input is recorded as JSON");
        };
        serde_json::from_str(&json).unwrap()
    }

    /// The number of frames of an XYZ movie.
    fn frames(&self, file: &str) -> usize {
        let text = std::fs::read_to_string(self.dir.join(file)).unwrap();
        text.lines().filter(|l| l.contains("Lattice=")).count()
    }
}

/// A value of the `Status` section of the stdout report.
fn status_line(r: &Run, key: &str) -> String {
    r.stdout
        .lines()
        .rev()
        .find_map(|l| {
            let (k, v) = l.split_once(':')?;
            (k.trim() == key).then(|| v.trim().to_string())
        })
        .unwrap_or_else(|| panic!("no {key} in the Status section"))
}

/// A string attribute of `attrs`.
fn attr_string(
    attrs: &std::collections::HashMap<String, hdf5_pure::AttrValue>,
    key: &str,
) -> String {
    match &attrs[key] {
        hdf5_pure::AttrValue::String(s) => s.clone(),
        other => panic!("{key}: {other:?}"),
    }
}

/// An integer attribute of `attrs`.
fn attr_u64(attrs: &std::collections::HashMap<String, hdf5_pure::AttrValue>, key: &str) -> u64 {
    match &attrs[key] {
        hdf5_pure::AttrValue::U64(n) => *n,
        other => panic!("{key}: {other:?}"),
    }
}
