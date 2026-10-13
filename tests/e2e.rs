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

/// Liquid argon: 108 particles in a 17.6 A box at 87.3 K.
const BASE: &str = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "NVT",
    "ExternalTemperature": 87.3,
    "RandomSeed": 42,
    "NumberOfCycles": 100,
    "NumberOfEquilibrationCycles": 20,
    "Systems": [
        { "BoxLengths": [17.6, 17.6, 17.6], "MaximumDisplacement": 0.5 }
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

/// An example input with `patch` merged in.
fn example(name: &str, patch: &Value) -> Value {
    let file = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("examples")
        .join(name);
    input(&std::fs::read_to_string(file).unwrap(), patch)
}

/// A fresh working directory for the run `name`.
fn workdir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("mc_e2e_{}_{name}", std::process::id()));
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

/// A finished run: its directory and its stdout.
struct Run {
    dir: PathBuf,
    stdout: String,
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
        .report_row("energy_diff_percent")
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
    String::from_utf8_lossy(&out.stderr).into_owned()
}

impl Run {
    fn exists(&self, file: &str) -> bool {
        self.dir.join(file).exists()
    }

    /// The values of the report row `name` (one per box; the last one
    /// printed).
    fn report_row(&self, name: &str) -> Vec<f64> {
        self.stdout
            .lines()
            .rev()
            .find(|l| l.split_whitespace().next() == Some(name))
            .map(|l| {
                l.split_whitespace()
                    .skip(1)
                    .map(|x| x.parse().unwrap_or(f64::NAN))
                    .collect()
            })
            .unwrap_or_default()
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

#[test]
fn nvt_runs_every_potential() {
    let wf = json!({ "Components": [ { "ForceField": { "Potential": "WangFrenkel", "Parameters": { "Cutoff": 6.0 } } } ] });
    let lj = run("nvt_lj", &input(BASE, &json!({})));
    let wf = run("nvt_wf", &input(BASE, &wf));
    for r in [&lj, &wf] {
        assert!(r.report_row("energy_K")[0] < 0.0);
        // 20 equilibration and 100 production cycles, each stage from
        // its cycle 0.
        assert_eq!(r.csv("samples.equilibration.csv").1.len(), 21);
        assert_eq!(r.csv("samples.production.csv").1.len(), 101);
    }
    for name in ["kick-morse.json", "kick-wf.json"] {
        let r = run(
            name,
            &example(
                name,
                &json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1 }),
            ),
        );
        let (header, rows) = r.csv("samples.production.csv");
        assert_eq!(header.last().unwrap(), "coordination_box1");
        assert!(
            rows.iter().all(|row| row.last().unwrap() > &0.0),
            "{name}: bonds"
        );
        // The running counts accumulate rounding over the accepted moves.
        let max_diff = r.report_row("coordination_max_diff")[0];
        assert!(max_diff < 1e-9, "{name}: coordination_max_diff {max_diff}");
        // The final state holds the coordination check per particle.
        let h5 = r.h5();
        let at = |what: &str| {
            h5.dataset(&format!("final_state/box1/{what}"))
                .and_then(|d| d.read_f64())
                .unwrap_or_else(|e| panic!("{name}: {what}: {e}"))
        };
        let (running, full, diff) = (
            at("coordination_running"),
            at("coordination_full"),
            at("coordination_diff"),
        );
        assert_eq!(running.len(), at("x_A").len());
        assert!(running.iter().any(|&n| n > 0.0), "{name}: bonds");
        for k in 0..running.len() {
            assert_eq!(diff[k], running[k] - full[k]);
        }
    }
}

#[test]
fn npt_and_gibbs_change_their_volumes() {
    let short =
        json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1 });
    let npt = run("npt", &example("npt.json", &short));
    let densities: Vec<f64> = npt
        .csv("samples.production.csv")
        .1
        .iter()
        .map(|r| r[1])
        .collect();
    assert!(
        densities.windows(2).any(|w| w[0] != w[1]),
        "the density must change"
    );
    assert_eq!(
        npt.csv("density_histogram.production.csv").0,
        ["density_kg_per_m3", "probability_box1"]
    );

    let gibbs = run("gibbs", &example("gibbs.json", &short));
    assert_eq!(gibbs.report_row("npart").iter().sum::<f64>(), 256.0);
    assert!(gibbs.stdout.contains("gibbs_swap"), "{}", gibbs.stdout);
    assert_eq!(gibbs.csv("density_histogram.production.csv").0.len(), 3);
    assert!(gibbs.exists("coordnew_1.pdb") && gibbs.exists("coordnew_2.pdb"));
}

#[test]
fn reactions_conserve_the_atoms_and_report_the_reaction_balance() {
    let short = json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1,
        "Systems": [ { "BoxLengths": [30.0, 30.0, 30.0] }, { "BoxLengths": [30.0, 30.0, 30.0] } ],
        "Components": [ { "CreateNumberOfMolecules": 100 }, { "CreateNumberOfMolecules": 50 } ] });
    let run = run("reaction", &example("reaction-gibbs.json", &short));
    let (no2, n2o4) = (run.report_row("npart_NO2"), run.report_row("npart_N2O4"));
    let dimers: f64 = n2o4.iter().sum();
    assert_eq!(no2.iter().sum::<f64>() + 2.0 * dimers, 200.0);
    assert!(dimers != 50.0, "the reactions changed the composition");
    assert!(run.stdout.contains("reaction_1"), "{}", run.stdout);
    let header = run.csv("widom.production.csv").0;
    assert_eq!(header.last().unwrap(), "sum_nu_mu_reaction1_K");
}

#[test]
fn cfc_runs_write_their_lambda_and_chemical_potential_tables() {
    // Every group type in one run: the NO2/N2O4 example in the Gibbs
    // ensemble, short, with a Gibbs and a Reaction group per box.
    let patch = json!({ "NumberOfCycles": 200, "NumberOfEquilibrationCycles": 100, "RandomSeed": 3,
        "Systems": [ { "BoxLengths": [30.0, 30.0, 30.0] }, { "BoxLengths": [30.0, 30.0, 30.0] } ],
        "Components": [ { "CreateNumberOfMolecules": 60 }, { "CreateNumberOfMolecules": 30 } ],
        "CFC": { "LambdaProbability": 0.2, "HybridProbability": 0.2, "Fractionals": [
            { "Type": "Gibbs", "Component": "NO2", "LambdaBins": 10 },
            { "Type": "Reaction", "Reaction": 1, "Box": 1, "LambdaBins": 10 },
            { "Type": "Reaction", "Reaction": 1, "Box": 2, "LambdaBins": 10 } ] } });
    let run = run("cfc", &example("reaction-gibbs.json", &patch));
    for row in ["cfc_lambda", "cfc_swap", "cfc_change"] {
        assert!(run.stdout.contains(row), "{row}\n{}", run.stdout);
    }
    let (header, rows) = run.csv("lambda.production.csv");
    assert_eq!(
        header,
        [
            "fractional",
            "box",
            "step",
            "bin",
            "lambda",
            "weight",
            "p_biased",
            "p"
        ]
    );
    // Gibbs: 2 boxes x 10 bins; each Reaction group: 2 steps x 10 bins.
    assert_eq!(rows.len(), 20 + 20 + 20);
    let (header, rows) = run.csv("cfc.production.csv");
    assert_eq!(header.last().unwrap(), "sum_nu_mu_K");
    assert_eq!(rows.len(), 2 + 1 + 1);
}

#[test]
fn a_cuboid_box_keeps_its_shape_and_restarts() {
    // An NPT run in a box twice as long along z: the volume changes scale
    // every edge alike, and a restart from output.h5 takes back all three.
    let box_row = |r: &Run, last: bool| -> Vec<f64> {
        ["box_x_A", "box_y_A", "box_z_A"]
            .iter()
            .map(|axis| {
                let rows: Vec<&str> = r
                    .stdout
                    .lines()
                    .filter(|l| l.split_whitespace().next() == Some(*axis))
                    .collect();
                let line = if last { rows.last() } else { rows.first() }.expect(axis);
                line.split_whitespace().nth(1).unwrap().parse().unwrap()
            })
            .collect()
    };
    let cuboid = json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1,
        "Systems": [ { "BoxLengths": [18.6, 18.6, 37.2], "MaximumVolumeChange": 400.0 } ] });
    let npt = run("cuboid_npt", &example("npt.json", &cuboid));
    assert_eq!(box_row(&npt, false), [18.6, 18.6, 37.2]);
    let [x, y, z] = box_row(&npt, true)[..] else {
        unreachable!()
    };
    assert!(x != 18.6, "the volume changed");
    assert!(
        // The edges are printed to 6 decimals.
        (y / x - 1.0).abs() < 1e-6 && (z / x - 2.0).abs() < 1e-6,
        "{x} {y} {z}"
    );

    let dir = workdir("cuboid_restart");
    std::fs::copy(npt.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let mut patch = cuboid.clone();
    merge(
        &mut patch,
        &json!({ "InitializeFromScratch": false, "RestartFile": "old.h5" }),
    );
    let again = run_in(dir, &example("npt.json", &patch));
    assert_eq!(box_row(&again, false), [x, y, z]);
}

#[test]
fn a_mixture_restarts_from_its_final_coordinates() {
    let short =
        json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1 });
    let first = run("mixture", &example("mixture.json", &short));
    let counts = (first.report_row("npart_Ar"), first.report_row("npart_Xe"));
    assert_eq!((counts.0[0], counts.1[0]), (216.0, 32.0));
    let restart = workdir("mixture_restart");
    std::fs::copy(first.dir.join("coordnew.xyz"), restart.join("coordold.xyz")).unwrap();
    let mut patch = short.clone();
    merge(&mut patch, &json!({ "InitializeFromScratch": false }));
    let second = run_in(restart, &example("mixture.json", &patch));
    assert_eq!(second.report_row("npart_Ar")[0], 216.0);
    assert_eq!(second.report_row("npart_Xe")[0], 32.0);
}

#[test]
fn the_same_seed_repeats_the_run() {
    let a = run("seed_a", &input(BASE, &json!({})));
    let b = run("seed_b", &input(BASE, &json!({})));
    assert_eq!(
        a.csv("samples.production.csv"),
        b.csv("samples.production.csv")
    );
}

#[test]
#[allow(clippy::too_many_lines)]
fn every_output_is_written_in_both_formats() {
    // Every output on, both formats.
    let all = input(
        BASE,
        &json!({ "WriteWidom": true, "WriteRadial": true, "WriteRadialLong": true, "EquilibrationFrequency": 5, "ResultsFrequency": 10, "TrajectoryFrequency": 25, "AveragesFrequency": 2, "WidomFrequency": 3, "RadialFrequency": 4, "RadialLongFrequency": 5 }),
    );
    let r = run("outputs_all", &all);
    let (header, rows) = r.csv("samples.production.csv");
    assert_eq!(
        header,
        [
            "cycle",
            "density_box1_kg_per_m3",
            "energy_per_particle_box1_K",
            "virial_box1_K",
            "pressure_box1_Pa"
        ]
    );
    // Each stage counts its own cycles from 0: every 10th of the 100
    // production cycles, every 5th of the 20 equilibration cycles, with
    // the same columns.
    assert_eq!(
        rows.iter().map(|row| row[0]).collect::<Vec<_>>(),
        (0..=10).map(|k| f64::from(10 * k)).collect::<Vec<_>>()
    );
    let (eq_header, eq_rows) = r.csv("samples.equilibration.csv");
    assert_eq!(eq_header, header);
    assert_eq!(
        eq_rows.iter().map(|row| row[0]).collect::<Vec<_>>(),
        [0.0, 5.0, 10.0, 15.0, 20.0]
    );
    // The production starts from the state the equilibration left.
    assert_eq!(rows[0][1..], eq_rows[4][1..]);
    assert_eq!(r.frames("traject.xyz"), 4);
    for stage in ["equilibration", "production"] {
        for (name, first) in [
            ("averages", "statistic"),
            ("widom", "statistic"),
            ("radial", "r_A"),
            ("radial_long", "r_A"),
        ] {
            let file = format!("{name}.{stage}.csv");
            assert_eq!(r.csv(&file).0[0], first, "{file}");
        }
    }
    // output.h5 holds the same tables at full precision, the recorded
    // input with the seed, the initial state and the trajectory.
    let h5 = r.h5();
    let cycles = h5
        .dataset("production/samples/cycle")
        .unwrap()
        .read_i64()
        .unwrap();
    assert_eq!(cycles.len(), 11);
    assert_eq!(
        h5.dataset("equilibration/samples/cycle")
            .unwrap()
            .read_i64()
            .unwrap(),
        [0, 5, 10, 15, 20]
    );
    let energy = h5
        .dataset("production/samples/energy_per_particle_box1_K")
        .unwrap()
        .read_f64()
        .unwrap();
    for (csv, exact) in rows.iter().map(|row| row[2]).zip(&energy) {
        assert!((csv - exact).abs() < 1e-6, "{csv} vs {exact}");
    }
    // The trajectory of each stage counts its cycles: every 25th of the
    // 100 production cycles, none of the 20 equilibration cycles.
    let frames = |stage: &str| {
        h5.dataset(&format!("{stage}/trajectory/box1/cycle"))
            .unwrap()
            .read_i64()
            .unwrap()
    };
    assert_eq!(frames("equilibration"), Vec::<i64>::new());
    assert_eq!(frames("production"), [25, 50, 75, 100]);
    assert_eq!(
        h5.dataset("production/trajectory/box1/x_A")
            .unwrap()
            .read_f64()
            .unwrap()
            .len(),
        4 * 108
    );
    // The initial state, the end of the equilibration and the final
    // state hold the same per-particle datasets.
    for state in ["initial_state", "equilibration/final_state", "final_state"] {
        for dataset in ["x_A", "image_x", "species"] {
            let path = format!("{state}/box1/{dataset}");
            assert_eq!(h5.dataset(&path).unwrap().shape().unwrap(), [108], "{path}");
        }
        assert_eq!(
            h5.dataset(&format!("{state}/box1/name"))
                .unwrap()
                .read_string()
                .unwrap()
                .len(),
            108
        );
    }
    // The block averages label their rows.
    assert_eq!(
        h5.dataset("production/averages/statistic")
            .unwrap()
            .read_string()
            .unwrap(),
        ["mean", "std"]
    );
    // A MonteCarlo run writes no velocities anywhere.
    assert!(h5.dataset("initial_state/box1/vx_A_per_fs").is_err());
    assert!(h5.dataset("final_state/box1/vx_A_per_fs").is_err());
    assert!(
        h5.dataset("production/radial_long/g")
            .unwrap()
            .read_f64()
            .unwrap()
            .len()
            > 100
    );
    let recorded = r.recorded_input();
    assert_eq!(recorded["RandomSeed"], 42);
    assert_eq!(
        recorded["Components"][0]["ForceField"]["Parameters"]["Cutoff"],
        8.5
    );
    // Only the settings the run uses are recorded, none of the unused.
    let unused = [
        "RestartFile",
        "WriteDensityHistogram",
        "DensityHistogramFrequency",
        "GibbsSwapProbability",
    ];
    assert!(unused.iter().all(|k| recorded.get(*k).is_none()));
    assert!(recorded["Systems"][0].get("ExternalPressure").is_none());
}

#[test]
fn each_stage_samples_on_its_own() {
    // An equilibration shorter than a frequency writes no table of that
    // sampler; each stage's radial table holds its own samples.
    let short = json!({ "WriteWidom": true, "WriteRadial": true, "WriteRadialLong": true,
        "NumberOfEquilibrationCycles": 5, "RadialLongFrequency": 10 });
    let r = run("samplers_short_equilibration", &input(BASE, &short));
    assert_eq!(r.csv("averages.production.csv").1[0][7], 108.0, "npart");
    assert!(!r.exists("radial_long.equilibration.csv"));
    assert!(r.exists("radial_long.production.csv") && r.exists("radial.equilibration.csv"));
    for file in ["radial.production.csv", "radial.equilibration.csv"] {
        let g: Vec<f64> = r.csv(file).1.iter().map(|row| row[1]).collect();
        assert!(
            g.iter().all(|x| x.is_finite()) && g.iter().any(|&x| x > 1.0),
            "{file}"
        );
    }
}

#[test]
fn the_steps_adapt_only_in_the_equilibration_and_are_reported_after_it() {
    // 100 equilibration cycles of 108 translations: two windows of
    // 5000 trials adjust the step; the 100 production cycles keep it.
    let r = run(
        "equilibration_summary",
        &input(
            BASE,
            &json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 100 }),
        ),
    );
    let rows: Vec<Vec<&str>> = r
        .stdout
        .lines()
        .filter(|l| l.starts_with("translation"))
        .map(|l| l.split_whitespace().collect())
        .collect();
    let [equilibration, production] = rows.as_slice() else {
        panic!("one translation row per stage\n{}", r.stdout);
    };
    assert!(r.stdout.contains("=== Equilibration ==="));
    // move, box, attempted, accepted, acceptance_percent, max_step,
    // adjustments: one per window of more than 5000 trials.
    assert_eq!(equilibration[2], "10800");
    assert_eq!(equilibration[6], "2");
    assert_ne!(equilibration[5], "0.500000", "the step was adjusted");
    // The production counts start at zero; the step stays.
    assert_eq!((production.len(), production[2]), (6, "10800"));
    assert_eq!(production[5], equilibration[5]);
}

#[test]
fn every_stage_prints_block_averages() {
    // Each stage counts its cycles from 0, the state it starts from: the
    // 20 equilibration cycles in blocks of 30 end in the partial block
    // at 20; the 100 production cycles have lines at 30, 60 and 90 and
    // the partial block at 100.
    let r = run(
        "block_averages",
        &input(BASE, &json!({ "PrintFrequency": 30 })),
    );
    let stage = |title: &str| -> Vec<&str> {
        r.stdout
            .lines()
            .skip_while(|l| !l.contains(&format!("= {title} =")))
            .skip(1)
            .take_while(|l| !l.is_empty() && !l.starts_with('='))
            .collect()
    };
    let cycles = |table: &[&str]| -> Vec<String> {
        table[2..]
            .iter()
            .map(|l| l.split_whitespace().next().unwrap().to_string())
            .collect()
    };
    assert_eq!(cycles(&stage("Equilibration")), ["0", "20"]);
    let table = stage("Production");
    assert_eq!(
        table[0].split_whitespace().collect::<Vec<_>>(),
        [
            "cycle",
            "density_box1_kg_per_m3",
            "energy_box1_K",
            "pressure_box1_Pa"
        ]
    );
    assert_eq!(cycles(&table), ["0", "30", "60", "90", "100"]);
    assert!(
        table.iter().all(|l| l.len() == table[0].len()),
        "{table:#?}"
    );
    let density: f64 = table[2].split_whitespace().nth(1).unwrap().parse().unwrap();
    // Seven significant digits of the fixed volume NVT mass density.
    let exact = mc::units::amu_per_a3_to_kg_per_m3(108.0 * 39.948 / 17.6f64.powi(3));
    assert!((density / exact - 1.0).abs() < 1e-6);
}

#[test]
fn one_format_at_a_time_and_the_switches_off() {
    // One format at a time; the switches off.
    let csv = run(
        "outputs_csv",
        &input(BASE, &json!({ "OutputFormat": "csv" })),
    );
    assert!(
        csv.exists("samples.equilibration.csv")
            && csv.exists("samples.production.csv")
            && csv.exists("traject.xyz")
            && !csv.exists("output.h5")
    );
    let h5 = run(
        "outputs_h5",
        &input(BASE, &json!({ "OutputFormat": "HDF5" })),
    );
    assert!(
        !h5.exists("samples.production.csv") && !h5.exists("traject.xyz") && h5.exists("output.h5")
    );
    assert!(
        h5.exists("coordnew.xyz"),
        "the final coordinates are always written"
    );
    let off = run(
        "outputs_off",
        &input(
            BASE,
            &json!({ "WriteEquilibration": false, "WriteResults": false, "WriteTrajectory": false }),
        ),
    );
    for file in [
        "samples.equilibration.csv",
        "samples.production.csv",
        "traject.xyz",
    ] {
        assert!(!off.exists(file), "{file}");
    }
    let h5 = off.h5();
    for dataset in [
        "equilibration/samples/cycle",
        "production/samples/cycle",
        "equilibration/trajectory/box1/cycle",
        "production/trajectory/box1/cycle",
    ] {
        assert!(h5.dataset(dataset).is_err(), "{dataset}");
    }
}

#[test]
fn unwrapped_positions_differ_by_whole_boxes() {
    let patch = |unwrapped| json!({ "UnwrappedTrajectory": unwrapped, "OutputFormat": "CSV", "Systems": [ { "MaximumDisplacement": 2.0 } ] });
    let read = |r: &Run| -> Vec<[f64; 3]> {
        let text = std::fs::read_to_string(r.dir.join("traject.xyz")).unwrap();
        let last: Vec<&str> = text.lines().collect();
        last[last.len() - 108..]
            .iter()
            .map(|l| {
                let v: Vec<f64> = l
                    .split_whitespace()
                    .skip(1)
                    .take(3)
                    .map(|x| x.parse().unwrap())
                    .collect();
                [v[0], v[1], v[2]]
            })
            .collect()
    };
    let unwrapped = read(&run("unwrapped", &input(BASE, &patch(true))));
    let wrapped = read(&run("wrapped", &input(BASE, &patch(false))));
    let mut crossed = 0;
    for (u, w) in unwrapped.iter().zip(&wrapped) {
        for k in 0..3 {
            let images = (u[k] - w[k]) / 17.6;
            assert!((images - images.round()).abs() < 1e-4, "{u:?} vs {w:?}");
            crossed += usize::from(images.round() != 0.0);
        }
    }
    assert!(crossed > 0, "some particle must cross a face");
}

#[test]
fn nemd_runs_write_their_profile_and_result() {
    // A small cuboid argon box, twice as long along z: the method acts
    // throughout, the equilibration also runs the thermostat, the
    // production measures. Six
    // slabs: source 0, sink 3.
    for (method, settings, column, coefficient) in [
        (
            "MullerPlathe",
            json!({ "Method": "MullerPlathe", "NumberOfSlabs": 6, "ExchangeFrequency": 5 }),
            4,
            "viscosity_mPa_s",
        ),
        (
            "eHEX",
            json!({ "Method": "eHEX", "NumberOfSlabs": 6, "HeatRate": 5.0 }),
            3,
            "thermal_conductivity_W_per_m_K",
        ),
    ] {
        let patch = json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE",
            "NumberOfCycles": 1500, "NumberOfEquilibrationCycles": 1000,
            "TimeStep": 5.0, "EquilibrationTimeStep": 2.0,
            "EquilibrationThermostat": true, "ThermostatTimeConstant": 100.0,
            "WriteTrajectory": false,
            "Systems": [ { "BoxLengths": [17.6, 17.6, 35.2], "Nemd": settings } ],
            "Components": [ { "CreateNumberOfMolecules": 216 } ] });
        let r = run(&format!("nemd_{method}"), &input(BASE, &patch));
        // The thermostat held the second half of the equilibration at
        // the target temperature.
        let (header, rows) = r.csv("samples.equilibration.csv");
        let t = header
            .iter()
            .position(|h| h == "temperature_box1_K")
            .unwrap();
        let half = &rows[rows.len() / 2..];
        let mean = half.iter().map(|row| row[t]).sum::<f64>() / half.len() as f64;
        assert!((mean / 87.3 - 1.0).abs() < 0.03, "{method}: {mean}");
        let (header, profile) = r.csv("nemd_profile.production.csv");
        assert_eq!(
            header,
            [
                "slab",
                "z_A",
                "npart",
                "temperature_K",
                "velocity_x_A_per_fs"
            ]
        );
        assert_eq!(profile.len(), 6);
        let npart: f64 = profile.iter().map(|row| row[2]).sum();
        assert!((npart - 216.0).abs() < 1e-4, "{npart}");
        // eHEX: the source is the hottest slab, the sink the coldest;
        // Müller-Plathe: the sink is the fastest along x, the source the
        // slowest.
        let (source, sink) = (profile[0][column], profile[3][column]);
        if method == "eHEX" {
            assert!(source > sink + 5.0, "T {source} -> {sink}");
        } else {
            assert!(sink > source, "vx {source} -> {sink}");
        }
        let (header, result) = r.csv("nemd.production.csv");
        let value = result[0][header.iter().position(|h| h == coefficient).unwrap()];
        assert!(value.is_finite(), "{method}: {value}");
        assert!(r.stdout.contains(coefficient), "the result is printed");
        // The equilibration builds the steady state and samples it on
        // its own.
        let (_, built) = r.csv("nemd_profile.equilibration.csv");
        assert_eq!(built.len(), 6);
        let h5 = r.h5();
        for stage in ["equilibration", "production"] {
            for dataset in [
                format!("{stage}/nemd_profile/slab"),
                format!("{stage}/nemd/{coefficient}"),
            ] {
                assert!(h5.dataset(&dataset).is_ok(), "{dataset}");
            }
        }
    }
}

#[test]
fn nemd_stops_on_a_cubic_box() {
    let patch = json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "TimeStep": 5.0,
        "Systems": [ { "Nemd": { "Method": "eHEX", "HeatRate": 1.0 } } ] });
    let text = input(BASE, &patch).to_string();
    let stderr = run_failing("nemd_cubic", &text, &[]);
    assert!(
        stderr.contains("Error Nemd !!! The box must be longer along z"),
        "{stderr}"
    );
}

#[test]
fn pdb_files_are_written_and_read() {
    let first = run(
        "pdb",
        &input(
            BASE,
            &json!({ "TrajectoryFile": "traject.pdb", "FinalCoordinateFile": "coordnew.pdb" }),
        ),
    );
    assert!(
        first
            .stdout
            .contains("\"FinalCoordinateFile\": \"coordnew.pdb\""),
        "the used settings are recorded"
    );
    let text = std::fs::read_to_string(first.dir.join("traject.pdb")).unwrap();
    assert_eq!(text.matches("CRYST1").count(), 120);
    let restart = workdir("pdb_restart");
    std::fs::copy(first.dir.join("coordnew.pdb"), restart.join("start.pdb")).unwrap();
    let second = run_in(
        restart,
        &input(
            BASE,
            &json!({ "InitializeFromScratch": false, "RestartFile": "start.pdb" }),
        ),
    );
    assert_eq!(second.report_row("npart")[0], 108.0);
}

#[test]
fn nvt_molecular_dynamics_holds_the_temperature() {
    // The argon box of BASE as NVT molecular dynamics: the SVR
    // thermostat holds the mean temperature of the production at
    // ExternalTemperature, and the record holds the time constant used.
    let md = input(
        BASE,
        &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVT", "TimeStep": 5.0,
            "ThermostatTimeConstant": 100.0, "NumberOfEquilibrationCycles": 200,
            "NumberOfCycles": 400 }),
    );
    let r = run("md_nvt", &md);
    let (_, rows) = r.csv("samples.production.csv");
    let mean = rows.iter().map(|row| row[6]).sum::<f64>() / rows.len() as f64;
    assert!((mean / 87.3 - 1.0).abs() < 0.03, "mean temperature {mean}");
    assert!(r.stdout.contains("\"ThermostatTimeConstant\": 100.0"));
}

#[test]
fn molecular_dynamics_samples_the_diffusion_msd() {
    // The argon box of BASE as NVT molecular dynamics with the order-n
    // MSD every 2 time steps of 5 fs: blocks of 5 elements give lags of
    // 10 fs up to 1250 fs; the liquid's MSD grows with the lag, to the
    // order of an Angstrom^2 within a picosecond (D ~ 2e-9 m^2/s).
    let md = input(
        BASE,
        &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVT", "TimeStep": 5.0,
            "NumberOfCycles": 400, "WriteDiffusion": true, "DiffusionFrequency": 2,
            "OrderNBlocks": 4, "OrderNBlockElements": 5 }),
    );
    let r = run("md_diffusion", &md);
    let (header, rows) = r.csv("diffusion.production.csv");
    assert_eq!(
        header,
        ["time_fs", "correlations", "msd_Ar_A2", "onsager_Ar_Ar_A2"]
    );
    let times: Vec<f64> = rows.iter().map(|row| row[0]).collect();
    assert_eq!(
        times,
        [
            10.0, 20.0, 30.0, 40.0, 50.0, 100.0, 150.0, 200.0, 250.0, 500.0, 750.0, 1000.0, 1250.0
        ]
    );
    assert!(rows.windows(2).all(|w| w[1][2] > w[0][2]), "{rows:?}");
    let last = rows.last().unwrap()[2];
    assert!((0.2..5.0).contains(&last), "MSD {last} A^2 after 1250 fs");
    // One component: the centre of mass stays at rest.
    assert!(
        rows.iter().all(|row| row[3].abs() < 1e-6 * row[2]),
        "{rows:?}"
    );
    assert!(r.exists("diffusion.equilibration.csv"));
}

#[test]
fn the_morse_potential_runs_monte_carlo_and_molecular_dynamics() {
    // Argon as a Morse fluid with the Lennard-Jones well (depth,
    // minimum and curvature): Monte Carlo keeps its running energy
    // (checked by `run`) and NVE molecular dynamics its total energy.
    let morse = json!({ "Components": [ { "ForceField": { "Potential": "Morse",
        "Parameters": { "Epsilon": 119.8, "Sigma": null, "BondDistance": 3.822, "BondBeta": 1.57,
            "Cutoff": 8.5 } } } ] });
    let mc = run("morse_mc", &input(BASE, &morse));
    assert!(mc.report_row("energy_K")[0] < 0.0);
    let mut md = morse.clone();
    merge(
        &mut md,
        &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "TimeStep": 2.0 }),
    );
    let r = run("morse_md", &input(BASE, &md));
    let (_, rows) = r.csv("samples.production.csv");
    let total = |row: &[f64]| row[2] * 108.0 + row[5];
    let first = total(&rows[0]);
    for row in &rows {
        let e = total(row);
        assert!(
            (e - first).abs() < 5.0e-3 * first.abs(),
            "total energy {e} vs {first}"
        );
    }
}

#[test]
fn nve_molecular_dynamics_conserves_the_energy() {
    // The argon box of BASE as NVE molecular dynamics: every cycle one
    // time step of 1 fs.
    let md = input(
        BASE,
        &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "TimeStep": 1.0 }),
    );
    let r = run("md_nve", &md);
    // The row tables and the stdout carry the kinetic state.
    let (header, rows) = r.csv("samples.production.csv");
    assert_eq!(
        header,
        [
            "cycle",
            "density_box1_kg_per_m3",
            "energy_per_particle_box1_K",
            "virial_box1_K",
            "pressure_box1_Pa",
            "kinetic_energy_box1_K",
            "temperature_box1_K"
        ]
    );
    // 100 production time steps from cycle 0.
    assert_eq!(rows.len(), 101);
    // The total energy (potential per particle x N plus kinetic) of
    // every production row stays within a fraction of a percent of
    // its first value: the conserved quantity of NVE.
    let total = |row: &[f64]| row[2] * 108.0 + row[5];
    let first = total(&rows[0]);
    for row in &rows {
        let e = total(row);
        assert!(
            (e - first).abs() < 5.0e-3 * first.abs(),
            "total energy {e} vs {first}"
        );
        assert!(row[6] > 0.0, "the temperature is positive");
    }
    assert!(r.stdout.contains("timesteps_per_second"));
    assert!(r.stdout.contains("temperature_K"));
    // The averages table carries the kinetic columns too.
    let (header, _) = r.csv("averages.production.csv");
    assert_eq!(
        header,
        [
            "statistic",
            "box",
            "energy_K",
            "virial_K",
            "pressure_Pa",
            "density_kg_per_m3",
            "volume_A3",
            "npart",
            "kinetic_energy_K",
            "temperature_K"
        ]
    );
    // The record holds the time step and none of the trial moves.
    let record = r.recorded_input();
    assert_eq!(record["TimeStep"], 1.0);
    assert!(record.get("EquilibrationTimeStep").is_none());
    for key in ["AdjustMoveSizes", "GibbsSwapProbability"] {
        assert!(record.get(key).is_none(), "{key}");
    }
    for key in ["TranslationProbability", "MaximumDisplacement"] {
        assert!(record["Systems"][0].get(key).is_none(), "{key}");
    }
    // The same seed repeats the trajectory.
    let again = run("md_nve_repeat", &md);
    assert_eq!(
        r.csv("samples.production.csv"),
        again.csv("samples.production.csv")
    );
}

#[test]
fn a_blown_up_md_run_stops_with_an_error() {
    // 1000 fs: argon moves about its own size per step, the particles
    // overlap and the energy runs away within a few steps.
    let patch = json!({
        "SimulationType": "MolecularDynamics",
        "Ensemble": "NVE",
        "TimeStep": 1000.0,
        "TrajectoryFrequency": 10
    });
    let text = serde_json::to_string(&input(BASE, &patch)).unwrap();
    let dir = workdir("md_blow_up");
    std::fs::write(dir.join("input.json"), &text).unwrap();
    let out = mc(&dir, &[]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Error TimeStep !!! The total energy of box 1 drifted"),
        "{stderr}"
    );
    // The run still closes: exit code 1, the status in stdout and in
    // output.h5, and the final state of the restart point (the last
    // trajectory cycle, every 10th, before the blow-up), with an exact
    // energy.
    assert_eq!(out.status.code(), Some(1));
    let r = Run {
        dir,
        stdout: String::from_utf8_lossy(&out.stdout).into_owned(),
    };
    assert_eq!(status_line(&r, "status"), "failed");
    assert!(status_line(&r, "message").starts_with("Error TimeStep !!!"));
    let attrs = r.h5().root().attrs().unwrap();
    assert_eq!(attr_string(&attrs, "status"), "failed");
    assert!(attr_string(&attrs, "status_message").starts_with("Error TimeStep !!!"));
    let at = attr_u64(&attrs, "final_state_cycle");
    assert!(at.is_multiple_of(10), "{at}");
    assert!(at <= attr_u64(&attrs, "equilibration_cycles_completed"));
    assert_eq!(status_line(&r, "final_state_cycle"), at.to_string());
    let x = r
        .h5()
        .dataset("final_state/box1/x_A")
        .unwrap()
        .read_f64()
        .unwrap();
    assert_eq!(x.len(), 108);
    assert!(x.iter().all(|x| (0.0..17.6).contains(x)));
    assert!(r.report_row("energy_diff_percent")[0] < 1e-6);
}

#[test]
fn molecular_dynamics_has_no_npt_ensemble() {
    let patch = json!({
        "SimulationType": "MolecularDynamics",
        "Ensemble": "NPT",
        "TimeStep": 1.0,
        "Systems": [{ "ExternalPressure": 1.0e5 }]
    });
    let text = serde_json::to_string(&input(BASE, &patch)).unwrap();
    let stderr = run_failing("md_NPT", &text, &[]);
    assert!(
        stderr.contains("Molecular dynamics has no NPT ensemble"),
        "{stderr}"
    );
}

#[test]
fn md_restarts_from_the_velocities_of_the_restart_file() {
    // A lattice of 108 atoms, every one at [1e-3, 0, 0] A/fs: the
    // initial temperature is the one these velocities carry
    // (2 Ekin / (3 N kB) ~ 16.02 K), not a drawn Boltzmann one.
    let dir = workdir("md_restart_velocities");
    let step = 17.6 / 5.0;
    let at = |i: usize, k: usize| ((i / 5usize.pow(k as u32)) % 5) as f64 + 0.5;
    let mut atoms = String::new();
    for i in 0..108 {
        let _ = writeln!(
            atoms,
            "Ar {:.4} {:.4} {:.4} 1.0e-3 0.0 0.0",
            at(i, 2) * step,
            at(i, 1) * step,
            at(i, 0) * step
        );
    }
    std::fs::write(
        dir.join("coordold.xyz"),
        format!(
            "108\nLattice=\"17.6 0.0 0.0 0.0 17.6 0.0 0.0 0.0 17.6\" Properties=species:S:1:pos:R:3:velocities:R:3\n{atoms}"
        ),
    )
    .unwrap();
    let md = input(
        BASE,
        &json!({
            "SimulationType": "MolecularDynamics",
            "Ensemble": "NVE",
            "TimeStep": 1.0,
            "InitializeFromScratch": false
        }),
    );
    let r = run_in(dir, &md);
    let initial_temp: f64 = r
        .stdout
        .lines()
        .find(|l| l.starts_with("temperature_K"))
        .and_then(|l| l.split_whitespace().nth(1))
        .and_then(|x| x.parse().ok())
        .expect("the Initial State holds the temperature");
    // 0.5 m v^2 per particle per axis: T = 2 Ekin / ((3 N - 3) kB).
    let expect =
        39.948 * 1.0e-6 * 1.660_539_066_60e-27 * 1.0e10 / 1.380_649e-23 / 3.0 * 108.0 / 107.0;
    assert!(
        (initial_temp - expect).abs() < 1e-2,
        "{initial_temp} vs {expect}"
    );
    assert!(r.stdout.contains("\"RestartFile\": \"coordold.xyz\""));
}

#[test]
fn the_final_state_group_holds_every_box() {
    // A MonteCarlo Gibbs run: the final state of both boxes, one group
    // each, with the names, positions, images and species; MonteCarlo
    // writes no velocities.
    let gibbs = run(
        "final_state_gibbs",
        &example(
            "gibbs.json",
            &json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1 }),
        ),
    );
    let h5 = gibbs.h5();
    assert!(
        h5.root()
            .groups()
            .unwrap()
            .contains(&"final_state".to_string())
    );
    let mut total = 0;
    for b in [1, 2] {
        let npart = match &h5
            .group(&format!("final_state/box{b}"))
            .unwrap()
            .attrs()
            .unwrap()["npart"]
        {
            hdf5_pure::AttrValue::U64(n) => *n,
            other => panic!("box{b}: {other:?}"),
        };
        total += npart;
        let at = |what: &str| {
            h5.dataset(&format!("final_state/box{b}/{what}"))
                .unwrap_or_else(|e| panic!("box{b}: {e}"))
        };
        assert_eq!(at("name").read_string().unwrap().len(), npart as usize);
        assert_eq!(at("x_A").read_f64().unwrap().len(), npart as usize);
        assert_eq!(at("image_x").read_i64().unwrap().len(), npart as usize);
        assert_eq!(at("species").read_i64().unwrap().len(), npart as usize);
        assert!(
            h5.dataset(&format!("final_state/box{b}/vx_A_per_fs"))
                .is_err(),
            "MonteCarlo writes no velocities"
        );
        assert!(
            h5.dataset(&format!("final_state/box{b}/coordination_running"))
                .is_err(),
            "no coordination without a Kick potential"
        );
    }
    assert_eq!(total, 256, "the boxes hold every particle");
    // A molecular dynamics run writes the velocities of both states.
    let md = run(
        "final_state_md",
        &input(
            BASE,
            &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "TimeStep": 1.0 }),
        ),
    );
    let h5 = md.h5();
    let v0 = h5
        .dataset("initial_state/box1/vx_A_per_fs")
        .unwrap()
        .read_f64()
        .unwrap();
    let v1 = h5
        .dataset("final_state/box1/vx_A_per_fs")
        .unwrap()
        .read_f64()
        .unwrap();
    assert_eq!(v0.len(), 108);
    assert!(v0.iter().all(|v| v.is_finite()));
    assert_ne!(v0, v1, "the velocities evolved");
    assert!(v0.iter().any(|v| *v != 0.0) && v1.iter().any(|v| *v != 0.0));
}

#[test]
fn every_run_restarts_from_the_output_h5_of_a_previous_run() {
    // A state row of the stdout report: the first (the Initial State
    // section) or the last (the Final State one).
    fn state_row(r: &Run, name: &str, first: bool) -> Vec<f64> {
        let rows: Vec<&str> = r
            .stdout
            .lines()
            .filter(|l| l.split_whitespace().next() == Some(name))
            .collect();
        let line = if first { rows.first() } else { rows.last() }.expect(name);
        line.split_whitespace()
            .skip(1)
            .map(|x| x.parse().unwrap_or(f64::NAN))
            .collect()
    }
    let restart = |name: &str, from: &Run, run_input: &Value| {
        let dir = workdir(name);
        std::fs::copy(from.dir.join("output.h5"), dir.join("old.h5")).unwrap();
        run_in(dir, run_input)
    };
    let reads = json!({ "InitializeFromScratch": false, "RestartFile": "old.h5" });

    // MonteCarlo NVT: the final state of the first run is the initial
    // state of the second, recomputed to the same energy.
    let first = run("h5_restart_mc", &input(BASE, &json!({})));
    let patch = reads.clone();
    let second = restart("h5_restart_mc2", &first, &input(BASE, &patch));
    assert_eq!(state_row(&second, "npart", true), [108.0]);
    assert_eq!(
        state_row(&second, "energy_K", true),
        state_row(&first, "energy_K", false),
        "the initial energy of the restart is the final one of the run"
    );
    assert_eq!(second.recorded_input()["RestartFile"], "old.h5");

    // MonteCarlo Gibbs: both boxes come back from the one file, with
    // their particles and their box lengths.
    let short =
        json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1 });
    let gibbs = run("h5_restart_gibbs", &example("gibbs.json", &short));
    let mut again_patch = short.clone();
    merge(&mut again_patch, &reads);
    let again = restart(
        "h5_restart_gibbs2",
        &gibbs,
        &example("gibbs.json", &again_patch),
    );
    assert_eq!(
        state_row(&again, "npart", true),
        state_row(&gibbs, "npart", false)
    );
    for axis in ["box_x_A", "box_y_A", "box_z_A"] {
        assert_eq!(
            state_row(&again, axis, true),
            state_row(&gibbs, axis, false)
        );
    }

    // Molecular dynamics: the velocities ride along, and the initial
    // temperature of the restart is the final one of the run.
    let md = json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "TimeStep": 1.0 });
    let first = run("h5_restart_md", &input(BASE, &md));
    let mut md_restart = md.clone();
    merge(&mut md_restart, &reads);
    let second = restart("h5_restart_md2", &first, &input(BASE, &md_restart));
    let final_temp = state_row(&first, "temperature_K", false)[0];
    assert!(final_temp > 0.0);
    assert_eq!(state_row(&second, "temperature_K", true), [final_temp]);

    // A MonteCarlo output.h5 carries no velocities: the molecular
    // dynamics restart draws them from the Boltzmann distribution.
    let mc = run("h5_restart_mc_novelocity", &input(BASE, &json!({})));
    let drawn = restart("h5_restart_mc_to_md", &mc, &input(BASE, &md_restart));
    let temp = state_row(&drawn, "temperature_K", true)[0];
    assert!((temp - 87.3).abs() < 15.0, "drawn at 87.3 K, got {temp}");
}

#[test]
fn the_hybrid_mc_md_move_runs_alongside_every_ensemble() {
    let hybrid = json!({ "Systems": [ { "HybridMCProbability": 0.5, "HybridMCTimeStep": 1.0, "HybridMCMaximumSteps": 3 } ] });
    // NVT: alongside the translations, one hybrid_mc row per stage of
    // the moves report, attempted and accepted, the time step as its
    // maximum step: adjusted in the equilibration (about 700 hybrid
    // trials, windows of 100), kept in the production.
    let hybrid_rows = |r: &Run| -> Vec<Vec<String>> {
        r.stdout
            .lines()
            .filter(|l| l.starts_with("hybrid_mc"))
            .map(|l| l.split_whitespace().map(String::from).collect())
            .collect()
    };
    let r = run("hybrid_nvt", &input(BASE, &hybrid));
    let rows = hybrid_rows(&r);
    assert_eq!(rows.len(), 2, "one row per stage\n{}", r.stdout);
    for row in &rows {
        assert!(row[2].parse::<u64>().unwrap() > 0, "attempted: {row:?}");
        assert!(row[3].parse::<u64>().unwrap() > 0, "accepted: {row:?}");
    }
    // move, box, attempted, accepted, acceptance_percent, max_step,
    // adjustments
    assert!(rows[0][6].parse::<u64>().unwrap() > 0, "{:?}", rows[0]);
    assert_ne!(rows[0][5], "1", "the time step was adjusted");
    assert_eq!(rows[1][5], rows[0][5], "the production keeps it");
    // Without AdjustMoveSizes the time step stays.
    let mut fixed = hybrid.clone();
    merge(&mut fixed, &json!({ "AdjustMoveSizes": false }));
    let rows = hybrid_rows(&run("hybrid_nvt_fixed", &input(BASE, &fixed)));
    assert!(rows.iter().all(|row| row[5] == "1"), "{rows:?}");
    assert_eq!(
        r.recorded_input()["Systems"][0]["HybridMCProbability"],
        json!(0.5)
    );
    // NPT and Gibbs: the volume changes and the swaps run alongside.
    let short =
        json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1 });
    let mut patch = hybrid.clone();
    merge(&mut patch, &short);
    for (name, example_name) in [("hybrid_npt", "npt.json"), ("hybrid_gibbs", "gibbs.json")] {
        let r = run(name, &example(example_name, &patch));
        assert!(r.stdout.contains("hybrid_mc"), "{name}: {}", r.stdout);
    }
}

#[test]
fn bad_input_is_reported() {
    let check = |name: &str, text: &str, args: &[&str], needle: &str| {
        let stderr = run_failing(name, text, args);
        assert!(stderr.contains(needle), "{name}: {stderr}");
    };
    check(
        "bad_key",
        &BASE.replace("\"RandomSeed\"", "\"RandomSeeds\""),
        &[],
        "Error Reading input.json !!!",
    );
    check(
        "bad_value",
        &BASE.replace("\"NumberOfCycles\": 100", "\"NumberOfCycles\": 50"),
        &[],
        "Error NumberOfCycles !!!",
    );
    check(
        "missing",
        BASE,
        &["other.json"],
        "Error Opening other.json !!!",
    );
    check("two_args", BASE, &["input.json", "x"], "Error Argument !!!");
    let restart = BASE.replace(
        "\"RandomSeed\": 42,",
        "\"RandomSeed\": 42, \"InitializeFromScratch\": false,",
    );
    check(
        "no_restart",
        &restart,
        &[],
        "Error Opening coordold.xyz !!!",
    );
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

/// Start `input` in a fresh directory `name`, send `signal` (`kill
/// -<signal>`) once a stdout line contains `until`, and wait for the end:
/// the run and its exit code.
#[cfg(unix)]
fn run_signalled(name: &str, input: &Value, until: &str, signal: &str) -> (Run, Option<i32>) {
    use std::io::{BufRead, BufReader, Read};
    let dir = workdir(name);
    std::fs::write(
        dir.join("input.json"),
        serde_json::to_string_pretty(input).unwrap(),
    )
    .unwrap();
    let mut child = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::null())
        .spawn()
        .unwrap();
    let mut reader = BufReader::new(child.stdout.take().unwrap());
    let mut stdout = String::new();
    let mut line = String::new();
    while reader.read_line(&mut line).unwrap() > 0 {
        stdout.push_str(&line);
        let found = line.contains(until);
        line.clear();
        if found {
            break;
        }
    }
    Command::new("kill")
        .arg(format!("-{signal}"))
        .arg(child.id().to_string())
        .status()
        .unwrap();
    reader.read_to_string(&mut stdout).unwrap();
    let code = child.wait().unwrap().code();
    (Run { dir, stdout }, code)
}

#[cfg(unix)]
#[test]
fn a_terminated_run_closes_cleanly_and_restarts_from_its_final_state() {
    // A run far longer than the test, ended by SIGTERM (a batch
    // scheduler at its time limit) in its production.
    let long = json!({ "NumberOfCycles": 100_000_000, "NumberOfEquilibrationCycles": 50 });
    let (r, code) = run_signalled("sigterm", &input(BASE, &long), " Production ", "TERM");
    assert_eq!(code, Some(2), "{}", r.stdout);
    assert_eq!(status_line(&r, "status"), "interrupted");
    assert_eq!(status_line(&r, "message"), "signal SIGTERM");
    assert_eq!(status_line(&r, "equilibration_cycles"), "50 of 50");
    let production: u64 = status_line(&r, "production_cycles")
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert!((1..100_000_000).contains(&production));
    // output.h5 carries the same status; the tables of the completed
    // cycles are complete and the energy is exact.
    let attrs = r.h5().root().attrs().unwrap();
    assert_eq!(attr_string(&attrs, "status"), "interrupted");
    assert_eq!(attr_string(&attrs, "status_message"), "signal SIGTERM");
    assert_eq!(attr_u64(&attrs, "equilibration_cycles_completed"), 50);
    assert_eq!(attr_u64(&attrs, "production_cycles_completed"), production);
    // An interrupt stops between cycles: the final state is the last one.
    assert_eq!(attr_u64(&attrs, "final_state_cycle"), 50 + production);
    assert_eq!(
        r.csv("samples.production.csv").1.len() as u64,
        production + 1,
        "a row per completed cycle and cycle 0"
    );
    // The completed production cycles in blocks: a mean and a finite
    // standard error.
    let (header, rows) = r.csv("averages.production.csv");
    assert_eq!(header[..3], ["statistic", "box", "energy_K"]);
    assert_eq!(rows.len(), 2);
    assert!(rows[1][2].is_finite() && rows[1][2] > 0.0, "{rows:?}");
    assert!(r.report_row("energy_diff_percent")[0] < 1e-6);

    // The final state is a restart point: the next run starts from it
    // and completes.
    let dir = workdir("sigterm_restart");
    std::fs::copy(r.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let again = run_in(
        dir,
        &input(
            BASE,
            &json!({ "InitializeFromScratch": false, "RestartFile": "old.h5" }),
        ),
    );
    assert_eq!(status_line(&again, "status"), "completed");
    let x = |run: &Run, state: &str| {
        run.h5()
            .dataset(&format!("{state}/box1/x_A"))
            .unwrap()
            .read_f64()
            .unwrap()
    };
    assert_eq!(x(&again, "initial_state"), x(&r, "final_state"));
    assert_eq!(
        attr_string(&again.h5().root().attrs().unwrap(), "status"),
        "completed"
    );
}

#[cfg(unix)]
#[test]
fn an_interrupt_in_the_equilibration_writes_no_production_tables() {
    // SIGUSR1 (a scheduler's early warning) as soon as the run started
    // (the handlers are in place before the Input section).
    let long = json!({ "NumberOfCycles": 100_000_000, "NumberOfEquilibrationCycles": 50_000_000 });
    let (r, code) = run_signalled("sigusr1", &input(BASE, &long), " Input ", "USR1");
    assert_eq!(code, Some(2), "{}", r.stdout);
    assert_eq!(status_line(&r, "message"), "signal SIGUSR1");
    assert!(status_line(&r, "production_cycles").starts_with("0 of"));
    assert!(!r.dir.join("averages.production.csv").exists());
    let h5 = r.h5();
    let attrs = h5.root().attrs().unwrap();
    assert_eq!(attr_u64(&attrs, "production_cycles_completed"), 0);
    assert_eq!(
        h5.dataset("final_state/box1/x_A")
            .unwrap()
            .read_f64()
            .unwrap()
            .len(),
        108
    );
}

#[test]
fn a_completed_run_says_so() {
    let r = run("completed", &input(BASE, &json!({})));
    assert_eq!(status_line(&r, "status"), "completed");
    assert_eq!(status_line(&r, "production_cycles"), "100 of 100");
    let attrs = r.h5().root().attrs().unwrap();
    assert_eq!(attr_string(&attrs, "status"), "completed");
    assert_eq!(attr_string(&attrs, "status_message"), "");
    assert_eq!(attr_u64(&attrs, "equilibration_cycles_completed"), 20);
}
