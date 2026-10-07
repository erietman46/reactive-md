//! End-to-end tests: run the `mc` binary on JSON inputs for each ensemble
//! (NVT, NpT, muVT, Gibbs) and check that it completes, produces the
//! expected output files, and behaves physically.
//!
//! The setups are small but realistic simulations, the same shape as
//! `examples/*.json`: argon (epsilon = 119.8 K, sigma = 3.405 A,
//! cut-off 8.5 A, 39.948 amu), 1000 cycles of which the first 100
//! equilibrate (each cycle is Max(20, Npart) trial moves followed by
//! sampling the observables), with 256 argon particles everywhere
//! (one NVT case runs 1024 particles in a scaled box to exercise the
//! Verlet neighbor list through the binary), and a fixed RandomSeed
//! so every case is deterministic: the same input always gives the
//! same run. The NVT-family cases run liquid argon (a 23.4 A box at 87.3 K, as
//! `examples/nvt.json`); the NpT case expands argon at 300 K and 1 bar;
//! the muVT case fills a box at 300 K and a 500 bar fugacity; the Gibbs
//! case runs 256 particles over two boxes above the critical point.

// Exact float comparisons are intended here (reference values, bit-identical checks).
#![allow(clippy::float_cmp)]

use std::path::Path;
use std::process::Command;

/// The Lennard-Jones force field of argon.
const ARGON_LJ: &str = r#",
            "Mass": 39.948,
            "ForceField": {
                "Potential": "LennardJones",
                "Parameters": {
                    "Epsilon": 119.8,
                    "Sigma": 3.405,
                    "Cutoff": 8.5
                }
            }"#;

/// 256 argon particles: the particle count of every case, as in
/// `examples/*.json`.
const NPART: usize = 256;

/// Liquid argon at its boiling point: 256 particles at a density of
/// 0.0198 A^-3 (rho* = 0.78) in a cubic box of 23.4 A, at 87.3 K - the
/// same setup as `examples/nvt.json`.
const LIQUID_N: usize = 256;
const LIQUID_BOX: &str = "23.4";
const LIQUID_TEMP: &str = "87.3";

/// Read a written coordinate file and return (box length, particle count).
fn check_coordnew(path: &Path) -> (f64, usize) {
    let path_str = path.to_str().unwrap();
    let format = mc::io::coords::FileFormat::from_path(path_str)
        .unwrap_or_else(|| panic!("{path_str} must have a .xyz or .pdb extension"));
    let (box_len, positions) =
        mc::io::coords::read_box(path_str, format).expect("coordnew must be readable");
    (box_len, positions.len())
}

/// The columns of one line of the per-box tables of the report: the
/// fixed-width columns are separated by runs of two or more spaces (a
/// single space stays inside a column, e.g. `translation success` or the
/// description).
fn columns(line: &str) -> Vec<&str> {
    line.split("  ")
        .map(str::trim)
        .filter(|c| !c.is_empty())
        .collect()
}

/// The values of one row of the per-box tables (all boxes side by
/// side): the first column is the quantity, the second the unit (an
/// empty unit column collapses), the last the description.
fn report_values(stdout: &str, key: &str) -> Vec<f64> {
    let line = stdout
        .lines()
        .find(|l| columns(l).first() == Some(&key))
        .unwrap_or_else(|| panic!("no {key} row in the report"));
    let cols = columns(line);
    cols[1..cols.len() - 1]
        .iter()
        .filter_map(|t| t.parse().ok())
        .collect()
}

/// The first value of one row of the per-box tables, e.g. `<E>` or
/// `<P>` of the `Averages` section.
fn report_value(stdout: &str, key: &str) -> f64 {
    *report_values(stdout, key)
        .first()
        .unwrap_or_else(|| panic!("no {key} value in the report"))
}

/// A JSON input built from the given overrides: 1000 cycles, the first
/// 100 of which equilibrate.
fn json(ensemble: &str, npart: usize, systems: &str, extra_component: &str) -> String {
    format!(
        r#"{{
    "SimulationType": "MonteCarlo",
    "Ensemble": "{ensemble}",
    "RandomSeed": 42,
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "InitializeFromScratch": true,
    "Systems": [
{systems}
    ],
    "Components": [
        {{
            "Name": "Ar",
            "CreateNumberOfMolecules": {npart},
            "TranslationProbability": 1.0,
            "SwapProbability": 1.0,
            "MaximumDisplacement": 0.5{extra_component}
        }}
    ]
}}"#
    )
}

/// One argon system: a cubic box of edge `len` A at `temp` K.
fn box_json(len: &str, temp: &str, extra: &str) -> String {
    format!(
        r#"        {{
            "Type": "Box",
            "BoxLengths": [{len}, {len}, {len}],
            "ExternalTemperature": {temp}{extra}
        }}"#
    )
}

/// A fresh, empty run directory `mc_e2e_{name}` in the temp directory.
fn fresh_dir(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("mc_e2e_{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Write `input` as `input.json` into `dir` and run the binary there,
/// passing `input.json` as its argument when `with_arg` (else it finds
/// the default file name itself).
fn run_mc(dir: &std::path::Path, input: &str, with_arg: bool) -> std::process::Output {
    std::fs::write(dir.join("input.json"), input).unwrap();
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_mc"));
    cmd.current_dir(dir);
    if with_arg {
        cmd.arg("input.json");
    }
    cmd.output().unwrap()
}

/// Assert that a run succeeded (else show its output) and return its
/// standard output.
fn assert_ok(out: &std::process::Output, what: &str) -> String {
    let stdout = String::from_utf8_lossy(&out.stdout).to_string();
    assert!(
        out.status.success(),
        "{what} failed\nstdout:\n{stdout}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    stdout
}

/// Run the binary on `input`, check the outputs, and return the run
/// directory and the standard output.
fn run_case(
    name: &str,
    input: &str,
    expected_files: &[&str],
    use_default_filename: bool,
) -> (std::path::PathBuf, String) {
    let dir = fresh_dir(name);
    let start = std::time::Instant::now();
    let out = run_mc(&dir, input, !use_default_filename);
    let elapsed = start.elapsed();
    let stdout = assert_ok(&out, name);
    // A generous wall-clock bound: only catastrophic slowdowns fail.
    assert!(
        elapsed.as_secs() < 300,
        "{name} took {elapsed:.2?}, which is far too long"
    );

    for f in expected_files {
        let path = dir.join(f);
        assert!(path.exists(), "{name}: missing output file {f}");
        assert!(path.metadata().unwrap().len() > 0, "{name}: {f} is empty");
    }

    assert!(stdout.contains("The Simulation Is Running....."));
    assert!(stdout.contains("Iens"));
    // The final energy check reports the difference between the incremental
    // and the recomputed energy; with a correct port they are small. The
    // boxes share one row, so every value of both Diff rows is checked.
    let diffs: Vec<f64> = ["Energy Diff", "Virial Diff"]
        .iter()
        .flat_map(|key| report_values(&stdout, key))
        .collect();
    assert!(!diffs.is_empty(), "{name}: no Diff rows in output");
    for d in diffs {
        assert!(d < 1e-6, "{name}: energy drift {d}");
    }
    println!("{name}: ok ({elapsed:.2?})");
    (dir, stdout)
}

#[test]
fn nvt_ensemble() {
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );
    // Also covers the default input.json filename (no CLI argument).
    let (dir, stdout) = run_case(
        "nvt",
        &input,
        &["traject.xyz", "results.csv", "coordnew.xyz"],
        true,
    );
    // The radial tables are opt-in: without WriteRadial none is written.
    assert!(
        !dir.join("radial.csv").exists(),
        "radial.csv must be opt-in"
    );
    assert!(
        !dir.join("radial_long.csv").exists(),
        "radial_long.csv must be opt-in"
    );
    let (box_len, npart) = check_coordnew(&dir.join("coordnew.xyz"));
    assert_eq!(npart, LIQUID_N);
    assert_eq!(box_len, LIQUID_BOX.parse::<f64>().unwrap());
    // Behaviour: liquid argon at 87.3 K has a cohesive energy of
    // roughly -5 epsilon per particle.
    let e = report_value(&stdout, "<E>") / npart as f64;
    assert!(
        (-1000.0..-300.0).contains(&e),
        "<E> = {e} K per particle is not a liquid argon energy"
    );
    // And a pressure of the order of the equation of state.
    let p = report_value(&stdout, "<P>");
    assert!(
        (-1.0e8..1.0e9).contains(&p),
        "<P> = {p} Pa is out of the physical range"
    );
}

#[test]
fn nvt_ensemble_large_system_1024() {
    // The same liquid argon at four times the particles (box
    // 23.4 * 4^(1/3) = 37.145 A): the translation moves now run
    // through the Verlet neighbor list (performance TODO item 3) at a
    // size where it pays. The physics assertions are those of the
    // 256-particle case; the energy drift check (`Diff`) additionally
    // guards the list against missing pairs.
    let input = json(
        "NVT",
        1024,
        &box_json("37.145", LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    // 250 cycles of 1024 moves keep the debug-profile runtime of the
    // test in line with the 256-particle cases.
    .replace("\"NumberOfCycles\": 1000,", "\"NumberOfCycles\": 250,")
    .replace(
        "\"NumberOfInitializationCycles\": 100,",
        "\"NumberOfInitializationCycles\": 25,",
    );
    let (dir, stdout) = run_case(
        "nvt-1024",
        &input,
        &["traject.xyz", "results.csv", "coordnew.xyz"],
        true,
    );
    let (box_len, npart) = check_coordnew(&dir.join("coordnew.xyz"));
    assert_eq!(npart, 1024);
    assert_eq!(box_len, 37.145);
    let e = report_value(&stdout, "<E>") / npart as f64;
    assert!(
        (-1000.0..-300.0).contains(&e),
        "<E> = {e} K per particle is not a liquid argon energy"
    );
    let p = report_value(&stdout, "<P>");
    assert!(
        (-1.0e8..1.0e9).contains(&p),
        "<P> = {p} Pa is out of the physical range"
    );
}

#[test]
fn same_seed_reproduces_the_same_run() {
    // Two runs with the same RandomSeed must produce identical output:
    // the whole trajectory, and therefore the whole results file and
    // the final coordinates.
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );

    let (first, _) = run_case("repro1", &input, &["results.csv", "coordnew.xyz"], false);
    let results1 = std::fs::read_to_string(first.join("results.csv")).unwrap();
    let coords1 = std::fs::read_to_string(first.join("coordnew.xyz")).unwrap();

    let (second, _) = run_case("repro2", &input, &["results.csv", "coordnew.xyz"], false);
    let results2 = std::fs::read_to_string(second.join("results.csv")).unwrap();
    let coords2 = std::fs::read_to_string(second.join("coordnew.xyz")).unwrap();

    assert_eq!(results1, results2, "the same seed must give the same run");
    assert_eq!(coords1, coords2);
}

#[test]
// One run, checked section by section, top to bottom.
#[allow(clippy::too_many_lines)]
fn run_report_and_reproduction_record() {
    // The end-of-run report: the acceptance fractions, the wall-clock
    // throughput (atom moves/s, cycles/hour) and the complete input
    // summary - plus the `input` group of output.h5, the record the run
    // reproduces from: the settings as attributes, the component with
    // its full force field, and the initial configuration.
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );
    let (dir, stdout) = run_case(
        "report",
        &input,
        &["traject.xyz", "results.csv", "coordnew.xyz", "output.h5"],
        false,
    );

    // The input summary: the settings of the input file, the seed and
    // the component with its full force field.
    for line in [
        "Random Seed          : 42",
        "Sample Frequency     : 1",
        "External Pressure    : 0 Pa",
        "Potential          : LennardJones",
        "Epsilon            : 119.8 K",
        "Sigma              : 3.405 A",
        "Cutoff             : 8.5 A",
    ] {
        assert!(stdout.contains(line), "missing input summary line: {line}");
    }
    assert!(stdout.contains("Box 1 (input)        : 23.4 A"));
    assert!(
        !stdout.contains("Box 2"),
        "a single-box run must not print about box 2"
    );

    // The section headers.
    for title in [
        "NVT Ensemble",
        "Input",
        "Initial Configuration",
        "Initial State",
        "Averages",
        "Run Statistics",
        "Final State",
    ] {
        assert!(
            stdout.contains(&format!(" {title} ")),
            "missing the {title} section header"
        );
    }

    // The per-box tables of the initial and final state: a header row
    // (`Quantity`, `Unit`, `Box 1`, `Description`), a rule, then one
    // aligned row per quantity.
    assert!(stdout.contains("Quantity"));
    assert!(stdout.contains("Box 1  Description"));
    for row in [
        "Box",
        "Npbox",
        "Npbox [Ar]",
        "Rho",
        "Energy",
        "Virial",
        "Particles",
        "Energy Sim.",
        "Energy Diff",
        "Virial Diff",
    ] {
        assert!(
            !report_values(&stdout, row).is_empty(),
            "missing the {row} table row"
        );
    }
    // A single-box table has exactly one value per row.
    for row in ["Box", "Npbox", "Energy"] {
        assert_eq!(
            report_values(&stdout, row).len(),
            1,
            "a single-box row must have one value"
        );
    }

    // The acceptance and throughput report: only the moves of the
    // ensemble (NVT: translations only - no swap, no volume, no
    // insertion/removal rows).
    for line in [
        "translation success",
        "Attempted Moves",
        "Accepted Moves",
        "Atom Moves/s",
        "Matom Moves/s",
        "Cycles/hour",
        "Wall Time",
    ] {
        assert!(stdout.contains(line), "missing run statistics line: {line}");
    }
    assert_eq!(report_values(&stdout, "Attempted Moves"), vec![256_000.0]);
    for absent in [
        "swap success",
        "volume success",
        "insertion success",
        "removal success",
    ] {
        assert!(
            !stdout.contains(absent),
            "NVT must not report the {absent} moves"
        );
    }

    // The reproduction record of output.h5: the settings, the seed and
    // the initial state.
    let h5 = hdf5_pure::File::open(dir.join("output.h5")).unwrap();
    let attrs = h5.group("input").unwrap().attrs().unwrap();
    assert_eq!(
        attrs["ensemble"],
        hdf5_pure::AttrValue::String("NVT".into())
    );
    assert_eq!(attrs["random_seed"], hdf5_pure::AttrValue::U32(42));
    assert_eq!(attrs["temperature_K"], hdf5_pure::AttrValue::F64(87.3));
    let comp = h5.group("input/component_1").unwrap().attrs().unwrap();
    assert_eq!(
        comp["potential"],
        hdf5_pure::AttrValue::String("LennardJones".into())
    );
    assert_eq!(comp["Epsilon_K"], hdf5_pure::AttrValue::F64(119.8));

    // The initial configuration: every particle's position and species
    // of the state the cycle loop started from.
    let box1 = h5.group("input/initial_state/box_1").unwrap();
    assert_eq!(
        box1.attrs().unwrap()["npart"],
        hdf5_pure::AttrValue::U64(256)
    );
    let positions = h5
        .dataset("input/initial_state/box_1/positions_A")
        .unwrap()
        .read_f64()
        .unwrap();
    assert_eq!(positions.len(), 3 * NPART);
    for c in &positions {
        assert!((0.0..=LIQUID_BOX.parse::<f64>().unwrap()).contains(c));
    }
    let species = h5
        .dataset("input/initial_state/box_1/species")
        .unwrap()
        .read_u32()
        .unwrap();
    assert_eq!(species, vec![0; NPART]);
}

#[test]
fn npt_ensemble() {
    // Argon at 300 K and 1 bar, started from a dense 20 A box: the
    // equilibrium is a gas at a much larger volume, so the box expands
    // (shrinking below twice the cut-off would abort the run). The
    // volume probability is small because a volume move costs O(N^2).
    // WriteRadial is on: the cut-off range does not depend on the box,
    // so the histogram survives the volume moves - the radial output
    // fits any ensemble.
    let input = json(
        "NPT",
        NPART,
        &box_json(
            "20.0",
            "300.0",
            r#",
            "ExternalPressure": 1.0e5,
            "VolumeChangeProbability": 0.01,
            "MaximumVolumeChange": 500.0"#,
        ),
        ARGON_LJ,
    )
    .replace(
        "\"NumberOfInitializationCycles\": 100,",
        "\"NumberOfInitializationCycles\": 100,\n    \"WriteRadial\": true,",
    );
    let (dir, _) = run_case(
        "npt",
        &input,
        &[
            "traject.xyz",
            "results.csv",
            "coordnew.xyz",
            "rho.csv",
            "radial.csv",
        ],
        false,
    );
    let (box_len, npart) = check_coordnew(&dir.join("coordnew.xyz"));
    assert_eq!(npart, NPART);
    // Behaviour: the box expands towards the gas at 300 K and 1 bar.
    assert!(
        box_len > 25.0,
        "the box did not expand towards the gas phase: {box_len} A"
    );
}

#[test]
#[cfg(feature = "muvt")]
fn muvt_ensemble() {
    // Argon at 300 K and a fugacity of 500 bar: the box fills with a
    // few hundred atoms - the equilibrium between insertion and removal.
    let input = json(
        "MuVT",
        0,
        &box_json(
            "23.4",
            "300.0",
            r#",
            "ExternalPressure": 5.0e7,
            "VolumeChangeProbability": 0.03,
            "MaximumVolumeChange": 500.0"#,
        ),
        ARGON_LJ,
    );
    let (dir, stdout) = run_case(
        "muvt",
        &input,
        &["traject.xyz", "results.csv", "coordnew.xyz"],
        false,
    );
    let (_, npart) = check_coordnew(&dir.join("coordnew.xyz"));
    // The muVT acceptance report carries the insertion and removal
    // moves (one box - no second column), and none of the move types
    // the ensemble does not run.
    for row in ["insertion success", "removal success"] {
        assert_eq!(report_values(&stdout, row).len(), 1, "muVT has one box");
    }
    for absent in ["swap success", "volume success"] {
        assert!(
            !stdout.contains(absent),
            "muVT must not report the {absent} moves"
        );
    }
    // The muVT simulation must have inserted particles.
    let stdout = std::fs::read_to_string(dir.join("results.csv")).unwrap();
    let final_density: f64 = stdout
        .lines()
        .skip(1)
        .last()
        .unwrap()
        .split(',')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    assert!(
        final_density > 1.0e-3 && npart > 50,
        "an equilibrium of a few hundred particles is expected: density {final_density} A^-3, {npart} particles"
    );
}

#[test]
fn gibbs_ensemble() {
    // Gibbs above the critical point of argon (Tc = 150.7 K): both
    // boxes keep about half of the 256 particles, so the volumes stay
    // near equilibrium and cannot diffuse below the twice-the-cut-off
    // limit. (Below Tc the vapor box empties, and its volume then
    // random-walks into that limit at these run lengths.)
    let volume = r#",
            "VolumeChangeProbability": 0.05,
            "MaximumVolumeChange": 500.0"#;
    let systems = format!(
        "{},\n{}",
        box_json("30.0", "200.0", volume),
        box_json("30.0", "200.0", volume)
    );
    let input = json("Gibbs", NPART, &systems, ARGON_LJ);
    let (dir, stdout) = run_case(
        "gibbs",
        &input,
        &[
            "traject.xyz",
            "results.csv",
            "coordnew_1.xyz",
            "coordnew_2.xyz",
            "rho.csv",
        ],
        false,
    );
    // The acceptance report is one table row per move type, the two
    // boxes side by side (the swaps attributed to the donor box, the
    // joint volume move counted in both).
    for row in ["translation success", "swap success", "volume success"] {
        assert_eq!(
            report_values(&stdout, row).len(),
            2,
            "a Gibbs row must hold both boxes"
        );
    }
    // The muVT-only move types have no row here.
    for absent in ["insertion success", "removal success"] {
        assert!(
            !stdout.contains(absent),
            "Gibbs must not report the {absent} moves"
        );
    }
    let (box1, n1) = check_coordnew(&dir.join("coordnew_1.xyz"));
    let (box2, n2) = check_coordnew(&dir.join("coordnew_2.xyz"));
    assert_eq!(n1 + n2, NPART, "the two boxes must hold all particles");
    // Both boxes must stay larger than twice the cut-off radius.
    assert!(
        box1 > 17.0 && box2 > 17.0,
        "boxes too small: {box1}, {box2}"
    );
    // The total volume is conserved by construction; the boxes exchange
    // volume between them.
    assert!(
        (box1.powi(3) + box2.powi(3) - 2.0 * 30.0f64.powi(3)).abs() < 1.0,
        "the total volume must be conserved"
    );
    // Behaviour: above the critical point the particles split about
    // evenly over the two boxes.
    assert!(
        n1 > 10 && n2 > 10,
        "both boxes must hold particles: {n1} and {n2}"
    );
}

#[test]
fn wang_frenkel_potential() {
    // NVT with the Wang-Frenkel potential instead of Lennard-Jones.
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        r#",
            "Mass": 39.948,
            "ForceField": {
                "Potential": "WangFrenkel",
                "Parameters": {
                    "Epsilon": 119.8,
                    "Sigma": 3.405,
                    "Cutoff": 6.0
                }
            }"#,
    );
    let (dir, stdout) = run_case(
        "wangfrenkel",
        &input,
        &["traject.xyz", "results.csv", "coordnew.xyz"],
        false,
    );
    let (box_len, npart) = check_coordnew(&dir.join("coordnew.xyz"));
    assert_eq!(npart, LIQUID_N);
    assert_eq!(box_len, LIQUID_BOX.parse::<f64>().unwrap());
    // Behaviour: the Wang-Frenkel well is also attractive at liquid
    // density (shorter ranged than Lennard-Jones, so somewhat less
    // cohesive).
    let e = report_value(&stdout, "<E>") / npart as f64;
    assert!(
        (-900.0..-20.0).contains(&e),
        "<E> = {e} K per particle is not a physical Wang-Frenkel energy"
    );
}

#[test]
fn pdb_trajectory_and_final_state() {
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    .replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"TrajectoryFile\": \"traject.pdb\",\n    \"FinalCoordinateFile\": \"coordnew.pdb\",",
    );
    let (dir, _) = run_case(
        "pdb",
        &input,
        &["traject.pdb", "results.csv", "coordnew.pdb"],
        false,
    );
    let stdout = std::fs::read_to_string(dir.join("traject.pdb")).unwrap();
    assert!(stdout.contains("CRYST1"), "missing CRYST1 box record");
    assert!(stdout.contains("MODEL"), "missing MODEL record");
    check_coordnew(&dir.join("coordnew.pdb"));
}

#[test]
fn trajectory_file_null_writes_no_movie_but_output_h5_holds_it() {
    // TrajectoryFile null: no movie file at all; the final coordinates
    // (the restart point) are still written, and output.h5 holds the
    // trajectory - per box, per saved timestep the box edge and the
    // flat 3N positions list, at full precision and unscaled (the
    // movie file scales the coordinates by 4 for viewing).
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    .replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"TrajectoryFile\": null,\n    \"TrajectoryFrequency\": 100,",
    );
    let (dir, stdout) = run_case(
        "no_traject",
        &input,
        &["results.csv", "coordnew.xyz", "output.h5"],
        false,
    );
    assert!(
        !dir.join("traject.xyz").exists(),
        "TrajectoryFile null must not write a movie file"
    );
    assert!(stdout.contains("Trajectory File      : none"));
    assert!(stdout.contains("Trajectory Frequency : 100"));

    // The trajectory group: one subgroup per saved timestep (1000
    // cycles at frequency 100 = 10 frames), each with the box
    // geometry and every particle's position and species.
    let h5 = hdf5_pure::File::open(dir.join("output.h5")).unwrap();
    let mut cycles = h5.group("trajectory/box_1").unwrap().groups().unwrap();
    cycles.sort();
    assert_eq!(
        cycles,
        (1..=10)
            .map(|i| format!("cycle_{:06}", i * 100))
            .collect::<Vec<_>>(),
        "1000 cycles at TrajectoryFrequency 100 must give 10 frames"
    );
    let attrs = h5
        .group("trajectory/box_1/cycle_000100")
        .unwrap()
        .attrs()
        .unwrap();
    assert_eq!(attrs["cycle"], hdf5_pure::AttrValue::U64(100));
    assert_eq!(attrs["npart"], hdf5_pure::AttrValue::U64(NPART as u64));
    assert_eq!(attrs["box_length_A"], hdf5_pure::AttrValue::F64(23.4));
    let positions = h5
        .dataset("trajectory/box_1/cycle_000100/positions_A")
        .unwrap()
        .read_f64()
        .unwrap();
    assert_eq!(positions.len(), 3 * NPART);
    for c in &positions {
        assert!(
            (0.0..=LIQUID_BOX.parse::<f64>().unwrap()).contains(c),
            "a raw (unscaled) position out of the box: {c}"
        );
    }
    let species = h5
        .dataset("trajectory/box_1/cycle_000100/species")
        .unwrap()
        .read_u32()
        .unwrap();
    assert_eq!(species, vec![0u32; NPART]);
}

#[test]
fn trajectory_frequency_sets_the_frame_rate() {
    // TrajectoryFrequency 50 on a 1000-cycle run: 20 frames in the
    // movie file (the atom-count line occurs once per frame).
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    .replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"TrajectoryFrequency\": 50,",
    );
    let (dir, stdout) = run_case(
        "trajectfreq",
        &input,
        &["traject.xyz", "results.csv", "coordnew.xyz"],
        false,
    );
    assert!(stdout.contains("Trajectory Frequency : 50"));
    let traject = std::fs::read_to_string(dir.join("traject.xyz")).unwrap();
    let frames = traject.lines().filter(|l| *l == "256").count();
    assert_eq!(frames, 20, "1000 cycles at frequency 50 = 20 frames");
}

#[test]
fn restart_from_pdb_into_xyz() {
    // First run: start from scratch, write the final state as PDB.
    let dir = fresh_dir("cross");

    let first = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    .replace(
        "\"InitializeFromScratch\": true,",
        "\"FinalCoordinateFile\": \"coordnew.pdb\",\n    \"InitializeFromScratch\": true,",
    );
    let out = run_mc(&dir, &first, false);
    assert_ok(&out, "first run");
    check_coordnew(&dir.join("coordnew.pdb"));

    // Second run: restart from that PDB file, write XYZ everywhere.
    std::fs::copy(dir.join("coordnew.pdb"), dir.join("coordold.pdb")).unwrap();
    let second = first
        .replace(
            "\"FinalCoordinateFile\": \"coordnew.pdb\",",
            "\"RestartFile\": \"coordold.pdb\",\n    \"FinalCoordinateFile\": \"coordnew.xyz\",",
        )
        .replace(
            "\"InitializeFromScratch\": true",
            "\"InitializeFromScratch\": false",
        );
    let out = run_mc(&dir, &second, false);
    let stdout = assert_ok(&out, "restart from PDB");
    assert!(stdout.contains("Read Coordinates From Disk"));
    assert_eq!(report_values(&stdout, "Npbox"), vec![LIQUID_N as f64]);
    let (_, npart) = check_coordnew(&dir.join("coordnew.xyz"));
    assert_eq!(npart, LIQUID_N);
}

#[test]
fn conflicting_format_tag_reports_a_clear_error() {
    let dir = fresh_dir("conflict");
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    .replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"TrajectoryFile\": \"traject.xyz\",\n    \"TrajectoryFormat\": \"PDB\",",
    );
    let out = run_mc(&dir, &input, true);
    assert!(!out.status.success(), "must fail on a conflicting format");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("has extension .xyz (XYZ) but TrajectoryFormat is set to PDB"),
        "unexpected error: {stderr}"
    );
}

#[test]
fn invalid_input_reports_the_validation_error() {
    let dir = fresh_dir("invalid");
    // 50 cycles is below the minimum of 100.
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    .replace("1000,", "50,");
    let out = run_mc(&dir, &input, true);
    assert!(!out.status.success(), "must fail on an invalid input");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Minimal 100 Cycles !!!"),
        "unexpected error: {stderr}"
    );
}

#[test]
fn restart_from_coordold() {
    // Run a simulation, then restart from its coordnew.
    let dir = fresh_dir("restart");

    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );
    let out = run_mc(&dir, &input, false);
    assert_ok(&out, "first run");

    std::fs::copy(dir.join("coordnew.xyz"), dir.join("coordold.xyz")).unwrap();
    let restart = input.replace(
        "\"InitializeFromScratch\": true",
        "\"InitializeFromScratch\": false",
    );
    let out = run_mc(&dir, &restart, false);
    let stdout = assert_ok(&out, "restart");
    assert!(stdout.contains("Read Coordinates From Disk"));
    assert_eq!(report_values(&stdout, "Npbox"), vec![LIQUID_N as f64]);
}

#[cfg(feature = "profiling")]
#[test]
fn flamegraph_of_a_full_run() {
    // The binary built with the `profiling` feature runs under the pprof
    // sampling profiler and writes flamegraph.svg when the run ends.
    let dir = fresh_dir("flamegraph");

    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );
    let out = run_mc(&dir, &input, false);
    assert_ok(&out, "the profiled run");

    let svg = dir.join("flamegraph.svg");
    assert!(svg.exists(), "the profiled run wrote no flamegraph.svg");
    let bytes = svg.metadata().unwrap().len();
    assert!(
        bytes > 1024,
        "flamegraph.svg is suspiciously small: {bytes} bytes"
    );
    println!(
        "flamegraph of a full run: {} ({bytes} bytes)",
        svg.display()
    );
}

#[test]
fn sample_frequency_reduces_the_number_of_samples() {
    // With SampleFrequency 10, the <N> average is still exact (N is
    // constant in NVT), and the run completes with the same physics.
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    .replace(
        "\"NumberOfInitializationCycles\": 100,",
        "\"NumberOfInitializationCycles\": 100,\n    \"WriteRadial\": true,\n    \"SampleFrequency\": 10,",
    );
    let (dir, stdout) = run_case(
        "samplefreq",
        &input,
        &["traject.xyz", "results.csv", "coordnew.xyz", "radial.csv"],
        false,
    );
    let n = report_value(&stdout, "<N>");
    assert_eq!(n as usize, LIQUID_N, "N is constant in NVT");
    // The Radial histogram is written (opt-in via WriteRadial) and non-empty.
    let radial = std::fs::read_to_string(dir.join("radial.csv")).unwrap();
    assert!(radial.lines().count() > 100);
}

/// The largest `r` value (the last row, first column) of a radial table.
fn last_r(table: &str) -> f64 {
    table
        .lines()
        .last()
        .unwrap()
        .split(',')
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

#[test]
fn write_radial_and_radial_long_are_optional_outputs() {
    // The `radial` histogram covers the cut-off (8.5 A), the
    // `WriteRadialLong` one the full FORTRAN range (half the box,
    // 11.7 A). Each is opt-in; both on at once is legal (warned
    // about, then calculated).
    let base = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );
    let with_options = |options: &str| {
        base.replace(
            "\"NumberOfInitializationCycles\": 100,",
            &format!("\"NumberOfInitializationCycles\": 100,\n    {options}"),
        )
    };

    // WriteRadial alone: the cut-off range, no long table.
    let (dir, stdout) = run_case(
        "radial",
        &with_options("\"WriteRadial\": true,"),
        &["traject.xyz", "results.csv", "coordnew.xyz", "radial.csv"],
        false,
    );
    assert!(stdout.contains("Write Radial         : true"));
    assert!(stdout.contains("Write Radial Long    : false"));
    assert!(
        !dir.join("radial_long.csv").exists(),
        "radial_long must be opt-in"
    );
    let radial = std::fs::read_to_string(dir.join("radial.csv")).unwrap();
    assert!(radial.lines().count() > 100);
    assert!(last_r(&radial) < 8.5, "radial r_max = {}", last_r(&radial));

    // Both: warned about, then both tables are written; the long
    // range reaches half the box.
    let (dir, stdout) = run_case(
        "radial_long",
        &with_options("\"WriteRadial\": true,\n    \"WriteRadialLong\": true,"),
        &[
            "traject.xyz",
            "results.csv",
            "coordnew.xyz",
            "radial.csv",
            "radial_long.csv",
        ],
        false,
    );
    assert!(
        stdout.contains("Warning !!! WriteRadial and WriteRadialLong are both enabled"),
        "both radial outputs must warn"
    );
    let radial = std::fs::read_to_string(dir.join("radial.csv")).unwrap();
    let radial_long = std::fs::read_to_string(dir.join("radial_long.csv")).unwrap();
    // Both tables have the same number of bins.
    assert!(radial.lines().count() > 100);
    assert_eq!(radial.lines().count(), radial_long.lines().count());
    // The default range ends at the cut-off, the long one at half the box.
    assert!(last_r(&radial) < 8.5, "radial r_max = {}", last_r(&radial));
    assert!(
        last_r(&radial_long) > 11.0 && last_r(&radial_long) < 11.7,
        "radial_long r_max = {}",
        last_r(&radial_long)
    );
}

#[test]
fn radial_long_needs_a_fixed_box() {
    // WriteRadialLong in NPT: the volume moves change the box, so the
    // input is rejected - nothing runs.
    let input = json(
        "NPT",
        NPART,
        &box_json(
            "20.0",
            "300.0",
            r#",
            "ExternalPressure": 1.0e5,
            "VolumeChangeProbability": 0.01,
            "MaximumVolumeChange": 500.0"#,
        ),
        ARGON_LJ,
    )
    .replace(
        "\"NumberOfInitializationCycles\": 100,",
        "\"NumberOfInitializationCycles\": 100,\n    \"WriteRadialLong\": true,",
    );
    let dir = std::env::temp_dir().join("mc_e2e_radial_long_npt");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("input.json"), &input).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .arg("input.json")
        .output()
        .unwrap();
    assert!(!out.status.success(), "NPT must reject WriteRadialLong");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Error RadialLong !!!"),
        "unexpected error: {stderr}"
    );
}

/// A binary Ar/Xe Lennard-Jones mixture (the components combine with the
/// Lorentz-Berthelot rules).
const AR_XE_COMPONENTS: &str = r#"[
        {
            "Name": "Ar",
            "CreateNumberOfMolecules": {nar},
            "TranslationProbability": 1.0,
            "SwapProbability": 1.0,
            "MaximumDisplacement": 0.5,
            "Mass": 39.948,
            "ForceField": {
                "Potential": "LennardJones",
                "Parameters": {
                    "Epsilon": 119.8,
                    "Sigma": 3.405,
                    "Cutoff": 8.5
                }
            }
        },
        {
            "Name": "Xe",
            "CreateNumberOfMolecules": {nxe},
            "TranslationProbability": 1.0,
            "SwapProbability": 1.0,
            "MaximumDisplacement": 0.5,
            "Mass": 131.29,
            "ForceField": {
                "Potential": "LennardJones",
                "Parameters": {
                    "Epsilon": 229.0,
                    "Sigma": 4.1,
                    "Cutoff": 8.5
                }
            }
        }
    ]"#;

/// The input of a mixture run: the given ensemble, systems block and
/// component counts (the Ar/Xe force fields above).
fn mixture_json(ensemble: &str, systems: &str, nar: usize, nxe: usize) -> String {
    format!(
        r#"{{
    "SimulationType": "MonteCarlo",
    "Ensemble": "{ensemble}",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "RandomSeed": 42,
    "Systems":
{systems},
    "Components": {components}
}}"#,
        components = AR_XE_COMPONENTS
            .replace("{nar}", &nar.to_string())
            .replace("{nxe}", &nxe.to_string())
    )
}

#[test]
fn binary_mixture_nvt_and_restart() {
    // NVT with two components; every particle keeps the name of its
    // component in the coordinate and trajectory files.
    let input = mixture_json(
        "NVT",
        r#"[
        {
            "Type": "Box",
            "BoxLengths": [23.4, 23.4, 23.4],
            "ExternalTemperature": 87.3,
            "ExternalPressure": 0.0
        }
    ]"#,
        128,
        128,
    );
    let (dir, stdout) = run_case(
        "mixture",
        &input,
        &["traject.xyz", "results.csv", "coordnew.xyz"],
        false,
    );

    // Both species are present in the final state, under their own name.
    let coord = dir.join("coordnew.xyz").to_str().unwrap().to_string();
    let (_, names, positions) =
        mc::io::coords::read_box_named(&coord, mc::io::coords::FileFormat::Xyz)
            .expect("coordnew must be readable");
    assert_eq!(positions.len(), 256);
    assert_eq!(names.iter().filter(|n| n.as_str() == "Ar").count(), 128);
    assert_eq!(names.iter().filter(|n| n.as_str() == "Xe").count(), 128);

    // The averages report a chemical potential per species.
    assert!(stdout.contains("<Mu>[Ar] (Widom)"));
    assert!(stdout.contains("<Mu>[Xe] (Widom)"));

    // The movie trajectory carries the species names too.
    let traject = std::fs::read_to_string(dir.join("traject.xyz")).unwrap();
    assert!(traject.contains("Ar "), "no Ar in the trajectory");
    assert!(traject.contains("Xe "), "no Xe in the trajectory");

    // Restart from the mixture: the atom names map back to the species.
    // The initial energy of the restart must equal the final energy of
    // the first run - the proof that every particle got back its own
    // force field (a swapped assignment would change the energy).
    let final_energy = stdout
        .lines()
        .rfind(|l| columns(l).first() == Some(&"Energy"))
        .and_then(|l| columns(l).get(2).copied())
        .and_then(|t| t.parse::<f64>().ok())
        .unwrap();

    std::fs::copy(dir.join("coordnew.xyz"), dir.join("coordold.xyz")).unwrap();
    let restart = input.replace(
        "\"RandomSeed\": 42,",
        "\"RandomSeed\": 42,\n    \"InitializeFromScratch\": false,",
    );
    let out = run_mc(&dir, &restart, true);
    let stdout = assert_ok(&out, "restart");
    assert!(stdout.contains("Read Coordinates From Disk"));
    assert_eq!(report_values(&stdout, "Npbox"), vec![256.0]);
    let restart_energy = stdout
        .lines()
        .find(|l| columns(l).first() == Some(&"Energy"))
        .and_then(|l| columns(l).get(2).copied())
        .and_then(|t| t.parse::<f64>().ok())
        .unwrap();
    assert!(
        (final_energy - restart_energy).abs() < 1e-6 * (1.0 + final_energy.abs()),
        "species mapping on restart changed the energy: {final_energy} vs {restart_energy}"
    );
}

#[test]
#[cfg(feature = "muvt")]
fn muvt_mixture_inserts_both_species() {
    // muVT with two components, each with its own fugacity: both species
    // must be inserted from an empty box. 10 MPa gives an ideal-gas
    // <N> = beta f V ~ 19 per species (1 MPa gave ~2: an empty species in
    // the final snapshot about 1 run in 7).
    let systems = r#"[
        {
            "Type": "Box",
            "BoxLengths": [20.0, 20.0, 20.0],
            "ExternalTemperature": 300.0
        }
    ]"#;
    let input = mixture_json("MuVT", systems, 0, 0)
        .replace(
            "\"Cutoff\": 8.5\n                }\n            }\n        },",
            "\"Cutoff\": 8.5\n                }\n            },\n            \"Fugacity\": 1.0e7\n        },",
        )
        .replace(
            "\"Cutoff\": 8.5\n                }\n            }\n        }",
            "\"Cutoff\": 8.5\n                }\n            },\n            \"Fugacity\": 1.0e7\n        }",
        );
    let (dir, _stdout) = run_case(
        "muvt_mixture",
        &input,
        &["results.csv", "coordnew.xyz"],
        false,
    );

    let coord = dir.join("coordnew.xyz").to_str().unwrap().to_string();
    let (_, names, _) = mc::io::coords::read_box_named(&coord, mc::io::coords::FileFormat::Xyz)
        .expect("coordnew must be readable");
    assert!(
        names.iter().any(|n| n == "Ar"),
        "Ar must be inserted: {names:?}"
    );
    assert!(
        names.iter().any(|n| n == "Xe"),
        "Xe must be inserted: {names:?}"
    );
}

#[test]
fn max_walk_level_caps_the_acceleration() {
    // MaxWalkLevel FullScan: the plain scans everywhere, the
    // pre-acceleration behavior (no neighbor list is built at all).
    // The run completes and its end-of-run energy check passes
    // (run_case) - the full scans keep everything exact.
    let input = json(
        "NVT",
        1024,
        &box_json("37.145", LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    // 250 cycles: the un-accelerated debug-profile run of 1024
    // particles is slow, and the correctness needs no more.
    .replace("\"NumberOfCycles\": 1000,", "\"NumberOfCycles\": 250,")
    .replace(
        "\"NumberOfInitializationCycles\": 100,",
        "\"NumberOfInitializationCycles\": 25,",
    )
    .replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"MaxWalkLevel\": \"FullScan\",",
    );
    let (_, stdout) = run_case(
        "full_scan_cap",
        &input,
        &["traject.xyz", "results.csv", "coordnew.xyz"],
        false,
    );
    assert!(stdout.contains("Max Walk Level       : FullScan"));

    // The default input (no cap) prints the un-capped default.
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );
    let (_, stdout) = run_case("cap_default", &input, &["results.csv"], false);
    assert!(stdout.contains("Max Walk Level       : Auto"));

    // The reproduction record carries the cap.
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    .replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"MaxWalkLevel\": \"Grid\",\n    \"OutputFormat\": \"HDF5\",",
    );
    let (dir, _) = run_case("cap_grid", &input, &["output.h5"], false);
    let h5 = hdf5_pure::File::open(dir.join("output.h5")).unwrap();
    assert_eq!(
        h5.group("input").unwrap().attrs().unwrap()["max_walk_level"],
        hdf5_pure::AttrValue::String("Grid".into())
    );
}

#[test]
fn the_cli_overrides_the_walk_level() {
    // --full-scan / --max-walk-level=... override the input's
    // MaxWalkLevel (the command line wins); an unknown value or flag
    // is a clear error.
    let base = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );
    let dir = fresh_dir("cli_flags");
    std::fs::write(dir.join("input.json"), &base).unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .arg("--full-scan")
        .output()
        .unwrap();
    let stdout = assert_ok(&out, "--full-scan");
    assert!(stdout.contains("Max Walk Level       : FullScan"));

    // The = spelling, case insensitive, beats the input file's value.
    let with_grid = base.replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"MaxWalkLevel\": \"List\",",
    );
    let dir = fresh_dir("cli_flags_eq");
    std::fs::write(dir.join("input.json"), &with_grid).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .arg("--max-walk-level=grid")
        .output()
        .unwrap();
    let stdout = assert_ok(&out, "--max-walk-level=grid");
    assert!(stdout.contains("Max Walk Level       : Grid"));

    // An unknown level: a clear error, nothing runs.
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .arg("--max-walk-level=cells")
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("Error MaxWalkLevel !!!"));

    // An unknown flag: a clear error.
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .arg("--verbose")
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("Error Argument !!!"));
}

#[test]
fn the_description_is_printed_and_recorded() {
    // The optional Description: free text for the goal or material of
    // the run. It is printed as the first line of the report and
    // recorded as the `description` attribute of output.h5's `input`
    // group - and nothing else is done with it.
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    )
    .replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"Description\": \"liquid argon reference case\",",
    );
    let (dir, stdout) = run_case(
        "description",
        &input,
        &["results.csv", "coordnew.xyz", "output.h5"],
        false,
    );
    assert!(stdout.contains("Description          : liquid argon reference case"));
    let h5 = hdf5_pure::File::open(dir.join("output.h5")).unwrap();
    assert_eq!(
        h5.group("input").unwrap().attrs().unwrap()["description"],
        hdf5_pure::AttrValue::String("liquid argon reference case".into())
    );

    // Without a Description: no line, no attribute.
    let input = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );
    let (dir, stdout) = run_case("no_description", &input, &["results.csv"], false);
    assert!(
        !stdout.contains("Description          :"),
        "a run without a Description must not print the line"
    );
    let _ = dir;
}

#[test]
fn output_format_selects_csv_or_hdf5_with_the_same_numbers() {
    // The same seeded NVT run twice: OutputFormat CSV writes only the
    // .csv tables, HDF5 only output.h5 - and every HDF5 column holds
    // the numbers of the matching CSV column, up to the CSV rounding
    // (the CSV values are rounded to six decimals for reading, the
    // HDF5 datasets keep the exact f64s).
    let base = json(
        "NVT",
        LIQUID_N,
        &box_json(LIQUID_BOX, LIQUID_TEMP, r#", "ExternalPressure": 0.0"#),
        ARGON_LJ,
    );
    let with_format = |format: &str| {
        base.replace(
            "\"RandomSeed\": 42,",
            &format!(
                "\"RandomSeed\": 42,\n    \"OutputFormat\": \"{format}\",\n    \"WriteRadial\": true,"
            ),
        )
    };

    let (csv_dir, _) = run_case(
        "format_csv",
        &with_format("CSV"),
        &["results.csv", "radial.csv"],
        false,
    );
    assert!(
        !csv_dir.join("output.h5").exists(),
        "CSV must not write output.h5"
    );

    let (h5_dir, _) = run_case("format_hdf5", &with_format("hdf5"), &["output.h5"], false);
    for f in ["results.csv", "radial.csv"] {
        assert!(!h5_dir.join(f).exists(), "HDF5 must not write {f}");
    }

    let h5 = hdf5_pure::File::open(h5_dir.join("output.h5")).unwrap();
    for table in ["results", "radial"] {
        let text = std::fs::read_to_string(csv_dir.join(format!("{table}.csv"))).unwrap();
        let mut lines = text.lines();
        let names: Vec<&str> = lines.next().unwrap().split(',').collect();
        let rows: Vec<Vec<f64>> = lines
            .map(|l| l.split(',').map(|t| t.parse().unwrap()).collect())
            .collect();
        for (k, name) in names.iter().enumerate() {
            let column: Vec<f64> = rows.iter().map(|r| r[k]).collect();
            // The HDF5 datasets carry the CSV header names, and their
            // values agree with the CSV up to its six-decimal rounding
            // (half of the last decimal, absolute in the plain range
            // and relative in the scientific one).
            let dataset = h5.dataset(&format!("{table}/{name}")).unwrap();
            let exact = dataset.read_f64().unwrap();
            assert_eq!(exact.len(), column.len(), "{table}/{name}");
            for (csv, &h5_value) in column.iter().zip(&exact) {
                assert!(
                    (csv - h5_value).abs() <= 5.0e-7 * (1.0 + h5_value.abs()),
                    "{table}/{name}: {csv} vs the exact {h5_value}"
                );
            }
        }
    }
    // The cycle index is a proper integer: an i64 dataset whose values
    // are exactly the row numbers of results.csv.
    let cycle = h5.dataset("results/cycle").unwrap();
    assert_eq!(cycle.dtype().unwrap(), hdf5_pure::DType::I64);
    assert_eq!(
        cycle.read_i64().unwrap(),
        (1..=1000).collect::<Vec<i64>>(),
        "results/cycle must hold the cycle numbers 1..=1000"
    );

    // The units live in the `unit` attribute of the HDF5 datasets.
    for (path, unit) in [
        ("results/rho_A^-3", "A^-3"),
        ("results/energy_per_particle_K", "K"),
        ("results/pressure_Pa", "Pa"),
        ("radial/r_A", "A"),
    ] {
        let attrs = h5.dataset(path).unwrap().attrs().unwrap();
        assert_eq!(
            attrs["unit"],
            hdf5_pure::AttrValue::String(unit.into()),
            "{path}"
        );
    }
    assert!(
        !h5.dataset("results/cycle")
            .unwrap()
            .attrs()
            .unwrap()
            .contains_key("unit")
    );
}

#[test]
fn kick_examples_run_and_pass_the_end_checks() {
    // Both Kick examples (shortened): the run completes, the energy check
    // passes (run_case), the running coordination numbers of the final
    // state equal the full count, bonds have formed, and results.csv
    // carries the mean coordination per cycle.
    for (name, text) in [
        ("kick_morse", include_str!("../examples/kick-morse.json")),
        ("kick_wf", include_str!("../examples/kick-wf.json")),
    ] {
        let input = text
            .replace("\"NumberOfCycles\": 1000", "\"NumberOfCycles\": 200")
            .replace(
                "\"NumberOfInitializationCycles\": 100",
                "\"NumberOfInitializationCycles\": 50",
            )
            .replace(
                "\"InitializeFromScratch\": true,",
                "\"InitializeFromScratch\": true,\n  \"RandomSeed\": 5,",
            );
        let (dir, stdout) = run_case(name, &input, &["results.csv", "coordnew.xyz"], false);
        assert!(
            report_value(&stdout, "Coord. Max Diff") < 1e-9,
            "{name}: running coordination drifted"
        );
        let mean = report_value(&stdout, "Coordination Sim.");
        assert!(mean > 0.3 && mean < 1.2, "{name}: mean coordination {mean}");
        let results = std::fs::read_to_string(dir.join("results.csv")).unwrap();
        assert_eq!(
            results.lines().next().unwrap(),
            "cycle,rho_A^-3,energy_per_particle_K,pressure_Pa,coordination"
        );
    }
}
