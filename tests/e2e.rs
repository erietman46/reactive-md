//! End-to-end tests: run the `mc` binary on small JSON inputs for each
//! ensemble (NVT, NpT, muVT, Gibbs) and check that it completes and
//! produces the expected output files.

use std::path::Path;
use std::process::Command;

/// Read a written coordinate file and return (box length, particle count).
fn check_coordnew(path: &Path) -> (f64, usize) {
    let path_str = path.to_str().unwrap();
    let format = mc::coords::FileFormat::from_path(path_str)
        .unwrap_or_else(|| panic!("{path_str} must have a .xyz or .pdb extension"));
    let (box_len, positions) =
        mc::coords::read_box(path_str, format).expect("Coordnew must be readable");
    (box_len, positions.len())
}

/// A small JSON input built from the given overrides.
fn json(ensemble: &str, npart: usize, systems: &str, extra_component: &str) -> String {
    format!(
        r#"{{
    "SimulationType": "MonteCarlo",
    "Ensemble": "{ensemble}",
    "NumberOfCycles": 100,
    "NumberOfInitializationCycles": 10,
    "InitializeFromScratch": true,
    "Systems": [
{systems}
    ],
    "Components": [
        {{
            "Name": "LJ",
            "CreateNumberOfMolecules": {npart},
            "TranslationProbability": 1.0,
            "SwapProbability": 1.0,
            "MaximumDisplacement": 0.5{extra_component}
        }}
    ]
}}"#
    )
}

fn box_json(len: &str, temp: &str, extra: &str) -> String {
    format!(
        r#"        {{
            "Type": "Box",
            "BoxLengths": [{len}, {len}, {len}],
            "ExternalTemperature": {temp}{extra}
        }}"#
    )
}

fn run_case(name: &str, input: &str, expected_files: &[&str], use_default_filename: bool) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("mc_e2e_{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let path = if use_default_filename {
        dir.join("Input.json")
    } else {
        dir.join("input.json")
    };
    std::fs::write(&path, input).unwrap();

    let mut cmd = Command::new(env!("CARGO_BIN_EXE_mc"));
    cmd.current_dir(&dir);
    if !use_default_filename {
        cmd.arg(&path);
    }
    let start = std::time::Instant::now();
    let out = cmd.output().unwrap();
    let elapsed = start.elapsed();

    assert!(
        out.status.success(),
        "{name} failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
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

    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("The Simulation Is Running....."));
    assert!(stdout.contains("Iens"));
    // The final energy check reports the difference between the incremental
    // and the recomputed energy; with a correct port they are small.
    let diffs: Vec<f64> = stdout
        .lines()
        .filter(|l| l.starts_with("Diff"))
        .filter_map(|l| l.split(':').nth(1))
        .filter_map(|t| t.trim().split_whitespace().next())
        .filter_map(|t| t.parse().ok())
        .collect();
    assert!(!diffs.is_empty(), "{name}: no Diff lines in output");
    for d in diffs {
        assert!(d < 1e-6, "{name}: energy drift {d}");
    }
    println!("{name}: ok ({elapsed:.2?})");
    dir
}

#[test]
fn nvt_ensemble() {
    let input = json(
        "NVT",
        8,
        &box_json(
            "8.0",
            "0.7",
            r#",
            "ExternalPressure": 0.0,
            "VolumeChangeProbability": 0.03,
            "MaximumVolumeChange": 40.0"#,
        ),
        "",
    );
    // Also covers the default Input.json filename (no CLI argument).
    let dir = run_case(
        "nvt",
        &input,
        &["Traject.xyz", "Results", "Coordnew.xyz", "Radial"],
        true,
    );
    let (box_len, npart) = check_coordnew(&dir.join("Coordnew.xyz"));
    assert_eq!(npart, 8);
    assert_eq!(box_len, 8.0);
}

#[test]
fn npt_ensemble() {
    let input = json(
        "NPT",
        32,
        &box_json(
            "8.0",
            "0.7",
            r#",
            "ExternalPressure": 6.903245e5,
            "VolumeChangeProbability": 0.1,
            "MaximumVolumeChange": 5.0"#,
        ),
        "",
    );
    let dir = run_case(
        "npt",
        &input,
        &["Traject.xyz", "Results", "Coordnew.xyz", "Rho"],
        false,
    );
    let (box_len, npart) = check_coordnew(&dir.join("Coordnew.xyz"));
    assert_eq!(npart, 32);
    assert!(box_len > 5.0, "the box must stay larger than twice the cut-off");
}

#[test]
fn muvt_ensemble() {
    let input = json(
        "MuVT",
        0,
        &box_json(
            "8.0",
            "0.7",
            r#",
            "ExternalPressure": 1.380649e6,
            "VolumeChangeProbability": 0.03,
            "MaximumVolumeChange": 40.0"#,
        ),
        "",
    );
    let dir = run_case(
        "muvt",
        &input,
        &["Traject.xyz", "Results", "Coordnew.xyz"],
        false,
    );
    let (_, _npart) = check_coordnew(&dir.join("Coordnew.xyz"));
    // The muVT simulation must have inserted particles.
    let stdout = std::fs::read_to_string(dir.join("Results")).unwrap();
    let final_density: f64 = stdout
        .lines()
        .last()
        .unwrap()
        .split_whitespace()
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    assert!(final_density > 0.0, "particles must have been inserted");
}

#[test]
fn gibbs_ensemble() {    let volume = r#",
            "VolumeChangeProbability": 0.1,
            "MaximumVolumeChange": 10.0"#;
    let systems = format!(
        "{},\n{}",
        box_json("8.0", "0.7", volume),
        box_json("8.0", "0.7", volume)
    );
    let input = json("Gibbs", 64, &systems, "");
    let dir = run_case(
        "gibbs",
        &input,
        &["Traject.xyz", "Results", "Coordnew_1.xyz", "Coordnew_2.xyz", "Rho"],
        false,
    );
    let (_, n1) = check_coordnew(&dir.join("Coordnew_1.xyz"));
    let (_, n2) = check_coordnew(&dir.join("Coordnew_2.xyz"));
    assert_eq!(n1 + n2, 64, "the two boxes must hold all particles");
}

#[test]
fn wang_frenkel_potential() {
    // NVT with the Wang-Frenkel potential instead of Lennard-Jones.
    let input = json(
        "NVT",
        8,
        &box_json(
            "20.0",
            "300.0",
            r#",
            "ExternalPressure": 0.0"#,
        ),
        r#",
            "ForceField": {
                "Potential": "WangFrenkel",
                "Epsilon": 119.8,
                "Sigma": 3.405,
                "Cutoff": 6.0
            }"#,
    );
    let dir = run_case(
        "wangfrenkel",
        &input,
        &["Traject.xyz", "Results", "Coordnew.xyz", "Radial"],
        false,
    );
    let (_, npart) = check_coordnew(&dir.join("Coordnew.xyz"));
    assert_eq!(npart, 8);
}

#[test]
fn pdb_trajectory_and_final_state() {
    let input = json(
        "NVT",
        8,
        &box_json(
            "8.0",
            "0.7",
            r#",
            "ExternalPressure": 0.0,
            "VolumeChangeProbability": 0.03,
            "MaximumVolumeChange": 40.0"#,
        ),
        "",
    )
    .replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"TrajectoryFile\": \"Traject.pdb\",\n    \"FinalCoordinateFile\": \"Coordnew.pdb\",",
    );
    let dir = run_case(
        "pdb",
        &input,
        &["Traject.pdb", "Results", "Coordnew.pdb"],
        false,
    );
    let stdout = std::fs::read_to_string(dir.join("Traject.pdb")).unwrap();
    assert!(stdout.contains("CRYST1"), "missing CRYST1 box record");
    assert!(stdout.contains("MODEL"), "missing MODEL record");
    check_coordnew(&dir.join("Coordnew.pdb"));
}

#[test]
fn restart_from_pdb_into_xyz() {
    // First run: start from scratch, write the final state as PDB.
    let dir = std::env::temp_dir().join("mc_e2e_cross");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let first = json(
        "NVT",
        8,
        &box_json("8.0", "0.7", r#", "ExternalPressure": 0.0"#),
        "",
    )
    .replace(
        "\"InitializeFromScratch\": true,",
        "\"FinalCoordinateFile\": \"Coordnew.pdb\",\n    \"InitializeFromScratch\": true,",
    );
    std::fs::write(dir.join("Input.json"), &first).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "first run failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    check_coordnew(&dir.join("Coordnew.pdb"));

    // Second run: restart from that PDB file, write XYZ everywhere.
    std::fs::copy(dir.join("Coordnew.pdb"), dir.join("Coordold.pdb")).unwrap();
    let second = first
        .replace(
            "\"FinalCoordinateFile\": \"Coordnew.pdb\",",
            "\"RestartFile\": \"Coordold.pdb\",\n    \"FinalCoordinateFile\": \"Coordnew.xyz\",",
        )
        .replace("\"InitializeFromScratch\": true", "\"InitializeFromScratch\": false");
    std::fs::write(dir.join("Input.json"), &second).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "restart from PDB failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("Read Coordinates From Disk"));
    assert!(stdout.contains("Npbox 1              : 8"));
    let (_, npart) = check_coordnew(&dir.join("Coordnew.xyz"));
    assert_eq!(npart, 8);
}

#[test]
fn conflicting_format_tag_reports_a_clear_error() {
    let dir = std::env::temp_dir().join("mc_e2e_conflict");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let input = json(
        "NVT",
        8,
        &box_json("8.0", "0.7", r#", "ExternalPressure": 0.0"#),
        "",
    )
    .replace(
        "\"SimulationType\": \"MonteCarlo\",",
        "\"SimulationType\": \"MonteCarlo\",\n    \"TrajectoryFile\": \"Traject.xyz\",\n    \"TrajectoryFormat\": \"PDB\",",
    );
    std::fs::write(dir.join("input.json"), input).unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .arg("input.json")
        .output()
        .unwrap();
    assert!(!out.status.success(), "must fail on a conflicting format");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("has extension .xyz (XYZ) but TrajectoryFormat is set to PDB"),
        "unexpected error: {stderr}"
    );
}

#[test]
fn invalid_input_reports_the_validation_error() {
    let dir = std::env::temp_dir().join("mc_e2e_invalid");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    // 50 cycles is below the minimum of 100.
    let input = json("NVT", 8, &box_json("8.0", "0.7", ""), "")
        .replace("100,", "50,");
    std::fs::write(dir.join("input.json"), input).unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .arg("input.json")
        .output()
        .unwrap();
    assert!(!out.status.success(), "must fail on an invalid input");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Minimal 100 Cycles !!!"),
        "unexpected error: {stderr}"
    );
}

#[test]
fn restart_from_coordold() {
    // Run a short NVT simulation, then restart from its Coordnew.
    let dir = std::env::temp_dir().join("mc_e2e_restart");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let input = json(
        "NVT",
        8,
        &box_json("8.0", "0.7", r#", "ExternalPressure": 0.0"#),
        "",
    );
    std::fs::write(dir.join("Input.json"), &input).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(out.status.success(), "first run failed");

    std::fs::copy(dir.join("Coordnew.xyz"), dir.join("Coordold.xyz")).unwrap();
    let restart = input.replace("\"InitializeFromScratch\": true", "\"InitializeFromScratch\": false");
    std::fs::write(dir.join("Input.json"), restart).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "restart failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("Read Coordinates From Disk"));
    assert!(stdout.contains("Npbox 1              : 8"));
}

#[cfg(feature = "profiling")]
#[test]
fn flamegraph_of_a_full_run() {
    // The binary built with the `profiling` feature runs under the pprof
    // sampling profiler and writes flamegraph.svg when the run ends.
    let dir = std::env::temp_dir().join("mc_e2e_flamegraph");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let input = json(
        "NVT",
        8,
        &box_json("8.0", "0.7", r#", "ExternalPressure": 0.0"#),
        "",
    );
    std::fs::write(dir.join("Input.json"), &input).unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "the profiled run failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );

    let svg = dir.join("flamegraph.svg");
    assert!(svg.exists(), "the profiled run wrote no flamegraph.svg");
    let bytes = svg.metadata().unwrap().len();
    assert!(bytes > 1024, "flamegraph.svg is suspiciously small: {bytes} bytes");
    println!("flamegraph of a full run: {} ({bytes} bytes)", svg.display());
}
