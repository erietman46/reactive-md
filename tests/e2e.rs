//! End-to-end tests: run the `mc` binary on small JSON inputs for each
//! ensemble (NVT, NpT, muVT, Gibbs) and check that it completes and
//! produces the expected output files.

use std::process::Command;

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

fn run_case(name: &str, input: &str, expected_files: &[&str], use_default_filename: bool) {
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
    let out = cmd.output().unwrap();

    assert!(
        out.status.success(),
        "{name} failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );

    for f in expected_files {
        let path = dir.join(f);
        assert!(path.exists(), "{name}: missing output file {f}");
        assert!(path.metadata().unwrap().len() > 0, "{name}: {f} is empty");
    }

    // Coordnew must be readable back: box lengths, particle count and one
    // coordinate line per particle.
    let coordnew = std::fs::read_to_string(dir.join("Coordnew")).unwrap();
    let mut lines = coordnew.lines();
    let boxes: Vec<f64> = lines
        .next()
        .unwrap()
        .split_whitespace()
        .map(|t| t.parse().unwrap())
        .collect();
    assert_eq!(boxes.len(), 2);
    assert!(boxes[0] > 0.0 && boxes[1] > 0.0);
    let npart: usize = lines.next().unwrap().trim().parse().unwrap();
    let ncoords = lines.count();
    assert_eq!(ncoords, npart, "{name}: Coordnew particle count mismatch");

    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("The Simulation Is Running....."));
    assert!(stdout.contains("Iens"));
    // The final energy check reports the difference between the incremental
    // and the recomputed energy; with a correct port they are small.
    let diffs: Vec<f64> = stdout
        .lines()
        .filter(|l| l.starts_with("Diff"))
        .filter_map(|l| l.split(':').nth(1))
        .filter_map(|t| t.trim().parse().ok())
        .collect();
    assert!(!diffs.is_empty(), "{name}: no Diff lines in output");
    for d in diffs {
        assert!(d < 1e-6, "{name}: energy drift {d}");
    }
    println!("{name}: ok");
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
    run_case(
        "nvt",
        &input,
        &["Traject.xyz", "Results", "Coordnew", "Radial"],
        true,
    );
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
            "ExternalPressure": 0.05,
            "VolumeChangeProbability": 0.1,
            "MaximumVolumeChange": 5.0"#,
        ),
        "",
    );
    run_case(
        "npt",
        &input,
        &["Traject.xyz", "Results", "Coordnew", "Rho"],
        false,
    );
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
            "ExternalPressure": 0.1,
            "VolumeChangeProbability": 0.03,
            "MaximumVolumeChange": 40.0"#,
        ),
        "",
    );
    run_case("muvt", &input, &["Traject.xyz", "Results", "Coordnew"], false);
}

#[test]
fn gibbs_ensemble() {
    let volume = r#",
            "VolumeChangeProbability": 0.1,
            "MaximumVolumeChange": 10.0"#;
    let systems = format!(
        "{},\n{}",
        box_json("8.0", "0.7", volume),
        box_json("8.0", "0.7", volume)
    );
    let input = json("Gibbs", 64, &systems, "");
    run_case(
        "gibbs",
        &input,
        &["Traject.xyz", "Results", "Coordnew", "Rho"],
        false,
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

    std::fs::copy(dir.join("Coordnew"), dir.join("Coordold")).unwrap();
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
