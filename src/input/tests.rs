use super::*;
use crate::potentials::ForceField;

/// A minimal NVT input.
const NVT: &str = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "NVT",
    "NumberOfCycles": 1000,
    "NumberOfInitializationCycles": 100,
    "Systems": [
        { "BoxLengths": [8.0, 8.0, 8.0], "ExternalTemperature": 0.7, "MaximumDisplacement": 0.5 }
    ],
    "Components": [
        { "Name": "LJ", "CreateNumberOfMolecules": 256 }
    ]
}"#;

/// `NVT` with the top-level keys of `extra` merged in (a JSON object).
fn nvt_with(extra: &str) -> String {
    let mut input: serde_json::Value = serde_json::from_str(NVT).unwrap();
    let extra: serde_json::Value = serde_json::from_str(extra).unwrap();
    merge(&mut input, &extra);
    input.to_string()
}

/// Merge `patch` into `value`: objects key by key, arrays element by
/// element, everything else replaced.
fn merge(value: &mut serde_json::Value, patch: &serde_json::Value) {
    match (value, patch) {
        (serde_json::Value::Object(v), serde_json::Value::Object(p)) => {
            for (k, x) in p {
                merge(v.entry(k.clone()).or_insert(serde_json::Value::Null), x);
            }
        }
        (serde_json::Value::Array(v), serde_json::Value::Array(p)) => {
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

fn settings(text: &str) -> Settings {
    serde_json::from_str::<SimulationInput>(text)
        .expect("valid JSON")
        .into_settings()
        .expect("valid input")
}

#[track_caller]
fn expect_error(text: &str, needle: &str) {
    let err = serde_json::from_str::<SimulationInput>(text)
        .expect("valid JSON")
        .into_settings()
        .expect_err("validation must fail");
    assert!(err.contains(needle), "unexpected error: {err}");
}

#[test]
fn a_minimal_input_takes_every_default() {
    let s = settings(NVT);
    let input = &s.input;
    assert_eq!(input.ensemble, EnsembleKind::Nvt);
    assert_eq!(input.random_seed, None);
    assert!(input.adjust_move_sizes && input.initialize_from_scratch);
    assert_eq!(input.max_walk_level, WalkLevel::List);
    assert_eq!(input.output_format, OutputFormat::Both);
    assert_eq!(
        [
            input.equilibration_frequency,
            input.results_frequency,
            input.trajectory_frequency,
            input.averages_frequency,
            input.widom_frequency,
            input.radial_frequency,
            input.radial_long_frequency,
            input.density_histogram_frequency,
        ],
        [1; 8]
    );
    assert_eq!(input.print_frequency, 10_000);
    assert!(input.write_results && input.write_trajectory && input.unwrapped_trajectory);
    assert!(
        !(input.write_widom
            || input.write_radial
            || input.write_radial_long
            || input.write_density_histogram)
    );
    assert_eq!(
        (
            input.restart_file.as_str(),
            input.trajectory_file.as_str(),
            input.final_coordinate_file.as_str()
        ),
        ("coordold.xyz", "traject.xyz", "coordnew.xyz")
    );
    let sys = &input.systems[0];
    assert_eq!(
        (sys.translation_probability, sys.volume_change_probability),
        (1.0, 0.0)
    );
    let comp = &s.components[0];
    assert_eq!((comp.name.as_str(), comp.mass), ("LJ", 1.0));
    assert_eq!(comp.force_field, ForceField::default());
    // The recorded input holds the filled-in parameters.
    let p = input.components[0].force_field.parameters;
    assert_eq!(
        (p.epsilon, p.sigma, p.cutoff),
        (Some(1.0), Some(1.0), Some(2.5))
    );
}

#[test]
fn enum_values_ignore_case() {
    let s = settings(&nvt_with(
        r#"{ "Ensemble": "nvt", "OutputFormat": "csv", "MaxWalkLevel": "full-scan", "SimulationType": "montecarlo" }"#,
    ));
    assert_eq!(s.input.output_format, OutputFormat::Csv);
    assert_eq!(s.input.max_walk_level, WalkLevel::FullScan);
    for bad in [
        r#"{ "Ensemble": "NVZ" }"#,
        r#"{ "OutputFormat": "NetCDF" }"#,
        r#"{ "MaxWalkLevel": "Cells" }"#,
    ] {
        assert!(
            serde_json::from_str::<SimulationInput>(&nvt_with(bad)).is_err(),
            "{bad}"
        );
    }
}

#[test]
fn unknown_and_missing_keys_fail_when_the_file_is_read() {
    for extra in [
        r#"{ "Typo": 1 }"#,
        r#"{ "Systems": [ { "Type": "Box" } ] }"#,
        r#"{ "Components": [ { "Typo": 1 } ] }"#,
        r#"{ "RestartFormat": "PDB" }"#,
        r#"{ "Title": "x" }"#,
    ] {
        let err = serde_json::from_str::<SimulationInput>(&nvt_with(extra)).unwrap_err();
        assert!(err.to_string().contains("unknown field"), "{extra}: {err}");
    }
    let missing = NVT.replace(r#""NumberOfCycles": 1000,"#, "");
    assert!(serde_json::from_str::<SimulationInput>(&missing).is_err());
}

#[test]
fn the_moves_the_ensemble_does_not_run_are_switched_off() {
    let all = r#"{ "Systems": [ { "VolumeChangeProbability": 0.1 } ], "GibbsVolumeChangeProbability": 0.3, "GibbsSwapProbability": 0.4 }"#;
    let s = settings(&nvt_with(all));
    let sys = &s.input.systems[0];
    assert_eq!(sys.volume_change_probability, 0.0);
    assert_eq!(
        (
            s.input.gibbs_volume_change_probability,
            s.input.gibbs_swap_probability
        ),
        (0.0, 0.0)
    );
    let s = settings(&nvt_with(
        &all.replace("{ \"Systems\"", "{ \"Ensemble\": \"NPT\", \"Systems\""),
    ));
    assert_eq!(s.input.systems[0].volume_change_probability, 0.1);
}

#[test]
fn gibbs_has_two_boxes_and_its_moves_at_the_top_level() {
    let gibbs = nvt_with(
        r#"{ "Ensemble": "Gibbs", "GibbsVolumeChangeProbability": 0.05, "GibbsMaximumVolumeChange": 20.0, "GibbsSwapProbability": 1.0,
             "Systems": [ {}, { "BoxLengths": [9.0, 9.0, 9.0], "ExternalTemperature": 0.7, "MaximumDisplacement": 0.5 } ] }"#,
    );
    let s = settings(&gibbs);
    assert_eq!(s.input.systems[1].box_lengths, [9.0; 3]);
    assert_eq!(s.input.gibbs_maximum_volume_change, 20.0);
    expect_error(
        NVT.replace("NVT", "Gibbs").as_str(),
        "Error Systems !!! The Gibbs ensemble needs 2 system(s)",
    );
}

#[test]
fn every_check_names_its_key() {
    for (extra, needle) in [
        (r#"{ "NumberOfCycles": 50 }"#, "Error NumberOfCycles !!!"),
        (
            r#"{ "NumberOfInitializationCycles": 1001 }"#,
            "Error NumberOfInitializationCycles !!!",
        ),
        (
            r#"{ "EquilibrationFrequency": 0 }"#,
            "Error EquilibrationFrequency !!!",
        ),
        (r#"{ "PrintFrequency": 0 }"#, "Error PrintFrequency !!!"),
        (r#"{ "ResultsFrequency": 0 }"#, "Error ResultsFrequency !!!"),
        (
            r#"{ "TrajectoryFrequency": 0 }"#,
            "Error TrajectoryFrequency !!!",
        ),
        (
            r#"{ "AveragesFrequency": 0 }"#,
            "Error AveragesFrequency !!!",
        ),
        (r#"{ "WidomFrequency": 0 }"#, "Error WidomFrequency !!!"),
        (r#"{ "RadialFrequency": 0 }"#, "Error RadialFrequency !!!"),
        (
            r#"{ "RadialLongFrequency": 0 }"#,
            "Error RadialLongFrequency !!!",
        ),
        (
            r#"{ "DensityHistogramFrequency": 0 }"#,
            "Error DensityHistogramFrequency !!!",
        ),
        (
            r#"{ "Ensemble": "NPT", "WriteRadialLong": true }"#,
            "Error WriteRadialLong !!!",
        ),
        (
            r#"{ "WriteDensityHistogram": true }"#,
            "Error WriteDensityHistogram !!!",
        ),
        (
            r#"{ "TrajectoryFile": "movie.dcd" }"#,
            "Error TrajectoryFile !!!",
        ),
        (r#"{ "RestartFile": "coordold" }"#, "Error RestartFile !!!"),
        (
            r#"{ "Systems": [ { "BoxLengths": [8.0, 8.0, 9.0] } ] }"#,
            "Error BoxLengths !!! Only cubic",
        ),
        (
            r#"{ "Systems": [ { "BoxLengths": [4.0, 4.0, 4.0] } ] }"#,
            "Error BoxLengths !!! The box 4",
        ),
        (
            r#"{ "Systems": [ { "ExternalTemperature": -0.7 } ] }"#,
            "Error ExternalTemperature !!!",
        ),
        (
            r#"{ "Systems": [ { "MaximumDisplacement": 2.6 } ] }"#,
            "Error MaximumDisplacement !!! At most the cut-off 2.5 A",
        ),
        (
            r#"{ "Systems": [ { "MaximumVolumeChange": 204.9 } ] }"#,
            "Error MaximumVolumeChange !!! At most 40% of the box volume 512 A^3",
        ),
        (
            r#"{ "GibbsMaximumVolumeChange": 204.9 }"#,
            "Error GibbsMaximumVolumeChange !!! At most 40% of the smaller box volume 512 A^3",
        ),
        (
            r#"{ "Systems": [ { "MaximumDisplacement": -0.5 } ] }"#,
            "Error MaximumDisplacement !!!",
        ),
        (
            r#"{ "Systems": [ { "TranslationProbability": 0.0 } ] }"#,
            "Error Moves !!!",
        ),
        (r#"{ "Components": [ { "Name": " " } ] }"#, "Error Name !!!"),
        (
            r#"{ "Components": [ { "InitialDimerFraction": 0.5 } ] }"#,
            "Error InitialDimerFraction !!!",
        ),
    ] {
        expect_error(&nvt_with(extra), needle);
    }
    // A displacement of exactly the cut-off and volume changes of
    // exactly 40% of the box are allowed.
    settings(&nvt_with(
        r#"{ "Systems": [ { "MaximumDisplacement": 2.5, "MaximumVolumeChange": 204.8 } ], "GibbsMaximumVolumeChange": 204.8 }"#,
    ));
}

#[test]
fn mixtures_need_unique_names_and_one_potential() {
    let mixture = r#"{ "Components": [
        { "Name": "Ar", "CreateNumberOfMolecules": 8, "ForceField": { "Potential": "LennardJones", "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 3.0 } } },
        { "Name": "Xe", "CreateNumberOfMolecules": 1, "ForceField": { "Potential": "LennardJones", "Parameters": { "Epsilon": 229.0, "Sigma": 2.0, "Cutoff": 3.0 } } } ] }"#;
    let s = settings(&nvt_with(mixture));
    assert_eq!(s.components.len(), 2);
    assert_eq!(
        s.components[1].force_field,
        ForceField::lennard_jones(229.0, 2.0, 3.0)
    );
    expect_error(
        &nvt_with(&mixture.replace("\"Xe\"", "\"Ar\"")),
        "Error Name !!! 'Ar' is used twice",
    );
    expect_error(
        &nvt_with(&mixture.replace(
            r#""Potential": "LennardJones", "Parameters": { "Epsilon": 229.0"#,
            r#""Potential": "WangFrenkel", "Parameters": { "Epsilon": 229.0"#,
        )),
        "Error ForceField !!! All components need the same potential",
    );
}

#[test]
fn example_inputs_validate() {
    for (name, text) in [
        ("nvt", include_str!("../../examples/nvt.json")),
        ("npt", include_str!("../../examples/npt.json")),
        ("gibbs", include_str!("../../examples/gibbs.json")),
        ("mixture", include_str!("../../examples/mixture.json")),
        ("kick-morse", include_str!("../../examples/kick-morse.json")),
        ("kick-wf", include_str!("../../examples/kick-wf.json")),
    ] {
        let input: SimulationInput =
            serde_json::from_str(text).unwrap_or_else(|e| panic!("{name}: {e}"));
        input
            .into_settings()
            .unwrap_or_else(|e| panic!("{name}: {e}"));
    }
}

/// The committed schema matches the structs; regenerate it with
/// `cargo test write_input_schema -- --ignored`.
#[test]
fn committed_schema_is_current() {
    let committed = include_str!("../../input.schema.json");
    assert!(
        committed.replace("\r\n", "\n") == SimulationInput::schema(),
        "input.schema.json is stale: cargo test write_input_schema -- --ignored"
    );
}

#[test]
#[ignore = "writes input.schema.json"]
fn write_input_schema() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/input.schema.json");
    std::fs::write(path, SimulationInput::schema()).unwrap();
}
