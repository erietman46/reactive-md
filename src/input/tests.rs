use super::*;
use crate::md::RigidBody;
use crate::potentials::{CoreTail, ForceField};

/// A minimal NVT input.
const NVT: &str = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "NVT",
    "ExternalTemperature": 0.7,
    "NumberOfCycles": 1000,
    "NumberOfEquilibrationCycles": 100,
    "Systems": [
        { "BoxLengths": [8.0, 8.0, 8.0], "Translation": { "MaximumDisplacement": 0.5 } }
    ],
    "Components": [
        { "Name": "LJ", "CreateNumberOfMolecules": 256 }
    ]
}"#;

/// `NVT` with the top-level keys of `extra` merged in (a JSON object).
fn with(base: &str, extra: &str) -> String {
    let mut input: serde_json::Value = serde_json::from_str(base).unwrap();
    let extra: serde_json::Value = serde_json::from_str(extra).unwrap();
    merge(&mut input, &extra);
    input.to_string()
}

fn nvt_with(extra: &str) -> String {
    with(NVT, extra)
}

fn md_with(extra: &str) -> String {
    with(MD, extra)
}

use crate::system::testing::merge;

fn settings(text: &str) -> Settings {
    serde_json::from_str::<SimulationInput>(text)
        .expect("valid JSON")
        .into_settings()
        .expect("valid input")
}

/// A minimal NVE molecular dynamics input.
const MD: &str = r#"{
    "SimulationType": "MolecularDynamics",
    "Ensemble": "NVE",
    "ExternalTemperature": 0.7,
    "NumberOfCycles": 1000,
    "NumberOfEquilibrationCycles": 100,
    "MolecularDynamics": { "TimeStep": 1.0 },
    "Systems": [
        { "BoxLengths": [8.0, 8.0, 8.0] }
    ],
    "Components": [
        { "Name": "LJ", "CreateNumberOfMolecules": 256 }
    ]
}"#;

#[track_caller]
fn expect_error(text: &str, needle: &str) {
    let err = serde_json::from_str::<SimulationInput>(text)
        .expect("valid JSON")
        .into_settings()
        .expect_err("validation must fail");
    assert!(err.contains(needle), "unexpected error: {err}");
}

#[test]
fn random_generator_names_parse_and_record() {
    for (text, kind) in [
        ("mt19937", RandomGenerator::Mt19937),
        ("MT19937-64", RandomGenerator::Mt19937_64),
        ("xoshiro256++", RandomGenerator::Xoshiro256PlusPlus),
        ("pcg64", RandomGenerator::Pcg64),
    ] {
        let s = settings(&nvt_with(&format!(r#"{{ "RandomGenerator": "{text}" }}"#)));
        assert_eq!(s.input.random_generator, kind);
        let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
        assert_eq!(record["RandomGenerator"], kind.name());
    }
    let err = serde_json::from_str::<SimulationInput>(&nvt_with(
        r#"{ "RandomGenerator": "xoshiro256+" }"#,
    ))
    .unwrap_err()
    .to_string();
    assert!(err.contains("unknown variant"), "unexpected error: {err}");
}

#[test]
fn a_minimal_input_takes_every_default() {
    let s = settings(NVT);
    let input = &s.input;
    assert_eq!(input.ensemble, EnsembleKind::Nvt);
    assert_eq!(input.random_seed, None);
    assert_eq!(input.random_generator, RandomGenerator::Mt19937);
    assert!(input.adjust_move_sizes() && input.restart_file.is_none());
    assert_eq!(input.neighbor_list.max_walk_level, WalkLevel::List);
    assert_eq!(input.neighbor_list.skin, None);
    assert_eq!(input.output.format, OutputFormat::Both);
    assert_eq!(input.sampling.averages.frequency, 1);
    assert_eq!(input.output.print_frequency, 10_000);
    assert!(
        input.output.equilibration_samples.is_none()
            && input.output.production_samples.is_none()
            && input.output.trajectory.is_none()
    );
    let sampling = &input.sampling;
    assert!(
        sampling.widom.is_none()
            && sampling.radial.is_none()
            && sampling.radial_long.is_none()
            && sampling.density_histogram.is_none()
            && sampling.diffusion.is_none()
            && sampling.viscosity.is_none()
    );
    assert_eq!(input.output.final_coordinate_file, "coordnew.xyz");
    // An empty block switches an output on with its defaults.
    let on = settings(&nvt_with(
        r#"{ "Output": { "ProductionSamples": {}, "Trajectory": {} } }"#,
    ));
    let trajectory = on.input.output.trajectory.as_ref().unwrap();
    assert_eq!(
        (
            trajectory.frequency,
            trajectory.file.as_str(),
            trajectory.unwrapped
        ),
        (1, "traject.xyz", true)
    );
    assert_eq!(on.input.output.production_samples.unwrap().frequency, 1);
    let sys = &input.systems[0];
    assert_eq!(
        (
            sys.translation.map(|t| t.probability),
            sys.regrow,
            sys.volume_change
        ),
        (Some(1.0), None, None)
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
        r#"{ "Ensemble": "nvt", "Output": { "Format": "csv" }, "NeighborList": { "MaxWalkLevel": "full-scan" }, "SimulationType": "montecarlo" }"#,
    ));
    assert_eq!(s.input.output.format, OutputFormat::Csv);
    assert_eq!(s.input.neighbor_list.max_walk_level, WalkLevel::FullScan);
    for bad in [
        r#"{ "Ensemble": "NVZ" }"#,
        r#"{ "NeighborList": { "MaxWalkLevel": "Cells" } }"#,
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
fn a_move_of_another_ensemble_is_an_error() {
    let volume =
        r#"{ "Systems": [ { "VolumeChange": { "Probability": 0.1, "MaximumChange": 10.0 } } ] }"#;
    let s = settings(&nvt_with(
        &volume.replace("{ \"Systems\"", "{ \"Ensemble\": \"NPT\", \"Systems\""),
    ));
    let v = s.input.systems[0].volume_change.unwrap();
    assert_eq!((v.probability, v.maximum_change), (0.1, 10.0));
    for (patch, needle) in [
        (volume, "Error VolumeChange !!! Only the NPT ensemble"),
        (
            r#"{ "GibbsVolumeChange": { "MaximumChange": 10.0 } }"#,
            "Error GibbsVolumeChange !!! Only the Gibbs ensemble",
        ),
        (
            r#"{ "GibbsSwap": {} }"#,
            "Error GibbsSwap !!! Only the Gibbs ensemble",
        ),
        (
            r#"{ "Systems": [ { "ExternalPressure": 1.0e5 } ] }"#,
            "Error ExternalPressure !!! Needs the VolumeChange of its box",
        ),
    ] {
        expect_error(&nvt_with(patch), needle);
    }
}

#[test]
fn gibbs_has_two_boxes_and_its_moves_at_the_top_level() {
    let gibbs = nvt_with(
        r#"{ "Ensemble": "Gibbs", "GibbsVolumeChange": { "Probability": 0.05, "MaximumChange": 20.0 }, "GibbsSwap": {},
             "Systems": [ {}, { "BoxLengths": [9.0, 9.0, 9.0], "Translation": { "MaximumDisplacement": 0.5 } } ] }"#,
    );
    let s = settings(&gibbs);
    assert_eq!(s.input.systems[1].box_lengths, [9.0; 3]);
    assert_eq!(s.input.gibbs_volume_change.unwrap().maximum_change, 20.0);
    assert_eq!(s.input.gibbs_swap.unwrap().probability, 1.0);
    expect_error(
        &nvt_with(
            r#"{ "Ensemble": "Gibbs", "Systems": [ {}, { "BoxLengths": [9.0, 9.0, 9.0], "Translation": { "MaximumDisplacement": 0.5 }, "ExternalPressure": 1.0e5 } ] }"#,
        ),
        "Error ExternalPressure !!! Needs the VolumeChange of its box",
    );
    expect_error(
        &gibbs.replace("20.0", "204.9"),
        "Error GibbsVolumeChange.MaximumChange !!! At most 40% of the smaller box volume 512 A^3",
    );
    expect_error(
        NVT.replace("NVT", "Gibbs").as_str(),
        "Error Systems !!! The Gibbs ensemble needs 2 system(s)",
    );
}

#[test]
fn the_record_holds_only_the_settings_the_run_uses() {
    // A Gibbs run: its moves are in the record, the pressure is not.
    let gibbs = settings(include_str!("../../examples/gibbs.json"));
    let record: serde_json::Value = serde_json::from_str(&gibbs.input.record(1)).unwrap();
    assert_eq!(record["RandomSeed"], 1);
    assert_eq!(record["GibbsSwap"]["Probability"], 1.0);
    for system in record["Systems"].as_array().unwrap() {
        assert!(system.get("ExternalPressure").is_none());
        assert!(system.get("VolumeChange").is_none());
    }
    // An NVT run with Widom on and the trajectory off: the settings of
    // the switched-off samplers are gone, the applied defaults stay and
    // the record is a valid input.
    let s = settings(&nvt_with(r#"{ "Sampling": { "Widom": {} } }"#));
    let record: serde_json::Value = serde_json::from_str(&s.input.record(7)).unwrap();
    for key in ["RestartFile", "GibbsSwap"] {
        assert!(record.get(key).is_none(), "{key} is unused");
    }
    assert!(record["Output"].get("Trajectory").is_none());
    assert_eq!(record["Sampling"]["Widom"]["Frequency"], 1);
    assert!(record["Sampling"].get("Radial").is_none());
    assert_eq!(record["Output"]["PrintFrequency"], 10_000);
    assert!(record["Systems"][0].get("ExternalPressure").is_none());
    assert_eq!(
        record["Components"][0]["ForceField"]["Parameters"]["Cutoff"],
        2.5
    );
    let again = serde_json::from_value::<SimulationInput>(record.clone())
        .unwrap()
        .into_settings()
        .unwrap();
    assert_eq!(again.input.random_seed, Some(7));
    assert_eq!(
        (
            again.input.sampling.widom.is_some(),
            again.input.output.trajectory.is_none()
        ),
        (true, true)
    );
}

// One row per checked key.
#[allow(clippy::too_many_lines)]
#[test]
fn every_check_names_its_key() {
    for (extra, needle) in [
        (r#"{ "NumberOfCycles": 50 }"#, "Error NumberOfCycles !!!"),
        (
            r#"{ "Sampling": { "Diffusion": {} } }"#,
            "Error Diffusion !!! Needs molecular dynamics",
        ),
        (
            r#"{ "Sampling": { "Diffusion": { "Frequency": 0 } } }"#,
            "Error Diffusion.Frequency !!!",
        ),
        (
            r#"{ "SimulationType": "MolecularDynamics", "MolecularDynamics": { "TimeStep": 1.0 }, "Sampling": { "Diffusion": { "OrderNBlocks": 0 } } }"#,
            "Error Diffusion.OrderNBlocks !!!",
        ),
        (
            r#"{ "SimulationType": "MolecularDynamics", "MolecularDynamics": { "TimeStep": 1.0 }, "Sampling": { "Diffusion": { "OrderNBlockElements": 1 } } }"#,
            "Error Diffusion.OrderNBlockElements !!!",
        ),
        (
            r#"{ "Sampling": { "Viscosity": {} } }"#,
            "Error Viscosity !!! Needs molecular dynamics",
        ),
        (
            r#"{ "Sampling": { "Viscosity": { "Frequency": 0 } } }"#,
            "Error Viscosity.Frequency !!!",
        ),
        (
            r#"{ "SimulationType": "MolecularDynamics", "MolecularDynamics": { "TimeStep": 1.0 }, "Sampling": { "Viscosity": { "OrderNBlocks": 0 } } }"#,
            "Error Viscosity.OrderNBlocks !!!",
        ),
        (
            r#"{ "SimulationType": "MolecularDynamics", "MolecularDynamics": { "TimeStep": 1.0 }, "Sampling": { "Viscosity": { "OrderNBlockElements": 1 } } }"#,
            "Error Viscosity.OrderNBlockElements !!!",
        ),
        (
            r#"{ "Sampling": { "ThermalConductivity": {} } }"#,
            "Error ThermalConductivity !!! Needs molecular dynamics",
        ),
        (
            r#"{ "SimulationType": "MolecularDynamics", "MolecularDynamics": { "TimeStep": 1.0 }, "Sampling": { "ThermalConductivity": { "OrderNBlockElements": 1 } } }"#,
            "Error ThermalConductivity.OrderNBlockElements !!!",
        ),
        (
            r#"{ "Sampling": { "VelocityAutocorrelation": {} } }"#,
            "Error VelocityAutocorrelation !!! Needs molecular dynamics",
        ),
        (
            r#"{ "Sampling": { "VelocityAutocorrelation": { "Frequency": 0 } } }"#,
            "Error VelocityAutocorrelation.Frequency !!!",
        ),
        (
            r#"{ "SimulationType": "MolecularDynamics", "MolecularDynamics": { "TimeStep": 1.0 }, "Sampling": { "VelocityAutocorrelation": { "MaxLag": 0 } } }"#,
            "Error VelocityAutocorrelation.MaxLag !!!",
        ),
        (
            r#"{ "SimulationType": "MolecularDynamics", "MolecularDynamics": { "TimeStep": 1.0 }, "Sampling": { "VelocityAutocorrelation": { "OriginInterval": 0 } } }"#,
            "Error VelocityAutocorrelation.OriginInterval !!!",
        ),
        (
            r#"{ "Output": { "EquilibrationSamples": { "Frequency": 0 } } }"#,
            "Error EquilibrationSamples.Frequency !!!",
        ),
        (
            r#"{ "Output": { "PrintFrequency": 0 } }"#,
            "Error PrintFrequency !!!",
        ),
        (
            r#"{ "Output": { "ProductionSamples": { "Frequency": 0 } } }"#,
            "Error ProductionSamples.Frequency !!!",
        ),
        (
            r#"{ "Output": { "Trajectory": { "Frequency": 0 } } }"#,
            "Error Trajectory.Frequency !!!",
        ),
        (
            r#"{ "Sampling": { "Averages": { "Frequency": 0 } } }"#,
            "Error Averages.Frequency !!!",
        ),
        (
            r#"{ "Sampling": { "Widom": { "Frequency": 0 } } }"#,
            "Error Widom.Frequency !!!",
        ),
        (
            r#"{ "Sampling": { "Radial": { "Frequency": 0 } } }"#,
            "Error Radial.Frequency !!!",
        ),
        (
            r#"{ "Sampling": { "RadialLong": { "Frequency": 0 } } }"#,
            "Error RadialLong.Frequency !!!",
        ),
        (
            r#"{ "Ensemble": "NPT", "Sampling": { "DensityHistogram": { "Frequency": 0 } } }"#,
            "Error DensityHistogram.Frequency !!!",
        ),
        (
            r#"{ "Ensemble": "NPT", "Sampling": { "RadialLong": {} } }"#,
            "Error RadialLong !!!",
        ),
        (
            r#"{ "Sampling": { "DensityHistogram": {} } }"#,
            "Error DensityHistogram !!!",
        ),
        (
            r#"{ "Sampling": { "Averages": { "Frequency": 1001 } } }"#,
            "Error Averages.Frequency !!! 1001 is more than the 1000 production cycles",
        ),
        (
            r#"{ "Sampling": { "Widom": { "Frequency": 1001 } } }"#,
            "Error Widom.Frequency !!! 1001 is more than the 1000",
        ),
        (
            r#"{ "Sampling": { "Radial": { "Frequency": 5000 } } }"#,
            "Error Radial.Frequency !!!",
        ),
        (
            r#"{ "Sampling": { "RadialLong": { "Frequency": 5000 } } }"#,
            "Error RadialLong.Frequency !!!",
        ),
        (
            r#"{ "Ensemble": "NPT", "Sampling": { "DensityHistogram": { "Frequency": 5000 } } }"#,
            "Error DensityHistogram.Frequency !!!",
        ),
        (
            r#"{ "Output": { "Trajectory": { "File": "movie.dcd" } } }"#,
            "Error Trajectory.File !!!",
        ),
        (r#"{ "RestartFile": "coordold" }"#, "Error RestartFile !!!"),
        (
            r#"{ "Systems": [ { "BoxLengths": [4.0, 4.0, 4.0] } ] }"#,
            "Error BoxLengths !!! The shortest edge 4",
        ),
        (
            r#"{ "Systems": [ { "BoxLengths": [8.0, 4.9, 30.0] } ] }"#,
            "Error BoxLengths !!! The shortest edge 4.9",
        ),
        (
            r#"{ "Systems": [ { "BoxLengths": [8.0, -8.0, 8.0] } ] }"#,
            "Error BoxLengths !!! The shortest edge -8",
        ),
        (
            r#"{ "ExternalTemperature": -0.7 }"#,
            "Error ExternalTemperature !!!",
        ),
        (
            r#"{ "Systems": [ { "Translation": { "MaximumDisplacement": 2.6 } } ] }"#,
            "Error Translation.MaximumDisplacement !!! At most the cut-off 2.5 A",
        ),
        (
            r#"{ "Ensemble": "NPT", "Systems": [ { "VolumeChange": { "MaximumChange": 204.9 } } ] }"#,
            "Error VolumeChange.MaximumChange !!! At most 40% of the box volume 512 A^3",
        ),
        (
            r#"{ "Systems": [ { "Translation": { "MaximumDisplacement": -0.5 } } ] }"#,
            "Error Translation.MaximumDisplacement !!!",
        ),
        (
            r#"{ "Output": { "FinalCoordinateFile": "final.pdb" }, "Components": [ { "Name": "Argon" } ] }"#,
            "Error Name !!! 'Argon' has more than the 4 characters of a PDB atom name (FinalCoordinateFile 'final.pdb')",
        ),
        (
            r#"{ "Systems": [ { "Translation": { "MaximumDisplacement": 0.0 } } ] }"#,
            "Error Translation.MaximumDisplacement !!! Must be positive",
        ),
        (
            r#"{ "Systems": [ { "Translation": { "Probability": 0.0 } } ] }"#,
            "Error Moves !!!",
        ),
        (
            r#"{ "Systems": [ { "Translation": null } ] }"#,
            "Error Moves !!!",
        ),
        (r#"{ "Components": [ { "Name": " " } ] }"#, "Error Name !!!"),
        (
            r#"{ "Output": { "Trajectory": { "File": "coordnew.xyz" } } }"#,
            "Error Trajectory.File !!! 'coordnew.xyz' is also the FinalCoordinateFile",
        ),
        (
            r#"{ "Components": [ { "Name": "Xe+" } ] }"#,
            "Error Name !!! 'Xe+' may hold only letters, digits, _ and -",
        ),
        (
            r#"{ "Components": [ { "CreateNumberOfMolecules": 0 } ] }"#,
            "Error CreateNumberOfMolecules !!! Every box needs at least 2 particles",
        ),
        (
            r#"{ "Components": [ { "CreateNumberOfMolecules": 1 } ] }"#,
            "Error CreateNumberOfMolecules !!! Every box needs at least 2 particles",
        ),
        (
            r#"{ "Ensemble": "Gibbs", "Systems": [ { "BoxLengths": [8.0, 8.0, 8.0], "Translation": { "MaximumDisplacement": 0.5 } }, { "BoxLengths": [8.0, 8.0, 8.0], "Translation": { "MaximumDisplacement": 0.5 } } ], "Components": [ { "CreateNumberOfMolecules": 3 } ] }"#,
            "Error CreateNumberOfMolecules !!! Every box needs at least 2 particles",
        ),
        (
            r#"{ "Ensemble": "Gibbs", "InitialBox1Fraction": 0.99, "Systems": [ { "BoxLengths": [8.0, 8.0, 8.0], "Translation": { "MaximumDisplacement": 0.5 } }, { "BoxLengths": [8.0, 8.0, 8.0], "Translation": { "MaximumDisplacement": 0.5 } } ], "Components": [ { "CreateNumberOfMolecules": 20 } ] }"#,
            "Error CreateNumberOfMolecules !!! Every box needs at least 2 particles",
        ),
        (
            r#"{ "Output": { "FinalCoordinateFile": "coordnew.h5" } }"#,
            "is the HDF5 output of a run; only RestartFile reads one",
        ),
        (
            r#"{ "Output": { "Trajectory": { "File": "movie.h5" } } }"#,
            "is the HDF5 output of a run; only RestartFile reads one",
        ),
    ] {
        expect_error(&nvt_with(extra), needle);
    }
    // The restart file itself may be the output.h5 of a previous run.
    settings(&nvt_with(r#"{ "RestartFile": "old.h5" }"#));
    // A restart takes its boxes from the file: the volume caps are the
    // run's to check against them, not against BoxLengths.
    settings(&nvt_with(
        r#"{ "Ensemble": "NPT", "RestartFile": "old.h5", "Systems": [ { "VolumeChange": { "MaximumChange": 300.0 } } ] }"#,
    ));
    // NPT changes the volume: its VolumeChange is required.
    expect_error(
        &nvt_with(r#"{ "Ensemble": "NPT" }"#),
        "Error VolumeChange !!! The NPT ensemble needs the VolumeChange of every box",
    );
    // A displacement of exactly the cut-off and a volume change of
    // exactly 40% of the box are allowed.
    settings(&nvt_with(
        r#"{ "Ensemble": "NPT", "Systems": [ { "Translation": { "MaximumDisplacement": 2.5 }, "VolumeChange": { "MaximumChange": 204.8 } } ] }"#,
    ));
    // A block without its required step does not parse.
    let missing = NVT.replace(r#"{ "MaximumDisplacement": 0.5 }"#, "{}");
    assert!(
        serde_json::from_str::<SimulationInput>(&missing).is_err(),
        "{missing}"
    );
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
fn molecular_dynamics_runs_nve_and_needs_a_time_step() {
    let s = settings(MD);
    assert_eq!(s.input.ensemble, EnsembleKind::Nve);
    let md = s.input.molecular_dynamics.as_ref().unwrap();
    assert_eq!((md.time_step, md.equilibration_dt()), (1.0, 1.0));
    let block = r#""MolecularDynamics": { "TimeStep": 1.0 },"#;
    let with = |inner: &str| MD.replace(block, &format!(r#""MolecularDynamics": {inner},"#));
    for (text, needle) in [
        (MD.replace(block, ""), "Error MolecularDynamics !!!"),
        (
            with(r#"{ "TimeStep": -1.0 }"#),
            "Error TimeStep !!! Must be positive",
        ),
        (
            with(r#"{ "TimeStep": 1.0, "EquilibrationTimeStep": 0.0 }"#),
            "Error EquilibrationTimeStep !!!",
        ),
        (
            MD.replace(
                block,
                &format!(r#"{block} "NeighborList": {{ "Skin": 0.0 }},"#),
            ),
            "Error NeighborList.Skin !!! Must be positive",
        ),
        (
            with(r#"{ "TimeStep": 1.0, "EquilibrationThermostat": { "TimeConstant": 0.0 } }"#),
            "Error EquilibrationThermostat.TimeConstant !!!",
        ),
        (
            with(r#"{ "TimeStep": 1.0, "Thermostat": {} }"#),
            "Error Thermostat !!! Only NVT runs the thermostat",
        ),
        (
            MD.replace(
                block,
                r#""MonteCarlo": {}, "MolecularDynamics": { "TimeStep": 1.0 },"#,
            ),
            "Error MonteCarlo !!! Only a MonteCarlo run",
        ),
        (
            MD.replace("NVE", "npt"),
            "Molecular dynamics has no NPT ensemble",
        ),
        (MD.replace("NVE", "Gibbs"), "Error Ensemble !!!"),
        (
            MD.replace(
                r#""SimulationType": "MolecularDynamics""#,
                r#""SimulationType": "MonteCarlo""#,
            ),
            "Error Ensemble !!! MonteCarlo has no NVE",
        ),
        (
            nvt_with(r#"{ "MolecularDynamics": { "TimeStep": 2.0 } }"#),
            "Error MolecularDynamics !!! Only a molecular dynamics run",
        ),
    ] {
        expect_error(&text, needle);
    }
}

#[test]
fn molecular_dynamics_nvt_runs_the_svr_thermostat() {
    // NVT: the time constant defaults to 100 time steps and is recorded.
    let nvt = MD.replace("NVE", "NVT");
    let s = settings(&nvt);
    assert_eq!(s.input.ensemble, EnsembleKind::Nvt);
    assert_eq!(s.input.production_thermostat(), Some(100.0));
    assert_eq!(s.input.equilibration_thermostat(), Some(100.0));
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    assert_eq!(
        record["MolecularDynamics"]["Thermostat"]["TimeConstant"],
        100.0
    );
    let s = settings(&nvt.replace(
        r#"{ "TimeStep": 1.0 }"#,
        r#"{ "TimeStep": 1.0, "Thermostat": { "TimeConstant": 50.0 } }"#,
    ));
    assert_eq!(s.input.production_thermostat(), Some(50.0));
    // NVE runs no thermostat.
    let s = settings(MD);
    assert_eq!(
        (
            s.input.production_thermostat(),
            s.input.equilibration_thermostat()
        ),
        (None, None)
    );
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    assert!(record["MolecularDynamics"].get("Thermostat").is_none());
    // NEMD needs NVE.
    let mut nemd: serde_json::Value = serde_json::from_str(&nvt).unwrap();
    merge(
        &mut nemd,
        &serde_json::json!({ "Systems": [ { "Nemd": { "eHEX": { "HeatRate": 1.0 } } } ] }),
    );
    expect_error(&nemd.to_string(), "Error Nemd !!! Needs the NVE ensemble");
}

#[test]
fn widom_needs_the_fixed_temperature_of_monte_carlo_or_nvt() {
    let widom = r#"{ "Sampling": { "Widom": {} } }"#;
    expect_error(&md_with(widom), "Error Widom !!! Needs a fixed temperature");
    expect_error(
        &md_with(
            r#"{ "Sampling": { "Widom": {} }, "Systems": [ { "Nemd": { "eHEX": { "HeatRate": 1.0 } } } ] }"#,
        ),
        "Error Widom !!! Needs a fixed temperature",
    );
    settings(&md_with(widom).replace("NVE", "NVT"));
    settings(&nvt_with(widom));
}

#[test]
fn ehex_is_the_paper_version_and_ehex_a_the_lammps_one() {
    for (key, symmetric) in [("eHEX", true), ("eHEX/a", false)] {
        let s = settings(&md_with(&format!(
            r#"{{ "Systems": [ {{ "Nemd": {{ "{key}": {{ "HeatRate": 0.7 }} }} }} ] }}"#
        )));
        assert_eq!(
            s.input.systems[0].nemd.as_ref().unwrap().drive(),
            crate::sampling::nemd::NemdDrive::Ehex {
                heat_rate: 0.7,
                symmetric
            }
        );
        let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
        assert_eq!(record["Systems"][0]["Nemd"][key]["HeatRate"], 0.7);
    }
}

#[test]
#[allow(clippy::too_many_lines)]
fn nemd_and_the_equilibration_thermostat_are_checked() {
    let mp = r#"{ "MolecularDynamics": { "EquilibrationThermostat": {} }, "Systems": [ { "Nemd": { "MullerPlathe": { "ExchangeFrequency": 20 } } } ] }"#;
    let s = settings(&md_with(mp));
    let nemd = s.input.systems[0].nemd.as_ref().unwrap();
    assert_eq!(
        nemd.drive(),
        crate::sampling::nemd::NemdDrive::MullerPlathe {
            exchange_frequency: 20,
            component: 0,
            correct: false,
            placement: super::SwapPlacement::End
        }
    );
    assert_eq!(nemd.number_of_slabs, 20);
    assert_eq!(nemd.profile_frequency, 1);
    // The defaults: the gradient along z, Muller-Plathe moves x momentum.
    assert_eq!(nemd.gradient_axis, super::Axis::Z);
    assert_eq!(
        nemd.muller_plathe.unwrap().momentum_component,
        super::Axis::X
    );
    // The thermal Müller-Plathe, its correction off unless asked for.
    let thermal = settings(&md_with(&mp.replace(
        r#""MullerPlathe": { "ExchangeFrequency": 20 }"#,
        r#""MullerPlatheThermal": { "ExchangeFrequency": 7 }"#,
    )));
    assert_eq!(
        thermal.input.systems[0].nemd.as_ref().unwrap().drive(),
        crate::sampling::nemd::NemdDrive::MullerPlatheThermal {
            exchange_frequency: 7,
            correct: false,
            placement: super::SwapPlacement::End
        }
    );
    // The swap placement: at the end unless asked for.
    let staggered = settings(&md_with(&mp.replace(
        r#""ExchangeFrequency": 20"#,
        r#""ExchangeFrequency": 20, "SwapPlacement": "staggered""#,
    )));
    assert!(matches!(
        staggered.input.systems[0].nemd.as_ref().unwrap().drive(),
        crate::sampling::nemd::NemdDrive::MullerPlathe {
            placement: super::SwapPlacement::Staggered,
            ..
        }
    ));
    // The shadow-energy correction is off unless asked for.
    let corrected = settings(&md_with(&mp.replace(
        r#""ExchangeFrequency": 20"#,
        r#""ExchangeFrequency": 20, "ShadowEnergyCorrection": true"#,
    )));
    assert!(matches!(
        corrected.input.systems[0].nemd.as_ref().unwrap().drive(),
        crate::sampling::nemd::NemdDrive::MullerPlathe { correct: true, .. }
    ));
    assert_eq!(
        (
            s.input.production_thermostat(),
            s.input.equilibration_thermostat()
        ),
        (None, Some(100.0))
    );
    // The record keeps the thermostat with the time constant used.
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    assert_eq!(
        record["Systems"][0]["Nemd"]["MullerPlathe"]["ExchangeFrequency"],
        20
    );
    assert_eq!(
        record["MolecularDynamics"]["EquilibrationThermostat"]["TimeConstant"],
        100.0
    );
    let s = settings(&md_with(
        r#"{ "Systems": [ { "Nemd": { "eHEX": { "HeatRate": 0.5 } } } ] }"#,
    ));
    assert_eq!(
        s.input.systems[0].nemd.as_ref().unwrap().drive(),
        crate::sampling::nemd::NemdDrive::Ehex {
            heat_rate: 0.5,
            symmetric: true
        }
    );
    let record: serde_json::Value = serde_json::from_str(&settings(MD).input.record(1)).unwrap();
    assert!(
        record["MolecularDynamics"]
            .get("EquilibrationThermostat")
            .is_none()
            && record["Systems"][0].get("Nemd").is_none()
    );
    for (text, needle) in [
        (
            nvt_with(r#"{ "Systems": [ { "Nemd": { "eHEX": { "HeatRate": 1.0 } } } ] }"#),
            "Error Nemd !!! Needs molecular dynamics",
        ),
        (
            md_with(
                r#"{ "Ensemble": "NVT", "MolecularDynamics": { "EquilibrationThermostat": {} } }"#,
            ),
            "Error EquilibrationThermostat !!! Needs NVE molecular dynamics",
        ),
        (
            md_with(r#"{ "Systems": [ { "Nemd": {} } ] }"#),
            "Error Nemd !!! Needs exactly one method block",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "MullerPlathe": { "ExchangeFrequency": 0 } } } ] }"#,
            ),
            "Error MullerPlathe.ExchangeFrequency !!! Must be at least 1",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "MullerPlathe": { "ExchangeFrequency": 5 }, "ProfileFrequency": 0 } } ] }"#,
            ),
            "Error Nemd.ProfileFrequency !!! Must be at least 1",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "MullerPlathe": { "ExchangeFrequency": 5 }, "ProfileFrequency": 1001 } } ] }"#,
            ),
            "Error Nemd.ProfileFrequency !!! 1001 is more than the 1000 production cycles",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "MullerPlathe": { "ExchangeFrequency": 2000 } } } ] }"#,
            ),
            "Error MullerPlathe.ExchangeFrequency !!! 2000 is more than the 1000 production cycles",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "MullerPlatheThermal": { "ExchangeFrequency": 1001 } } } ] }"#,
            ),
            "Error MullerPlatheThermal.ExchangeFrequency !!! 1001 is more than the 1000 production cycles",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "GradientAxis": "x", "MullerPlathe": { "ExchangeFrequency": 5, "MomentumComponent": "X" } } } ] }"#,
            ),
            "Error MullerPlathe.MomentumComponent !!! Must differ from Nemd.GradientAxis (x)",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "MullerPlathe": { "ExchangeFrequency": 5 }, "eHEX": { "HeatRate": 1.0 } } } ] }"#,
            ),
            "Error Nemd !!! Needs exactly one method block",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "eHEX": { "HeatRate": 1.0 }, "eHEX/a": { "HeatRate": 1.0 } } } ] }"#,
            ),
            "Error Nemd !!! Needs exactly one method block",
        ),
        (
            md_with(r#"{ "Systems": [ { "Nemd": { "eHEX": { "HeatRate": -1.0 } } } ] }"#),
            "Error eHEX.HeatRate !!! Must be positive",
        ),
        (
            md_with(r#"{ "Systems": [ { "Nemd": { "eHEX/a": { "HeatRate": 0.0 } } } ] }"#),
            "Error eHEX/a.HeatRate !!! Must be positive",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "eHEX": { "HeatRate": 1.0 }, "NumberOfSlabs": 7 } } ] }"#,
            ),
            "Error NumberOfSlabs !!!",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "eHEX": { "HeatRate": 1.0 }, "NumberOfSlabs": 4 } } ] }"#,
            ),
            "Error NumberOfSlabs !!!",
        ),
    ] {
        expect_error(&text, needle);
    }
}

#[test]
fn the_record_holds_the_time_steps_of_md_and_the_moves_of_mc() {
    // Molecular dynamics: the time step is a setting of the run; a
    // trial move is an error.
    let s = settings(MD);
    let record: serde_json::Value = serde_json::from_str(&s.input.record(3)).unwrap();
    assert_eq!(record["RandomSeed"], 3);
    assert_eq!(record["MolecularDynamics"]["TimeStep"], 1.0);
    assert!(
        record["MolecularDynamics"]
            .get("EquilibrationTimeStep")
            .is_none(),
        "it defaults to TimeStep"
    );
    assert!(record.get("MonteCarlo").is_none());
    assert!(record["Systems"][0].get("Translation").is_none());
    expect_error(
        &md_with(r#"{ "Systems": [ { "Translation": { "MaximumDisplacement": 1.0 } } ] }"#),
        "Error Translation !!! Molecular dynamics runs no trial moves",
    );
    // The record is a valid input that reproduces the run.
    let again = serde_json::from_value::<SimulationInput>(record)
        .unwrap()
        .into_settings()
        .unwrap();
    assert_eq!(
        (
            again.input.molecular_dynamics.unwrap().time_step,
            again.input.ensemble
        ),
        (1.0, EnsembleKind::Nve)
    );
    // MonteCarlo: its record keeps the translation.
    let record: serde_json::Value = serde_json::from_str(&settings(NVT).input.record(5)).unwrap();
    assert_eq!(
        record["Systems"][0]["Translation"]["MaximumDisplacement"],
        0.5
    );
}

#[test]
fn the_regrow_runs_when_its_block_is_present() {
    let ens = crate::simulation::build_ensemble(&settings(NVT), 1);
    assert_eq!(ens.systems[0].regrow.weight, 0.0);
    let regrow = r#"{ "Systems": [ { "Regrow": { "Probability": 0.25 } } ] }"#;
    let s = settings(&nvt_with(regrow));
    let ens = crate::simulation::build_ensemble(&s, 1);
    assert_eq!(ens.systems[0].regrow.weight, 0.25);
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    assert_eq!(
        record["Systems"][0]["Regrow"],
        serde_json::json!({ "Probability": 0.25 })
    );
    // The default weight is 1.
    let s = settings(&nvt_with(r#"{ "Systems": [ { "Regrow": {} } ] }"#));
    assert_eq!(
        crate::simulation::build_ensemble(&s, 1).systems[0]
            .regrow
            .weight,
        1.0
    );
    expect_error(
        &nvt_with(r#"{ "Systems": [ { "Regrow": { "Probability": -1.0 } } ] }"#),
        "Error Regrow.Probability !!! Must not be negative",
    );
    expect_error(
        &md_with(regrow),
        "Error Regrow !!! Molecular dynamics runs no trial moves",
    );
}

#[test]
fn the_hybrid_move_is_gone() {
    // HybridMC was removed: its block no longer parses.
    let hybrid = nvt_with(
        r#"{ "Systems": [ { "HybridMC": { "Probability": 0.5, "TimeStep": 2.0, "MaximumSteps": 5 } } ] }"#,
    );
    assert!(serde_json::from_str::<SimulationInput>(&hybrid).is_err());
}

#[test]
fn example_inputs_validate() {
    // Every input under examples/.
    fn inputs(dir: &std::path::Path, found: &mut Vec<std::path::PathBuf>) {
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                inputs(&path, found);
            } else if path.extension().is_some_and(|e| e == "json") {
                found.push(path);
            }
        }
    }
    let mut found = Vec::new();
    inputs(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("examples"),
        &mut found,
    );
    assert!(found.len() > 15, "{} examples", found.len());
    for path in found {
        let name = path.display();
        let text = std::fs::read_to_string(&path).unwrap();
        let input: SimulationInput =
            serde_json::from_str(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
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

#[test]
fn the_gibbs_box_share_is_checked() {
    // The Gibbs share of box 1 is a fraction, and only Gibbs has it.
    expect_error(
        &nvt_with(r#"{ "InitialBox1Fraction": 0.9 }"#),
        "Error InitialBox1Fraction !!! Only the Gibbs ensemble",
    );
    let mut gibbs: serde_json::Value =
        serde_json::from_str(include_str!("../../examples/gibbs.json")).unwrap();
    gibbs["InitialBox1Fraction"] = serde_json::json!(1.5);
    expect_error(
        &gibbs.to_string(),
        "Error InitialBox1Fraction !!! Must lie between 0 and 1",
    );
}

#[test]
fn tail_corrections_unshift_the_lennard_jones_pairs_and_are_checked() {
    let s = settings(&nvt_with(r#"{ "TailCorrections": true }"#));
    let ens = crate::simulation::build_ensemble(&s, 1);
    let pair = ens.systems[0].pair_potentials.pair(0, 0);
    assert!(pair.tail().is_some());
    assert_eq!(pair.virial_energy(6.24).1, {
        let x = (1.0f64 / 6.24).powi(3);
        4.0 * (x * x - x)
    });
    let plain = crate::simulation::build_ensemble(&settings(NVT), 1);
    assert!(plain.systems[0].pair_potentials.pair(0, 0).tail().is_none());
    expect_error(
        &nvt_with(
            r#"{ "TailCorrections": true, "Components": [ { "ForceField": { "Potential": "WangFrenkel" } } ] }"#,
        ),
        "Error TailCorrections !!! Only the LennardJones potential",
    );
    expect_error(
        &md_with(r#"{ "TailCorrections": true }"#),
        "Error TailCorrections !!! MonteCarlo only",
    );
}

#[test]
fn diffusion_is_refused_with_nemd() {
    let nemd = r#"{ "Systems": [ { "Nemd": { "MullerPlathe": { "ExchangeFrequency": 20 } } } ] }"#;
    settings(&md_with(nemd));
    expect_error(
        &with(&md_with(nemd), r#"{ "Sampling": { "Diffusion": {} } }"#),
        "Error Diffusion !!! Not with Nemd",
    );
}

#[test]
fn viscosity_needs_equilibrium_dynamics_of_pair_potentials() {
    // Point particles of a pair potential and patchy monomers take it,
    // with its defaults; NEMD does not.
    let viscosity = r#"{ "Sampling": { "Viscosity": {} } }"#;
    assert_eq!(
        settings(&md_with(viscosity)).input.sampling.viscosity,
        Some(OrderNInput {
            frequency: 1,
            order_n_blocks: 10,
            order_n_block_elements: 10
        })
    );
    settings(&monomer_with(MD, MONOMER, viscosity));
    let nemd = r#"{ "Systems": [ { "Nemd": { "MullerPlathe": { "ExchangeFrequency": 20 } } } ] }"#;
    expect_error(
        &with(&md_with(nemd), viscosity),
        "Error Viscosity !!! Not with Nemd",
    );
}

#[test]
fn the_transport_samplers_take_patchy_monomers() {
    // Self-diffusion, the velocity autocorrelation and the thermal
    // conductivity of the centres, with their defaults.
    let transport = r#"{ "Sampling": { "Diffusion": {}, "VelocityAutocorrelation": {}, "ThermalConductivity": {} } }"#;
    let sampling = settings(&monomer_with(MD, MONOMER, transport))
        .input
        .sampling;
    assert!(sampling.diffusion.is_some());
    assert_eq!(
        sampling.velocity_autocorrelation,
        Some(VelocityAutocorrelationInput {
            frequency: 1,
            max_lag: 1000,
            origin_interval: 10
        })
    );
    assert_eq!(
        sampling.thermal_conductivity,
        Some(OrderNInput {
            frequency: 1,
            order_n_blocks: 10,
            order_n_block_elements: 10
        })
    );
}

#[test]
fn thermal_conductivity_needs_equilibrium_dynamics_of_one_pair_potential() {
    // NEMD drives the heat current; a mixture needs the partial
    // enthalpies. The velocity
    // autocorrelation is refused with NEMD as well.
    let conductivity = r#"{ "Sampling": { "ThermalConductivity": {} } }"#;
    settings(&md_with(conductivity));
    let nemd = r#"{ "Systems": [ { "Nemd": { "MullerPlathe": { "ExchangeFrequency": 20 } } } ] }"#;
    expect_error(
        &with(&md_with(nemd), conductivity),
        "Error ThermalConductivity !!! Not with Nemd",
    );
    expect_error(
        &with(
            &md_with(nemd),
            r#"{ "Sampling": { "VelocityAutocorrelation": {} } }"#,
        ),
        "Error VelocityAutocorrelation !!! Not with Nemd",
    );
    let mut mixture: serde_json::Value =
        serde_json::from_str(include_str!("../../examples/nemd-tconductivity.json")).unwrap();
    mixture["Systems"][0] = serde_json::json!({ "BoxLengths": [30.0, 30.0, 90.0] });
    mixture["Sampling"] = serde_json::json!({ "ThermalConductivity": {} });
    expect_error(
        &mixture.to_string(),
        "Error ThermalConductivity !!! A single component only",
    );
}

/// The model monomer with the default moment of inertia, a uniform
/// sphere of diameter `Sigma`.
const MONOMER: &str = "{}";

/// The PatchyLJ model `w_1 = -3`, `Delta W = 7` in Angstrom and Kelvin
/// (`PatchyLj::model`): the bond criterion defaults to its PMF barrier
/// top, 0.8366 sigma.
const PATCHY_POTENTIAL: &str = r#"{ "Potential": "PatchyLJ", "PatchModel": "W1=-3,DW=7", "Parameters": {
    "Sigma": 3.727, "Epsilon": 262.17, "Cutoff": 9.3175 } }"#;

/// `base` with its component made a patchy monomer of 46.0055 amu with
/// `monomer` (a JSON object) and the [`PATCHY_POTENTIAL`] in a box of 20 A,
/// and the top-level keys of `extra` merged in.
fn monomer_with(base: &str, monomer: &str, extra: &str) -> String {
    let component = format!(
        r#"{{ "Systems": [ {{ "BoxLengths": [20.0, 20.0, 20.0] }} ],
            "Components": [ {{ "Mass": 46.0055, "Monomer": {monomer}, "ForceField": {PATCHY_POTENTIAL} }} ] }}"#
    );
    with(&with(base, &component), extra)
}

#[test]
fn patchy_monomers_take_the_mass_and_the_moment_of_inertia() {
    let s = settings(&monomer_with(MD, MONOMER, "{}"));
    let molecules = s.molecules.expect("patchy monomers");
    assert!(s.components.is_empty(), "no point particles");
    let model = molecules.model;
    assert_eq!(molecules.name, "LJ");
    // The whole Mass on the one bead, and by default the moment of
    // inertia of a uniform sphere of diameter Sigma, 0.1 m sigma^2.
    assert_eq!(model.mass, 46.0055);
    let sphere = 0.1 * 46.0055 * 3.727 * 3.727;
    assert!((model.moment_of_inertia - sphere).abs() < 1e-12);
    assert!((sphere - 63.905).abs() < 1e-3);
    assert!((molecules.potential.bond_cutoff() - 0.8366 * 3.727).abs() < 1e-12);
    assert_eq!(molecules.potential.cutoff(), 9.3175);
    // The record fills in the default.
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    assert!(
        (record["Components"][0]["Monomer"]["MomentOfInertia"]
            .as_f64()
            .unwrap()
            - sphere)
            .abs()
            < 1e-12
    );
    // A given moment of inertia is taken as it is.
    let s = settings(&monomer_with(MD, r#"{ "MomentOfInertia": 25.0 }"#, "{}"));
    assert_eq!(s.molecules.unwrap().model.moment_of_inertia, 25.0);
    // Point particles have none.
    assert_eq!(settings(MD).molecules, None);
}

#[test]
fn core_and_dummy_monomers_put_the_centre_of_mass_half_way_to_the_dummy() {
    // "Sites": "CoreAndDummy": the Lennard-Jones centre on site A, the
    // dummy B at A + l n, both of mass m / 2, l = Sigma by default, so I
    // = m Sigma^2 / 4 and the centre of mass sits Sigma / 2 off the core.
    let s = settings(&monomer_with(MD, r#"{ "Sites": "CoreAndDummy" }"#, "{}"));
    let model = s.molecules.expect("patchy monomers").model;
    let inertia = 0.25 * 46.0055 * 3.727 * 3.727;
    assert!((model.moment_of_inertia - inertia).abs() < 1e-12 * inertia);
    assert!((model.core_offset - 0.5 * 3.727).abs() < 1e-12);
    // The record keeps the layout and the moment of inertia, and reads
    // back to the same monomer.
    let record = s.input.record(1);
    let value: serde_json::Value = serde_json::from_str(&record).unwrap();
    assert_eq!(value["Components"][0]["Monomer"]["Sites"], "CoreAndDummy");
    assert_eq!(settings(&record).molecules.unwrap().model, model);
    // A given site distance sets l, and the default layout is symmetric.
    let s = settings(&monomer_with(
        MD,
        r#"{ "Sites": "CoreAndDummy", "SiteDistance": 2.0 }"#,
        "{}",
    ));
    assert!((s.molecules.unwrap().model.core_offset - 1.0).abs() < 1e-12);
    let s = settings(&monomer_with(MD, MONOMER, "{}"));
    assert_eq!(s.molecules.unwrap().model.core_offset, 0.0);
}

#[test]
fn patchy_monomers_refuse_what_they_cannot_run_yet() {
    let nvt_md = MD.replace("NVE", "NVT");
    let not = "Error Monomer !!! Patchy monomers run NVT Monte Carlo or NVE and NVT molecular dynamics only, not";
    for (text, needle) in [
        (
            monomer_with(NVT, MONOMER, r#"{ "Systems": [ { "Regrow": {} } ] }"#),
            format!("{not} the Regrow move"),
        ),
        (
            monomer_with(
                NVT,
                MONOMER,
                r#"{ "Ensemble": "NPT", "Systems": [ { "VolumeChange": { "MaximumChange": 10.0 } } ] }"#,
            ),
            format!("{not} the NPT ensemble"),
        ),
        (
            monomer_with(
                NVT,
                MONOMER,
                r#"{ "Ensemble": "Gibbs", "Systems": [ {}, { "BoxLengths": [20.0, 20.0, 20.0] } ] }"#,
            ),
            format!("{not} the Gibbs ensemble"),
        ),
        (
            monomer_with(
                MD,
                MONOMER,
                r#"{ "Systems": [ { "Nemd": { "eHEX": { "HeatRate": 1.0 } } } ] }"#,
            ),
            format!("{not} Nemd"),
        ),
        (
            monomer_with(&nvt_md, MONOMER, r#"{ "Sampling": { "Widom": {} } }"#),
            format!("{not} Widom insertions"),
        ),
        (
            monomer_with(MD, MONOMER, r#"{ "Sampling": { "Radial": {} } }"#),
            format!("{not} the Radial samplers"),
        ),
        (
            monomer_with(MD, MONOMER, r#"{ "TailCorrections": true }"#),
            format!("{not} TailCorrections"),
        ),
        (
            monomer_with(MD, MONOMER, r#"{ "RestartFile": "coordold.pdb" }"#),
            format!("{not} a PDB RestartFile"),
        ),
        (
            monomer_with(NVT, MONOMER, r#"{ "RestartFile": "coordold.xyz" }"#),
            "Error RestartFile !!! Monte Carlo of patchy monomers restarts from an output.h5"
                .to_string(),
        ),
        (
            monomer_with(
                MD,
                MONOMER,
                r#"{ "Components": [ {}, { "Name": "Ar", "CreateNumberOfMolecules": 10 } ] }"#,
            ),
            "Error Monomer !!! Patchy monomers need a single component".to_string(),
        ),
        (
            monomer_with(MD, r#"{ "MomentOfInertia": 0.0 }"#, "{}"),
            "Error Monomer.MomentOfInertia !!! Must be positive".to_string(),
        ),
    ] {
        expect_error(&text, &needle);
    }
}

#[test]
fn patchy_monomers_integrate_as_two_sites_held_by_lincs() {
    // Integrator: Lincs with the default single correction; SiteDistance
    // l sets I = m l^2 / 4 (and MomentOfInertia the l of the sites).
    let lincs = r#"{ "MolecularDynamics": { "TimeStep": 0.5, "Integrator": "Lincs" } }"#;
    let s = settings(&monomer_with(MD, r#"{ "SiteDistance": 2.0 }"#, lincs));
    let md = s.input.molecular_dynamics.as_ref().unwrap();
    assert_eq!(md.rigid_body(), RigidBody::Lincs { iterations: 1 });
    let model = s.molecules.unwrap().model;
    assert!((model.moment_of_inertia - 0.25 * 46.0055 * 4.0).abs() < 1e-12);
    assert!((model.site_distance() - 2.0).abs() < 1e-12);
    let three = r#"{ "MolecularDynamics": { "TimeStep": 0.5, "Integrator": "Lincs", "LincsIterations": 3 } }"#;
    let s = settings(&monomer_with(MD, MONOMER, three));
    assert_eq!(
        s.input.molecular_dynamics.as_ref().unwrap().rigid_body(),
        RigidBody::Lincs { iterations: 3 }
    );
    // The rotor stays the default, and is not written to the record.
    let s = settings(&monomer_with(MD, MONOMER, "{}"));
    assert_eq!(
        s.input.molecular_dynamics.as_ref().unwrap().rigid_body(),
        RigidBody::Rotor
    );
    assert!(!s.input.record(1).contains("Integrator"));
    for (text, needle) in [
        (
            with(MD, lincs),
            "Error Integrator !!! Only patchy monomers have orientations to integrate",
        ),
        (
            monomer_with(
                MD,
                MONOMER,
                r#"{ "MolecularDynamics": { "TimeStep": 0.5, "LincsIterations": 2 } }"#,
            ),
            "Error LincsIterations !!! Needs Integrator: Lincs",
        ),
        (
            monomer_with(
                MD,
                r#"{ "SiteDistance": 2.0, "MomentOfInertia": 25.0 }"#,
                lincs,
            ),
            "Error Monomer.SiteDistance !!! Give MomentOfInertia or SiteDistance, not both",
        ),
        (
            monomer_with(MD, r#"{ "SiteDistance": -1.0 }"#, lincs),
            "Error Monomer.SiteDistance !!! Must be positive",
        ),
    ] {
        expect_error(&text, needle);
    }
}

#[test]
fn patchy_monomers_run_monte_carlo_with_their_moves() {
    let moves = r#"{ "Systems": [ { "Rotation": { "MaximumAngle": 0.3 },
        "Reorientation": { "Probability": 0.25 }, "AVBMC": { "InProbability": 0.5 } } ] }"#;
    let s = settings(&monomer_with(NVT, MONOMER, moves));
    assert!(s.molecules.is_some());
    let system = &s.input.systems[0];
    assert_eq!(system.translation.unwrap().maximum_displacement, 0.5);
    let rotation = system.rotation.unwrap();
    assert_eq!((rotation.probability, rotation.maximum_angle), (1.0, 0.3));
    assert_eq!(system.reorientation.unwrap().probability, 0.25);
    // The record names the bonded radius (R_c = 0.8366 sigma) and the
    // concentration the run uses.
    let avbmc = system.avbmc.unwrap();
    assert_eq!((avbmc.in_probability, avbmc.out_probability), (0.5, 1.0));
    assert!((avbmc.bonded_radius.unwrap() - 0.8366 * 3.727).abs() < 1e-12);
    assert_eq!(avbmc.concentration, Some(100.0));
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    assert_eq!(record["Systems"][0]["AVBMC"]["Concentration"], 100.0);
}

#[test]
fn the_moves_of_patchy_monomers_are_checked() {
    let mc =
        |system: &str| monomer_with(NVT, MONOMER, &format!(r#"{{ "Systems": [ {system} ] }}"#));
    for (text, needle) in [
        (
            with(
                NVT,
                r#"{ "Systems": [ { "Rotation": { "MaximumAngle": 0.3 } } ] }"#,
            ),
            "Error Rotation !!! Needs patchy monomers (Monomer)",
        ),
        (
            with(NVT, r#"{ "Systems": [ { "AVBMC": {} } ] }"#),
            "Error AVBMC !!! Needs patchy monomers (Monomer)",
        ),
        (
            monomer_with(MD, MONOMER, r#"{ "Systems": [ { "Reorientation": {} } ] }"#),
            "Error Reorientation !!! Molecular dynamics runs no trial moves",
        ),
        (
            mc(r#"{ "Rotation": { "MaximumAngle": 4.0 } }"#),
            "Error Rotation.MaximumAngle !!! At most pi",
        ),
        (
            mc(r#"{ "Rotation": { "MaximumAngle": 0.0 } }"#),
            "Error Rotation.MaximumAngle !!! Must be positive",
        ),
        (
            mc(r#"{ "AVBMC": { "OutProbability": -1.0 } }"#),
            "Error AVBMC.OutProbability !!! Must not be negative",
        ),
        (
            mc(r#"{ "AVBMC": { "BondedRadius": 0.0 } }"#),
            "Error AVBMC.BondedRadius !!! Must be positive",
        ),
        (
            mc(r#"{ "AVBMC": { "Concentration": -1.0 } }"#),
            "Error AVBMC.Concentration !!! Must not be negative",
        ),
        (
            mc(r#"{ "Translation": { "Probability": 0.0 } }"#),
            "Error Moves !!! No trial move has a positive probability",
        ),
    ] {
        expect_error(&text, needle);
    }
}

#[test]
fn patchy_monomers_need_a_valid_patchy_potential() {
    let patchy = |parameters: &str| {
        monomer_with(
            MD,
            MONOMER,
            &format!(r#"{{ "Components": [ {{ "ForceField": {parameters} }} ] }}"#),
        )
    };
    for (text, needle) in [
        (
            patchy(r#"{ "Potential": "LennardJones" }"#),
            "Error ForceField !!! Patchy monomers (Monomer) need the PatchyLJ potential, not LennardJones",
        ),
        (patchy(r#"{ "Parameters": { "Sigma": null } }"#), "Sigma"),
        (
            patchy(r#"{ "PatchModel": "W1=-3,DW=11" }"#),
            "No tabulated patchy model",
        ),
        (
            patchy(r#"{ "Parameters": { "Cutoff": 4.0 } }"#),
            "Error PatchyLJ !!! The cutoff 4 must lie beyond",
        ),
        (patchy(r#"{ "Parameters": { "Cutoff": 12.0 } }"#), "twice"),
    ] {
        expect_error(&text, needle);
    }
    // The tail is PatchyLJ's alone, and point particles cannot take the
    // PatchyLJ potential.
    expect_error(
        &md_with(
            r#"{ "Components": [ { "ForceField": { "Potential": "LennardJones", "Tail": "Shifted" } } ] }"#,
        ),
        "Tail",
    );
    expect_error(
        &with(
            MD,
            &format!(r#"{{ "Components": [ {{ "ForceField": {PATCHY_POTENTIAL} }} ] }}"#),
        ),
        "Error ForceField !!! PatchyLJ is the pair potential of patchy monomers: its component needs Monomer",
    );
    // The tail is recorded, its default filled in.
    let s = settings(&patchy(r#"{ "Tail": "Truncated" }"#));
    assert_eq!(s.molecules.unwrap().potential.tail(), CoreTail::Truncated);
    let record: serde_json::Value =
        serde_json::from_str(&settings(&patchy("{}")).input.record(1)).unwrap();
    assert_eq!(record["Components"][0]["ForceField"]["Tail"], "Shifted");
}

/// `base` with the `Clusters` sampler `clusters` (a JSON object, the
/// bond cut-off 0.7 sigma of the reduced Lennard-Jones fluid unless it
/// sets one).
fn with_clusters(base: &str, clusters: &str) -> String {
    let base = with(
        base,
        r#"{ "Sampling": { "Clusters": { "BondCutoff": 0.7 } } }"#,
    );
    with(
        &base,
        &format!(r#"{{ "Sampling": {{ "Clusters": {clusters} }} }}"#),
    )
}

#[test]
fn clusters_take_their_defaults() {
    let s = settings(&with_clusters(NVT, "{}"));
    let clusters = s.input.sampling.clusters.unwrap();
    assert_eq!(
        (clusters.max_cluster_size, clusters.bond_length_bins),
        (4, 100)
    );
    let c = clusters.cutoffs();
    assert_eq!((c.bond, c.dimer), (0.7, 0.7));
    assert!((c.monomer - 0.84).abs() < 1e-15);
    assert!(!clusters.time_correlations());
    // The default bond cut-off lies beyond the reduced pair cut-off 2.5.
    let default: ClustersInput = serde_json::from_str("{}").unwrap();
    assert_eq!(default.bond_cutoff, 3.20522);
    expect_error(
        &nvt_with(r#"{ "Sampling": { "Clusters": {} } }"#),
        "Error Clusters.BondCutoff !!! 3.20522 A lies beyond the largest pair cut-off 2.5 A",
    );
}

#[test]
fn clusters_are_checked() {
    for (clusters, needle) in [
        (r#"{ "BondCutoff": 0 }"#, "Error Clusters.BondCutoff !!!"),
        (
            r#"{ "MaxClusterSize": 2 }"#,
            "Error Clusters.MaxClusterSize !!! Must be at least 3",
        ),
        (
            r#"{ "BondLengthBins": 0 }"#,
            "Error Clusters.BondLengthBins !!!",
        ),
        (r#"{ "Frequency": 0 }"#, "Error Clusters.Frequency !!!"),
        (
            r#"{ "Lifetime": true }"#,
            "Error Clusters.Lifetime !!! Needs molecular dynamics",
        ),
        (
            r#"{ "FractionCorrelation": true }"#,
            "Error Clusters.FractionCorrelation !!! Needs molecular dynamics: a time correlation",
        ),
        (
            r#"{ "Diffusion": true }"#,
            "Error Clusters.Diffusion !!! Needs molecular dynamics",
        ),
        (
            r#"{ "ClusterSnapshots": 5 }"#,
            "Error Clusters.ClusterSnapshots !!! Needs PatchContacts",
        ),
        (
            r#"{ "PatchContacts": true }"#,
            "Error Clusters.PatchContacts !!! Needs patchy monomers (Monomer)",
        ),
        (
            r#"{ "BondEnergy": -1000.0 }"#,
            "Error Clusters.BondEnergy !!! Needs patchy monomers (Monomer)",
        ),
    ] {
        expect_error(&with_clusters(NVT, clusters), needle);
    }
    // A stable-state cut-off is only checked when a correlation uses it.
    settings(&with_clusters(MD, r#"{ "MonomerCutoff": 99 }"#));
    settings(&with_clusters(
        MD,
        r#"{ "Lifetime": true, "Diffusion": true, "FractionCorrelation": true }"#,
    ));
    for (clusters, needle) in [
        (
            r#"{ "Lifetime": true, "DimerCutoff": 1.0, "MonomerCutoff": 0.9 }"#,
            "Error Clusters.DimerCutoff !!! 1 A is not below the MonomerCutoff 0.9 A",
        ),
        (
            r#"{ "Diffusion": true, "MonomerCutoff": 3 }"#,
            "Error Clusters.MonomerCutoff !!! 3 A lies beyond the largest pair cut-off 2.5 A",
        ),
        (
            r#"{ "Lifetime": true, "DimerCutoff": 0 }"#,
            "Error Clusters.DimerCutoff !!! Must be positive",
        ),
        (
            r#"{ "FractionCorrelation": true, "OrderNBlockElements": 1 }"#,
            "Error Clusters.OrderNBlockElements !!!",
        ),
        (
            r#"{ "Lifetime": true, "Correlator": "Linear", "MaxLag": 0 }"#,
            "Error Clusters.MaxLag !!!",
        ),
    ] {
        expect_error(&with_clusters(MD, clusters), needle);
    }
    let nemd = r#"{ "Systems": [ { "Nemd": { "eHEX": { "HeatRate": 1.0 } } } ] }"#;
    expect_error(
        &with_clusters(&md_with(nemd), r#"{ "Diffusion": true }"#),
        "Error Clusters.Diffusion !!! Not with Nemd",
    );
    settings(&with_clusters(&md_with(nemd), r#"{ "Lifetime": true }"#));
}

#[test]
fn patchy_monomers_sample_clusters_within_the_reach_of_the_core_list() {
    let nvt_md = MD.replace("NVE", "NVT");
    let every_table = r#"{ "Sampling": { "Clusters":
        { "Lifetime": true, "Diffusion": true, "FractionCorrelation": true } } }"#;
    for base in [MD, &nvt_md] {
        let s = settings(&monomer_with(base, MONOMER, every_table));
        assert!(s.molecules.is_some());
        assert!(s.input.sampling.clusters.unwrap().time_correlations());
    }
    // The bonds are searched in the neighbor list of the cores, which
    // reaches the cut-off 9.3175 A of the PatchyLJ potential.
    for (clusters, needle) in [
        (
            r#"{ "BondCutoff": 9.5 }"#,
            "Error Clusters.BondCutoff !!! 9.5 A lies beyond the largest pair cut-off 9.3175 A",
        ),
        (
            r#"{ "Lifetime": true, "MonomerCutoff": 9.4 }"#,
            "Error Clusters.MonomerCutoff !!! 9.4 A lies beyond the largest pair cut-off 9.3175 A",
        ),
    ] {
        let sampling = format!(r#"{{ "Sampling": {{ "Clusters": {clusters} }} }}"#);
        expect_error(&monomer_with(MD, MONOMER, &sampling), needle);
    }
}

#[test]
fn the_rescale_at_production_is_for_patchy_monomers_with_an_equilibration() {
    let rescale = r#"{ "MolecularDynamics": { "RescaleAtProduction": true } }"#;
    let s = settings(&monomer_with(MD, MONOMER, rescale));
    assert!(s.input.md().rescale_at_production);
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    assert_eq!(
        record["MolecularDynamics"]["RescaleAtProduction"],
        serde_json::json!(true)
    );
    // Absent: off, and not recorded.
    let s = settings(&monomer_with(MD, MONOMER, "{}"));
    assert!(!s.input.md().rescale_at_production);
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    assert!(
        record["MolecularDynamics"]
            .get("RescaleAtProduction")
            .is_none()
    );
    expect_error(
        &with(MD, rescale),
        "Error RescaleAtProduction !!! Only patchy monomers",
    );
    expect_error(
        &monomer_with(
            MD,
            MONOMER,
            r#"{ "NumberOfEquilibrationCycles": 0, "MolecularDynamics": { "RescaleAtProduction": true } }"#,
        ),
        "Error RescaleAtProduction !!! It acts at the end of the equilibration",
    );
}
