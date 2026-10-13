use super::*;
use crate::potentials::ForceField;

/// A minimal NVT input.
const NVT: &str = r#"{
    "SimulationType": "MonteCarlo",
    "Ensemble": "NVT",
    "ExternalTemperature": 0.7,
    "NumberOfCycles": 1000,
    "NumberOfEquilibrationCycles": 100,
    "Systems": [
        { "BoxLengths": [8.0, 8.0, 8.0], "MaximumDisplacement": 0.5 }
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
fn a_minimal_input_takes_every_default() {
    let s = settings(NVT);
    let input = &s.input;
    assert_eq!(input.ensemble, EnsembleKind::Nvt);
    assert_eq!(input.random_seed, None);
    assert!(input.adjust_move_sizes() && input.initialize_from_scratch);
    assert_eq!(input.max_walk_level, WalkLevel::List);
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
    );
    assert_eq!(
        (
            input.restart_file.as_str(),
            input.output.final_coordinate_file.as_str()
        ),
        ("coordold.xyz", "coordnew.xyz")
    );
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
        r#"{ "Ensemble": "nvt", "Output": { "Format": "csv" }, "MaxWalkLevel": "full-scan", "SimulationType": "montecarlo" }"#,
    ));
    assert_eq!(s.input.output.format, OutputFormat::Csv);
    assert_eq!(s.input.max_walk_level, WalkLevel::FullScan);
    for bad in [
        r#"{ "Ensemble": "NVZ" }"#,
        r#"{ "Output": { "Format": "NetCDF" } }"#,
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
             "Systems": [ {}, { "BoxLengths": [9.0, 9.0, 9.0], "MaximumDisplacement": 0.5 } ] }"#,
    );
    let s = settings(&gibbs);
    assert_eq!(s.input.systems[1].box_lengths, [9.0; 3]);
    assert_eq!(s.input.gibbs_maximum_volume_change, 20.0);
    expect_error(
        &nvt_with(
            r#"{ "Ensemble": "Gibbs", "Systems": [ {}, { "BoxLengths": [9.0, 9.0, 9.0], "MaximumDisplacement": 0.5, "ExternalPressure": 1.0e5 } ] }"#,
        ),
        "Error ExternalPressure !!! Not an input of the Gibbs ensemble",
    );
    expect_error(
        NVT.replace("NVT", "Gibbs").as_str(),
        "Error Systems !!! The Gibbs ensemble needs 2 system(s)",
    );
}

#[test]
fn the_record_holds_only_the_settings_the_run_uses() {
    // A Gibbs run: the pressure and the volume change are not its
    // settings (even when the input sets them), its own moves stay.
    let gibbs = settings(include_str!("../../examples/gibbs.json"));
    let record: serde_json::Value = serde_json::from_str(&gibbs.input.record(1)).unwrap();
    assert_eq!(record["RandomSeed"], 1);
    assert_eq!(record["GibbsSwapProbability"], 1.0);
    for key in [
        "ExternalPressure",
        "VolumeChangeProbability",
        "MaximumVolumeChange",
    ] {
        for system in record["Systems"].as_array().unwrap() {
            assert!(system.get(key).is_none(), "{key} is unused in Gibbs");
        }
    }
    // An NVT run with Widom on and the trajectory off: the settings of
    // the switched-off samplers are gone, the applied defaults stay and
    // the record is a valid input.
    let s = settings(&nvt_with(
        r#"{ "Sampling": { "Widom": {} }, "RestartFile": "old.pdb",
             "Systems": [ { "ExternalPressure": 1.0e5 } ] }"#,
    ));
    let record: serde_json::Value = serde_json::from_str(&s.input.record(7)).unwrap();
    for key in ["RestartFile", "GibbsSwapProbability"] {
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
        (
            r#"{ "Output": { "FinalCoordinateFile": "coordnew.h5" } }"#,
            "is the HDF5 output of a run; only RestartFile reads one",
        ),
        (
            r#"{ "Output": { "Trajectory": { "File": "movie.h5" } } }"#,
            "is the HDF5 output of a run; only RestartFile reads one",
        ),
        (
            r#"{ "Systems": [ { "HybridMCProbability": 0.5 } ] }"#,
            "Error HybridMCTimeStep !!!",
        ),
        (
            r#"{ "Systems": [ { "HybridMCProbability": 0.5, "HybridMCTimeStep": 0.0 } ] }"#,
            "Error HybridMCTimeStep !!! Must be positive",
        ),
        (
            r#"{ "Systems": [ { "HybridMCProbability": 0.5, "HybridMCTimeStep": 1.0 } ] }"#,
            "Error HybridMCMaximumSteps !!!",
        ),
        (
            r#"{ "Systems": [ { "HybridMCProbability": 0.5, "HybridMCTimeStep": 1.0, "HybridMCMaximumSteps": 0 } ] }"#,
            "Error HybridMCMaximumSteps !!! Must be at least 1",
        ),
        (
            r#"{ "Systems": [ { "HybridMCProbability": -0.5 } ] }"#,
            "Error HybridMCProbability !!!",
        ),
    ] {
        expect_error(&nvt_with(extra), needle);
    }
    // The restart file itself may be the output.h5 of a previous run.
    settings(&nvt_with(
        r#"{ "InitializeFromScratch": false, "RestartFile": "old.h5" }"#,
    ));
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
fn molecular_dynamics_runs_nve_and_needs_a_time_step() {
    let s = settings(MD);
    assert_eq!(s.input.ensemble, EnsembleKind::Nve);
    let md = s.input.molecular_dynamics.as_ref().unwrap();
    assert_eq!(
        (md.time_step, md.equilibration_dt(), md.neighbor_skin),
        (1.0, 1.0, crate::neighbors::MD_SKIN)
    );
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
            with(r#"{ "TimeStep": 1.0, "NeighborSkin": 0.0 }"#),
            "Error NeighborSkin !!!",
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
        &serde_json::json!({ "Systems": [ { "Nemd": { "Method": "eHEX", "HeatRate": 1.0 } } ] }),
    );
    expect_error(&nemd.to_string(), "Error Nemd !!! Needs the NVE ensemble");
}

#[test]
fn nemd_and_the_equilibration_thermostat_are_checked() {
    let md_with = |extra: &str| {
        let mut input: serde_json::Value = serde_json::from_str(MD).unwrap();
        merge(&mut input, &serde_json::from_str(extra).unwrap());
        input.to_string()
    };
    let mp = r#"{ "MolecularDynamics": { "EquilibrationThermostat": {} }, "Systems": [ { "Nemd": { "Method": "muller-plathe", "ExchangeFrequency": 20 } } ] }"#;
    let s = settings(&md_with(mp));
    let nemd = s.input.systems[0].nemd.as_ref().unwrap();
    assert_eq!(nemd.method, NemdMethod::MullerPlathe);
    assert_eq!(nemd.number_of_slabs, 20);
    assert_eq!(
        (
            s.input.production_thermostat(),
            s.input.equilibration_thermostat()
        ),
        (None, Some(100.0))
    );
    // The record keeps the thermostat with the time constant used.
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    assert_eq!(record["Systems"][0]["Nemd"]["Method"], "MullerPlathe");
    assert_eq!(
        record["MolecularDynamics"]["EquilibrationThermostat"]["TimeConstant"],
        100.0
    );
    let s = settings(&md_with(
        r#"{ "Systems": [ { "Nemd": { "Method": "ehex", "HeatRate": 0.5 } } ] }"#,
    ));
    assert_eq!(
        s.input.systems[0].nemd.as_ref().unwrap().method,
        NemdMethod::Ehex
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
            nvt_with(r#"{ "Systems": [ { "Nemd": { "Method": "eHEX", "HeatRate": 1.0 } } ] }"#),
            "Error Nemd !!! Needs molecular dynamics",
        ),
        (
            md_with(
                r#"{ "Ensemble": "NVT", "MolecularDynamics": { "EquilibrationThermostat": {} } }"#,
            ),
            "Error EquilibrationThermostat !!! Needs NVE molecular dynamics",
        ),
        (
            md_with(r#"{ "Systems": [ { "Nemd": { "Method": "MullerPlathe" } } ] }"#),
            "Error ExchangeFrequency !!! MullerPlathe needs",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "Method": "MullerPlathe", "ExchangeFrequency": 0 } } ] }"#,
            ),
            "Error ExchangeFrequency !!! Must be at least 1",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "Method": "MullerPlathe", "ExchangeFrequency": 5, "HeatRate": 1.0 } } ] }"#,
            ),
            "Error HeatRate !!! Only eHEX",
        ),
        (
            md_with(r#"{ "Systems": [ { "Nemd": { "Method": "eHEX" } } ] }"#),
            "Error HeatRate !!! eHEX needs",
        ),
        (
            md_with(r#"{ "Systems": [ { "Nemd": { "Method": "eHEX", "HeatRate": -1.0 } } ] }"#),
            "Error HeatRate !!! Must be positive",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "Method": "eHEX", "HeatRate": 1.0, "ExchangeFrequency": 5 } } ] }"#,
            ),
            "Error ExchangeFrequency !!! Only MullerPlathe",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "Method": "eHEX", "HeatRate": 1.0, "NumberOfSlabs": 7 } } ] }"#,
            ),
            "Error NumberOfSlabs !!!",
        ),
        (
            md_with(
                r#"{ "Systems": [ { "Nemd": { "Method": "eHEX", "HeatRate": 1.0, "NumberOfSlabs": 4 } } ] }"#,
            ),
            "Error NumberOfSlabs !!!",
        ),
    ] {
        expect_error(&text, needle);
    }
}

#[test]
fn the_record_holds_the_time_steps_of_md_and_the_moves_of_mc() {
    // Molecular dynamics: the time step is a setting of the run, the
    // trial moves are not (even when the input sets them).
    let mut with_moves = serde_json::from_str::<serde_json::Value>(MD).unwrap();
    merge(
        &mut with_moves,
        &serde_json::from_str::<serde_json::Value>(
            r#"{ "Systems": [ { "TranslationProbability": 2.0, "MaximumDisplacement": 1.0, "ExternalPressure": 1.0e5 } ] }"#,
        )
        .unwrap(),
    );
    let s = settings(&with_moves.to_string());
    let record: serde_json::Value = serde_json::from_str(&s.input.record(3)).unwrap();
    assert_eq!(record["RandomSeed"], 3);
    assert_eq!(record["MolecularDynamics"]["TimeStep"], 1.0);
    assert!(
        record["MolecularDynamics"]
            .get("EquilibrationTimeStep")
            .is_none(),
        "it defaults to TimeStep"
    );
    for key in ["MonteCarlo", "GibbsSwapProbability"] {
        assert!(
            record.get(key).is_none(),
            "{key} is unused in molecular dynamics"
        );
    }
    for key in [
        "TranslationProbability",
        "MaximumDisplacement",
        "ExternalPressure",
        "VolumeChangeProbability",
        "MaximumVolumeChange",
    ] {
        assert!(
            record["Systems"][0].get(key).is_none(),
            "{key} is unused in molecular dynamics"
        );
    }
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
    // MonteCarlo: its record keeps the maximum displacement.
    let record: serde_json::Value = serde_json::from_str(&settings(NVT).input.record(5)).unwrap();
    assert_eq!(record["Systems"][0]["MaximumDisplacement"], 0.5);
}

#[test]
fn the_hybrid_move_is_off_by_default_and_its_record_follows_its_weight() {
    // Off by default: the keys are not the run's settings, whatever the
    // input sets them to.
    let mut input: serde_json::Value = serde_json::from_str(NVT).unwrap();
    merge(
        &mut input,
        &serde_json::from_str::<serde_json::Value>(
            r#"{ "Systems": [ { "HybridMCTimeStep": 2.0, "HybridMCMaximumSteps": 5 } ] }"#,
        )
        .unwrap(),
    );
    let s = settings(&input.to_string());
    let record: serde_json::Value = serde_json::from_str(&s.input.record(1)).unwrap();
    for key in [
        "HybridMCProbability",
        "HybridMCTimeStep",
        "HybridMCMaximumSteps",
    ] {
        assert!(record["Systems"][0].get(key).is_none(), "{key} is unused");
    }
    // A positive weight makes them settings of the run.
    let hybrid = r#"{ "Systems": [ { "HybridMCProbability": 0.5, "HybridMCTimeStep": 2.0, "HybridMCMaximumSteps": 5 } ] }"#;
    let s = settings(&nvt_with(hybrid));
    let record: serde_json::Value = serde_json::from_str(&s.input.record(2)).unwrap();
    let system = &record["Systems"][0];
    assert_eq!(system["HybridMCProbability"], serde_json::json!(0.5));
    assert_eq!(system["HybridMCTimeStep"], serde_json::json!(2.0));
    assert_eq!(system["HybridMCMaximumSteps"], serde_json::json!(5));
    // The record is a valid input that reproduces the run.
    serde_json::from_value::<SimulationInput>(record)
        .unwrap()
        .into_settings()
        .unwrap();
    // A molecular dynamics run ignores the hybrid move like every move.
    let mut md: serde_json::Value = serde_json::from_str(MD).unwrap();
    merge(
        &mut md,
        &serde_json::from_str::<serde_json::Value>(hybrid).unwrap(),
    );
    let s = settings(&md.to_string());
    assert_eq!(s.input.systems[0].hybrid_mc_probability, 0.0);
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
        ("md-nve", include_str!("../../examples/md-nve.json")),
        ("md-nve-wf", include_str!("../../examples/md-nve-wf.json")),
        ("md-nvt", include_str!("../../examples/md-nvt.json")),
        (
            "hybrid-mixture",
            include_str!("../../examples/hybrid-mixture.json"),
        ),
        (
            "nemd-viscosity",
            include_str!("../../examples/nemd-viscosity.json"),
        ),
        (
            "nemd-tconductivity",
            include_str!("../../examples/nemd-tconductivity.json"),
        ),
        (
            "reaction-gibbs",
            include_str!("../../examples/reaction-gibbs.json"),
        ),
        (
            "cfc-gibbs-lj",
            include_str!("../../examples/cfc-gibbs-lj.json"),
        ),
        ("cfc-npt-lj", include_str!("../../examples/cfc-npt-lj.json")),
        (
            "npt-methane",
            include_str!("../../examples/npt-methane.json"),
        ),
        (
            "cfc-npt-lj-dense",
            include_str!("../../examples/cfc-npt-lj-dense.json"),
        ),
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

#[test]
fn kick_potentials_have_no_molecular_dynamics_and_no_hybrid_move() {
    // The KickMorse example: valid as MonteCarlo without the hybrid move,
    // rejected as molecular dynamics and with the hybrid move.
    let kick: serde_json::Value =
        serde_json::from_str(include_str!("../../examples/kick-morse.json")).unwrap();
    let with = |patch: serde_json::Value| {
        let mut input = kick.clone();
        for (key, value) in patch.as_object().unwrap() {
            input[key] = value.clone();
        }
        input.to_string()
    };
    settings(&kick.to_string());
    expect_error(
        &with(serde_json::json!({
            "SimulationType": "MolecularDynamics", "Ensemble": "NVE",
            "MolecularDynamics": { "TimeStep": 1.0 }
        })),
        "Error ForceField !!! Molecular dynamics needs forces",
    );
    let mut system = kick["Systems"][0].clone();
    system["HybridMCProbability"] = serde_json::json!(0.5);
    system["HybridMCTimeStep"] = serde_json::json!(1.0);
    system["HybridMCMaximumSteps"] = serde_json::json!(5);
    expect_error(
        &with(serde_json::json!({ "Systems": [system] })),
        "Error HybridMCProbability !!! The hybrid move needs forces",
    );
}

/// `NVT` with two components and the reaction 2 A <-> B.
const REACTIVE: &str = r#"{
    "ReactionProbability": 0.1,
    "Reactions": [ { "Stoichiometry": { "A": -2, "B": 1 } } ],
    "Components": [
        { "Name": "A", "CreateNumberOfMolecules": 20, "LnQ": 1.0 },
        { "Name": "B", "CreateNumberOfMolecules": 10, "LnQ": 3.0 }
    ]
}"#;

#[test]
fn reactions_are_built_in_component_order_and_checked() {
    let s = settings(&nvt_with(REACTIVE));
    let ens = crate::simulation::build_ensemble(&s, 1);
    assert_eq!(ens.ln_q, vec![1.0, 3.0]);
    assert_eq!(ens.reactions.len(), 1);
    assert_eq!(ens.reactions[0].stoichiometry, vec![-2, 1]);
    assert_eq!(ens.reactions[0].trial.weight, 0.1);
    let record = s.input.record(1);
    assert!(record.contains("ReactionProbability") && record.contains("Stoichiometry"));
    // Off: no reaction in the record.
    let off = settings(&nvt_with(&REACTIVE.replace("0.1", "0.0")));
    assert!(!off.input.record(1).contains("Reactions"));

    for (patch, needle) in [
        (
            r#"{ "Reactions": [ { "Stoichiometry": { "A": -2, "C": 1 } } ] }"#,
            "Error Stoichiometry !!! 'C' is no component",
        ),
        (
            r#"{ "Reactions": [ { "Stoichiometry": { "A": -2, "B": -1 } } ] }"#,
            "Error Stoichiometry !!! A reaction needs a reactant",
        ),
        (
            r#"{ "Components": [ {}, { "LnQ": null } ] }"#,
            "Error LnQ !!! 'B' takes part in a reaction",
        ),
        (
            r#"{ "ReactionProbability": -1.0 }"#,
            "Error ReactionProbability !!!",
        ),
    ] {
        let mut input: serde_json::Value = serde_json::from_str(&nvt_with(REACTIVE)).unwrap();
        merge(&mut input, &serde_json::from_str(patch).unwrap());
        // `null` drops the key (an absent LnQ).
        if let Some(c) = input["Components"][1].as_object_mut()
            && c.get("LnQ").is_some_and(serde_json::Value::is_null)
        {
            c.remove("LnQ");
        }
        // A replaced map keeps the keys of the original: rebuild it.
        if let Some(nu) = serde_json::from_str::<serde_json::Value>(patch).unwrap()["Reactions"][0]
            .get("Stoichiometry")
        {
            input["Reactions"][0]["Stoichiometry"] = nu.clone();
        }
        expect_error(&input.to_string(), needle);
    }
    expect_error(
        &nvt_with(r#"{ "InitialBox1Fraction": 0.9 }"#),
        "Error InitialBox1Fraction !!! Only the Gibbs ensemble",
    );
    expect_error(
        &nvt_with(r#"{ "ReactionProbability": 1.0 }"#),
        "Error Reactions !!! The reaction move needs at least one reaction",
    );
}

/// `NVT` with a CFC block of one NVT fractional group of `LJ`.
const CFC: &str = r#"{
    "CFC": { "LambdaProbability": 1.0, "HybridProbability": 1.0,
             "Fractionals": [ { "Type": "NVT", "Component": "LJ" } ] }
}"#;

#[test]
fn the_cfc_block_builds_its_groups_and_is_checked() {
    let s = settings(&nvt_with(CFC));
    let ens = crate::simulation::build_ensemble(&s, 1);
    assert_eq!(ens.fractionals.len(), 1);
    let f = &ens.fractionals[0];
    assert_eq!(
        (f.kind, f.box_, f.bins, f.lambda_move.max_step),
        (crate::moves::cfc::FractionalKind::Nvt(0), 0, 50, 0.1)
    );
    assert_eq!((ens.cfc.swap_switch, ens.cfc.change_switch), (0.3, 0.7));
    assert!(matches!(
        ens.cfc.wang_landau,
        crate::moves::cfc::WangLandauState::Learning(_)
    ));

    for (patch, needle) in [
        (
            r#"{ "CFC": { "Fractionals": [ { "Type": "Gibbs" } ] } }"#,
            "Error Type !!! A Gibbs fractional group in the NVT ensemble",
        ),
        (
            r#"{ "CFC": { "Fractionals": [ { "Component": "Xe" } ] } }"#,
            "Error Component !!! 'Xe' is no component",
        ),
        (
            r#"{ "CFC": { "Fractionals": [ { "Box": 2 } ] } }"#,
            "Error Box !!! Box 2 of a fractional group does not exist",
        ),
        (
            r#"{ "CFC": { "Fractionals": [ { "LambdaBins": 2 } ] } }"#,
            "Error LambdaBins !!! At least 3",
        ),
        (
            r#"{ "CFC": { "SwapSwitch": 0.8 } }"#,
            "Error SwapSwitch !!!",
        ),
        (
            r#"{ "CFC": { "WangLandauReduction": 0.5 } }"#,
            "Error WangLandauReduction !!! At least 1",
        ),
        (
            r#"{ "CFC": { "Fractionals": [ { "Type": "Reaction", "Component": null } ] } }"#,
            "Error Reaction !!! A Reaction group needs the number of one of Reactions",
        ),
        (
            r#"{ "Systems": [ { "HybridMCProbability": 1.0, "HybridMCTimeStep": 1.0, "HybridMCMaximumSteps": 5 } ] }"#,
            "Error HybridMCProbability !!! The hybrid move has no forces of fractional molecules",
        ),
        (
            r#"{ "Components": [ { "ForceField": { "Potential": "WangFrenkel" } } ] }"#,
            "Error CFC !!! Fractional molecules need the LennardJones potential",
        ),
    ] {
        let mut input: serde_json::Value = serde_json::from_str(&nvt_with(CFC)).unwrap();
        merge(&mut input, &serde_json::from_str(patch).unwrap());
        // `null` drops the key.
        if let Some(f) = input["CFC"]["Fractionals"][0].as_object_mut() {
            f.retain(|_, v| !v.is_null());
        }
        expect_error(&input.to_string(), needle);
    }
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
    assert!(
        settings(NVT).components[0]
            .force_field
            .kernel()
            .tail()
            .is_none()
    );
    expect_error(
        &nvt_with(
            r#"{ "TailCorrections": true, "Components": [ { "ForceField": { "Potential": "WangFrenkel" } } ] }"#,
        ),
        "Error TailCorrections !!! Only the LennardJones potential",
    );
    let mut md: serde_json::Value = serde_json::from_str(MD).unwrap();
    md["TailCorrections"] = serde_json::json!(true);
    expect_error(&md.to_string(), "Error TailCorrections !!! MonteCarlo only");
}
