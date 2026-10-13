//! The outputs: both formats, the stages, the block averages, the
//! switches, the trajectories and the final state.

use super::*;

/// Every output on, both formats.
fn all_outputs() -> Value {
    input(
        BASE,
        &json!({ "Output": { "EquilibrationSamples": { "Frequency": 5 }, "ProductionSamples": { "Frequency": 10 }, "Trajectory": { "Frequency": 25 } }, "Sampling": { "Averages": { "Frequency": 2 }, "Widom": { "Frequency": 3 }, "Radial": { "Frequency": 4 }, "RadialLong": { "Frequency": 5 } } }),
    )
}

#[test]
fn every_output_is_written_as_csv() {
    let all = all_outputs();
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
}

#[test]
fn output_h5_holds_the_tables_and_the_states() {
    let r = run("outputs_all_h5", &all_outputs());
    let rows = r.csv("samples.production.csv").1;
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
}

#[test]
fn the_recorded_input_holds_the_used_settings() {
    let r = run("outputs_recorded", &all_outputs());
    let recorded = r.recorded_input();
    assert_eq!(recorded["RandomSeed"], 42);
    assert_eq!(
        recorded["Components"][0]["ForceField"]["Parameters"]["Cutoff"],
        8.5
    );
    // Only the settings the run uses are recorded, none of the unused.
    let unused = ["RestartFile", "GibbsSwap"];
    assert!(unused.iter().all(|k| recorded.get(*k).is_none()));
    assert!(recorded["Sampling"].get("DensityHistogram").is_none());
    assert!(recorded["Systems"][0].get("ExternalPressure").is_none());
}

#[test]
fn each_stage_samples_on_its_own() {
    // An equilibration shorter than a frequency writes no table of that
    // sampler; each stage's radial table holds its own samples.
    let short = json!({ "Sampling": { "Widom": {}, "Radial": {}, "RadialLong": { "Frequency": 10 } },
        "NumberOfEquilibrationCycles": 5 });
    let r = run("samplers_short_equilibration", &input(BASE, &short));
    assert_eq!(r.csv("averages.production.csv").1[0][7], 108.0, "particles");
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
fn every_stage_prints_block_averages() {
    // Each stage counts its cycles from 0, the state it starts from: the
    // 20 equilibration cycles in blocks of 30 end in the partial block
    // at 20; the 100 production cycles have lines at 30, 60 and 90 and
    // the partial block at 100.
    let r = run(
        "block_averages",
        &input(BASE, &json!({ "Output": { "PrintFrequency": 30 } })),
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
    let exact = ::mc::units::amu_per_a3_to_kg_per_m3(108.0 * 39.948 / 17.6f64.powi(3));
    assert!((density / exact - 1.0).abs() < 1e-6);
}

#[test]
fn one_format_at_a_time_and_the_switches_off() {
    // One format at a time; the switches off.
    let csv = run(
        "outputs_csv",
        &input(BASE, &json!({ "Output": { "Format": "csv" } })),
    );
    assert!(
        csv.exists("samples.equilibration.csv")
            && csv.exists("samples.production.csv")
            && csv.exists("traject.xyz")
            && !csv.exists("output.h5")
    );
    let h5 = run(
        "outputs_h5",
        &input(BASE, &json!({ "Output": { "Format": "HDF5" } })),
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
            &json!({ "Output": { "EquilibrationSamples": null, "ProductionSamples": null, "Trajectory": null } }),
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
    let patch = |unwrapped| json!({ "Output": { "Format": "CSV", "Trajectory": { "Unwrapped": unwrapped } }, "Systems": [ { "Translation": { "MaximumDisplacement": 2.0 } } ] });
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
fn pdb_files_are_written_and_read() {
    let first = run(
        "pdb",
        &input(
            BASE,
            &json!({ "Output": { "Trajectory": { "File": "traject.pdb" }, "FinalCoordinateFile": "coordnew.pdb" } }),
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
    assert_eq!(second.report_row("particles")[0], 108.0);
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
            .unwrap()["particles"]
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
            &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "MolecularDynamics": { "TimeStep": 1.0 },
                "Systems": [ { "Translation": null } ] }),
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
