//! Runs of rigid molecules (`Sites` with the `Anchor` potential): the
//! NO2 example in NVE and NVT, its files and its restart.

use super::*;

/// The NO2 example (256 molecules at rho* = 0.4) with `patch` merged in.
fn no2(patch: &Value) -> Value {
    example("md-nve-anchor-no2.json", patch)
}

/// The NVT run of the example over `cycles` production cycles of 1 fs
/// without equilibration (time constant 50 fs).
fn nvt(cycles: usize) -> Value {
    no2(&json!({ "Ensemble": "NVT", "RandomSeed": 5,
        "NumberOfCycles": cycles, "NumberOfEquilibrationCycles": 0,
        "MolecularDynamics": { "TimeStep": 1.0, "EquilibrationThermostat": null,
            "Thermostat": { "TimeConstant": 50.0 } },
        "Output": { "Trajectory": null, "ProductionSamples": { "Frequency": 1 } } }))
}

/// The sites of the final coordinates: per line the name and the
/// position.
fn final_sites(r: &Run) -> Vec<(String, [f64; 3])> {
    std::fs::read_to_string(r.dir.join("coordnew.xyz"))
        .unwrap()
        .lines()
        .skip(2)
        .map(|l| {
            let cells: Vec<&str> = l.split_whitespace().collect();
            let x: Vec<f64> = cells[1..4].iter().map(|x| x.parse().unwrap()).collect();
            (cells[0].to_string(), [x[0], x[1], x[2]])
        })
        .collect()
}

#[test]
fn rigid_molecules_run_nve_and_write_their_cores_and_patches() {
    let r = run(
        "molecules_nve",
        &no2(
            &json!({ "NumberOfCycles": 200, "NumberOfEquilibrationCycles": 100,
            "RandomSeed": 3, "Output": { "Trajectory": { "Frequency": 100 } } }),
        ),
    );
    // The NVE production conserves the energy; the thermostat of the
    // equilibration removed some, which the conserved energy carries.
    let conserved = r.column(
        "samples.production.csv",
        "conserved_energy_per_particle_box1_K",
    );
    let total = r.column("samples.production.csv", "total_energy_per_particle_box1_K");
    for (h, e) in conserved.iter().zip(&total) {
        assert!((h - conserved[0]).abs() < 0.05, "{h} vs {}", conserved[0]);
        assert!((h - e - (conserved[0] - total[0])).abs() < 1e-6);
    }
    // Both pressures, both temperatures.
    let (header, _) = r.csv("samples.production.csv");
    for name in [
        "pressure_box1_Pa",
        "site_pressure_box1_Pa",
        "translational_temperature_box1_K",
        "rotational_temperature_box1_K",
    ] {
        assert!(header.iter().any(|h| h == name), "{header:?}");
    }
    let averages = r.column("averages.production.csv", "temperature_K");
    assert!(averages[0] > 200.0 && averages[0] < 500.0, "{averages:?}");
    // Two sites per molecule: the cores (N), then the patches (X), each
    // patch a bond length from its core (minimum image).
    let sites = final_sites(&r);
    assert_eq!(sites.len(), 512);
    let length = 32.118_312;
    for i in 0..256 {
        let ((core_name, core), (patch_name, patch)) = (&sites[i], &sites[256 + i]);
        assert_eq!((core_name.as_str(), patch_name.as_str()), ("N", "X"));
        let d2: f64 = (0..3)
            .map(|k| {
                let d = patch[k] - core[k];
                (d - length * (d / length).round()).powi(2)
            })
            .sum();
        assert!(
            (d2.sqrt() - 1.211_275).abs() < 1e-5,
            "molecule {i}: {}",
            d2.sqrt()
        );
    }
    assert_eq!(
        r.frames("traject.xyz"),
        3,
        "cycle 100 of the equilibration, 100 and 200 of the production"
    );
    let text = std::fs::read_to_string(r.dir.join("traject.xyz")).unwrap();
    assert_eq!(text.lines().next().unwrap().trim(), "512");
    // The final state of output.h5 holds the cores and the bonds.
    let h5 = r.h5();
    let bonds = h5
        .dataset("final_state/box1/bond_x_A")
        .unwrap()
        .read_f64()
        .unwrap();
    assert_eq!(bonds.len(), 256);
    let names = h5
        .dataset("final_state/box1/name")
        .unwrap()
        .read_string()
        .unwrap();
    assert_eq!(names.len(), 256);
}

#[test]
fn rigid_molecules_sample_the_viscosity_of_their_molecular_pressure() {
    // A short NVT run with the viscosity every 2 steps of 1 fs: the
    // table of each stage, its lags (2 fs to 200 fs and 400 fs) and a
    // Helfand moment that grows with the lag, a positive running
    // viscosity of a plausible size for a dense gas.
    let mut md = nvt(400);
    merge(
        &mut md,
        &json!({ "NumberOfEquilibrationCycles": 40,
            "Sampling": { "Viscosity": { "Frequency": 2, "OrderNBlocks": 2, "OrderNBlockElements": 10 } } }),
    );
    let r = run("molecules_viscosity", &md);
    let (header, rows) = r.csv("viscosity.production.csv");
    assert_eq!(
        header,
        [
            "time_fs",
            "correlations",
            "einstein_mPa_s_fs",
            "viscosity_mPa_s"
        ]
    );
    let times: Vec<f64> = rows.iter().map(|row| row[0]).collect();
    let mut expected: Vec<f64> = (1..=10).map(|k| 2.0 * f64::from(k)).collect();
    expected.extend((2..=10).map(|k| 20.0 * f64::from(k)));
    assert_eq!(times, expected);
    assert!(rows.windows(2).all(|w| w[1][2] > w[0][2]), "{rows:?}");
    let eta = rows.last().unwrap()[3];
    assert!(eta > 1e-4 && eta < 1.0, "running viscosity {eta} mPa s");
    assert!(r.exists("viscosity.equilibration.csv"));
}

#[test]
fn a_chained_molecular_run_continues_one_long_run() {
    // NVT: 200 time steps in one run, or 100 and 100 more from its
    // output.h5. The restart carries the cores with their images, the
    // bonds, the site velocities, the random stream and the energy the
    // thermostat removed: the second part ends at the long run's final
    // coordinates up to rounding (the list is rebuilt at the restart)
    // and continues its conserved energy.
    let long = run("molecules_chain_long", &nvt(200));
    let first = run("molecules_chain_first", &nvt(100));
    let dir = workdir("molecules_chain_second");
    std::fs::copy(first.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let mut second = nvt(100);
    merge(&mut second, &json!({ "RestartFile": "old.h5" }));
    let second = run_in(dir, &second);
    for line in [
        "The molecules and the thermostat energy continue from old.h5",
        "The random stream continues from old.h5",
    ] {
        assert!(second.stdout.contains(line), "{}", second.stdout);
    }
    let positions =
        |r: &Run| -> Vec<f64> { final_sites(r).into_iter().flat_map(|(_, x)| x).collect() };
    let largest = |a: &[f64], b: &[f64]| {
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs())
            .fold(0.0, f64::max)
    };
    let (l, f, s) = (positions(&long), positions(&first), positions(&second));
    assert!(largest(&s, &l) < 1e-8, "{}", largest(&s, &l));
    assert!(largest(&f, &l) > 0.01, "{}", largest(&f, &l));
    let conserved = |r: &Run| {
        r.column(
            "samples.production.csv",
            "conserved_energy_per_particle_box1_K",
        )
    };
    let (long, second) = (conserved(&long), conserved(&second));
    let tail = &long[long.len() - second.len()..];
    let off = largest(&second, tail);
    assert!(off < 1e-6, "{off}: {second:?} vs {tail:?}");
}

#[test]
fn rigid_molecules_refuse_a_restart_without_bonds() {
    // The output.h5 of argon (point particles) holds no bond vectors.
    let argon = run(
        "molecules_from_argon",
        &input(
            BASE,
            &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE",
                "MolecularDynamics": { "TimeStep": 5.0 }, "NumberOfCycles": 100,
                "NumberOfEquilibrationCycles": 0, "Systems": [ { "Translation": null } ] }),
        ),
    );
    let dir = workdir("molecules_from_argon_restart");
    std::fs::copy(argon.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let molecules = no2(&json!({ "RestartFile": "old.h5", "NumberOfCycles": 100,
        "NumberOfEquilibrationCycles": 0, "Components": [ { "Name": "Ar" } ] }));
    std::fs::write(dir.join("input.json"), molecules.to_string()).unwrap();
    let out = mc(&dir, &[]);
    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Error RestartFile !!! old.h5 holds no bond vectors"),
        "{stderr}"
    );
}

#[test]
fn a_blown_up_molecular_run_closes_at_its_restart_point() {
    // 20 fs steps: the bound pairs of the anchor potential, far stiffer
    // than their Lennard-Jones tails, blow up within the equilibration.
    // The run closes as a failed run of point particles does: exit code
    // 1, the status, and the final state of the last trajectory cycle
    // with an exact energy.
    let text = no2(&json!({ "RandomSeed": 2, "NumberOfCycles": 100,
        "NumberOfEquilibrationCycles": 2000,
        "MolecularDynamics": { "TimeStep": 20.0, "EquilibrationThermostat": null },
        "Output": { "Trajectory": { "Frequency": 10 } } }))
    .to_string();
    let dir = workdir("molecules_blow_up");
    std::fs::write(dir.join("input.json"), &text).unwrap();
    let out = mc(&dir, &[]);
    assert_eq!(out.status.code(), Some(1));
    let r = Run {
        dir,
        stdout: String::from_utf8_lossy(&out.stdout).into_owned(),
    };
    assert_eq!(status_line(&r, "status"), "failed");
    let message = status_line(&r, "message");
    assert!(message.starts_with("Error "), "{message}");
    let attrs = r.h5().root().attrs().unwrap();
    let at = attr_u64(&attrs, "final_state_cycle");
    assert!(at.is_multiple_of(10), "{at}");
    assert!(at < 2000, "{at}");
    let diff = r.report_row("potential_energy_diff_percent")[0];
    assert!(diff < 1e-6, "{diff}");
}
