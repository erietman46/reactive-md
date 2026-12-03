//! Molecular dynamics runs: NVT and NVE, the diffusion MSD, the shear
//! viscosity, the Morse potential and the errors.

use super::*;

/// Assert that the column `name` of the production samples stays within
/// `tol` (relative) of its first row.
#[track_caller]
fn assert_flat(r: &Run, name: &str, tol: f64) {
    let values = r.column("samples.production.csv", name);
    let first = values[0];
    for &e in &values {
        assert!(
            (e - first).abs() < tol * first.abs(),
            "{name}: {e} vs {first}"
        );
    }
}

/// The list rebuilds the stdout reports for box 1, one per stage.
fn list_rebuilds(r: &Run) -> Vec<usize> {
    r.report_lines("list_rebuilds_box1")
        .iter()
        .map(|cells| cells[2].parse().unwrap())
        .collect()
}

#[test]
fn molecular_dynamics_reports_its_list_rebuilds() {
    // A 26 A box, twice the list radius (8.5 A cut-off, 2 A skin), keeps
    // a list: the equilibration counts its first build and those after
    // it, the production its own (5 fs steps carry the fastest particles
    // past half the skin within its 100).
    let md = input(
        BASE,
        &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "MolecularDynamics": { "TimeStep": 5.0 },
            "Systems": [ { "BoxLengths": [26.0, 26.0, 26.0], "Translation": null } ],
            "Components": [ { "CreateNumberOfMolecules": 350 } ] }),
    );
    let r = run("md_list_rebuilds", &md);
    let rebuilds = list_rebuilds(&r);
    assert_eq!(rebuilds.len(), 2, "{rebuilds:?}");
    assert!(rebuilds.iter().all(|&n| n > 0), "{rebuilds:?}");
}

#[test]
fn nvt_molecular_dynamics_holds_the_temperature() {
    // The argon box of BASE as NVT molecular dynamics: the SVR
    // thermostat holds the mean temperature of the production at
    // ExternalTemperature, and the record holds the time constant used.
    let md = input(
        BASE,
        &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVT",
            "MolecularDynamics": { "TimeStep": 5.0, "Thermostat": { "TimeConstant": 100.0 } },
            "NumberOfEquilibrationCycles": 200, "NumberOfCycles": 400,
            "Systems": [ { "Translation": null } ] }),
    );
    let r = run("md_nvt", &md);
    r.assert_mean_near("production", "temperature_K", 87.3);
    // The thermostat exchanges energy with the box; the total energy
    // plus what it removed is conserved, to the integration error.
    assert_flat(&r, "conserved_energy_per_particle_box1_K", 1e-3);
    let total = r.column("samples.production.csv", "total_energy_per_particle_box1_K");
    let conserved = r.column(
        "samples.production.csv",
        "conserved_energy_per_particle_box1_K",
    );
    assert!(
        total.iter().zip(&conserved).any(|(t, c)| t != c),
        "the thermostat removed energy"
    );
    assert!(r.stdout.contains("\"TimeConstant\": 100.0"));
}

#[test]
fn molecular_dynamics_samples_the_diffusion_msd() {
    // The argon box of BASE as NVT molecular dynamics with the order-n
    // MSD every 2 time steps of 5 fs: blocks of 5 elements give lags of
    // 10 fs up to 1250 fs; the liquid's MSD grows with the lag, to the
    // order of an Angstrom^2 within a picosecond (D ~ 2e-9 m^2/s).
    let md = input(
        BASE,
        &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVT", "MolecularDynamics": { "TimeStep": 5.0 },
            "NumberOfCycles": 400, "Systems": [ { "Translation": null } ],
            "Sampling": { "Diffusion": { "Frequency": 2, "OrderNBlocks": 4, "OrderNBlockElements": 5 } } }),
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

/// The least-squares slope of `y` against `x`.
fn slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let (mx, my) = points
        .iter()
        .fold((0.0, 0.0), |(a, b), (x, y)| (a + x / n, b + y / n));
    let sxy: f64 = points.iter().map(|(x, y)| (x - mx) * (y - my)).sum();
    let sxx: f64 = points.iter().map(|(x, _)| (x - mx).powi(2)).sum();
    sxy / sxx
}

#[test]
#[ignore = "about a minute: cargo test --test e2e -- --ignored"]
fn the_lennard_jones_viscosity_near_the_triple_point_matches_the_literature() {
    // The example at T* = 0.722, rho* = 0.8442 with 256 atoms (a 22.872
    // A box), 10 fs steps (dt* = 0.0046), 1 ns of NVE production: the
    // slope of the Einstein-Helfand moment between 4 and 20 ps against
    // eta* = 3.24 +/- 0.04 (Ferrario, Ciccotti, Holian and Ryckaert,
    // Phys. Rev. A 44, 6936 (1991), Green-Kubo and NEMD), in units of
    // sqrt(m epsilon) / sigma^2 = 0.0903 mPa s for argon. A run of this
    // length scatters by some 7%: eta* = 2.97, 3.42 and 3.14 for the
    // seeds 3, 4 and 5 (mean 3.18). The running viscosity of the
    // longest lag of the fit agrees with the slope.
    let md = example(
        "emd-viscosity-argon.json",
        &json!({ "RandomSeed": 3, "NumberOfCycles": 100_000, "NumberOfEquilibrationCycles": 5000,
            "MolecularDynamics": { "TimeStep": 10.0 },
            "Output": { "PrintFrequency": 10_000, "EquilibrationSamples": null, "ProductionSamples": null },
            "Sampling": { "Viscosity": { "Frequency": 2, "OrderNBlocks": 4, "OrderNBlockElements": 10 } },
            "Systems": [ { "BoxLengths": [22.872, 22.872, 22.872] } ],
            "Components": [ { "CreateNumberOfMolecules": 256 } ] }),
    );
    let r = run("md_viscosity_lj", &md);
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
    let linear: Vec<(f64, f64)> = rows
        .iter()
        .filter(|row| (4000.0..=20_000.0).contains(&row[0]))
        .map(|row| (row[0], row[2]))
        .collect();
    assert_eq!(linear.len(), 9, "{rows:?}");
    let eta = slope(&linear);
    let (amu, kb, angstrom) = (1.660_539_066_60e-27_f64, 1.380_649e-23, 1e-10_f64);
    let unit = (39.948 * amu * 119.8 * kb).sqrt() / (3.405 * angstrom).powi(2) * 1e3;
    let reduced = eta / unit;
    eprintln!("eta = {eta:.4} mPa s, eta* = {reduced:.3}");
    assert!((reduced / 3.24 - 1.0).abs() < 0.25, "eta* = {reduced}");
    let running = rows.iter().find(|row| row[0] == 20_000.0).unwrap()[3];
    assert!((running / eta - 1.0).abs() < 0.25, "{running} vs {eta}");
}

#[test]
#[ignore = "about a minute: cargo test --test e2e -- --ignored"]
fn the_lennard_jones_thermal_conductivity_near_the_triple_point_matches_the_literature() {
    // The viscosity state point above (T* = 0.722, rho* = 0.8442, 256
    // atoms, 10 fs steps, 1 ns of NVE production): the slope of the
    // Einstein-Helfand moment of the heat current between 2 and 10 ps
    // against lambda* = 7.1 (Evans, Phys. Rev. A 34, 1449 (1986),
    // homogeneous NEMD; Green-Kubo and Helfand-moment values of the
    // literature lie between about 6.6 and 7.3), in units of kB / (sigma
    // tau) = 0.0188 W/(m K) for argon, within a generous 25%.
    let md = example(
        "emd-thermal-conductivity-argon.json",
        &json!({ "RandomSeed": 3, "NumberOfCycles": 100_000, "NumberOfEquilibrationCycles": 5000,
            "MolecularDynamics": { "TimeStep": 10.0 },
            "Output": { "PrintFrequency": 10_000, "EquilibrationSamples": null, "ProductionSamples": null },
            "Sampling": { "ThermalConductivity": { "Frequency": 2, "OrderNBlocks": 4, "OrderNBlockElements": 10 },
                "Diffusion": null, "VelocityAutocorrelation": null },
            "Systems": [ { "BoxLengths": [22.872, 22.872, 22.872] } ],
            "Components": [ { "CreateNumberOfMolecules": 256 } ] }),
    );
    let r = run("md_thermal_conductivity_lj", &md);
    let (header, rows) = r.csv("thermal_conductivity.production.csv");
    assert_eq!(
        header,
        [
            "time_fs",
            "correlations",
            "einstein_W_per_m_K_fs",
            "thermal_conductivity_W_per_m_K"
        ]
    );
    let linear: Vec<(f64, f64)> = rows
        .iter()
        .filter(|row| (2000.0..=10_000.0).contains(&row[0]))
        .map(|row| (row[0], row[2]))
        .collect();
    let lambda = slope(&linear);
    let (amu, kb, angstrom) = (1.660_539_066_60e-27_f64, 1.380_649e-23, 1e-10_f64);
    let sigma = 3.405 * angstrom;
    let tau = sigma * (39.948 * amu / (119.8 * kb)).sqrt();
    let reduced = lambda / (kb / (sigma * tau));
    eprintln!("lambda = {lambda:.4} W/(m K), lambda* = {reduced:.3}");
    assert!((reduced / 7.1 - 1.0).abs() < 0.25, "lambda* = {reduced}");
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
    assert!(mc.report_row("potential_energy_per_particle_K")[0] < 0.0);
    let mut md = morse.clone();
    merge(
        &mut md,
        &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "MolecularDynamics": { "TimeStep": 2.0 },
            "Systems": [ { "Translation": null } ] }),
    );
    let r = run("morse_md", &input(BASE, &md));
    assert_flat(&r, "total_energy_per_particle_box1_K", 5.0e-3);
}

#[test]
fn nve_molecular_dynamics_conserves_the_energy() {
    // The argon box of BASE as NVE molecular dynamics: every cycle one
    // time step of 1 fs.
    let md = input(
        BASE,
        &json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "MolecularDynamics": { "TimeStep": 1.0 },
            "Systems": [ { "Translation": null } ] }),
    );
    let r = run("md_nve", &md);
    // The row tables and the stdout carry the kinetic state.
    let (header, rows) = r.csv("samples.production.csv");
    assert_eq!(
        header,
        [
            "cycle",
            "density_box1_kg_per_m3",
            "potential_energy_per_particle_box1_K",
            "kinetic_energy_per_particle_box1_K",
            "total_energy_per_particle_box1_K",
            "conserved_energy_per_particle_box1_K",
            "virial_per_particle_box1_K",
            "pressure_box1_Pa",
            "temperature_box1_K"
        ]
    );
    // 100 production time steps from cycle 0.
    assert_eq!(rows.len(), 101);
    // The total energy of every production row stays within a fraction
    // of a percent of its first value: the conserved quantity of NVE,
    // which the conserved energy is without a thermostat.
    assert_flat(&r, "total_energy_per_particle_box1_K", 5.0e-3);
    assert_eq!(
        r.column("samples.production.csv", "total_energy_per_particle_box1_K"),
        r.column(
            "samples.production.csv",
            "conserved_energy_per_particle_box1_K"
        )
    );
    let temperature = r.column("samples.production.csv", "temperature_box1_K");
    assert!(
        temperature.iter().all(|&t| t > 0.0),
        "the temperature is positive"
    );
    assert!(r.stdout.contains("timesteps_per_second"));
    assert!(r.stdout.contains("temperature_K"));
    // The list rebuilds of each stage: none, the 17.6 A box is under
    // twice the list radius (8.5 A cut-off, 2 A skin) and keeps no list.
    assert_eq!(list_rebuilds(&r), [0, 0]);
    // The averages table carries the kinetic columns too.
    let (header, _) = r.csv("averages.production.csv");
    assert_eq!(
        header,
        [
            "statistic",
            "box",
            "potential_energy_per_particle_K",
            "virial_per_particle_K",
            "pressure_Pa",
            "density_kg_per_m3",
            "volume_A3",
            "particles",
            "kinetic_energy_per_particle_K",
            "total_energy_per_particle_K",
            "conserved_energy_per_particle_K",
            "temperature_K"
        ]
    );
    // The record holds the time step and none of the trial moves.
    let record = r.recorded_input();
    assert_eq!(record["MolecularDynamics"]["TimeStep"], 1.0);
    assert!(
        record["MolecularDynamics"]
            .get("EquilibrationTimeStep")
            .is_none()
    );
    for key in ["MonteCarlo", "GibbsSwap"] {
        assert!(record.get(key).is_none(), "{key}");
    }
    assert!(record["Systems"][0].get("Translation").is_none());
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
        "MolecularDynamics": { "TimeStep": 1000.0 },
        "Output": { "Trajectory": { "Frequency": 10 } },
        "Systems": [ { "Translation": null } ]
    });
    let text = serde_json::to_string(&input(BASE, &patch)).unwrap();
    let dir = workdir("md_blow_up");
    std::fs::write(dir.join("input.json"), &text).unwrap();
    let out = mc(&dir, &[]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Error TimeStep !!! The conserved energy of box 1 drifted"),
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
    assert!(r.report_row("potential_energy_diff_percent")[0] < 1e-6);
}

#[test]
fn kick_states_writes_counts_lifetimes_and_diffusion() {
    let patch = json!({
        "SimulationType": "MolecularDynamics",
        "Ensemble": "NVT",
        "NumberOfCycles": 100,
        "NumberOfEquilibrationCycles": 20,
        "MolecularDynamics": { "TimeStep": 1.0, "Thermostat": { "TimeConstant": 50.0 } },
        "Systems": [ { "Translation": null } ],
        "Sampling": {
            "KickStates": {
                "Frequency": 5,
                "Lifetime": true,
                "Diffusion": true
            }
        }
    });
    let r = run("md_kick_states", &example("kick-quintic.json", &patch));
    let h5 = r.h5();
    for (table, first) in [
        ("kick_states", "statistic"),
        ("kick_lifetime", "time_fs"),
        ("kick_diffusion", "time_fs"),
    ] {
        let (header, rows) = r.csv(&format!("{table}.production.csv"));
        assert_eq!(header[0], first, "{table}");
        assert!(!rows.is_empty(), "{table}");
        assert!(
            h5.dataset(&format!("production/{table}/{first}")).is_ok(),
            "{table}"
        );
    }
}

#[test]
fn clusters_write_counts_lengths_and_correlations() {
    // Liquid argon with its first neighbors bonded: clusters of every
    // size, and bonds that form and break.
    let patch = json!({
        "NumberOfCycles": 100,
        "NumberOfEquilibrationCycles": 20,
        "Output": { "Trajectory": null },
        "Sampling": {
            "Radial": null,
            "Clusters": {
                "Frequency": 5,
                "BondCutoff": 3.6,
                "DimerCutoff": 3.4,
                "MonomerCutoff": 4.0,
                "Lifetime": true,
                "Diffusion": true,
                "FractionCorrelation": true
            }
        }
    });
    let r = run("md_clusters", &example("md-nvt.json", &patch));
    let h5 = r.h5();
    for (table, first) in [
        ("clusters", "statistic"),
        ("cluster_bond_lengths", "r_A"),
        ("cluster_lifetime", "time_fs"),
        ("cluster_events", "time_fs"),
        ("cluster_diffusion", "time_fs"),
        ("cluster_fraction_correlation", "time_fs"),
        ("cluster_relaxation", "time_fs"),
    ] {
        let (header, rows) = r.csv(&format!("{table}.production.csv"));
        assert_eq!(header[0], first, "{table}");
        assert!(!rows.is_empty(), "{table}");
        assert!(
            h5.dataset(&format!("production/{table}/{first}")).is_ok(),
            "{table}"
        );
    }
}
