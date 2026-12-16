//! Runs of patchy monomers (`Monomer` with the `PatchyLJ` potential): the
//! monomer example in NVE and NVT, its files and its restart.

use super::*;

/// The monomer example (256 PatchyLJ monomers at rho* = 0.4) with
/// `patch` merged in.
fn monomers(patch: &Value) -> Value {
    example("md-nve-patchylj.json", patch)
}

/// The NVT run of the example over `cycles` production cycles of 1 fs
/// without equilibration (time constant 50 fs).
fn nvt(cycles: usize) -> Value {
    monomers(&json!({ "Ensemble": "NVT", "RandomSeed": 5,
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

/// The vector column `column` (e.g. `orientation`) of every line of the
/// final coordinates, found by the `Properties` of the comment line.
fn final_column(r: &Run, column: &str) -> Vec<[f64; 3]> {
    let text = std::fs::read_to_string(r.dir.join("coordnew.xyz")).unwrap();
    let comment = text.lines().nth(1).unwrap();
    let properties = comment
        .split_whitespace()
        .find_map(|word| word.strip_prefix("Properties="))
        .unwrap_or_else(|| panic!("no Properties in {comment}"));
    let fields: Vec<&str> = properties.split(':').collect();
    let mut at = 0;
    let mut start = None;
    for field in fields.chunks(3) {
        let width: usize = field[2].parse().unwrap();
        if field[0] == column {
            start = Some(at);
        }
        at += width;
    }
    let start = start.unwrap_or_else(|| panic!("no {column} in {properties}"));
    text.lines()
        .skip(2)
        .map(|l| {
            let cells: Vec<f64> = l
                .split_whitespace()
                .skip(1)
                .map(|x| x.parse().unwrap())
                .collect();
            // `start` counts the species column, which `skip(1)` dropped.
            std::array::from_fn(|k| cells[start - 1 + k])
        })
        .collect()
}

#[test]
fn patchy_monomers_run_nve_and_write_their_centres_and_orientations() {
    let r = run(
        "molecules_nve",
        &monomers(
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
    // The CSV rounds both energies to 1e-6 K, so their difference can
    // move by up to 2e-6 K from rounding alone.
    for (h, e) in conserved.iter().zip(&total) {
        assert!((h - conserved[0]).abs() < 0.05, "{h} vs {}", conserved[0]);
        assert!((h - e - (conserved[0] - total[0])).abs() <= 2.0e-6);
    }
    // The pressure, both temperatures; no site pressure.
    let (header, _) = r.csv("samples.production.csv");
    for name in [
        "pressure_box1_Pa",
        "translational_temperature_box1_K",
        "rotational_temperature_box1_K",
    ] {
        assert!(header.iter().any(|h| h == name), "{header:?}");
    }
    assert!(!header.iter().any(|h| h.contains("site")), "{header:?}");
    let averages = r.column("averages.production.csv", "temperature_K");
    assert!(averages[0] > 200.0 && averages[0] < 500.0, "{averages:?}");
    // One line per monomer: its centre, velocity, unit orientation and
    // angular velocity perpendicular to it.
    let sites = final_sites(&r);
    assert_eq!(sites.len(), 256);
    assert!(sites.iter().all(|(name, _)| name == "N"));
    let orientations = final_column(&r, "orientation");
    let angular = final_column(&r, "angular_velocity");
    assert_eq!(final_column(&r, "velocities").len(), 256);
    for (n, w) in orientations.iter().zip(&angular) {
        let norm = n.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((norm - 1.0).abs() < 1e-5, "|n| = {norm}");
        let along: f64 = (0..3).map(|k| n[k] * w[k]).sum();
        let speed = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!(along.abs() < 1e-5 * speed.max(1e-6), "w . n = {along}");
    }
    assert_eq!(
        r.frames("traject.xyz"),
        3,
        "cycle 100 of the equilibration, 100 and 200 of the production"
    );
    let text = std::fs::read_to_string(r.dir.join("traject.xyz")).unwrap();
    assert_eq!(text.lines().next().unwrap().trim(), "256");
    assert!(text.lines().nth(1).unwrap().contains("orientation:R:3"));
    // The final state of output.h5 holds the centres, the orientations
    // and the angular velocities.
    let h5 = r.h5();
    for name in ["orientation_x", "wx_rad_per_fs", "vx_A_per_fs"] {
        let column = h5
            .dataset(&format!("final_state/box1/{name}"))
            .unwrap()
            .read_f64()
            .unwrap();
        assert_eq!(column.len(), 256, "{name}");
    }
    let names = h5
        .dataset("final_state/box1/name")
        .unwrap()
        .read_string()
        .unwrap();
    assert_eq!(names.len(), 256);
}

#[test]
fn patchy_monomers_sample_the_viscosity_of_their_molecular_pressure() {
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
            "viscosity_mPa_s",
            "bulk_einstein_mPa_s_fs",
            "bulk_viscosity_mPa_s"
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
    // output.h5. The restart carries the centres with their images, the
    // orientations, the velocities, the random stream and the energy the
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
fn patchy_monomers_start_from_their_final_coordinates() {
    // NVE: 100 time steps, then a run from its coordnew.xyz (the centres,
    // the orientations and their velocities). The second run starts where the
    // first ended: the same total energy up to the printed digits.
    let nve = |cycles: usize| {
        monomers(
            &json!({ "RandomSeed": 4, "NumberOfCycles": cycles, "NumberOfEquilibrationCycles": 0,
            "MolecularDynamics": { "TimeStep": 0.5, "EquilibrationThermostat": null },
            "Output": { "Trajectory": null, "ProductionSamples": { "Frequency": 1 } } }),
        )
    };
    let first = run("molecules_xyz_first", &nve(100));
    let dir = workdir("molecules_xyz_second");
    std::fs::copy(first.dir.join("coordnew.xyz"), dir.join("start.xyz")).unwrap();
    let mut second = nve(100);
    merge(&mut second, &json!({ "RestartFile": "start.xyz" }));
    let second = run_in(dir, &second);
    assert!(
        second.stdout.contains(
            "The monomers start from the centres, orientations and velocities of start.xyz"
        ),
        "{}",
        second.stdout
    );
    let total = |r: &Run| r.column("samples.production.csv", "total_energy_per_particle_box1_K");
    let (end, start) = (*total(&first).last().unwrap(), total(&second)[0]);
    assert!((end - start).abs() < 1e-6 * end.abs(), "{end} vs {start}");
}

#[test]
fn patchy_monomers_refuse_a_restart_without_orientations() {
    // The output.h5 of argon (point particles) holds no orientations.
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
    let molecules = monomers(&json!({ "RestartFile": "old.h5", "NumberOfCycles": 100,
        "NumberOfEquilibrationCycles": 0, "Components": [ { "Name": "Ar" } ] }));
    std::fs::write(dir.join("input.json"), molecules.to_string()).unwrap();
    let out = mc(&dir, &[]);
    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains(
            "Error RestartFile !!! old.h5 holds no orientations: it is no state of patchy monomers"
        ),
        "{stderr}"
    );
}

#[test]
fn a_blown_up_molecular_run_closes_at_its_restart_point() {
    // 20 fs steps: the bound pairs of the patch bonds, far stiffer than
    // their Lennard-Jones tails, blow up within the equilibration.
    // The run closes as a failed run of point particles does: exit code
    // 1, the status, and the final state of the last trajectory cycle
    // with an exact energy.
    let text = monomers(&json!({ "RandomSeed": 2, "NumberOfCycles": 100,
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

/// The Monte Carlo example (256 PatchyLJ monomers at rho* = 0.4 and 262.17 K)
/// shortened to 100 equilibration and 200 production cycles, with
/// `patch` merged in.
fn monomers_mc(patch: &Value) -> Value {
    let mut value = example(
        "mc-nvt-patchylj.json",
        &json!({ "NumberOfCycles": 200, "NumberOfEquilibrationCycles": 100, "RandomSeed": 4,
            "Output": { "PrintFrequency": 50, "Trajectory": { "Frequency": 100 } } }),
    );
    merge(&mut value, patch);
    value
}

#[test]
fn patchy_monomers_run_monte_carlo_and_report_the_dimer_fraction() {
    let r = run("molecules_mc", &monomers_mc(&json!({})));
    // Every move ran in both stages: a row in each move table.
    for name in [
        "translation",
        "rotation",
        "reorientation",
        "avbmc_in",
        "avbmc_out",
    ] {
        let rows = r.report_rows(name);
        assert_eq!(rows.len(), 2, "{name}");
        assert!(rows.iter().all(|row| row[1] > 0.0), "{name}: {rows:?}");
    }
    // The random start has few dimers; the moves make them within the
    // equilibration.
    let fraction = r.column("samples.equilibration.csv", "dimer_fraction_box1");
    let averages = r.column("averages.production.csv", "dimer_fraction");
    assert!(averages[0] > 0.2 && averages[0] <= 1.0, "{averages:?}");
    assert!(fraction[0] < averages[0], "{fraction:?} vs {averages:?}");
    let (header, _) = r.csv("samples.production.csv");
    assert!(header.iter().any(|h| h == "pressure_box1_Pa"), "{header:?}");
    for name in ["potential_energy_diff_percent", "virial_diff_percent"] {
        let diff = r.report_row(name)[0];
        assert!(diff.abs() < 1e-6, "{name}: {diff}");
    }
    // One line per monomer in the frames: cycle 100 of the
    // equilibration, 100 and 200 of the production.
    assert_eq!(r.frames("traject.xyz"), 3);
    assert_eq!(final_sites(&r).len(), 256);
    assert_eq!(final_column(&r, "orientation").len(), 256);
    // The final state holds the centres and the orientations, no
    // velocities.
    let h5 = r.h5();
    assert!(h5.dataset("final_state/box1/orientation_x").is_ok());
    assert!(h5.dataset("final_state/box1/vx_A_per_fs").is_err());
    assert!(h5.dataset("final_state/box1/wx_rad_per_fs").is_err());
}

#[test]
fn molecular_dynamics_continues_a_monte_carlo_equilibration() {
    // The final state of the Monte Carlo run starts an NVE run: its
    // centres and orientations, its random stream and velocities drawn at
    // ExternalTemperature.
    let mc = run("molecules_mc_then_md_mc", &monomers_mc(&json!({})));
    let dir = workdir("molecules_mc_then_md_md");
    std::fs::copy(mc.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let md = run_in(
        dir,
        &monomers(&json!({ "RestartFile": "old.h5", "RandomSeed": 6,
            "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 0 })),
    );
    for line in [
        "The molecules continue from old.h5, a state without velocities (Monte Carlo): the velocities are drawn at ExternalTemperature",
        "The random stream continues from old.h5",
    ] {
        assert!(md.stdout.contains(line), "{}", md.stdout);
    }
    // The molecular dynamics starts from the final state of the Monte
    // Carlo: the same energy, the temperature drawn.
    let start = |r: &Run, name: &str| r.report_rows(name)[0][0];
    let mc_end = mc.report_row("potential_energy_per_particle_K")[0];
    let md_start = start(&md, "potential_energy_per_particle_K");
    assert!(
        (md_start - mc_end).abs() < 1e-9 * mc_end.abs(),
        "{md_start} vs {mc_end}"
    );
    let temperature = start(&md, "temperature_K");
    assert!((temperature - 262.17).abs() < 30.0, "{temperature}");
}

#[test]
fn a_monte_carlo_run_continues_its_steps_and_random_stream() {
    // 300 production cycles in one run, or 150 and 150 more from its
    // output.h5: the same final coordinates up to rounding (the running
    // energy restarts from a full sum), as the second part continues the
    // random stream with the steps of the first.
    let cycles = |n: usize| {
        monomers_mc(
            &json!({ "NumberOfCycles": n, "NumberOfEquilibrationCycles": 0,
            "Output": { "Trajectory": null } }),
        )
    };
    let long = run("molecules_mc_chain_long", &cycles(300));
    let first = run("molecules_mc_chain_first", &cycles(150));
    let dir = workdir("molecules_mc_chain_second");
    std::fs::copy(first.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let mut second = cycles(150);
    merge(&mut second, &json!({ "RestartFile": "old.h5" }));
    let second = run_in(dir, &second);
    for line in [
        "The molecules continue from old.h5",
        "The move steps continue from old.h5",
        "The random stream continues from old.h5",
    ] {
        assert!(second.stdout.contains(line), "{}", second.stdout);
    }
    let positions =
        |r: &Run| -> Vec<f64> { final_sites(r).into_iter().flat_map(|(_, x)| x).collect() };
    let (l, f, s) = (positions(&long), positions(&first), positions(&second));
    let largest = |a: &[f64], b: &[f64]| {
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs())
            .fold(0.0, f64::max)
    };
    assert!(largest(&s, &l) < 1e-8, "{}", largest(&s, &l));
    assert!(largest(&f, &l) > 0.01, "{}", largest(&f, &l));
}

#[test]
fn an_nve_molecular_run_writes_every_cluster_table() {
    // The example's clusters with the state-gated diffusion too, both
    // stages, CSV and output.h5.
    let r = run(
        "molecules_clusters",
        &monomers(
            &json!({ "NumberOfCycles": 200, "NumberOfEquilibrationCycles": 100,
            "RandomSeed": 4, "Output": { "Trajectory": null },
            "Sampling": { "Clusters": { "Diffusion": true } } }),
        ),
    );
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
        for stage in ["equilibration", "production"] {
            let (header, rows) = r.csv(&format!("{table}.{stage}.csv"));
            assert_eq!(header[0], first, "{table}.{stage}");
            assert!(!rows.is_empty(), "{table}.{stage}");
            assert!(
                h5.dataset(&format!("{stage}/{table}/{first}")).is_ok(),
                "{stage}/{table}"
            );
        }
    }
    let molecules = r.column("clusters.production.csv", "molecules");
    assert_eq!(molecules[0], 256.0);
    // 200 samples, one per time step of the example (0.4 fs), from the
    // first to the last.
    let time = r.column("cluster_events.production.csv", "time_fs");
    assert_eq!(time.len(), 1);
    assert!((time[0] - 79.6).abs() < 1e-6, "{time:?}");
}

/// The clusters of 1, 2, 3 and 4 or more of the cores `cores` in a
/// cubic box of edge `length`, bonded below `cutoff` (minimum image),
/// by a search over all pairs.
fn brute_force_sizes(cores: &[[f64; 3]], length: f64, cutoff: f64) -> [f64; 4] {
    let n = cores.len();
    let mut cluster: Vec<usize> = (0..n).collect();
    let root = |cluster: &[usize], mut i: usize| {
        while cluster[i] != i {
            i = cluster[i];
        }
        i
    };
    for a in 0..n {
        for b in a + 1..n {
            let r2: f64 = (0..3)
                .map(|k| {
                    let d = cores[a][k] - cores[b][k];
                    (d - length * (d / length).round()).powi(2)
                })
                .sum();
            if r2 < cutoff * cutoff {
                let (ra, rb) = (root(&cluster, a), root(&cluster, b));
                cluster[ra] = rb;
            }
        }
    }
    let mut sizes = vec![0usize; n];
    for i in 0..n {
        sizes[root(&cluster, i)] += 1;
    }
    let mut counts = [0.0; 4];
    for size in sizes.into_iter().filter(|&s| s > 0) {
        counts[(size - 1).min(3)] += 1.0;
    }
    counts
}

#[test]
fn nvt_cluster_counts_equal_a_brute_force_count_on_the_saved_frames() {
    // A bond cut-off at the first shell of the cores gives clusters of
    // every size; a clusters sample and a trajectory frame every 10
    // cycles.
    let cutoff = 4.2;
    let mut input = nvt(100);
    merge(
        &mut input,
        &json!({ "Output": { "Trajectory": { "Frequency": 10 } },
            "Sampling": { "Clusters": { "Frequency": 10, "BondCutoff": cutoff } } }),
    );
    let r = run("molecules_clusters_brute_force", &input);
    let h5 = r.h5();
    let read = |name: &str| {
        h5.dataset(&format!("production/trajectory/box1/{name}"))
            .unwrap()
            .read_f64()
            .unwrap()
    };
    let (x, y, z, length) = (read("x_A"), read("y_A"), read("z_A"), read("box_x_A"));
    assert_eq!(length.len(), 10, "frames");
    // Per frame the 256 centres.
    let mut mean = [0.0; 4];
    for (frame, &length) in length.iter().enumerate() {
        let cores: Vec<[f64; 3]> = (frame * 256..frame * 256 + 256)
            .map(|i| [x[i], y[i], z[i]])
            .collect();
        let sizes = brute_force_sizes(&cores, length, cutoff);
        for (m, s) in mean.iter_mut().zip(sizes) {
            *m += s / 10.0;
        }
    }
    assert!(mean[3] > 0.0, "{mean:?}");
    // The mean row of the table, at full precision in output.h5.
    for (k, &want) in mean.iter().enumerate() {
        let name = if k < 3 {
            format!("clusters_of_{}", k + 1)
        } else {
            "clusters_of_4_or_more".to_string()
        };
        let column = h5.dataset(&format!("production/clusters/{name}")).unwrap();
        let got = column.read_f64().unwrap()[0];
        assert!((got - want).abs() < 1e-12, "{name}: {got} vs {want}");
    }
}

#[test]
fn patchy_monomers_sample_their_diffusion_and_thermal_conductivity() {
    // A short NVT run with the transport samplers of the centres: the
    // tables and their lags, a mean squared displacement that
    // grows with the lag, a velocity autocorrelation at lag 0 of the
    // size of 3 kB T / M, and a positive running thermal conductivity of
    // a plausible size.
    let mut md = nvt(400);
    merge(
        &mut md,
        &json!({ "Sampling": {
            "Diffusion": { "Frequency": 2, "OrderNBlocks": 2, "OrderNBlockElements": 10 },
            "VelocityAutocorrelation": { "Frequency": 2, "MaxLag": 50, "OriginInterval": 5 },
            "ThermalConductivity": { "Frequency": 2, "OrderNBlocks": 2, "OrderNBlockElements": 10 } } }),
    );
    let r = run("molecules_transport", &md);
    let (header, rows) = r.csv("diffusion.production.csv");
    assert_eq!(
        header,
        ["time_fs", "correlations", "msd_N_A2", "onsager_N_N_A2"]
    );
    assert_eq!(rows.len(), 19);
    assert!(rows.windows(2).all(|w| w[1][2] > w[0][2]), "{rows:?}");
    let (header, rows) = r.csv("velocity_autocorrelation.production.csv");
    assert_eq!(
        header,
        [
            "time_fs",
            "correlations",
            "vacf_N_A2_per_fs2",
            "diffusion_N_A2_per_fs"
        ]
    );
    assert_eq!(rows.len(), 51);
    // <|V|^2> = 3 kB T / M: about 1.4e-5 A^2/fs^2 for 46 amu at 262 K.
    assert!((1e-5..3e-5).contains(&rows[0][2]), "{:?}", rows[0]);
    // With `Clusters` the table adds the dimer current: its moment, its
    // cross moment with the heat current and the frozen conductivity
    // (the Onsager part at zero dimer current), never above the whole.
    let (header, rows) = r.csv("thermal_conductivity.production.csv");
    assert_eq!(
        header,
        [
            "time_fs",
            "correlations",
            "einstein_W_per_m_K_fs",
            "thermal_conductivity_W_per_m_K",
            "dimer_moment_A2",
            "cross_moment_K_A2",
            "frozen_thermal_conductivity_W_per_m_K"
        ]
    );
    let lambda = rows.last().unwrap()[3];
    assert!(
        lambda > 1e-4 && lambda < 10.0,
        "running conductivity {lambda} W/m/K"
    );
    for row in &rows {
        assert!(row[4] >= 0.0, "{row:?}");
        assert!(
            row[6].is_nan() || row[6] <= row[3] * (1.0 + 1e-9) + 1e-12,
            "{row:?}"
        );
    }
}

#[test]
fn monte_carlo_cluster_counts_equal_a_brute_force_count_on_the_saved_frames() {
    // The Monte Carlo example with a bond cut-off at the first shell of
    // the cores (clusters of every size), a clusters sample and a
    // trajectory frame every 10 cycles, and the patch contacts.
    let cutoff = 4.2;
    let r = run(
        "molecules_mc_clusters",
        &monomers_mc(
            &json!({ "NumberOfEquilibrationCycles": 20, "NumberOfCycles": 100,
            "Output": { "Trajectory": { "Frequency": 10 } },
            "Sampling": { "Clusters": { "Frequency": 10, "BondCutoff": cutoff,
                "PatchContacts": true, "ClusterSnapshots": 3 } } }),
        ),
    );
    let h5 = r.h5();
    let read = |name: &str| {
        h5.dataset(&format!("production/trajectory/box1/{name}"))
            .unwrap()
            .read_f64()
            .unwrap()
    };
    let (x, y, z, length) = (read("x_A"), read("y_A"), read("z_A"), read("box_x_A"));
    assert_eq!(length.len(), 10, "frames");
    let mut mean = [0.0; 4];
    for (frame, &length) in length.iter().enumerate() {
        let cores: Vec<[f64; 3]> = (frame * 256..frame * 256 + 256)
            .map(|i| [x[i], y[i], z[i]])
            .collect();
        let sizes = brute_force_sizes(&cores, length, cutoff);
        for (m, s) in mean.iter_mut().zip(sizes) {
            *m += s / 10.0;
        }
    }
    assert!(mean[3] > 0.0, "{mean:?}");
    for (k, &want) in mean.iter().enumerate() {
        let name = if k < 3 {
            format!("clusters_of_{}", k + 1)
        } else {
            "clusters_of_4_or_more".to_string()
        };
        let column = h5.dataset(&format!("production/clusters/{name}")).unwrap();
        let got = column.read_f64().unwrap()[0];
        assert!((got - want).abs() < 1e-12, "{name}: {got} vs {want}");
    }
    // The bonds of the contacts table are those of the clusters table.
    let bonds = r.column("clusters.production.csv", "bonds")[0];
    let classed: f64 = r
        .column("cluster_contacts.production.csv", "bonds_per_sample")
        .iter()
        .sum();
    assert!((classed - bonds).abs() < 1e-9, "{classed} vs {bonds}");
    for table in [
        "cluster_chemical_bonds",
        "cluster_patch_angles",
        "cluster_bond_energies",
    ] {
        assert!(r.exists(&format!("{table}.production.csv")), "{table}");
    }
    // Three clusters of 3 or more kept per stage, one line per monomer.
    let frames = std::fs::read_to_string(r.dir.join("cluster_snapshots.production.xyz")).unwrap();
    let counts: Vec<usize> = frames
        .lines()
        .filter(|l| !l.contains(' '))
        .map(|l| l.parse().unwrap())
        .collect();
    assert_eq!(counts.len(), 3, "{frames}");
    assert!(counts.iter().all(|&n| n >= 3), "{counts:?}");
}

#[test]
fn monte_carlo_refuses_the_time_correlations_of_the_clusters() {
    let mut input = monomers_mc(&json!({}));
    merge(
        &mut input,
        &json!({ "Sampling": { "Clusters": { "Lifetime": true } } }),
    );
    let stderr = run_failing("molecules_mc_lifetime", &input.to_string(), &[]);
    assert!(
        stderr.contains("Error Clusters.Lifetime !!! Needs molecular dynamics: a time correlation"),
        "{stderr}"
    );
}

/// The diagonal and off-diagonal components of a tensor.
const TENSOR: [&str; 9] = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"];

/// The trace of `term` in row `row` of the stress table.
fn trace(header: &[String], row: &[f64], term: &str) -> f64 {
    ["xx", "yy", "zz"]
        .iter()
        .map(|c| {
            let name = format!("{term}_{c}_Pa");
            row[header.iter().position(|h| *h == name).unwrap()]
        })
        .sum()
}

#[test]
fn patchy_monomers_write_the_stress_tensor_by_term_and_the_conservation_checks() {
    let r = run(
        "molecules_stress",
        &monomers(
            &json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 50,
            "RandomSeed": 9, "Output": { "Trajectory": null, "ProductionSamples": { "Frequency": 1 } },
            "Sampling": { "StressTensor": { "Frequency": 1 },
                "Conservation": { "Frequency": 2 } } }),
        ),
    );
    let (header, rows) = r.csv("stress_tensor.production.csv");
    assert_eq!(header.len(), 1 + 5 * 9, "{header:?}");
    assert_eq!(rows.len(), 100);
    let column = |name: &str| header.iter().position(|h| h == name).unwrap();
    // The samples start with the state before the first step, the stress
    // table after it.
    let pressure = r.column("samples.production.csv", "pressure_box1_Pa");
    assert_eq!(pressure.len(), rows.len() + 1);
    for (row, p) in rows.iter().zip(&pressure[1..]) {
        // The molecular virial is the core plus the patch term (the
        // offset term is zero with the centres at the centres of mass),
        // and a third of the trace of kinetic plus molecular virial is the
        // pressure of the samples.
        for c in TENSOR {
            let name = |term: &str| row[column(&format!("{term}_{c}_Pa"))];
            let (core, patch, virial) = (name("core"), name("patch"), name("molecular_virial"));
            assert_eq!(name("offset"), 0.0);
            assert!(
                (core + patch - virial).abs() <= 1e-6 * virial.abs().max(1.0) + 2e-6,
                "{c}: {core} + {patch} vs {virial}"
            );
        }
        let molecular =
            (trace(&header, row, "kinetic") + trace(&header, row, "molecular_virial")) / 3.0;
        assert!(
            (molecular - p).abs() < 1e-6 * p.abs().max(1e5),
            "{molecular} vs {p}"
        );
        // Central forces: the kinetic and the core terms are symmetric
        // (the patch term is not: the patches exert torques).
        for term in ["kinetic", "core"] {
            for (ab, ba) in [("xy", "yx"), ("xz", "zx"), ("yz", "zy")] {
                let (x, y) = (
                    row[column(&format!("{term}_{ab}_Pa"))],
                    row[column(&format!("{term}_{ba}_Pa"))],
                );
                assert!(
                    (x - y).abs() <= 1e-6 * x.abs().max(1.0) + 2e-6,
                    "{term} {ab}"
                );
            }
        }
    }
    let times = r.column("stress_tensor.production.csv", "time_fs");
    assert_eq!((times[0], times[1]), (0.0, 0.4));
    // The NVE production conserves the momentum (zero from the start) and
    // keeps every orientation a unit vector.
    let (header, rows) = r.csv("conservation.production.csv");
    assert_eq!(header.len(), 8, "{header:?}");
    assert_eq!(header[7], "orientation_residual_max");
    assert_eq!(rows.len(), 50);
    for row in &rows {
        for p in &row[1..4] {
            assert!(p.abs() < 1e-9, "momentum {p}");
        }
        assert!(row[7] < 1e-12, "orientation residual {}", row[7]);
    }
}

#[test]
fn monte_carlo_refuses_the_stress_tensor_and_the_conservation_checks() {
    for (key, name) in [("StressTensor", "stress"), ("Conservation", "conservation")] {
        let mut input = monomers_mc(&json!({}));
        merge(
            &mut input,
            &json!({ "Sampling": { key: { "Frequency": 1 } } }),
        );
        let stderr = run_failing(&format!("molecules_mc_{name}"), &input.to_string(), &[]);
        assert!(
            stderr.contains(&format!(
                "Error {key} !!! Needs molecular dynamics of patchy monomers (Monomer)"
            )),
            "{stderr}"
        );
    }
}
