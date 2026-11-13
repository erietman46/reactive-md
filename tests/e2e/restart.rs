//! Restarts from coordinate files and from the `output.h5` of a
//! previous run.

use super::*;

#[test]
fn a_cuboid_box_keeps_its_shape_and_restarts() {
    // An NPT run in a box twice as long along z: the volume changes scale
    // every edge alike, and a restart from output.h5 takes back all three.
    let box_row = |r: &Run, last: bool| -> Vec<f64> {
        ["box_x_A", "box_y_A", "box_z_A"]
            .iter()
            .map(|axis| {
                let rows = r.report_rows(axis);
                (if last { rows.last() } else { rows.first() }).expect(axis)[0]
            })
            .collect()
    };
    let cuboid = json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1,
        "Systems": [ { "BoxLengths": [18.6, 18.6, 37.2], "VolumeChange": { "MaximumChange": 400.0 } } ] });
    let npt = run("cuboid_npt", &example("npt.json", &cuboid));
    assert_eq!(box_row(&npt, false), [18.6, 18.6, 37.2]);
    let [x, y, z] = box_row(&npt, true)[..] else {
        unreachable!()
    };
    assert!(x != 18.6, "the volume changed");
    assert!(
        // The edges are printed to 6 decimals.
        (y / x - 1.0).abs() < 1e-6 && (z / x - 2.0).abs() < 1e-6,
        "{x} {y} {z}"
    );

    let dir = workdir("cuboid_restart");
    std::fs::copy(npt.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let mut patch = cuboid.clone();
    merge(&mut patch, &json!({ "RestartFile": "old.h5" }));
    let again = run_in(dir, &example("npt.json", &patch));
    assert_eq!(box_row(&again, false), [x, y, z]);
}

#[test]
fn a_restart_from_its_own_output_h5_is_refused_and_keeps_the_file() {
    // The run would empty output.h5 at its start, the only restart point
    // until its end: it stops before that and leaves the file as it was.
    let first = run("restart_in_place", &input(BASE, &short()));
    let before = std::fs::read(first.dir.join("output.h5")).unwrap();
    let mut patch = short();
    merge(&mut patch, &json!({ "RestartFile": "output.h5" }));
    std::fs::write(
        first.dir.join("input.json"),
        serde_json::to_string_pretty(&input(BASE, &patch)).unwrap(),
    )
    .unwrap();
    let out = mc(&first.dir, &[]);
    assert!(!out.status.success(), "the restart in place must fail");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("Error RestartFile !!!"), "{stderr}");
    assert_eq!(std::fs::read(first.dir.join("output.h5")).unwrap(), before);
}

#[test]
fn a_one_box_run_from_a_gibbs_output_h5_warns_that_it_leaves_box_2() {
    // Taking the first box of a Gibbs run is allowed, but not silently.
    let gibbs = run("gibbs_to_nvt", &example("gibbs.json", &short()));
    let dir = workdir("gibbs_to_nvt_restart");
    std::fs::copy(gibbs.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let nvt = run_in(dir, &input(BASE, &json!({ "RestartFile": "old.h5" })));
    assert!(
        nvt.stdout.contains(
            "Warning RestartFile !!! old.h5 holds 2 boxes: the run reads 1 of them and leaves the rest"
        ),
        "{}",
        nvt.stdout
    );
}

#[test]
fn a_chained_run_continues_the_random_stream_of_one_long_run() {
    // MonteCarlo NVT: 20 equilibration cycles (which adjust the
    // translation step) and 200 production cycles, or the same with 100
    // and 100 more from its output.h5 without equilibration. The second
    // part takes the adjusted step from the file and draws the numbers the
    // long run drew in its second half: the same moves, accepted alike,
    // end at its final coordinates up to rounding (the restart reads the
    // positions back as written and recounts the energies). The first
    // part alone ends far from them: the comparison is not trivial.
    let cycles =
        |n: usize, eq: usize| json!({ "NumberOfCycles": n, "NumberOfEquilibrationCycles": eq });
    let long = run("stream_long", &input(BASE, &cycles(200, 20)));
    let first = run("stream_first", &input(BASE, &cycles(100, 20)));
    let dir = workdir("stream_second");
    std::fs::copy(first.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let mut patch = cycles(100, 0);
    merge(&mut patch, &json!({ "RestartFile": "old.h5" }));
    let second = run_in(dir, &input(BASE, &patch));
    assert!(
        second
            .stdout
            .contains("The random stream continues from old.h5"),
        "{}",
        second.stdout
    );
    assert!(
        second
            .stdout
            .contains("The move steps and the thermostat energy continue from old.h5"),
        "{}",
        second.stdout
    );
    // The x, y, z of every atom line of the final coordinates.
    let coordinates = |r: &Run| -> Vec<f64> {
        std::fs::read_to_string(r.dir.join("coordnew.xyz"))
            .unwrap()
            .lines()
            .skip(2)
            .flat_map(|l| {
                l.split_whitespace()
                    .skip(1)
                    .take(3)
                    .map(|x| x.parse().unwrap())
                    .collect::<Vec<f64>>()
            })
            .collect()
    };
    let largest = |a: &[f64], b: &[f64]| {
        assert_eq!(a.len(), b.len());
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs())
            .fold(0.0, f64::max)
    };
    let (second, long, first) = (
        coordinates(&second),
        coordinates(&long),
        coordinates(&first),
    );
    assert!(
        largest(&second, &long) < 1e-9,
        "{}",
        largest(&second, &long)
    );
    assert!(largest(&first, &long) > 0.1, "{}", largest(&first, &long));
}

#[test]
fn a_mixture_restarts_from_its_final_coordinates() {
    let short = short();
    let first = run("mixture", &example("mixture.json", &short));
    let counts = (
        first.report_row("particles_Ar"),
        first.report_row("particles_Xe"),
    );
    assert_eq!((counts.0[0], counts.1[0]), (216.0, 32.0));
    let restart = workdir("mixture_restart");
    std::fs::copy(first.dir.join("coordnew.xyz"), restart.join("coordold.xyz")).unwrap();
    let mut patch = short.clone();
    merge(&mut patch, &json!({ "RestartFile": "coordold.xyz" }));
    let second = run_in(restart, &example("mixture.json", &patch));
    assert_eq!(second.report_row("particles_Ar")[0], 216.0);
    assert_eq!(second.report_row("particles_Xe")[0], 32.0);
}

#[test]
fn every_run_restarts_from_the_output_h5_of_a_previous_run() {
    // A state row of the stdout report: the first (the Initial State
    // section) or the last (the Final State one).
    fn state_row(r: &Run, name: &str, first: bool) -> Vec<f64> {
        let mut rows = r.report_rows(name);
        if first {
            rows.first().cloned()
        } else {
            rows.pop()
        }
        .expect(name)
    }
    let restart = |name: &str, from: &Run, run_input: &Value| {
        let dir = workdir(name);
        std::fs::copy(from.dir.join("output.h5"), dir.join("old.h5")).unwrap();
        run_in(dir, run_input)
    };
    let reads = json!({ "RestartFile": "old.h5" });

    // MonteCarlo NVT: the final state of the first run is the initial
    // state of the second, recomputed to the same energy.
    let first = run("h5_restart_mc", &input(BASE, &json!({})));
    let patch = reads.clone();
    let second = restart("h5_restart_mc2", &first, &input(BASE, &patch));
    assert_eq!(state_row(&second, "particles", true), [108.0]);
    assert_eq!(
        state_row(&second, "potential_energy_per_particle_K", true),
        state_row(&first, "potential_energy_per_particle_K", false),
        "the initial energy of the restart is the final one of the run"
    );
    assert_eq!(second.recorded_input()["RestartFile"], "old.h5");

    // MonteCarlo Gibbs: both boxes come back from the one file, with
    // their particles and their box lengths.
    let short = short();
    let gibbs = run("h5_restart_gibbs", &example("gibbs.json", &short));
    let mut again_patch = short.clone();
    merge(&mut again_patch, &reads);
    let again = restart(
        "h5_restart_gibbs2",
        &gibbs,
        &example("gibbs.json", &again_patch),
    );
    assert_eq!(
        state_row(&again, "particles", true),
        state_row(&gibbs, "particles", false)
    );
    for axis in ["box_x_A", "box_y_A", "box_z_A"] {
        assert_eq!(
            state_row(&again, axis, true),
            state_row(&gibbs, axis, false)
        );
    }

    // Molecular dynamics: the velocities ride along, and the initial
    // temperature of the restart is the final one of the run.
    let md = json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "MolecularDynamics": { "TimeStep": 1.0 },
        "Systems": [ { "Translation": null } ] });
    let first = run("h5_restart_md", &input(BASE, &md));
    let mut md_restart = md.clone();
    merge(&mut md_restart, &reads);
    let second = restart("h5_restart_md2", &first, &input(BASE, &md_restart));
    let final_temp = state_row(&first, "temperature_K", false)[0];
    assert!(final_temp > 0.0);
    assert_eq!(state_row(&second, "temperature_K", true), [final_temp]);
    // So does the final coordinate file (an extended XYZ).
    let dir = workdir("xyz_restart_md2");
    std::fs::copy(first.dir.join("coordnew.xyz"), dir.join("old.xyz")).unwrap();
    let mut xyz_restart = md.clone();
    merge(&mut xyz_restart, &json!({ "RestartFile": "old.xyz" }));
    let third = run_in(dir, &input(BASE, &xyz_restart));
    assert_eq!(state_row(&third, "temperature_K", true), [final_temp]);
    // The run's own velocities carry no drift to warn about.
    for r in [&second, &third] {
        assert!(!r.stdout.contains("Warning RestartFile"), "{}", r.stdout);
    }

    // A MonteCarlo output.h5 carries no velocities: the molecular
    // dynamics restart draws them from the Boltzmann distribution.
    let mc = run("h5_restart_mc_novelocity", &input(BASE, &json!({})));
    let drawn = restart("h5_restart_mc_to_md", &mc, &input(BASE, &md_restart));
    // A draw of 3 N - 3 = 321 degrees of freedom spreads the
    // temperature by sqrt(2 / 321) of itself; four of those.
    let temp = state_row(&drawn, "temperature_K", true)[0];
    let spread = 87.3 * (2.0f64 / 321.0).sqrt();
    assert!(
        (temp - 87.3).abs() < 4.0 * spread,
        "drawn at 87.3 K, got {temp}"
    );
}

#[test]
fn md_restarts_from_the_velocities_of_the_restart_file() {
    // A lattice of 108 atoms, every one at [1e-3, 0, 0] A/fs: the
    // initial temperature is the one these velocities carry
    // (2 Ekin / (3 N kB) ~ 16.02 K), not a drawn Boltzmann one.
    let dir = workdir("md_restart_velocities");
    let step = 17.6 / 5.0;
    let at = |i: usize, k: usize| ((i / 5usize.pow(k as u32)) % 5) as f64 + 0.5;
    let mut atoms = String::new();
    for i in 0..108 {
        let _ = writeln!(
            atoms,
            "Ar {:.4} {:.4} {:.4} 1.0e-3 0.0 0.0",
            at(i, 2) * step,
            at(i, 1) * step,
            at(i, 0) * step
        );
    }
    std::fs::write(
        dir.join("coordold.xyz"),
        format!(
            "108\nLattice=\"17.6 0.0 0.0 0.0 17.6 0.0 0.0 0.0 17.6\" Properties=species:S:1:pos:R:3:velocities:R:3\n{atoms}"
        ),
    )
    .unwrap();
    let md = input(
        BASE,
        &json!({
            "SimulationType": "MolecularDynamics",
            "Ensemble": "NVE",
            "MolecularDynamics": { "TimeStep": 1.0 },
            "Systems": [ { "Translation": null } ],
            "RestartFile": "coordold.xyz"
        }),
    );
    let r = run_in(dir, &md);
    // The first temperature row: the Initial State.
    let initial_temp = r.report_rows("temperature_K")[0][0];
    // 0.5 m v^2 per particle per axis: T = 2 Ekin / ((3 N - 3) kB).
    let expect =
        39.948 * 1.0e-6 * 1.660_539_066_60e-27 * 1.0e10 / 1.380_649e-23 / 3.0 * 108.0 / 107.0;
    assert!(
        (initial_temp - expect).abs() < 1e-2,
        "{initial_temp} vs {expect}"
    );
    assert!(r.stdout.contains("\"RestartFile\": \"coordold.xyz\""));
    // All of it is centre-of-mass drift: kept, and warned about.
    assert!(
        r.stdout
            .contains("Warning RestartFile !!! The velocities of box 1 drift")
    );
}

#[test]
fn a_chained_nvt_md_run_continues_the_conserved_energy() {
    // NVT molecular dynamics: 200 time steps, or 100 and 100 more from
    // its output.h5. The restart carries the energy the thermostat
    // removed, so the conserved energy of the second part is the long
    // run's second half, not shifted by that energy.
    let cycles = |n: usize| {
        json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVT",
            "MolecularDynamics": { "TimeStep": 5.0, "Thermostat": { "TimeConstant": 50.0 } },
            "NumberOfCycles": n, "NumberOfEquilibrationCycles": 0,
            "Output": { "Trajectory": null },
            "Systems": [ { "Translation": null } ] })
    };
    let conserved = |r: &Run| {
        r.column(
            "samples.production.csv",
            "conserved_energy_per_particle_box1_K",
        )
    };
    let long = run("nvt_chain_long", &input(BASE, &cycles(200)));
    let first = run("nvt_chain_first", &input(BASE, &cycles(100)));
    let dir = workdir("nvt_chain_second");
    std::fs::copy(first.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let mut patch = cycles(100);
    merge(&mut patch, &json!({ "RestartFile": "old.h5" }));
    let second = run_in(dir, &input(BASE, &patch));
    // The thermostat did remove energy, so a restart from zero would show.
    let total = first.column("samples.production.csv", "total_energy_per_particle_box1_K");
    let (long, first, second) = (conserved(&long), conserved(&first), conserved(&second));
    let removed = first[first.len() - 1] - total[total.len() - 1];
    assert!(removed.abs() > 1e-3, "{removed}");
    let tail = &long[long.len() - second.len()..];
    let largest = second
        .iter()
        .zip(tail)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max);
    assert!(largest < 1e-6, "{largest}: {second:?} vs {tail:?}");
}

#[test]
fn a_chained_nemd_run_continues_one_long_run() {
    // The Müller-Plathe swaps with the per-swap correction, with the
    // staggered placement, and the kinetic-energy exchange with both: 240
    // time steps in one run, or 120 and 120 more from its output.h5. The
    // restart carries the positions and the velocities, so the flow or the
    // temperature profile; the swap schedule and the staggered pattern
    // count from the start of every run. With the restart after a whole
    // number of staggered triples (24 swaps) the second part makes the
    // swaps of the long run's second half, at the same place in the time
    // step, and ends at its final coordinates up to rounding (the lists
    // are rebuilt at the restart); the logged shadow-energy changes of the
    // two parts add up to the long run's.
    let coordinates = |r: &Run| -> Vec<f64> {
        std::fs::read_to_string(r.dir.join("coordnew.xyz"))
            .unwrap()
            .lines()
            .skip(2)
            .flat_map(|l| {
                l.split_whitespace()
                    .skip(1)
                    .take(3)
                    .map(|x| x.parse().unwrap())
                    .collect::<Vec<f64>>()
            })
            .collect()
    };
    let largest = |a: &[f64], b: &[f64]| {
        assert_eq!(a.len(), b.len());
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs())
            .fold(0.0, f64::max)
    };
    let logged = |r: &Run| {
        r.column(
            "nemd.production.csv",
            "swap_shadow_energy_change_K_per_particle",
        )[0]
    };
    for (name, method) in [
        (
            "corrected",
            json!({ "MullerPlathe": { "ExchangeFrequency": 5, "ShadowEnergyCorrection": true } }),
        ),
        (
            "staggered",
            json!({ "MullerPlathe": { "ExchangeFrequency": 5, "SwapPlacement": "Staggered" } }),
        ),
        (
            "thermal",
            json!({ "MullerPlatheThermal": { "ExchangeFrequency": 5,
                "ShadowEnergyCorrection": true, "SwapPlacement": "Staggered" } }),
        ),
    ] {
        let mut nemd = json!({ "NumberOfSlabs": 6 });
        merge(&mut nemd, &method);
        let cycles = |n: usize| {
            json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE",
                "NumberOfCycles": n, "NumberOfEquilibrationCycles": 0,
                "MolecularDynamics": { "TimeStep": 5.0 },
                "Output": { "Trajectory": null },
                "Systems": [ { "BoxLengths": [17.6, 17.6, 35.2], "Translation": null, "Nemd": nemd } ],
                "Components": [ { "CreateNumberOfMolecules": 216 } ] })
        };
        let long = run(
            &format!("nemd_chain_{name}_long"),
            &input(BASE, &cycles(240)),
        );
        let first = run(
            &format!("nemd_chain_{name}_first"),
            &input(BASE, &cycles(120)),
        );
        let dir = workdir(&format!("nemd_chain_{name}_second"));
        std::fs::copy(first.dir.join("output.h5"), dir.join("old.h5")).unwrap();
        let mut patch = cycles(120);
        merge(&mut patch, &json!({ "RestartFile": "old.h5" }));
        let second = run_in(dir, &input(BASE, &patch));
        // The restart starts where the first part ended.
        assert_eq!(
            second.report_rows("temperature_K").first(),
            first.report_rows("temperature_K").last(),
            "{name}"
        );
        let apart = largest(&coordinates(&second), &coordinates(&long));
        assert!(apart < 1e-6, "{name}: {apart}");
        let alone = largest(&coordinates(&first), &coordinates(&long));
        assert!(alone > 0.1, "{name}: {alone}");
        // The tables hold six decimals.
        let (parts, whole) = (logged(&first) + logged(&second), logged(&long));
        assert!(whole != 0.0, "{name}");
        assert!((parts - whole).abs() < 2e-6, "{name}: {parts} {whole}");
    }
}
