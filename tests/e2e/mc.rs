//! Monte Carlo runs: every potential and ensemble, the reactions, the CFC
//! moves, the hybrid move, the step adjustment and the input errors.

use super::*;

#[test]
fn nvt_runs_every_potential() {
    let wf = json!({ "Components": [ { "ForceField": { "Potential": "WangFrenkel", "Parameters": { "Cutoff": 6.0 } } } ] });
    let lj = run("nvt_lj", &input(BASE, &json!({})));
    let wf = run("nvt_wf", &input(BASE, &wf));
    for r in [&lj, &wf] {
        assert!(r.report_row("potential_energy_per_particle_K")[0] < 0.0);
        // 20 equilibration and 100 production cycles, each stage from
        // its cycle 0.
        assert_eq!(r.csv("samples.equilibration.csv").1.len(), 21);
        assert_eq!(r.csv("samples.production.csv").1.len(), 101);
    }
    for name in ["kick-morse.json", "kick-wf.json"] {
        let r = run(name, &example(name, &short()));
        let (header, rows) = r.csv("samples.production.csv");
        assert_eq!(header.last().unwrap(), "coordination_box1");
        assert!(
            rows.iter().all(|row| row.last().unwrap() > &0.0),
            "{name}: bonds"
        );
        // The running counts accumulate rounding over the accepted moves.
        let max_diff = r.report_row("coordination_max_diff")[0];
        assert!(max_diff < 1e-9, "{name}: coordination_max_diff {max_diff}");
        // The coordination table holds the check per particle.
        let h5 = r.h5();
        let at = |what: &str| {
            h5.dataset(what)
                .and_then(|d| d.read_f64())
                .unwrap_or_else(|e| panic!("{name}: {what}: {e}"))
        };
        let (running, full, diff) = (
            at("production/coordination/coordination_running"),
            at("production/coordination/coordination_full"),
            at("production/coordination/coordination_diff"),
        );
        assert_eq!(running.len(), at("final_state/box1/x_A").len());
        assert!(running.iter().any(|&n| n > 0.0), "{name}: bonds");
        for k in 0..running.len() {
            assert_eq!(diff[k], running[k] - full[k]);
        }
    }
}

#[test]
fn npt_and_gibbs_change_their_volumes() {
    let short = short();
    let npt = run("npt", &example("npt.json", &short));
    let densities: Vec<f64> = npt
        .csv("samples.production.csv")
        .1
        .iter()
        .map(|r| r[1])
        .collect();
    assert!(
        densities.windows(2).any(|w| w[0] != w[1]),
        "the density must change"
    );
    assert_eq!(
        npt.csv("density_histogram.production.csv").0,
        ["density_kg_per_m3", "probability_box1"]
    );

    let gibbs = run("gibbs", &example("gibbs.json", &short));
    assert_eq!(gibbs.report_row("particles").iter().sum::<f64>(), 256.0);
    assert!(gibbs.stdout.contains("gibbs_swap"), "{}", gibbs.stdout);
    assert_eq!(gibbs.csv("density_histogram.production.csv").0.len(), 3);
    assert!(gibbs.exists("coordnew_1.pdb") && gibbs.exists("coordnew_2.pdb"));
}

#[test]
fn reactions_conserve_the_atoms_and_report_the_reaction_balance() {
    let short = json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 20, "RandomSeed": 1,
        "Systems": [ { "BoxLengths": [30.0, 30.0, 30.0] }, { "BoxLengths": [30.0, 30.0, 30.0] } ],
        "Components": [ { "CreateNumberOfMolecules": 100 }, { "CreateNumberOfMolecules": 50 } ] });
    let run = run("reaction", &example("reaction-gibbs.json", &short));
    let (no2, n2o4) = (
        run.report_row("particles_NO2"),
        run.report_row("particles_N2O4"),
    );
    let dimers: f64 = n2o4.iter().sum();
    assert_eq!(no2.iter().sum::<f64>() + 2.0 * dimers, 200.0);
    assert!(dimers != 50.0, "the reactions changed the composition");
    assert!(run.stdout.contains("reaction_1"), "{}", run.stdout);
    let header = run.csv("widom.production.csv").0;
    assert_eq!(header.last().unwrap(), "sum_nu_mu_reaction1_K");
}

#[test]
fn cfc_runs_write_their_lambda_and_chemical_potential_tables() {
    // Every group type in one run: the NO2/N2O4 example in the Gibbs
    // ensemble, short, with a Gibbs and a Reaction group per box.
    let patch = json!({ "NumberOfCycles": 200, "NumberOfEquilibrationCycles": 100, "RandomSeed": 3,
        "Systems": [ { "BoxLengths": [30.0, 30.0, 30.0] }, { "BoxLengths": [30.0, 30.0, 30.0] } ],
        "Components": [ { "CreateNumberOfMolecules": 60 }, { "CreateNumberOfMolecules": 30 } ],
        "CFC": { "Lambda": { "Probability": 0.2 }, "SwapChange": { "Probability": 0.2 }, "WangLandau": {}, "Fractionals": [
            { "Type": "Gibbs", "Component": "NO2", "LambdaBins": 10 },
            { "Type": "Reaction", "Reaction": 1, "Box": 1, "LambdaBins": 10 },
            { "Type": "Reaction", "Reaction": 1, "Box": 2, "LambdaBins": 10 } ] } });
    let run = run("cfc", &example("reaction-gibbs.json", &patch));
    for row in ["cfc_lambda", "cfc_swap", "cfc_change"] {
        assert!(run.stdout.contains(row), "{row}\n{}", run.stdout);
    }
    let (header, rows) = run.csv("lambda.production.csv");
    assert_eq!(
        header,
        [
            "fractional",
            "box",
            "step",
            "bin",
            "lambda",
            "weight",
            "p_biased",
            "p"
        ]
    );
    // Gibbs: 2 boxes x 10 bins; each Reaction group: 2 steps x 10 bins.
    assert_eq!(rows.len(), 20 + 20 + 20);
    let (header, rows) = run.csv("cfc.production.csv");
    assert_eq!(header.last().unwrap(), "sum_nu_mu_K");
    assert_eq!(rows.len(), 2 + 1 + 1);
}

#[test]
fn the_same_seed_repeats_the_run() {
    let a = run("seed_a", &input(BASE, &json!({})));
    let b = run("seed_b", &input(BASE, &json!({})));
    assert_eq!(
        a.csv("samples.production.csv"),
        b.csv("samples.production.csv")
    );
}

#[test]
fn every_walk_level_generator_and_the_regrow_keep_the_running_energy() {
    // Argon gas in a 30 A box: the Verlet list covers a small part of
    // the box, so each `MaxWalkLevel` runs its own walk.
    let gas = json!({ "Systems": [ { "BoxLengths": [30.0, 30.0, 30.0] } ] });
    for level in ["List", "Grid", "FullScan"] {
        let mut patch = gas.clone();
        merge(
            &mut patch,
            &json!({ "NeighborList": { "MaxWalkLevel": level, "Skin": 1.5 } }),
        );
        run(&format!("walk_{level}"), &input(BASE, &patch));
    }
    // Every generator draws its own stream from the same seed.
    let mut samples = Vec::new();
    for generator in ["MT19937", "MT19937_64", "Xoshiro256++", "PCG64"] {
        let mut patch = gas.clone();
        merge(&mut patch, &json!({ "RandomGenerator": generator }));
        let r = run(&format!("rng_{generator}"), &input(BASE, &patch));
        samples.push(r.csv("samples.production.csv").1);
    }
    for (k, a) in samples.iter().enumerate() {
        assert!(samples[k + 1..].iter().all(|b| b != a), "two equal streams");
    }
    // The regrow next to the translations, counted in the move table.
    let mut patch = gas.clone();
    merge(
        &mut patch,
        &json!({ "Systems": [ { "Regrow": { "Probability": 0.3 } } ] }),
    );
    let r = run("regrow", &input(BASE, &patch));
    let row: Vec<&str> = r
        .stdout
        .lines()
        .find(|l| l.starts_with("regrow"))
        .expect("a regrow row")
        .split_whitespace()
        .collect();
    let (attempted, accepted): (f64, f64) = (row[2].parse().unwrap(), row[3].parse().unwrap());
    assert!(attempted > 100.0 && accepted > 0.0, "{row:?}");
}

#[test]
fn the_steps_adapt_only_in_the_equilibration_and_are_reported_after_it() {
    // 100 equilibration cycles of 108 translations: two windows of
    // 5000 trials adjust the step; the 100 production cycles keep it.
    let r = run(
        "equilibration_summary",
        &input(
            BASE,
            &json!({ "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 100 }),
        ),
    );
    let rows: Vec<Vec<&str>> = r
        .stdout
        .lines()
        .filter(|l| l.starts_with("translation"))
        .map(|l| l.split_whitespace().collect())
        .collect();
    let [equilibration, production] = rows.as_slice() else {
        panic!("one translation row per stage\n{}", r.stdout);
    };
    assert!(r.stdout.contains("=== Equilibration ==="));
    // move, box, attempted, accepted, acceptance_percent, max_step,
    // adjustments: one per window of more than 5000 trials.
    assert_eq!(equilibration[2], "10800");
    assert_eq!(equilibration[6], "2");
    assert_ne!(equilibration[5], "0.500000", "the step was adjusted");
    // The production counts start at zero; the step stays.
    assert_eq!((production.len(), production[2]), (6, "10800"));
    assert_eq!(production[5], equilibration[5]);
}

#[test]
fn the_hybrid_mc_md_move_runs_alongside_every_ensemble() {
    let hybrid = json!({ "Systems": [ { "HybridMC": { "Probability": 0.5, "TimeStep": 1.0, "MaximumSteps": 3 } } ] });
    // NVT: alongside the translations, one hybrid_mc row per stage of
    // the moves report, attempted and accepted, the time step as its
    // maximum step: adjusted in the equilibration (about 700 hybrid
    // trials, windows of 100), kept in the production.
    let hybrid_rows = |r: &Run| -> Vec<Vec<String>> {
        r.stdout
            .lines()
            .filter(|l| l.starts_with("hybrid_mc"))
            .map(|l| l.split_whitespace().map(String::from).collect())
            .collect()
    };
    let r = run("hybrid_nvt", &input(BASE, &hybrid));
    let rows = hybrid_rows(&r);
    assert_eq!(rows.len(), 2, "one row per stage\n{}", r.stdout);
    for row in &rows {
        assert!(row[2].parse::<u64>().unwrap() > 0, "attempted: {row:?}");
        assert!(row[3].parse::<u64>().unwrap() > 0, "accepted: {row:?}");
    }
    // move, box, attempted, accepted, acceptance_percent, max_step,
    // adjustments
    assert!(rows[0][6].parse::<u64>().unwrap() > 0, "{:?}", rows[0]);
    assert_ne!(rows[0][5], "1", "the time step was adjusted");
    assert_eq!(rows[1][5], rows[0][5], "the production keeps it");
    // Without AdjustMoveSizes the time step stays.
    let mut fixed = hybrid.clone();
    merge(
        &mut fixed,
        &json!({ "MonteCarlo": { "AdjustMoveSizes": false } }),
    );
    let rows = hybrid_rows(&run("hybrid_nvt_fixed", &input(BASE, &fixed)));
    assert!(rows.iter().all(|row| row[5] == "1"), "{rows:?}");
    assert_eq!(
        r.recorded_input()["Systems"][0]["HybridMC"]["Probability"],
        json!(0.5)
    );
    // NPT and Gibbs: the volume changes and the swaps run alongside.
    let short = short();
    let mut patch = hybrid.clone();
    merge(&mut patch, &short);
    for (name, example_name) in [("hybrid_npt", "npt.json"), ("hybrid_gibbs", "gibbs.json")] {
        let r = run(name, &example(example_name, &patch));
        assert!(r.stdout.contains("hybrid_mc"), "{name}: {}", r.stdout);
    }
}

#[test]
fn bad_input_is_reported() {
    let check = |name: &str, text: &str, args: &[&str], needle: &str| {
        let stderr = run_failing(name, text, args);
        assert!(stderr.contains(needle), "{name}: {stderr}");
    };
    check(
        "bad_key",
        &BASE.replace("\"RandomSeed\"", "\"RandomSeeds\""),
        &[],
        "Error Reading input.json !!!",
    );
    check(
        "bad_value",
        &BASE.replace("\"NumberOfCycles\": 100", "\"NumberOfCycles\": 50"),
        &[],
        "Error NumberOfCycles !!!",
    );
    check(
        "missing",
        BASE,
        &["other.json"],
        "Error Opening other.json !!!",
    );
    check("two_args", BASE, &["input.json", "x"], "Error Argument !!!");
    let restart = BASE.replace(
        "\"RandomSeed\": 42,",
        "\"RandomSeed\": 42, \"RestartFile\": \"coordold.xyz\",",
    );
    check(
        "no_restart",
        &restart,
        &[],
        "Error Opening coordold.xyz !!!",
    );
}
