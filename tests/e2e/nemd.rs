//! Reverse non-equilibrium molecular dynamics runs.

use super::*;

#[test]
#[allow(clippy::too_many_lines)]
fn nemd_runs_write_their_profile_and_result() {
    // A small cuboid argon box, twice as long along the gradient (z by
    // default): the method acts throughout, the equilibration also runs
    // the thermostat, the production measures. Six slabs: source 0, sink
    // 3. The last case runs the gradient along x and exchanges the y
    // momentum.
    let along_z = json!([17.6, 17.6, 35.2]);
    for (method, settings, box_lengths, coordinate, column, coefficient) in [
        (
            "MullerPlathe",
            json!({ "NumberOfSlabs": 6, "MullerPlathe": { "ExchangeFrequency": 5 } }),
            &along_z,
            "z_A",
            "velocity_x_A_per_fs",
            "viscosity_mPa_s",
        ),
        (
            "eHEX",
            json!({ "NumberOfSlabs": 6, "eHEX": { "HeatRate": 5.0 } }),
            &along_z,
            "z_A",
            "temperature_K",
            "thermal_conductivity_W_per_m_K",
        ),
        (
            "eHEX/a",
            json!({ "NumberOfSlabs": 6, "eHEX/a": { "HeatRate": 5.0 } }),
            &along_z,
            "z_A",
            "temperature_K",
            "thermal_conductivity_W_per_m_K",
        ),
        (
            "MullerPlathe_x_y",
            json!({ "NumberOfSlabs": 6, "GradientAxis": "x",
                "MullerPlathe": { "ExchangeFrequency": 5, "MomentumComponent": "y" } }),
            &json!([35.2, 17.6, 17.6]),
            "x_A",
            "velocity_y_A_per_fs",
            "viscosity_mPa_s",
        ),
        (
            "MullerPlatheThermal",
            json!({ "NumberOfSlabs": 6, "MullerPlatheThermal": { "ExchangeFrequency": 5 } }),
            &along_z,
            "z_A",
            "temperature_K",
            "thermal_conductivity_W_per_m_K",
        ),
        (
            "MullerPlathe_staggered",
            json!({ "NumberOfSlabs": 6,
                "MullerPlathe": { "ExchangeFrequency": 5, "SwapPlacement": "Staggered" } }),
            &along_z,
            "z_A",
            "velocity_x_A_per_fs",
            "viscosity_mPa_s",
        ),
        (
            "MullerPlathe_corrected",
            json!({ "NumberOfSlabs": 6,
                "MullerPlathe": { "ExchangeFrequency": 5, "ShadowEnergyCorrection": true } }),
            &along_z,
            "z_A",
            "velocity_x_A_per_fs",
            "viscosity_mPa_s",
        ),
    ] {
        let patch = json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE",
            "NumberOfCycles": 1500, "NumberOfEquilibrationCycles": 1000,
            "MolecularDynamics": { "TimeStep": 5.0, "EquilibrationTimeStep": 2.0,
                "EquilibrationThermostat": { "TimeConstant": 100.0 } },
            "Output": { "Trajectory": null },
            "Systems": [ { "BoxLengths": box_lengths, "Translation": null, "Nemd": settings } ],
            "Components": [ { "CreateNumberOfMolecules": 216 } ] });
        let r = run(
            &format!("nemd_{}", method.replace('/', "_")),
            &input(BASE, &patch),
        );
        // The thermostat held the second half of the equilibration at
        // the target temperature.
        let (header, rows) = r.csv("samples.equilibration.csv");
        let t = header
            .iter()
            .position(|h| h == "temperature_box1_K")
            .unwrap();
        let half = &rows[rows.len() / 2..];
        let mean = half.iter().map(|row| row[t]).sum::<f64>() / half.len() as f64;
        assert!((mean / 87.3 - 1.0).abs() < 0.03, "{method}: {mean}");
        let (header, profile) = r.csv("nemd_profile.production.csv");
        // Only the method's own profile: the exchanged velocity component
        // for the viscosity, T for the thermal conductivity, against the
        // gradient coordinate.
        assert_eq!(header, ["slab", coordinate, "particles", column]);
        assert_eq!(profile.len(), 6);
        let npart: f64 = profile.iter().map(|row| row[2]).sum();
        assert!((npart - 216.0).abs() < 1e-4, "{npart}");
        // eHEX: the source is the hottest slab, the sink the coldest;
        // Müller-Plathe: the sink is the fastest along the exchanged
        // component, the source the slowest.
        let (source, sink) = (profile[0][3], profile[3][3]);
        if method.starts_with("eHEX") || method == "MullerPlatheThermal" {
            assert!(source > sink + 5.0, "T {source} -> {sink}");
        } else {
            assert!(sink > source, "vx {source} -> {sink}");
        }
        let (header, result) = r.csv("nemd.production.csv");
        let value = result[0][header.iter().position(|h| h == coefficient).unwrap()];
        assert!(value.is_finite(), "{method}: {value}");
        assert!(r.stdout.contains(coefficient), "the result is printed");
        // Müller-Plathe also reports the shadow-energy change of its swaps.
        let shadow = header
            .iter()
            .position(|h| h == "swap_shadow_energy_change_K_per_particle");
        assert_eq!(shadow.is_some(), method.starts_with("Muller"), "{method}");
        if let Some(k) = shadow {
            assert!(result[0][k].is_finite() && result[0][k] != 0.0, "{method}");
        }
        // The equilibration builds the steady state and samples it on
        // its own.
        let (_, built) = r.csv("nemd_profile.equilibration.csv");
        assert_eq!(built.len(), 6);
        let h5 = r.h5();
        for stage in ["equilibration", "production"] {
            for dataset in [
                format!("{stage}/nemd_profile/slab"),
                format!("{stage}/nemd/{coefficient}"),
            ] {
                assert!(h5.dataset(&dataset).is_ok(), "{dataset}");
            }
        }
    }
}

#[test]
fn nemd_stops_on_a_cubic_box() {
    let patch = json!({ "SimulationType": "MolecularDynamics", "Ensemble": "NVE", "MolecularDynamics": { "TimeStep": 5.0 },
        "Systems": [ { "Translation": null, "Nemd": { "eHEX": { "HeatRate": 1.0 } } } ] });
    let text = input(BASE, &patch).to_string();
    let stderr = run_failing("nemd_cubic", &text, &[]);
    assert!(
        stderr.contains("Error Nemd !!! The box must be longer along z"),
        "{stderr}"
    );
}
