//! Comparing this code's outputs against the FORTRAN reference outputs.
//!
//! The FORTRAN code (`FORTRAN_SMIT_VLUGT/Source`) works in reduced Lennard-Jones
//! units: length in sigma, energy and virial in epsilon, temperature in
//! epsilon/kB, pressure in epsilon/sigma^3. This code works in RASPA3
//! units (Angstrom, Kelvin, Pascal). [`mc::units::ReducedUnits`] bridges
//! the two, so a FORTRAN output can be converted to this code's units
//! (or the other way around) before comparing.
//!
//! The tests below rebuild small configurations with argon-like
//! Lennard-Jones parameters and check the quantities of the FORTRAN
//! output files - pair energy as in `epart.f`/`etot.f`, density and
//! pressure as in the `Results` file and `sample.f` - against the
//! reduced-unit values the FORTRAN code would print, computed with its
//! own (sigma = epsilon = 1) formulas.

// Exact float comparisons are intended here (reference values, bit-identical checks).
#![allow(clippy::float_cmp)]

use mc::potentials::ForceField;
use mc::system::{Component, Ensemble, Particle};
use mc::units::{ReducedUnits, kelvin_per_a3_to_pressure_pa};

/// Argon-like Lennard-Jones parameters, as in `examples/*.json`.
const EPSILON: f64 = 119.8; // Kelvin
const SIGMA: f64 = 3.405; // Angstrom
/// The FORTRAN cut-off: `Rcut = 2.5` reduced units.
const RCUT: f64 = 2.5;

/// The shifted Lennard-Jones pair potential and virial as the FORTRAN
/// code computes them, in reduced units (sigma = epsilon = 1), at the
/// reduced distance `r_star`.
fn fortran_pair(r_star: f64) -> (f64, f64) {
    // epart.f: R2 = (1/R)**3; Ecut = 4*R2*(R2-1) with R2 = 1/Rcut**6.
    let mut x = 1.0 / (r_star * r_star);
    x = x * x * x; // 1/r^6
    let cut6 = 1.0 / (RCUT * RCUT * RCUT).powi(2);
    let ecut = 4.0 * cut6 * (cut6 - 1.0);
    (48.0 * x * (x - 0.5), 4.0 * x * (x - 1.0) - ecut)
}

/// An ensemble with a single system holding two argon particles at the
/// reduced distance `r_star`, at the reduced temperature `t_star`.
fn pair_ensemble(r_star: f64, t_star: f64, box_star: f64) -> Ensemble {
    let units = ReducedUnits::new(EPSILON, SIGMA);
    let component = Component {
        name: "Ar".to_string(),
        mass: 39.948,
        force_field: ForceField::lennard_jones(
            EPSILON,
            SIGMA,
            units.reduced_length_to_angstrom(RCUT),
        ),
    };
    let mut ens = Ensemble::new(
        &[units.reduced_length_to_angstrom(box_star)],
        units.reduced_temperature_to_kelvin(t_star),
        1,
        std::slice::from_ref(&component),
    );
    let r = units.reduced_length_to_angstrom(r_star);
    ens.systems[0].add_particle(Particle::new(
        "Ar",
        [0.0; 3],
        component.force_field.clone(),
        0,
    ));
    ens.systems[0].add_particle(Particle::new(
        "Ar",
        [r, 0.0, 0.0],
        component.force_field.clone(),
        0,
    ));
    ens
}

#[test]
fn pair_energy_and_virial_match_the_fortran_output() {
    let units = ReducedUnits::new(EPSILON, SIGMA);
    for &r_star in &[1.1, 2.0f64.powf(1.0 / 6.0), 1.5, 2.2, 2.49] {
        let ens = pair_ensemble(r_star, 1.0, 10.0);
        let (vir, upot) = ens.systems[0].etot(1.0, mc::neighbors::WalkMode::FullScan); // this code: Kelvin

        let (vir_star, upot_star) = fortran_pair(r_star); // FORTRAN: reduced

        // Convert either side before comparing.
        assert!(
            (units.kelvin_to_reduced_energy(upot) - upot_star).abs() < 1e-9,
            "r* = {r_star}: {} vs FORTRAN {upot_star}",
            units.kelvin_to_reduced_energy(upot)
        );
        assert!(
            (units.kelvin_to_reduced_energy(vir) - vir_star).abs() < 1e-9,
            "r* = {r_star}: virial {} vs FORTRAN {vir_star}",
            units.kelvin_to_reduced_energy(vir)
        );
        assert!((units.reduced_energy_to_kelvin(upot_star) - upot).abs() < 1e-6);
    }
}

#[test]
fn density_matches_the_fortran_output() {
    let units = ReducedUnits::new(EPSILON, SIGMA);
    let ens = pair_ensemble(1.5, 1.0, 10.0);
    let rho = ens.systems[0].density(); // this code: Angstrom^-3

    // FORTRAN: Rho = Npart / Box**3 in reduced units.
    let rho_star = 2.0 / 10.0f64.powi(3);

    assert!(
        (units.per_angstrom3_to_reduced_density(rho) - rho_star).abs() < 1e-12,
        "rho {rho} A^-3 vs FORTRAN {rho_star}"
    );
    assert!((units.reduced_density_to_per_angstrom3(rho_star) - rho).abs() < 1e-12);
}

#[test]
fn pressure_matches_the_fortran_output() {
    let units = ReducedUnits::new(EPSILON, SIGMA);
    let box_star = 10.0;
    let t_star = 0.85;
    let r_star = 1.5;
    let ens = pair_ensemble(r_star, t_star, box_star);

    // This code: P = N/(beta V) + vir/(3 V) in Kelvin/A^3, in Pascal.
    let sys = &ens.systems[0];
    let (vir, _) = sys.etot(1.0, mc::neighbors::WalkMode::FullScan);
    let v = sys.box_.volume();
    let p_internal = sys.npart() as f64 / (ens.beta * v) + vir / (3.0 * v);
    let p_pa = kelvin_per_a3_to_pressure_pa(p_internal);

    // FORTRAN: P = Npbox/(Beta*Box**3) + Vtotal/(3*Box**3), all reduced;
    // N/(Beta*V*) = N*T*/V*.
    let (vir_star, _) = fortran_pair(r_star);
    let v_star = box_star.powi(3);
    let p_star = 2.0 * t_star / v_star + vir_star / (3.0 * v_star);

    assert!(
        (units.pa_to_reduced_pressure(p_pa) - p_star).abs() < 1e-9,
        "P = {p_pa} Pa vs FORTRAN {p_star} reduced"
    );
    assert!((units.reduced_pressure_to_pa(p_star) - p_pa).abs() < 1e-2 * p_pa);
}

#[test]
fn radial_distances_match_the_fortran_output() {
    // The `Radial` file of the FORTRAN code lists g(r) against r in
    // reduced units; this code writes r in Angstrom.
    let units = ReducedUnits::new(EPSILON, SIGMA);
    for &r_star in &[0.5, 1.0, 1.5, 2.0] {
        let r = units.reduced_length_to_angstrom(r_star);
        assert!((units.angstrom_to_reduced_length(r) - r_star).abs() < 1e-12);
    }
}
