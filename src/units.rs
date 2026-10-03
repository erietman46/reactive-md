//! The unit system of the simulation, the same as RASPA3: length in
//! Angstrom, time in picosecond, mass in atomic mass units (amu), charge
//! in elementary charges, temperature in Kelvin.
//!
//! Energies are expressed in Kelvin through the Boltzmann constant: an
//! energy `E` in Joule is stored as `E / kB`. With this convention the
//! Boltzmann factor of the Metropolis test is simply
//! `exp(-U[Kelvin] / T[Kelvin])`, i.e. `beta = 1/T`.
//!
//! Pressure is the one quantity with a visible conversion: input and
//! output pressures are in Pascal, while internally a pressure is in
//! `Kelvin / Angstrom^3`, so that `P * V[A^3]` is directly an energy in
//! Kelvin (see [`pressure_pa_to_kelvin_per_a3`]).

/// Boltzmann constant `kB` in J/K (SI defining constant).
pub const KB: f64 = 1.380649e-23;

/// Elementary charge in Coulomb.
pub const ELEMENTARY_CHARGE: f64 = 1.602176634e-19;

/// Atomic mass unit in kg.
pub const AMU: f64 = 1.66053906660e-27;

/// Angstrom in meter.
pub const ANGSTROM: f64 = 1.0e-10;

/// Picosecond in second.
pub const PICOSECOND: f64 = 1.0e-12;

/// Cubic Angstrom in cubic meter.
pub const A3_TO_M3: f64 = ANGSTROM * ANGSTROM * ANGSTROM;

/// Convert a pressure from Pascal to the internal unit
/// `Kelvin / Angstrom^3`.
pub fn pressure_pa_to_kelvin_per_a3(pressure: f64) -> f64 {
    pressure * A3_TO_M3 / KB
}

/// Convert an internal pressure `Kelvin / Angstrom^3` back to Pascal.
pub fn kelvin_per_a3_to_pressure_pa(pressure: f64) -> f64 {
    pressure * KB / A3_TO_M3
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constants_are_the_si_values() {
        assert_eq!(KB, 1.380649e-23);
        assert_eq!(ELEMENTARY_CHARGE, 1.602176634e-19);
        assert_eq!(ANGSTROM, 1.0e-10);
        assert_eq!(PICOSECOND, 1.0e-12);
        assert_eq!(A3_TO_M3, 1.0e-30);
        // 1 amu is about 1.66054e-27 kg.
        assert!((AMU - 1.66053906660e-27).abs() < 1e-35);
    }

    #[test]
    fn pressure_conversions_round_trip() {
        for &p in &[0.1, 1.0e3, 1.0e5, 1.380649e6, 2.5e7] {
            let internal = pressure_pa_to_kelvin_per_a3(p);
            assert!((kelvin_per_a3_to_pressure_pa(internal) - p).abs() < 1e-9 * p);
        }
    }

    #[test]
    fn one_reduced_pressure_unit_in_pascal() {
        // For the unit LJ fluid (epsilon = 1 K, sigma = 1 A) one reduced
        // pressure unit is kB * 1 K / (1 A)^3:
        // 1.380649e7 Pa.
        let pa = kelvin_per_a3_to_pressure_pa(1.0);
        assert!((pa - 1.380649e7).abs() < 1.0);
    }
}
