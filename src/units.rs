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
//!
//! The FORTRAN reference code works in reduced Lennard-Jones units
//! (length in sigma, energy and temperature in epsilon, pressure in
//! epsilon/sigma^3). To compare its outputs against this code's outputs,
//! convert them with [`ReducedUnits`]: the `results` file columns
//! (density, energy per particle, pressure), the `radial` distances and
//! the averages of `sample.f` all map onto the conversions below.

// The defining constants and conversion factors are copied verbatim
// (CODATA, RASPA3), and so are the FORTRAN reference values of the tests.
#![allow(clippy::unreadable_literal)]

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

/// Conversion between the reduced Lennard-Jones units of the FORTRAN
/// code and the units of this code (Angstrom, Kelvin, Pascal), for a
/// fluid with well depth `epsilon` (Kelvin) and size parameter `sigma`
/// (Angstrom). The reduced units are:
///
/// | Quantity    | Reduced unit        | This code            |
/// |-------------|---------------------|----------------------|
/// | length      | sigma               | Angstrom             |
/// | volume      | sigma^3             | Angstrom^3           |
/// | energy      | epsilon             | Kelvin               |
/// | virial      | epsilon             | Kelvin               |
/// | density     | sigma^-3            | Angstrom^-3          |
/// | temperature | epsilon (T = T* eps)| Kelvin               |
/// | pressure    | epsilon/sigma^3     | Pascal              |
///
/// Used to compare the outputs of the FORTRAN reference code against the
/// outputs of this code in tests: convert a FORTRAN value with the
/// `reduced_*` methods, or convert this code's value with the
/// `*_to_reduced` methods, before comparing. The unit fluid
/// `epsilon = 1 K, sigma = 1 A` is the FORTRAN code itself.
pub struct ReducedUnits {
    /// The well depth `epsilon` in Kelvin: one reduced unit of energy
    /// (and of temperature).
    pub epsilon: f64,
    /// The size parameter `sigma` in Angstrom: one reduced unit of
    /// length.
    pub sigma: f64,
}

impl Default for ReducedUnits {
    /// The unit Lennard-Jones fluid of the FORTRAN code
    /// (`epsilon = 1 K, sigma = 1 A`), for which reduced and RASPA3
    /// values coincide.
    fn default() -> ReducedUnits {
        ReducedUnits {
            epsilon: 1.0,
            sigma: 1.0,
        }
    }
}

impl ReducedUnits {
    /// The reduced units of a fluid with well depth `epsilon` (Kelvin)
    /// and size parameter `sigma` (Angstrom).
    pub fn new(epsilon: f64, sigma: f64) -> ReducedUnits {
        ReducedUnits { epsilon, sigma }
    }

    /// Energy: reduced (epsilon) -> Kelvin. The virial is an energy too.
    pub fn reduced_energy_to_kelvin(&self, energy: f64) -> f64 {
        energy * self.epsilon
    }

    /// Energy: Kelvin -> reduced (epsilon). The virial is an energy too.
    pub fn kelvin_to_reduced_energy(&self, energy: f64) -> f64 {
        energy / self.epsilon
    }

    /// Length: reduced (sigma) -> Angstrom.
    pub fn reduced_length_to_angstrom(&self, length: f64) -> f64 {
        length * self.sigma
    }

    /// Length: Angstrom -> reduced (sigma).
    pub fn angstrom_to_reduced_length(&self, length: f64) -> f64 {
        length / self.sigma
    }

    /// Volume: reduced (sigma^3) -> cubic Angstrom.
    pub fn reduced_volume_to_angstrom3(&self, volume: f64) -> f64 {
        volume * self.sigma * self.sigma * self.sigma
    }

    /// Volume: cubic Angstrom -> reduced (sigma^3).
    pub fn angstrom3_to_reduced_volume(&self, volume: f64) -> f64 {
        volume / (self.sigma * self.sigma * self.sigma)
    }

    /// Density: reduced (sigma^-3) -> Angstrom^-3.
    pub fn reduced_density_to_per_angstrom3(&self, density: f64) -> f64 {
        density / (self.sigma * self.sigma * self.sigma)
    }

    /// Density: Angstrom^-3 -> reduced (sigma^-3).
    pub fn per_angstrom3_to_reduced_density(&self, density: f64) -> f64 {
        density * self.sigma * self.sigma * self.sigma
    }

    /// Temperature: reduced (`T* = kB T / epsilon`) -> Kelvin.
    pub fn reduced_temperature_to_kelvin(&self, temp: f64) -> f64 {
        temp * self.epsilon
    }

    /// Temperature: Kelvin -> reduced (`T* = kB T / epsilon`).
    pub fn kelvin_to_reduced_temperature(&self, temp: f64) -> f64 {
        temp / self.epsilon
    }

    /// Pressure: reduced (`P* = P sigma^3 / epsilon`) -> Pascal.
    pub fn reduced_pressure_to_pa(&self, pressure: f64) -> f64 {
        kelvin_per_a3_to_pressure_pa(
            self.reduced_energy_to_kelvin(pressure) / (self.sigma * self.sigma * self.sigma),
        )
    }

    /// Pressure: Pascal -> reduced (`P* = P sigma^3 / epsilon`).
    pub fn pa_to_reduced_pressure(&self, pressure: f64) -> f64 {
        self.kelvin_to_reduced_energy(
            pressure_pa_to_kelvin_per_a3(pressure) * self.sigma * self.sigma * self.sigma,
        )
    }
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

    #[test]
    fn reduced_units_round_trip() {
        let units = ReducedUnits::new(119.8, 3.405); // argon
        for &x in &[0.5, 1.0, 87.3, 1.0e5] {
            assert!(
                (units.reduced_energy_to_kelvin(units.kelvin_to_reduced_energy(x)) - x).abs()
                    < 1e-9 * x
            );
            assert!(
                (units.reduced_length_to_angstrom(units.angstrom_to_reduced_length(x)) - x).abs()
                    < 1e-9 * x
            );
            assert!(
                (units.reduced_volume_to_angstrom3(units.angstrom3_to_reduced_volume(x)) - x).abs()
                    < 1e-9 * x
            );
            assert!(
                (units.reduced_density_to_per_angstrom3(units.per_angstrom3_to_reduced_density(x))
                    - x)
                    .abs()
                    < 1e-9 * x
            );
            assert!(
                (units.reduced_temperature_to_kelvin(units.kelvin_to_reduced_temperature(x)) - x)
                    .abs()
                    < 1e-9 * x
            );
            assert!(
                (units.reduced_pressure_to_pa(units.pa_to_reduced_pressure(x)) - x).abs()
                    < 1e-9 * x
            );
        }
    }

    #[test]
    fn reduced_units_of_the_unit_fluid_are_the_identity() {
        let units = ReducedUnits::default();
        assert_eq!(units.reduced_energy_to_kelvin(1.0), 1.0);
        assert_eq!(units.reduced_length_to_angstrom(2.5), 2.5);
        assert_eq!(units.reduced_density_to_per_angstrom3(0.8), 0.8);
        assert_eq!(units.reduced_temperature_to_kelvin(0.7), 0.7);
        // One reduced pressure unit of the unit fluid is 1.380649e7 Pa
        // (see the test above).
        let pa = units.reduced_pressure_to_pa(1.0);
        assert!((pa - 1.380649e7).abs() < 1.0);
        assert!((units.pa_to_reduced_pressure(1.380649e7) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn reduced_units_of_argon() {
        let units = ReducedUnits::new(119.8, 3.405);
        // epsilon = 119.8 K, sigma = 3.405 A.
        assert_eq!(units.reduced_energy_to_kelvin(1.0), 119.8);
        assert_eq!(units.reduced_length_to_angstrom(1.0), 3.405);
        assert_eq!(units.angstrom_to_reduced_length(3.405), 1.0);
        // T* = 0.7 is 83.86 K.
        assert!((units.reduced_temperature_to_kelvin(0.7) - 83.86).abs() < 1e-9);
        // rho* = 0.02 is 0.02 / sigma^3 = 5.068e-4 A^-3.
        let s3 = 3.405f64.powi(3);
        assert!((units.reduced_density_to_per_angstrom3(0.02) - 0.02 / s3).abs() < 1e-12);
        // One reduced pressure unit is kB * 119.8 K / sigma^3 in Pascal.
        let pa = units.reduced_pressure_to_pa(1.0);
        assert!((pa - 1.380649e7 * 119.8 / s3).abs() < 1.0);
    }
}
