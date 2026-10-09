//! The units: RASPA3's - lengths in Angstrom, masses in amu,
//! temperatures in Kelvin, and energies in Kelvin (`E / kB`), so the
//! Boltzmann factor is `exp(-U / T)`. Pressures are Pascal in the input
//! and output and `Kelvin / Angstrom^3` inside, where `P V` is an energy.
//! [`ReducedUnits`] converts to the reduced Lennard-Jones units of the
//! FORTRAN code.

/// Boltzmann constant `kB` in J/K.
pub const KB: f64 = 1.380_649e-23;

/// Angstrom in meter.
pub const ANGSTROM: f64 = 1.0e-10;

/// Cubic Angstrom in cubic meter.
pub const A3_TO_M3: f64 = ANGSTROM * ANGSTROM * ANGSTROM;

/// Pascal to `Kelvin / Angstrom^3`.
pub fn pressure_pa_to_kelvin_per_a3(pressure: f64) -> f64 {
    pressure * A3_TO_M3 / KB
}

/// `Kelvin / Angstrom^3` to Pascal.
pub fn kelvin_per_a3_to_pressure_pa(pressure: f64) -> f64 {
    pressure * KB / A3_TO_M3
}

/// The reduced Lennard-Jones units of a fluid with well depth `epsilon`
/// (Kelvin) and size `sigma` (Angstrom): lengths in sigma, energies and
/// temperatures in epsilon, pressures in epsilon / sigma^3.
pub struct ReducedUnits {
    pub epsilon: f64,
    pub sigma: f64,
}

impl ReducedUnits {
    pub fn new(epsilon: f64, sigma: f64) -> ReducedUnits {
        ReducedUnits { epsilon, sigma }
    }

    pub fn angstrom_to_reduced_length(&self, length: f64) -> f64 {
        length / self.sigma
    }

    pub fn angstrom3_to_reduced_volume(&self, volume: f64) -> f64 {
        volume / self.sigma.powi(3)
    }

    pub fn kelvin_to_reduced_temperature(&self, temp: f64) -> f64 {
        temp / self.epsilon
    }

    pub fn pa_to_reduced_pressure(&self, pressure: f64) -> f64 {
        pressure_pa_to_kelvin_per_a3(pressure) * self.sigma.powi(3) / self.epsilon
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pressures_convert_both_ways() {
        // One Kelvin per cubic Angstrom is kB / 1e-30 m^3.
        assert!((kelvin_per_a3_to_pressure_pa(1.0) - 1.380_649e7).abs() < 1e-6);
        for p in [0.1, 1.0e5, 2.5e7] {
            assert!(
                (kelvin_per_a3_to_pressure_pa(pressure_pa_to_kelvin_per_a3(p)) - p).abs()
                    < 1e-9 * p
            );
        }
    }

    #[test]
    fn reduced_units_of_argon() {
        let u = ReducedUnits::new(119.8, 3.405);
        assert_eq!(u.angstrom_to_reduced_length(3.405), 1.0);
        assert!((u.angstrom3_to_reduced_volume(3.405f64.powi(3)) - 1.0).abs() < 1e-12);
        assert!((u.kelvin_to_reduced_temperature(83.86) - 0.7).abs() < 1e-12);
        let one = 1.380_649e7 * 119.8 / 3.405f64.powi(3);
        assert!((u.pa_to_reduced_pressure(one) - 1.0).abs() < 1e-9);
    }
}
