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

/// The atomic mass unit in kilogram.
pub const AMU: f64 = 1.660_539_066_60e-27;

/// The femtosecond in seconds.
pub const FS: f64 = 1.0e-15;

/// Cubic Angstrom in cubic meter.
pub const A3_TO_M3: f64 = ANGSTROM * ANGSTROM * ANGSTROM;

/// `amu / Angstrom^3` to kg/m^3.
pub fn amu_per_a3_to_kg_per_m3(density: f64) -> f64 {
    density * AMU / A3_TO_M3
}

/// Pascal to `Kelvin / Angstrom^3`.
pub fn pressure_pa_to_kelvin_per_a3(pressure: f64) -> f64 {
    pressure * A3_TO_M3 / KB
}

/// `Kelvin / Angstrom^3` to Pascal.
pub fn kelvin_per_a3_to_pressure_pa(pressure: f64) -> f64 {
    pressure * KB / A3_TO_M3
}

/// The kinetic energy in Kelvin of a mass `mass` in amu at the velocity
/// `velocity` in Angstrom/fs: `0.5 m v^2 / kB`.
pub fn kinetic_kelvin(mass: f64, velocity: [f64; 3]) -> f64 {
    let v2 = velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2];
    0.5 * mass * v2 * AMU * (ANGSTROM / FS) * (ANGSTROM / FS) / KB
}

/// The thermal velocity `sqrt(kB T / m)` in Angstrom/fs: the standard
/// deviation of one Maxwell-Boltzmann velocity component of a mass
/// `mass` in amu at temperature `temp` in Kelvin.
pub fn thermal_velocity(temp: f64, mass: f64) -> f64 {
    (KB * temp / (mass * AMU)).sqrt() * FS / ANGSTROM
}

/// The acceleration in Angstrom/fs^2 of a mass `mass` in amu under the
/// force `force` in Kelvin/Angstrom.
pub fn acceleration(force: f64, mass: f64) -> f64 {
    force * KB * FS * FS / (mass * AMU * ANGSTROM * ANGSTROM)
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

    #[test]
    fn molecular_dynamics_conversions_round_trip() {
        // The thermal velocity of argon at 87.3 K: sqrt(kB T / m) ~ 135
        // m/s.
        let sigma = thermal_velocity(87.3, 39.948);
        assert!((sigma - 1.348e-3).abs() < 5.0e-6, "{sigma}");
        // One axis of that width carries half a kB T per particle.
        let one_axis = kinetic_kelvin(39.948, [sigma, 0.0, 0.0]);
        assert!((one_axis - 0.5 * 87.3).abs() < 1e-6, "{one_axis}");
        // A force of epsilon / sigma on a mass m accelerates it by
        // kB (T*) / (m sigma), here in Angstrom/fs^2.
        let a = acceleration(119.8 / 3.405, 39.948);
        let expect = 1.380_649e-23 * 119.8 / (39.948 * 1.660_539_066_60e-27 * 3.405e-10) * 1.0e-20;
        assert!((a - expect).abs() < 1e-12 * expect, "{a} vs {expect}");
    }
}
