//! The units: RASPA3's - lengths in Angstrom, masses in amu,
//! temperatures in Kelvin, and energies in Kelvin (`E / kB`), so the
//! Boltzmann factor is `exp(-U / T)`. Pressures are Pascal in the input
//! and output and `Kelvin / Angstrom^3` inside, where `P V` is an energy.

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

/// The energy `amu (Angstrom/fs)^2` in Kelvin: the unit of `m v^2` and
/// of `force * length` per `mass * acceleration` in the molecular
/// dynamics conversions.
pub const AMU_A2_PER_FS2_IN_K: f64 = AMU * (ANGSTROM / FS) * (ANGSTROM / FS) / KB;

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
    0.5 * mass * v2 * AMU_A2_PER_FS2_IN_K
}

/// The thermal velocity `sqrt(kB T / m)` in Angstrom/fs: the standard
/// deviation of one Maxwell-Boltzmann velocity component of a mass
/// `mass` in amu at temperature `temp` in Kelvin.
pub fn thermal_velocity(temp: f64, mass: f64) -> f64 {
    (temp / (mass * AMU_A2_PER_FS2_IN_K)).sqrt()
}

/// The acceleration in Angstrom/fs^2 of a mass `mass` in amu under the
/// force `force` in Kelvin/Angstrom.
pub fn acceleration(force: f64, mass: f64) -> f64 {
    force / (mass * AMU_A2_PER_FS2_IN_K)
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
