//! The momentum exchange of Müller-Plathe (J. Chem. Phys. 106, 6082,
//! 1997, in the unequal-mass form of LAMMPS `fix viscosity`).

use crate::system::System;
use crate::units;

/// The column of the profile Müller-Plathe samples per exchanged
/// component (x, y, z): the slab's velocity along it.
pub const PROFILE: [&str; 3] = [
    "velocity_x_A_per_fs",
    "velocity_y_A_per_fs",
    "velocity_z_A_per_fs",
];

/// The terms of one slab at one step of the velocity profile, summed
/// over the steps into the mass-weighted (barycentric) velocity of the
/// exchanged component: its momentum `momentum` (amu A/fs) over the mass
/// `mass` (amu).
pub fn profile_terms(mass: f64, momentum: f64) -> (f64, f64) {
    (momentum, mass)
}

/// The momentum flux `P / (2 A t)` of the momentum `exchanged` (amu
/// A/fs; the exchanged component) moved in `time` fs through the area
/// `area` (A^2, across the gradient), the velocity gradients of the two
/// halves `slopes` (1/fs: the exchange drives the velocity up towards the
/// sink in the first half, down in the second) and the shear viscosity
/// `J / |dv/dz|` in mPa s, with their column names.
pub fn result(
    exchanged: f64,
    time: f64,
    area: f64,
    slopes: (f64, f64),
) -> (Vec<&'static str>, Vec<f64>) {
    let (rise, fall) = slopes;
    let gradient = 0.5 * (rise - fall);
    let flux = exchanged / (2.0 * area * time);
    // amu / (Angstrom fs) in Pa s, reported in mPa s.
    let eta = flux / gradient * units::AMU / (units::ANGSTROM * units::FS) * 1.0e3;
    (
        vec![
            "momentum_flux_amu_per_A_fs2",
            "gradient_first_half_per_fs",
            "gradient_second_half_per_fs",
            "viscosity_mPa_s",
        ],
        vec![flux, rise, fall, eta],
    )
}

/// Exchange the momentum component `c` (0, 1, 2: x, y, z) between the
/// particle of slab `source` with the largest positive velocity along it
/// and the particle of slab `sink` with the most negative (`slabs`: the
/// slab of every particle), as an elastic collision along `c`: `v' = 2
/// v_cm - v` for both, which keeps the total momentum and kinetic energy
/// for any two masses. Returns the momentum moved into the sink in amu
/// Angstrom / fs (0: a slab had no candidate).
pub fn exchange(sys: &mut System, slabs: &[usize], source: usize, sink: usize, c: usize) -> f64 {
    let mut fast: Option<usize> = None;
    let mut slow: Option<usize> = None;
    for (i, (p, &s)) in sys.particles.iter().zip(slabs).enumerate() {
        let v = p.velocity()[c];
        if s == source && v > 0.0 && fast.is_none_or(|j| v > sys.particles.get(j).velocity()[c]) {
            fast = Some(i);
        }
        if s == sink && v < 0.0 && slow.is_none_or(|j| v < sys.particles.get(j).velocity()[c]) {
            slow = Some(i);
        }
    }
    let (Some(i), Some(j)) = (fast, slow) else {
        return 0.0;
    };
    let (mi, vi) = (
        sys.particles.get(i).mass(),
        sys.particles.get(i).velocity()[c],
    );
    let (mj, vj) = (
        sys.particles.get(j).mass(),
        sys.particles.get(j).velocity()[c],
    );
    let vcm = (mi * vi + mj * vj) / (mi + mj);
    sys.particles.get_mut(i).velocity_mut()[c] = 2.0 * vcm - vi;
    sys.particles.get_mut(j).velocity_mut()[c] = 2.0 * vcm - vj;
    // What the source particle lost, the sink particle gained.
    2.0 * mi * (vi - vcm)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{argon, ensemble};
    use crate::units::kinetic_kelvin;

    #[test]
    fn the_exchange_keeps_momentum_and_energy_for_unequal_masses() {
        let mut ens = ensemble(&[argon()], &[&[4]], 20.0, 87.3, 1);
        let sys = &mut ens.systems[0];
        // Slab 0: a fast and a slower argon; slab 1: a heavy particle
        // moving backwards and one moving forwards.
        let setup = [
            (39.948, [0.004, 0.001, 0.0]),
            (39.948, [0.002, 0.0, 0.0]),
            (131.29, [-0.003, 0.0, 0.002]),
            (131.29, [0.001, 0.0, 0.0]),
        ];
        let mut owned = sys.particles.to_vec();
        for (p, (m, v)) in owned.iter_mut().zip(setup) {
            (p.mass, p.velocity) = (m, v);
        }
        sys.particles = crate::system::ParticleStore::from_particles(owned, sys.box_.length());
        let momentum = |sys: &System| -> f64 {
            sys.particles
                .iter()
                .map(|p| p.mass() * p.velocity()[0])
                .sum()
        };
        let energy = |sys: &System| -> f64 {
            sys.particles
                .iter()
                .map(|p| kinetic_kelvin(p.mass(), p.velocity()))
                .sum()
        };
        let (p0, e0) = (momentum(sys), energy(sys));
        let moved = exchange(sys, &[0, 0, 1, 1], 0, 1, 0);
        assert!((momentum(sys) - p0).abs() < 1e-15);
        assert!((energy(sys) - e0).abs() < 1e-12 * e0);
        // The fastest of slab 0 and the most negative of slab 1 swapped;
        // the other two and the y, z components are untouched.
        let vcm = (39.948 * 0.004 - 131.29 * 0.003) / (39.948 + 131.29);
        assert!((sys.particles.get(0).velocity()[0] - (2.0 * vcm - 0.004)).abs() < 1e-15);
        assert!((sys.particles.get(2).velocity()[0] - (2.0 * vcm + 0.003)).abs() < 1e-15);
        assert_eq!(sys.particles.get(0).velocity()[1..], [0.001, 0.0]);
        assert_eq!(sys.particles.get(1).velocity(), [0.002, 0.0, 0.0]);
        assert_eq!(sys.particles.get(3).velocity(), [0.001, 0.0, 0.0]);
        let gained = 131.29 * (sys.particles.get(2).velocity()[0] + 0.003);
        assert!(moved > 0.0 && (moved - gained).abs() < 1e-15);
        // No forward particle in the source: nothing to exchange.
        assert_eq!(exchange(sys, &[1, 1, 0, 0], 1, 0, 0), 0.0);
    }
}
