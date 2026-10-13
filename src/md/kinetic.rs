//! The kinetic quantities of a box in molecular dynamics: the kinetic
//! energy, the instantaneous temperature, the pressure at that
//! temperature and the velocity rescaling.

use crate::system::System;
use crate::units;

impl System {
    /// The kinetic energy of the box in Kelvin.
    pub fn ekin(&self) -> f64 {
        self.particles
            .iter()
            .map(|p| units::kinetic_kelvin(p.mass, p.velocity))
            .sum()
    }

    /// The instantaneous kinetic temperature in Kelvin:
    /// `2 Ekin / (3 N kB)` - with the energies in Kelvin, `2 Ekin / (3 N)`.
    pub fn temperature(&self) -> f64 {
        2.0 * self.ekin() / (3.0 * self.npart().max(1) as f64)
    }

    /// Scale every velocity by `sqrt(target / T)` so the kinetic
    /// temperature becomes `target` Kelvin (the equilibration of a NEMD
    /// run, `RescaleVelocities`). The total momentum scales with it, so a
    /// box without drift keeps none. A box at rest stays at rest.
    pub fn rescale_velocities(&mut self, target: f64) {
        let temperature = self.temperature();
        if temperature > 0.0 {
            let factor = (target / temperature).sqrt();
            for p in &mut self.particles {
                for v in &mut p.velocity {
                    *v *= factor;
                }
            }
        }
    }

    /// The pressure in Kelvin / Angstrom^3 at the instantaneous kinetic
    /// temperature (molecular dynamics): the ideal gas `N kT / V` with
    /// the temperature the velocities carry, plus the virial term.
    pub fn md_pressure(&self) -> f64 {
        self.pressure(1.0 / self.temperature())
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::{ensemble, lj};

    #[test]
    fn rescaling_sets_the_temperature_and_keeps_zero_drift() {
        let mut s = ensemble(&[lj()], &[&[64]], 8.0, 0.7, 42);
        s.init_velocities();
        let sys = &mut s.systems[0];
        sys.rescale_velocities(2.5);
        assert!((sys.temperature() - 2.5).abs() < 1e-12);
        for k in 0..3 {
            let p: f64 = sys.particles.iter().map(|q| q.mass * q.velocity[k]).sum();
            assert!(p.abs() < 1e-12, "drift {p} along {k}");
        }
        // A box at rest stays at rest.
        for q in &mut sys.particles {
            q.velocity = [0.0; 3];
        }
        sys.rescale_velocities(2.5);
        assert_eq!(sys.ekin(), 0.0);
    }
}
