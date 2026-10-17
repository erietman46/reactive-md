//! The stochastic velocity rescaling thermostat (SVR; Bussi, Donadio and
//! Parrinello, J. Chem. Phys. 126, 014101 (2007); LAMMPS `fix
//! temp/csvr`, i-PI `ThermoSVR`). After a time step `dt` every velocity
//! of the box scales by one factor `alpha`, drawn so that the kinetic
//! energy `K` follows the stochastic dynamics that relaxes it to its
//! canonical distribution at the target temperature `T` with the time
//! constant `tau`:
//!
//! ```text
//! c      = exp(-dt / tau),  k = (T / 2) / K
//! alpha2 = c + k (1 - c) (R1^2 + S) + 2 R1 sqrt(k c (1 - c))
//! ```
//!
//! with `R1` a standard normal number, `S` the sum of `Nf - 1` squared
//! ones and `Nf = 3 N - 3` the degrees of freedom of
//! [`System::kinetic_dof`]. `alpha` takes the sign of
//! `R1 + sqrt(c / ((1 - c) k))`. One factor for all particles keeps a
//! zero total momentum zero. The kinetic energy the thermostat takes
//! out, `K (1 - alpha2)`, is returned, so the potential plus kinetic
//! energy plus the summed removals is the conserved quantity of the run.

use crate::random::{standard_normal, sum_of_squared_normals};
use crate::system::System;
use rand::RngExt;

impl System {
    /// Apply the SVR thermostat at `temperature` Kelvin with the time
    /// constant `tau` fs after a time step of `dt` fs, drawing from
    /// `rng`; the kinetic energy it removed in Kelvin (negative when it
    /// heated the box). A box at rest or without particles is left
    /// alone.
    pub fn svr_step<R: RngExt + ?Sized>(
        &mut self,
        temperature: f64,
        tau: f64,
        dt: f64,
        rng: &mut R,
    ) -> f64 {
        let kinetic = self.kinetic_energy();
        self.svr_rescale(kinetic, temperature, tau, dt, rng)
            .map_or(0.0, |alpha2| kinetic * (1.0 - alpha2))
    }

    /// [`System::svr_step`] for a box of the kinetic energy `kinetic`
    /// (Kelvin, its current one, computed by the caller): scales every
    /// velocity by `alpha` and returns `alpha2`, the factor of the
    /// kinetic energy; `None` for a box at rest or without particles,
    /// left alone.
    pub fn svr_rescale<R: RngExt + ?Sized>(
        &mut self,
        kinetic: f64,
        temperature: f64,
        tau: f64,
        dt: f64,
        rng: &mut R,
    ) -> Option<f64> {
        let ndof = self.kinetic_dof();
        if kinetic <= 0.0 || ndof == 0 {
            return None;
        }
        let c = (-dt / tau).exp();
        let k = 0.5 * temperature / kinetic;
        let r1 = standard_normal(rng);
        let s = sum_of_squared_normals(rng, ndof - 1);
        let alpha2 = c + k * (1.0 - c) * (r1 * r1 + s) + 2.0 * r1 * (k * c * (1.0 - c)).sqrt();
        let mut alpha = alpha2.sqrt();
        if r1 + (c / ((1.0 - c) * k)).sqrt() < 0.0 {
            alpha = -alpha;
        }
        self.particles.scale_velocities(alpha);
        Some(alpha2)
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::{ensemble, lj};

    #[test]
    fn the_kinetic_energy_relaxes_to_its_canonical_distribution() {
        // The thermostat alone (no time steps in between) on 64
        // particles started far too hot: the kinetic energy relaxes to
        // the canonical distribution of Nf = 3N - 3 degrees of freedom
        // at T, mean Nf T / 2 and variance Nf T^2 / 2.
        let mut s = ensemble(&[lj()], &[&[64]], 8.0, 5.0, 42);
        s.init_velocities();
        let target = 0.7;
        let nf = 3.0 * 63.0;
        let mut samples = Vec::new();
        for step in 0..60_000 {
            let crate::system::Ensemble { systems, rng, .. } = &mut s;
            let before = systems[0].kinetic_energy();
            let removed = systems[0].svr_step(target, 2.0, 1.0, rng);
            let after = systems[0].kinetic_energy();
            assert!((before - after - removed).abs() < 1e-9 * (1.0 + before));
            if step >= 1000 {
                samples.push(after);
            }
        }
        let m = samples.len() as f64;
        let mean = samples.iter().sum::<f64>() / m;
        let var = samples.iter().map(|k| (k - mean).powi(2)).sum::<f64>() / m;
        let (mean_ref, var_ref) = (0.5 * nf * target, 0.5 * nf * target * target);
        assert!(
            (mean / mean_ref - 1.0).abs() < 0.01,
            "mean {mean} vs {mean_ref}"
        );
        assert!(
            (var / var_ref - 1.0).abs() < 0.08,
            "variance {var} vs {var_ref}"
        );
    }

    #[test]
    fn the_rescale_factor_is_the_ratio_of_the_kinetic_energies() {
        // `alpha2` times the kinetic energy before is the kinetic energy
        // after, to rounding; a box at rest is left alone.
        let mut s = ensemble(&[lj()], &[&[64]], 8.0, 0.7, 42);
        s.init_velocities();
        let crate::system::Ensemble { systems, rng, .. } = &mut s;
        for _ in 0..100 {
            let before = systems[0].kinetic_energy();
            let alpha2 = systems[0]
                .svr_rescale(before, 1.0, 20.0, 1.0, rng)
                .expect("a moving box");
            let after = systems[0].kinetic_energy();
            assert!(
                (before * alpha2 - after).abs() < 1e-12 * after,
                "{before} {after}"
            );
        }
        systems[0].particles.zero_velocities();
        assert_eq!(systems[0].svr_rescale(0.0, 1.0, 20.0, 1.0, rng), None);
    }

    #[test]
    fn the_momentum_stays_zero_and_a_box_at_rest_stays_at_rest() {
        let mut s = ensemble(&[lj()], &[&[16]], 8.0, 0.7, 3);
        s.init_velocities();
        let crate::system::Ensemble { systems, rng, .. } = &mut s;
        for _ in 0..100 {
            systems[0].svr_step(2.0, 10.0, 1.0, rng);
        }
        for k in 0..3 {
            let p: f64 = systems[0]
                .particles
                .iter()
                .map(|q| q.mass() * q.velocity()[k])
                .sum();
            assert!(p.abs() < 1e-10, "drift {p} along {k}");
        }
        systems[0].particles.zero_velocities();
        assert_eq!(systems[0].svr_step(2.0, 10.0, 1.0, rng), 0.0);
        assert_eq!(systems[0].kinetic_energy(), 0.0);
    }

    #[test]
    fn nvt_dynamics_holds_the_temperature_and_its_conserved_energy() {
        // Velocity Verlet with the thermostat after every step, started
        // at 0.7 K and thermostatted to 1.0 K: the mean temperature of
        // the second half sits at the target, and the potential plus
        // kinetic energy plus the removed energy stays put.
        let mut s = ensemble(&[lj()], &[&[64]], 8.0, 0.7, 42);
        s.init_velocities();
        s.systems[0].compute_forces();
        let h0 = s.systems[0].total_energy();
        let mut removed = 0.0;
        let mut temperatures = Vec::new();
        for step in 0..20_000 {
            let crate::system::Ensemble { systems, rng, .. } = &mut s;
            systems[0].nve_verlet_step(5.0);
            removed += systems[0].svr_step(1.0, 200.0, 5.0, rng);
            if step >= 10_000 {
                temperatures.push(systems[0].temperature());
            }
        }
        let sys = &s.systems[0];
        let mean = temperatures.iter().sum::<f64>() / temperatures.len() as f64;
        assert!((mean - 1.0).abs() < 0.03, "mean temperature {mean}");
        let h = sys.total_energy() + removed;
        assert!(
            (h - h0).abs() < 1e-3 * 64.0,
            "conserved energy moved from {h0} to {h}"
        );
    }
}
