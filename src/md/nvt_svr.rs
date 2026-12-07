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
//! ones and `Nf` the degrees of freedom: `3 N - 3` for the point
//! particles ([`System::kinetic_dof`]), `5 N - 3` for the rigid
//! molecules ([`MoleculeStore::kinetic_dof`]). `alpha` takes the sign
//! of `R1 + sqrt(c / ((1 - c) k))`. One factor for all particles keeps
//! a zero total momentum zero, and the velocity constraints of the
//! molecules hold on. The kinetic energy the thermostat takes out, `K
//! (1 - alpha2)`, is returned, so the potential plus kinetic energy
//! plus the summed removals is the conserved quantity of the run.

use super::molecules::MoleculeStore;
use crate::random::{standard_normal, sum_of_squared_normals};
use crate::system::System;
use rand::RngExt;

/// The SVR factor of every velocity and its square.
struct Rescaling {
    alpha: f64,
    alpha2: f64,
}

/// Draw the SVR [`Rescaling`] of the kinetic energy `kinetic` in Kelvin
/// with `ndof` degrees of freedom (see the module documentation);
/// `None`, drawing nothing, for a box at rest or without degrees of
/// freedom.
fn svr_rescaling<R: RngExt + ?Sized>(
    kinetic: f64,
    ndof: usize,
    temperature: f64,
    tau: f64,
    dt: f64,
    rng: &mut R,
) -> Option<Rescaling> {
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
    Some(Rescaling { alpha, alpha2 })
}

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
        match svr_rescaling(kinetic, self.kinetic_dof(), temperature, tau, dt, rng) {
            Some(Rescaling { alpha, alpha2 }) => {
                self.particles.scale_velocities(alpha);
                kinetic * (1.0 - alpha2)
            }
            None => 0.0,
        }
    }
}

impl MoleculeStore {
    /// [`System::svr_step`] for the rigid molecules, with their `5 N -
    /// 3` degrees of freedom.
    pub fn svr_step<R: RngExt + ?Sized>(
        &mut self,
        temperature: f64,
        tau: f64,
        dt: f64,
        rng: &mut R,
    ) -> f64 {
        let kinetic = self.kinetic_energy();
        match svr_rescaling(kinetic, self.kinetic_dof(), temperature, tau, dt, rng) {
            Some(Rescaling { alpha, alpha2 }) => {
                self.scale_velocities(alpha);
                kinetic * (1.0 - alpha2)
            }
            None => 0.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::md::molecule_testing::{SoftSites, bond_residuals, cubic_gas, lattice_gas, random};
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
    fn the_removed_energy_is_the_change_of_the_kinetic_energy() {
        // The kinetic energy before minus the removed one is the kinetic
        // energy after, to rounding; a box at rest is left alone.
        let mut s = ensemble(&[lj()], &[&[64]], 8.0, 0.7, 42);
        s.init_velocities();
        let crate::system::Ensemble { systems, rng, .. } = &mut s;
        for _ in 0..100 {
            let before = systems[0].kinetic_energy();
            let removed = systems[0].svr_step(1.0, 20.0, 1.0, rng);
            let after = systems[0].kinetic_energy();
            assert!(
                (before - removed - after).abs() < 1e-12 * after,
                "{before} {after}"
            );
        }
        systems[0].particles.zero_velocities();
        assert_eq!(systems[0].svr_step(1.0, 20.0, 1.0, rng), 0.0);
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

    /// The mean of `samples`.
    fn mean(samples: &[f64]) -> f64 {
        samples.iter().sum::<f64>() / samples.len() as f64
    }

    #[test]
    fn the_molecular_kinetic_energy_relaxes_to_5n_minus_3_degrees_of_freedom() {
        // The thermostat alone on 27 rigid molecules started at twice
        // the target: the canonical distribution of Nf = 5N - 3 = 132
        // degrees of freedom, mean Nf T / 2 and variance Nf T^2 / 2; the
        // velocity constraints hold on.
        let mut store = lattice_gas(3, 600.0, 12);
        let mut rng = random(13);
        let (target, nf) = (300.0, 132.0);
        let mut samples = Vec::new();
        for step in 0..60_000 {
            store.svr_step(target, 2.0, 1.0, &mut rng);
            if step >= 1000 {
                samples.push(store.kinetic_energy());
            }
        }
        let m = mean(&samples);
        let var = samples.iter().map(|k| (k - m).powi(2)).sum::<f64>() / samples.len() as f64;
        let (mean_ref, var_ref) = (0.5 * nf * target, 0.5 * nf * target * target);
        assert!((m / mean_ref - 1.0).abs() < 0.01, "mean {m} vs {mean_ref}");
        assert!(
            (var / var_ref - 1.0).abs() < 0.08,
            "variance {var} vs {var_ref}"
        );
        let (_, velocity) = bond_residuals(&store);
        assert!(velocity < 1e-15, "velocity constraint {velocity}");
    }

    #[test]
    fn a_thermostatted_molecular_gas_shares_its_energy_by_equipartition() {
        // 64 NO2 rods in a dilute gas (one per 125 A^3), started without
        // rotation and thermostatted to 300 K: the collisions of the soft
        // beads (bead B much stickier than bead A, so the forces are off
        // the COM and exert torques) heat the rotations until the
        // temperature of the 5N - 3 degrees of freedom sits at the
        // target, the translations holding (3N - 3) / (5N - 3) of the
        // kinetic energy and the rotations 2N / (5N - 3).
        let soft = SoftSites {
            core_epsilon: 600.0,
            patch_epsilon: 30.0,
            cutoff: 3.0,
        };
        let mut store = cubic_gas(4, 20.0, 300.0, 14);
        for i in 0..store.len() {
            let v = store.centre_of_mass_velocity(i);
            store.set_velocities(i, v, v);
        }
        let mut rng = random(15);
        let (target, dt) = (300.0, 2.0);
        store.compute_site_forces(&mut soft.force_field());
        let (mut temperatures, mut translation) = (Vec::new(), Vec::new());
        for step in 0..150_000 {
            store.rattle_step(dt, &mut soft.force_field());
            store.svr_step(target, 500.0, dt, &mut rng);
            if step >= 50_000 && step % 10 == 0 {
                temperatures.push(store.temperature());
                translation.push(store.translational_kinetic_energy() / store.kinetic_energy());
            }
        }
        let n = store.len() as f64;
        let share = (3.0 * n - 3.0) / (5.0 * n - 3.0);
        let (t, x) = (mean(&temperatures), mean(&translation));
        assert!((t / target - 1.0).abs() < 0.02, "temperature {t}");
        assert!(
            (x - share).abs() < 0.015,
            "translational share {x} vs {share}"
        );
    }
}
