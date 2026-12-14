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
//! particles ([`System::kinetic_dof`]), `5 N - 3` for the patchy
//! monomers ([`MoleculeStore::kinetic_dof`]). `alpha` takes the sign
//! of `R1 + sqrt(c / ((1 - c) k))`. One factor for all particles keeps
//! a zero total momentum zero. The kinetic energy the thermostat takes
//! out, `K (1 - alpha2)`, is returned, so the potential plus kinetic energy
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
    /// [`MoleculeStore::svr_step`] with one thermostat for the translation
    /// of the centres (`3 N - 3` degrees of freedom) and one for the
    /// rotations (`2 N`), each relaxing its own kinetic energy to its
    /// canonical distribution with `tau` (the two are independent in the
    /// canonical ensemble, so their product is canonical): the split of
    /// the kinetic energy relaxes too. The total kinetic energy removed.
    pub fn svr_step_separate<R: RngExt + ?Sized>(
        &mut self,
        temperature: f64,
        tau: f64,
        dt: f64,
        rng: &mut R,
    ) -> f64 {
        let n = self.len();
        let translation = self.translational_kinetic_energy();
        let rotation = self.rotational_kinetic_energy();
        let mut removed = 0.0;
        let dof = (3 * n).saturating_sub(3);
        if let Some(Rescaling { alpha, alpha2 }) =
            svr_rescaling(translation, dof, temperature, tau, dt, rng)
        {
            self.scale_translation(alpha);
            removed += translation * (1.0 - alpha2);
        }
        if let Some(Rescaling { alpha, alpha2 }) =
            svr_rescaling(rotation, 2 * n, temperature, tau, dt, rng)
        {
            self.scale_rotation(alpha);
            removed += rotation * (1.0 - alpha2);
        }
        removed
    }

    /// Scale the translation and the rotations apart to exactly their
    /// equipartition kinetic energies at `temperature` (`(3 N - 3) / 2`
    /// and `2 N / 2` times k T): the hand-over of an equilibration to an
    /// NVE production at the target temperature rather than at the last
    /// draw of the thermostat, whose kinetic energy fluctuates by
    /// `(2 / f)^(1/2)` (2 % of T for N = 1024). Returns the kinetic energy
    /// removed (K), as the SVR steps do. A part without kinetic energy
    /// stays as it is.
    pub fn rescale_to_temperature(&mut self, temperature: f64) -> f64 {
        let n = self.len();
        let translation = self.translational_kinetic_energy();
        let rotation = self.rotational_kinetic_energy();
        let mut removed = 0.0;
        let target = 0.5 * (3 * n).saturating_sub(3) as f64 * temperature;
        if translation > 0.0 {
            self.scale_translation((target / translation).sqrt());
            removed += translation - target;
        }
        let target = 0.5 * (2 * n) as f64 * temperature;
        if rotation > 0.0 {
            self.scale_rotation((target / rotation).sqrt());
            removed += rotation - target;
        }
        removed
    }

    /// [`System::svr_step`] for the patchy monomers, with their `5 N -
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
    use crate::md::molecule_testing::{SoftPatches, cubic_gas, lattice_gas, random};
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
    fn the_molecular_kinetic_energy_relaxes_to_6n_minus_3_degrees_of_freedom() {
        // The thermostat alone on 27 monomers started at twice the
        // target: the canonical distribution of Nf = 5N - 3 = 132 degrees
        // of freedom, mean Nf T / 2 and variance Nf T^2 / 2; the total
        // momentum stays zero.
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
        let p = store.total_momentum();
        assert!(p.iter().all(|x| x.abs() < 1e-12), "momentum {p:?}");
    }

    #[test]
    fn the_rescale_sets_each_part_to_its_equipartition_energy() {
        // 27 monomers at 600 K with the rotations a hundred times slower:
        // after the rescale to 300 K the translation holds (3N - 3) kT / 2,
        // the rotations 2N kT / 2, the removed energy is the change of the
        // kinetic energy and the momentum stays zero.
        let mut store = lattice_gas(3, 600.0, 7);
        store.scale_rotation(0.01);
        let before = store.kinetic_energy();
        let removed = store.rescale_to_temperature(300.0);
        let n = store.len() as f64;
        let t = store.translational_kinetic_energy();
        let r = store.rotational_kinetic_energy();
        assert!(
            (t / (0.5 * (3.0 * n - 3.0) * 300.0) - 1.0).abs() < 1e-12,
            "{t}"
        );
        assert!((r / (0.5 * 2.0 * n * 300.0) - 1.0).abs() < 1e-12, "{r}");
        assert!((before - removed - store.kinetic_energy()).abs() < 1e-9 * before);
        let p = store.total_momentum();
        assert!(p.iter().all(|x| x.abs() < 1e-12), "momentum {p:?}");
    }

    #[test]
    fn the_separate_thermostats_relax_the_translation_and_the_rotations_apart() {
        // The two thermostats alone (no time steps: no exchange between
        // translation and rotation) on 27 monomers started at 600 K with
        // the rotations a hundred times slower: each kinetic energy reaches
        // its own canonical distribution, 3N - 3 = 78 and 2N = 54 degrees of
        // freedom. The removed energy is the change of the kinetic energy;
        // the momentum stays zero. A single thermostat on the sum keeps the
        // split it found (here the rotations at 1e-4 of their share).
        let cold = |seed| {
            let mut store = lattice_gas(3, 600.0, seed);
            store.scale_rotation(0.01);
            store
        };
        let mut store = cold(12);
        let mut rng = random(21);
        let target = 300.0;
        let (mut translation, mut rotation) = (Vec::new(), Vec::new());
        for step in 0..60_000 {
            let before = store.kinetic_energy();
            let removed = store.svr_step_separate(target, 2.0, 1.0, &mut rng);
            let after = store.kinetic_energy();
            assert!((before - removed - after).abs() < 1e-9 * (1.0 + before));
            if step >= 1000 {
                translation.push(store.translational_kinetic_energy());
                rotation.push(store.rotational_kinetic_energy());
            }
        }
        for (samples, nf) in [(&translation, 78.0), (&rotation, 54.0)] {
            let m = mean(samples);
            let var = samples.iter().map(|k| (k - m).powi(2)).sum::<f64>() / samples.len() as f64;
            let (mean_ref, var_ref) = (0.5 * nf * target, 0.5 * nf * target * target);
            assert!((m / mean_ref - 1.0).abs() < 0.01, "mean {m} vs {mean_ref}");
            assert!(
                (var / var_ref - 1.0).abs() < 0.08,
                "variance {var} vs {var_ref}"
            );
        }
        let p = store.total_momentum();
        assert!(p.iter().all(|x| x.abs() < 1e-12), "momentum {p:?}");
        let mut store = cold(12);
        let share = store.rotational_kinetic_energy() / store.kinetic_energy();
        for _ in 0..1000 {
            store.svr_step(target, 2.0, 1.0, &mut rng);
        }
        let after = store.rotational_kinetic_energy() / store.kinetic_energy();
        assert!((after / share - 1.0).abs() < 1e-9, "{after} vs {share}");
    }

    #[test]
    fn a_thermostatted_molecular_gas_shares_its_energy_by_equipartition() {
        // 64 monomers in a gas (one per 43 A^3), started without
        // rotation and thermostatted to 300 K: the torques of the
        // orientational term of the collisions heat the rotations until
        // the temperature of the 5N - 3 degrees of freedom sits at the
        // target, the translations holding (3N - 3) / (5N - 3) of the
        // kinetic energy and the rotations 2N / (5N - 3).
        let soft = SoftPatches {
            core_epsilon: 600.0,
            patch_epsilon: 600.0,
            cutoff: 4.0,
        };
        let mut store = cubic_gas(4, 14.0, 300.0, 14);
        for i in 0..store.len() {
            let v = store.centre_of_mass_velocity(i);
            store.set_velocities(i, v, [0.0; 3]);
        }
        let mut rng = random(15);
        let (target, dt) = (300.0, 2.0);
        store.compute_forces(&mut soft.force_field());
        let (mut temperatures, mut translation) = (Vec::new(), Vec::new());
        for step in 0..150_000 {
            store.md_step(dt, &mut soft.force_field());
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
