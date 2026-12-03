//! The pressure of the rigid molecules at the end of a time step, in two
//! formulations ([`MolecularPressure`]):
//!
//! ```text
//! molecular: P_mol  V = sum_i M v_i ⊗ v_i       + W_mol                    (v_i the COM velocities)
//! site:      P_site V = sum_sites m v ⊗ v       + W_site + W_constraint
//! ```
//!
//! with the virials `W_mol` and `W_site` of the force pass
//! (`crate::md::anchor_forces`) and the constraint virial `W_constraint
//! = -sum_i lambda_i d_i ⊗ d_i` of the bond forces (`crate::md::rattle`).
//! The scalar pressure is a third of the trace: `P_mol = (2 K_trans + tr
//! W_mol) / 3V` with `3N - 3` translational degrees of freedom, `P_site =
//! (2 K + tr W_site + tr W_constraint) / 3V` with all `5N - 3`.
//!
//! **Why they agree.** With `u = v_p - v_c`, `m_red = m_c m_p / m` and
//! the COM `e = (m_p / m) d` from the core, the kinetic tensors differ
//! by the rotation, `sum_i m_red u ⊗ u` (`2 K_rot` in the trace), and
//! the virials by `W_site - W_mol = sum_i d ⊗ (m_c f_p - m_p f_c) / m`
//! (`crate::md::anchor_forces`), so
//!
//! ```text
//! (P_site - P_mol) V = sum_i [ m_red u ⊗ u + d ⊗ (m_c f_p - m_p f_c) / m - lambda d ⊗ d ]
//!                    = d/dt sum_i m_red d ⊗ u,
//! ```
//!
//! since `m_red du/dt = (m_c f_p - m_p f_c) / m - lambda d` (the site
//! forces of the potential and the bond force `-lambda d` on the
//! patch). The difference is a total time derivative of a bounded
//! quantity, so the two tensors have the same mean and the same
//! Green-Kubo integrals. Its trace vanishes at every instant: `d . u =
//! 0` holds at all times, so its derivative `|u|^2 + d . du/dt` does, and
//! that is the trace over `m_red`. In the virials,
//!
//! ```text
//! tr W_mol = tr W_site + tr W_constraint + 2 K_rot,
//! ```
//!
//! which is the bond-length constraint solved for its multiplier,
//! `lambda |d|^2 = m_red |u|^2 + d . (m_c f_p - m_p f_c) / m`.
//!
//! **The time level.** The identity holds for the multiplier of the
//! state the pressure is sampled in: its positions, velocities and
//! forces. [`MoleculeStore::constraint_virial`] takes exactly that
//! multiplier ([`MoleculeStore::continuous_multiplier`]), so the two
//! scalar pressures are equal to rounding at every sample: at the end
//! of a time step, after a velocity rescaling of the thermostat (which
//! changes `|u|^2` but no force) and at the start of a run. The
//! multiplier of a step's own velocity constraint, `lambda_velocity`,
//! would not do: it is the multiplier above with the drift velocity
//! `(d(t + dt) - d(t)) / dt` in place of `u(t + dt)` (see
//! `crate::md::rattle`), an `O(dt)` difference of the rotational
//! kinetic energy at each step (whose mean vanishes to `O(dt^2)`), and
//! it is stale after a rescaling.
//!
//! **Which one.** The molecular pressure has no constraint force in it,
//! and it is the conventional molecular stress of the Green-Kubo
//! viscosity; the off-diagonal elements of the site pressure differ
//! from it by the time derivative above. The site pressure checks it. Units: Kelvin /
//! Angstrom^3.

use super::anchor_forces::{Tensor, Virials, add_outer, trace};
use super::molecules::MoleculeStore;
use crate::units;

impl MoleculeStore {
    /// The kinetic tensor of the COM motion, `sum_i M v_i ⊗ v_i` in
    /// Kelvin (twice the translational kinetic energy in its trace).
    pub fn translational_kinetic_tensor(&self) -> Tensor {
        let mut tensor = Tensor::default();
        for i in 0..self.len() {
            let v = self.centre_of_mass_velocity(i);
            let p = v.map(|x| x * self.model(i).mass() * units::AMU_A2_PER_FS2_IN_K);
            add_outer(&mut tensor, p, v);
        }
        tensor
    }

    /// The kinetic tensor of the sites, `sum_sites m v ⊗ v` in Kelvin
    /// (twice the kinetic energy in its trace).
    pub fn site_kinetic_tensor(&self) -> Tensor {
        let mut tensor = Tensor::default();
        for i in 0..self.len() {
            let model = self.model(i);
            for (mass, v) in [
                (model.core_mass, self.core_velocity(i)),
                (model.patch_mass, self.patch_velocity(i)),
            ] {
                let p = v.map(|x| x * mass * units::AMU_A2_PER_FS2_IN_K);
                add_outer(&mut tensor, p, v);
            }
        }
        tensor
    }
}

/// The two pressure tensors of the rigid molecules in Kelvin /
/// Angstrom^3 (see the module documentation).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MolecularPressure {
    /// `P_mol`: the COM kinetic tensor and the molecular virial.
    pub molecular: Tensor,
    /// `P_site`: the site kinetic tensor, the site virial and the
    /// constraint virial.
    pub site: Tensor,
}

impl MolecularPressure {
    /// The pressure tensors of `store` with the virials `virials` of its
    /// last force pass and its constraint virial.
    pub fn of(store: &MoleculeStore, virials: &Virials) -> MolecularPressure {
        let volume: f64 = store.length().iter().product();
        let (translation, sites) = (
            store.translational_kinetic_tensor(),
            store.site_kinetic_tensor(),
        );
        let constraint = store.constraint_virial();
        MolecularPressure {
            molecular: std::array::from_fn(|a| {
                std::array::from_fn(|b| (translation[a][b] + virials.molecular[a][b]) / volume)
            }),
            site: std::array::from_fn(|a| {
                std::array::from_fn(|b| {
                    (sites[a][b] + virials.site[a][b] + constraint[a][b]) / volume
                })
            }),
        }
    }

    /// The scalar molecular pressure, a third of the trace of `P_mol`.
    pub fn molecular_scalar(&self) -> f64 {
        trace(&self.molecular) / 3.0
    }

    /// The scalar site pressure, a third of the trace of `P_site`.
    pub fn site_scalar(&self) -> f64 {
        trace(&self.site) / 3.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::AnchorForces;
    use crate::md::molecule_testing::{no2_fluid, random};
    use crate::system::norm2;

    fn volume(store: &MoleculeStore) -> f64 {
        store.length().iter().product()
    }

    /// For the state of `store` (forces filled by `forces`): `P_site -
    /// P_mol` times `3V` and the defect `tr W_site + tr W_constraint + 2
    /// K_rot - tr W_mol` of the virial identity, both over the magnitude
    /// of the terms that cancel in them.
    fn relative_deviations(store: &MoleculeStore, forces: &AnchorForces) -> (f64, f64) {
        let virials = forces.virials(store);
        let pressure = MolecularPressure::of(store, &virials);
        let (molecular, site) = (trace(&virials.molecular), trace(&virials.site));
        let constraint = trace(&store.constraint_virial());
        let rotation = 2.0 * store.rotational_kinetic_energy();
        let scale = molecular.abs() + site.abs() + constraint.abs() + 2.0 * store.kinetic_energy();
        let pressures =
            3.0 * volume(store) * (pressure.site_scalar() - pressure.molecular_scalar());
        let identity = site + constraint + rotation - molecular;
        (pressures.abs() / scale, identity.abs() / scale)
    }

    #[test]
    fn the_site_pressure_is_the_molecular_one_at_every_sample_of_nve_and_nvt() {
        // 128 NO2 at rho* = 0.4: the fresh start, 300 NVE steps of 1 fs
        // from 300 K, then 300 NVT steps towards 450 K with a short time
        // constant, so the thermostat rescales the velocities noticeably
        // after every step.
        let (mut store, mut forces) = no2_fluid(128, 0.4, 300.0, 7);
        let mut rng = random(11);
        let mut worst = relative_deviations(&store, &forces);
        let mut rescaled = 0.0_f64;
        for step in 0..600 {
            store.rattle_step(1.0, &mut forces.force_field());
            if step >= 300 {
                let removed = store.svr_step(450.0, 20.0, 1.0, &mut rng);
                rescaled = rescaled.max(removed.abs() / store.kinetic_energy());
            }
            let (pressures, identity) = relative_deviations(&store, &forces);
            assert!(
                pressures < 1e-12,
                "step {step}: P_site - P_mol {pressures:e}"
            );
            assert!(
                identity < 1e-12,
                "step {step}: virial identity {identity:e}"
            );
            worst = (worst.0.max(pressures), worst.1.max(identity));
        }
        eprintln!(
            "largest relative |P_site - P_mol| {:.1e}, virial identity {:.1e}",
            worst.0, worst.1
        );
        assert!(rescaled > 1e-3, "the thermostat acted: {rescaled}");
    }

    #[test]
    fn the_multipliers_of_the_time_step_are_order_dt_off_the_stored_state() {
        // NVE of 128 NO2 at rho* = 0.4 over 1 ps: per step the scalar
        // pressure of the constraint virial `-sum lambda_velocity |d|^2`
        // of the step's own multipliers less that of the stored state
        // (the multipliers of the continuous dynamics). Its mean vanishes
        // within the noise of the pressure, its spread halves with the
        // time step: the step's multipliers would make the site pressure
        // scatter about the molecular one by O(dt).
        let mut spreads = Vec::new();
        for dt in [1.0, 0.5] {
            let (mut store, mut forces) = no2_fluid(128, 0.4, 300.0, 13);
            let steps = (1000.0 / dt) as usize;
            let (mut differences, mut pressures) = (Vec::new(), Vec::new());
            for _ in 0..steps {
                store.rattle_step(dt, &mut forces.force_field());
                let step: f64 = store
                    .bonds()
                    .iter()
                    .zip(store.lambda_velocity())
                    .map(|(&d, &lambda)| -lambda * norm2(d))
                    .sum();
                let stored = trace(&store.constraint_virial());
                differences.push((step - stored) / (3.0 * volume(&store)));
                let pressure = MolecularPressure::of(&store, &forces.virials(&store));
                pressures.push(pressure.molecular_scalar());
            }
            let mean = |x: &[f64]| x.iter().sum::<f64>() / x.len() as f64;
            let spread = |x: &[f64]| {
                let m = mean(x);
                (x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / x.len() as f64).sqrt()
            };
            let (bias, noise) = (mean(&differences), spread(&pressures));
            eprintln!(
                "dt {dt} fs: mean difference {bias:.3e}, its spread {:.3e}, spread of P_mol {noise:.3e} K/A^3",
                spread(&differences)
            );
            assert!(bias.abs() < 1e-3 * noise, "{bias} vs {noise}");
            spreads.push(spread(&differences));
        }
        let ratio = spreads[0] / spreads[1];
        assert!((1.6..2.5).contains(&ratio), "{spreads:?}");
    }
}
