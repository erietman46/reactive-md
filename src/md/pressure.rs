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
//! the COM `e = (m_p / m) d` from the core, the two differ by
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
//! that is the trace over `m_red`. That is the bond-length constraint
//! solved for its multiplier, `lambda a^2 = m_red |u|^2 + d . (m_c f_p -
//! m_p f_c) / m` ([`MoleculeStore::set_continuous_multipliers`]). With
//! that multiplier the two scalar pressures are equal to rounding.
//!
//! **The time level.** The pressure at the end of a step takes the
//! multiplier of that step's velocity constraint, `lambda_velocity`,
//! which acts on the bonds `d(t + dt)` (see `crate::md::rattle`). It is
//! the multiplier above with the drift velocity `(d(t + dt) - d(t)) /
//! dt` in place of `u(t + dt)`, an `O(dt)` difference of the rotational
//! kinetic energy at each step whose mean vanishes to `O(dt^2)`: the
//! scalar site pressure scatters about the molecular one by that much
//! and agrees with it on average.
//!
//! **Which one.** The molecular pressure has no constraint force in it:
//! it is exact at the end of the step, free of the stiff fluctuations
//! of the multipliers, and the conventional molecular stress of the
//! Green-Kubo viscosity. The site pressure checks it. Units: Kelvin /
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
    use crate::md::molecule_testing::no2_fluid;

    /// The scalar pressures (molecular, site) of `store` and the force
    /// pass `forces` that filled its forces.
    fn scalars(store: &MoleculeStore, forces: &AnchorForces) -> (f64, f64) {
        let pressure = MolecularPressure::of(store, &forces.virials(store));
        (pressure.molecular_scalar(), pressure.site_scalar())
    }

    #[test]
    fn the_pressures_are_equal_with_the_multipliers_of_the_continuous_dynamics() {
        let (mut store, mut forces) = no2_fluid(128, 0.4, 300.0, 7);
        for _ in 0..50 {
            store.rattle_step(1.0, &mut forces.force_field());
        }
        store.set_continuous_multipliers();
        let (molecular, site) = scalars(&store, &forces);
        // The scale of the terms that cancel: the kinetic pressure.
        let volume: f64 = store.length().iter().product();
        let scale = 2.0 * store.kinetic_energy() / (3.0 * volume);
        assert!(
            (molecular - site).abs() < 1e-12 * scale,
            "{molecular} vs {site} (scale {scale})"
        );
    }

    #[test]
    fn the_site_pressure_scatters_about_the_molecular_one_by_order_dt() {
        // NVE of 128 NO2 at rho* = 0.4 over 1 ps: per step the site
        // pressure (the multipliers of the step's end) less the molecular
        // one. Its mean vanishes within the noise of the pressure, its
        // spread halves with the time step.
        let mut spreads = Vec::new();
        for dt in [1.0, 0.5] {
            let (mut store, mut forces) = no2_fluid(128, 0.4, 300.0, 13);
            let steps = (1000.0 / dt) as usize;
            let (mut differences, mut pressures) = (Vec::new(), Vec::new());
            for _ in 0..steps {
                store.rattle_step(dt, &mut forces.force_field());
                let (molecular, site) = scalars(&store, &forces);
                differences.push(site - molecular);
                pressures.push(molecular);
            }
            let mean = |x: &[f64]| x.iter().sum::<f64>() / x.len() as f64;
            let spread = |x: &[f64]| {
                let m = mean(x);
                (x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / x.len() as f64).sqrt()
            };
            let (bias, noise) = (mean(&differences), spread(&pressures));
            eprintln!(
                "dt {dt} fs: mean P_site - P_mol {bias:.3e}, its spread {:.3e}, spread of P_mol {noise:.3e} K/A^3",
                spread(&differences)
            );
            assert!(bias.abs() < 1e-3 * noise, "{bias} vs {noise}");
            spreads.push(spread(&differences));
        }
        let ratio = spreads[0] / spreads[1];
        assert!((1.6..2.5).contains(&ratio), "{spreads:?}");
    }
}
