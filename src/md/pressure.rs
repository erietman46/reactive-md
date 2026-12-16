//! The pressure of the patchy monomers at the end of a time step
//! ([`MolecularPressure`]):
//!
//! ```text
//! P V = sum_i m V_i ⊗ V_i + W_mol        (V_i the centre velocities)
//! ```
//!
//! with the virial `W_mol = sum_i x_i ⊗ F_i` about the centres of mass
//! `x_i` of the force pass (`crate::md::patchy_forces`), split there into
//! its Lennard-Jones ("core"), bond ("patch") and offset terms (the last
//! only for cores off the centres of mass, the core-and-dummy form). The
//! rotations (the angular velocities and the torques) do not enter the
//! pressure. The scalar pressure is a third of the trace, `P =
//! (2 K_trans + tr W_mol) / 3V`. The tensor is not symmetric when the
//! patches exert torques; its off-diagonal elements are the
//! conventional molecular stress of the Green-Kubo viscosity. The
//! pressure tensor here is that of the positive-compression convention:
//! the Cauchy stress is its negative. Units: Kelvin / Angstrom^3.

use super::molecules::MoleculeStore;
use super::patchy_forces::{Tensor, Virials, add_outer, trace};
use crate::units;

impl MoleculeStore {
    /// The kinetic tensor of the centre motion, `sum_i m V_i ⊗ V_i` in
    /// Kelvin (twice the translational kinetic energy in its trace).
    pub fn translational_kinetic_tensor(&self) -> Tensor {
        let mut tensor = Tensor::default();
        for i in 0..self.len() {
            let v = self.centre_of_mass_velocity(i);
            let p = v.map(|x| x * self.model(i).mass * units::AMU_A2_PER_FS2_IN_K);
            add_outer(&mut tensor, p, v);
        }
        tensor
    }
}

/// The pressure tensor of the monomers in Kelvin / Angstrom^3 (see the
/// module documentation).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MolecularPressure {
    /// `P`: the kinetic tensor of the centres and the molecular virial.
    pub molecular: Tensor,
}

impl MolecularPressure {
    /// The pressure tensor of `store` with the virials `virials` of its
    /// last force pass.
    pub fn of(store: &MoleculeStore, virials: &Virials) -> MolecularPressure {
        let volume: f64 = store.length().iter().product();
        let translation = store.translational_kinetic_tensor();
        MolecularPressure {
            molecular: std::array::from_fn(|a| {
                std::array::from_fn(|b| (translation[a][b] + virials.molecular[a][b]) / volume)
            }),
        }
    }

    /// The scalar pressure, a third of the trace of `P`.
    pub fn molecular_scalar(&self) -> f64 {
        trace(&self.molecular) / 3.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::molecule_testing::{argon_molecules, model_fluid};
    use crate::system::testing::{argon, assert_close, ensemble};

    #[test]
    fn the_scalar_pressure_is_the_kinetic_and_the_virial_term() {
        // 128 monomers at rho* = 0.4 after a few steps.
        let (mut store, mut forces) = model_fluid(128, 0.4, 300.0, 7);
        for _ in 0..50 {
            store.md_step(1.0, &mut forces.force_field());
        }
        let virials = forces.virials(&store);
        let pressure = MolecularPressure::of(&store, &virials);
        let volume: f64 = store.length().iter().product();
        let expected = (2.0 * store.translational_kinetic_energy() + trace(&virials.molecular))
            / (3.0 * volume);
        assert_close(pressure.molecular_scalar(), expected, 1e-12, "pressure");
        assert_close(
            trace(&store.translational_kinetic_tensor()),
            2.0 * store.translational_kinetic_energy(),
            1e-12,
            "kinetic",
        );
    }

    #[test]
    fn lennard_jones_monomers_have_the_pressure_tensor_of_the_atoms() {
        // Liquid argon as monomers without patches: the pressure tensor
        // of the point particles.
        let mut s = ensemble(&[argon()], &[&[108]], 17.6, 87.3, 7);
        s.init_velocities();
        let sys = &mut s.systems[0];
        sys.compute_forces();
        let expected = sys.md_pressure_tensor();
        let (store, forces) = argon_molecules(&s, 3);
        let pressure = MolecularPressure::of(&store, &forces.virials(&store));
        for (a, (got, want)) in pressure.molecular.iter().zip(&expected).enumerate() {
            for (b, (x, y)) in got.iter().zip(want).enumerate() {
                assert_close(*x, *y, 1e-9, &format!("P[{a}][{b}]"));
            }
        }
    }
}
