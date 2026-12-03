//! The kinetic quantities of a box in molecular dynamics: the kinetic
//! energy, its degrees of freedom, the instantaneous temperature and
//! the pressure of the velocities and its tensor; for the point
//! particles of a [`System`] and for the rigid molecules of a
//! [`MoleculeStore`].

use super::anchor_forces::{Tensor, add_outer};
use super::molecules::MoleculeStore;
use crate::system::System;
use crate::units;

impl System {
    /// The kinetic energy of the box in Kelvin.
    pub fn kinetic_energy(&self) -> f64 {
        self.particles
            .iter()
            .map(|p| units::kinetic_kelvin(p.mass(), p.velocity()))
            .sum()
    }

    /// The total energy in Kelvin: the running potential energy plus
    /// the kinetic energy (what the NVE dynamics conserves).
    pub fn total_energy(&self) -> f64 {
        self.etotal + self.kinetic_energy()
    }

    /// The conserved energy in Kelvin: the total energy plus the energy
    /// the thermostat removed since the start of the run
    /// ([`System::thermostat_removed`]); the total energy in NVE. As the
    /// `econserve` of LAMMPS, it stays put in NVT as in NVE, so its drift
    /// is the error of the integration.
    pub fn conserved_energy(&self) -> f64 {
        self.total_energy() + self.thermostat_removed
    }

    /// The degrees of freedom of the kinetic energy, `3 N - 3`: the
    /// velocities start without drift and the dynamics conserves the
    /// total momentum, which takes three.
    pub fn kinetic_dof(&self) -> usize {
        (3 * self.npart()).saturating_sub(3)
    }

    /// The instantaneous kinetic temperature in Kelvin:
    /// `2 Ekin / (Nf kB)` with `Nf` the [`System::kinetic_dof`] - with
    /// the energies in Kelvin, `2 Ekin / Nf`.
    pub fn temperature(&self) -> f64 {
        2.0 * self.kinetic_energy() / self.kinetic_dof().max(1) as f64
    }

    /// The pressure in Kelvin / Angstrom^3 of the velocities
    /// (molecular dynamics): the kinetic term `2 Ekin / (3 V)` plus the
    /// virial term `W / (3 V)`.
    pub fn md_pressure(&self) -> f64 {
        (2.0 * self.kinetic_energy() + self.virial()) / (3.0 * self.box_.volume())
    }

    /// The kinetic tensor `sum_i m v_i ⊗ v_i` in Kelvin (twice the
    /// kinetic energy in its trace).
    pub fn kinetic_tensor(&self) -> Tensor {
        let mut tensor = Tensor::default();
        for p in self.particles.iter() {
            let v = p.velocity();
            let momentum = v.map(|x| x * p.mass() * units::AMU_A2_PER_FS2_IN_K);
            add_outer(&mut tensor, momentum, v);
        }
        tensor
    }

    /// The pressure tensor in Kelvin / Angstrom^3 of the velocities,
    /// `(sum_i m v_i ⊗ v_i + W) / V` with `W` the virial tensor of the
    /// pairs ([`System::pair_virial_tensor`]) and the tail virial, which
    /// is isotropic, on the diagonal: a third of its trace is
    /// [`System::md_pressure`]. It takes a pass over the pairs.
    ///
    /// # Panics
    ///
    /// With the coordination penalty of a Kick potential, whose virial
    /// has no tensor (validation keeps the samplers of the tensor away
    /// from Kick runs).
    pub fn md_pressure_tensor(&self) -> Tensor {
        assert!(
            self.coordination.is_none(),
            "the coordination penalty has no virial tensor"
        );
        let kinetic = self.kinetic_tensor();
        let pairs = self.pair_virial_tensor();
        let (tail, _) = self.tail_total();
        let volume = self.box_.volume();
        std::array::from_fn(|a| {
            std::array::from_fn(|b| {
                let isotropic = if a == b { tail / 3.0 } else { 0.0 };
                (kinetic[a][b] + pairs[a][b] + isotropic) / volume
            })
        })
    }
}

impl MoleculeStore {
    /// The kinetic energy of the sites in Kelvin.
    pub fn kinetic_energy(&self) -> f64 {
        (0..self.len())
            .map(|i| {
                let model = self.model(i);
                units::kinetic_kelvin(model.core_mass, self.core_velocity(i))
                    + units::kinetic_kelvin(model.patch_mass, self.patch_velocity(i))
            })
            .sum()
    }

    /// The kinetic energy of the COM motion in Kelvin.
    pub fn translational_kinetic_energy(&self) -> f64 {
        (0..self.len())
            .map(|i| units::kinetic_kelvin(self.model(i).mass(), self.centre_of_mass_velocity(i)))
            .sum()
    }

    /// The kinetic energy of the rotations in Kelvin: the rest of the
    /// kinetic energy, `m_red |v_p - v_c|^2 / 2` per molecule while the
    /// velocity constraint holds.
    pub fn rotational_kinetic_energy(&self) -> f64 {
        self.kinetic_energy() - self.translational_kinetic_energy()
    }

    /// The degrees of freedom of the kinetic energy, `5 N - 3`: three
    /// translations and two rotations per linear molecule (the bond
    /// constraint takes the sixth), less the three of the total
    /// momentum, which the initial velocities remove and the dynamics
    /// conserves.
    pub fn kinetic_dof(&self) -> usize {
        (5 * self.len()).saturating_sub(3)
    }

    /// The instantaneous kinetic temperature in Kelvin, `2 Ekin / Nf`
    /// with `Nf` the [`MoleculeStore::kinetic_dof`].
    pub fn temperature(&self) -> f64 {
        2.0 * self.kinetic_energy() / self.kinetic_dof().max(1) as f64
    }

    /// The temperature of the COM motion in Kelvin, `2 K_trans / (3 N -
    /// 3)`: the three degrees of freedom of the total momentum are all
    /// translational.
    pub fn translational_temperature(&self) -> f64 {
        let dof = (3 * self.len()).saturating_sub(3).max(1);
        2.0 * self.translational_kinetic_energy() / dof as f64
    }

    /// The temperature of the rotations in Kelvin, `2 K_rot / 2 N`: two
    /// per linear molecule.
    pub fn rotational_temperature(&self) -> f64 {
        self.rotational_kinetic_energy() / self.len().max(1) as f64
    }

    /// The mass density in kg/m^3.
    pub fn density(&self) -> f64 {
        let mass: f64 = (0..self.len()).map(|i| self.model(i).mass()).sum();
        let volume: f64 = self.length().iter().product();
        units::amu_per_a3_to_kg_per_m3(mass / volume)
    }
}

#[cfg(test)]
mod tests {
    use crate::md::anchor_forces::{Tensor, add_outer, trace};
    use crate::md::molecule_testing::lattice_gas;
    use crate::md::molecules::add_scaled;
    use crate::system::testing::{argon, assert_close, ensemble, lj, with_tail};
    use crate::units;

    #[test]
    fn the_temperature_counts_3n_minus_3_degrees_of_freedom() {
        let mut s = ensemble(&[lj()], &[&[64]], 8.0, 0.7, 42);
        s.init_velocities();
        let sys = &s.systems[0];
        assert_eq!(sys.kinetic_dof(), 189);
        assert!((sys.temperature() - 2.0 * sys.kinetic_energy() / 189.0).abs() < 1e-12);
        // The kinetic term of the pressure is 2 Ekin / (3 V).
        let kinetic = sys.md_pressure() - sys.virial() / (3.0 * sys.box_.volume());
        assert!((kinetic - 2.0 * sys.kinetic_energy() / (3.0 * 512.0)).abs() < 1e-12);
    }

    #[test]
    fn the_pair_virial_tensor_of_a_cluster_is_the_sum_of_position_times_force() {
        // Five argon atoms well inside a 30 A box: no pair crosses a
        // face, so `sum_{i<j} r_ij ⊗ f_ij = sum_i x_i ⊗ f_i`, the
        // off-diagonal terms included; its trace is the scalar virial.
        let mut s = ensemble(&[argon()], &[&[5]], 30.0, 87.3, 1);
        let sys = &mut s.systems[0];
        let cluster = [
            [15.0, 15.0, 15.0],
            [18.6, 15.4, 14.1],
            [14.2, 18.9, 15.8],
            [16.1, 14.3, 18.7],
            [12.4, 13.1, 13.6],
        ];
        for (i, x) in cluster.into_iter().enumerate() {
            sys.particles.get_mut(i).set_position(x);
        }
        sys.compute_forces();
        let mut expected = Tensor::default();
        for (x, f) in cluster.iter().zip(sys.particles.forces()) {
            add_outer(&mut expected, *x, *f);
        }
        let virial = sys.pair_virial_tensor();
        for a in 0..3 {
            for b in 0..3 {
                assert_close(virial[a][b], expected[a][b], 1e-9, &format!("W[{a}][{b}]"));
                assert_close(virial[a][b], virial[b][a], 1e-12, "symmetric");
            }
        }
        assert!(virial[0][1].abs() > 1.0, "a shear virial to test");
        assert_close(trace(&virial), sys.vtotal, 1e-9, "trace");
    }

    #[test]
    fn a_third_of_the_trace_of_the_pressure_tensor_is_the_pressure() {
        // Liquid argon with tail corrections and Boltzmann velocities.
        let mut s = ensemble(&[with_tail(argon())], &[&[108]], 17.6, 87.3, 7);
        s.init_velocities();
        let sys = &mut s.systems[0];
        assert!(sys.has_tail());
        sys.compute_forces();
        let tensor = sys.md_pressure_tensor();
        assert_close(trace(&tensor) / 3.0, sys.md_pressure(), 1e-10, "pressure");
        let kinetic = sys.kinetic_tensor();
        assert_close(
            trace(&kinetic),
            2.0 * sys.kinetic_energy(),
            1e-10,
            "kinetic",
        );
    }

    #[test]
    fn rigid_molecules_count_5n_minus_3_degrees_of_freedom() {
        // 27 molecules: 132 degrees of freedom. The rotational energy is
        // m_red |v_p - v_c|^2 / 2 per molecule.
        let store = lattice_gas(3, 300.0, 4);
        assert_eq!(store.kinetic_dof(), 132);
        assert!((store.temperature() - 2.0 * store.kinetic_energy() / 132.0).abs() < 1e-9);
        let rotation: f64 = (0..store.len())
            .map(|i| {
                let relative = add_scaled(store.patch_velocity(i), -1.0, store.core_velocity(i));
                units::kinetic_kelvin(store.model(i).reduced_mass(), relative)
            })
            .sum();
        assert!((store.rotational_kinetic_energy() - rotation).abs() < 1e-9 * rotation);
    }
}
