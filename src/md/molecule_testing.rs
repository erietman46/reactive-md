//! The fixtures of the patchy-monomer tests: the model monomer, a
//! lattice of monomers and a soft anisotropic force field that stands in
//! for the real pair potential; a fluid of monomers under a PatchyLJ
//! model, as a run starts it; argon as monomers under the Lennard-Jones
//! limit of the PatchyLJ potential.

use super::molecules::{
    MoleculeStore, MonomerForces, MonomerModel, add_scaled, random_orientation,
};
use super::patchy_forces::PatchyForces;
use crate::input::RandomGenerator;
use crate::potentials::{CoreTail, LJ_MINIMUM, MODEL_SIGMA, PatchyLj, PatchyLjParams};
use crate::random::Generator;
use crate::system::{Ensemble, dot, norm2};

/// The edge in Angstrom of the box of `count` monomers at the reduced
/// density `density` (`rho* = N sigma^3 / V`, `sigma` of the models).
pub fn model_box(count: usize, density: f64) -> f64 {
    (count as f64 / density).cbrt() * MODEL_SIGMA
}

/// `count` model monomers at the reduced density `density`, placed as a
/// run places them (centres at least 0.9 sigma apart, uniform
/// orientations), with the initial velocities of `temperature`, and the
/// force pass of the PatchyLJ model `w_1 = -3`, `Delta W = 7` (skin 2 A)
/// with the forces of their positions.
pub fn model_fluid(
    count: usize,
    density: f64,
    temperature: f64,
    seed: u32,
) -> (MoleculeStore, PatchyForces) {
    patchy_fluid(-3.0, 7.0, count, density, temperature, seed)
}

/// [`model_fluid`] under the PatchyLJ model `(well, barrier)` of the
/// table (sigma and epsilon of the models).
pub fn patchy_fluid(
    well: f64,
    barrier: f64,
    count: usize,
    density: f64,
    temperature: f64,
    seed: u32,
) -> (MoleculeStore, PatchyForces) {
    let mut rng = random(seed);
    let mut store = MoleculeStore::new([model_box(count, density); 3], vec![monomer()]);
    store
        .insert_random_apart(count, 0, 0.9 * MODEL_SIGMA, &mut rng)
        .expect("room for the molecules");
    store.init_velocities(temperature, &mut rng);
    let kernel = PatchyLj::model(well, barrier).expect("a tabulated model");
    let mut forces = PatchyForces::new(kernel, 2.0);
    store.compute_forces(&mut forces.force_field());
    (store, forces)
}

/// The box edge of the test stores in Angstrom: at least twice the
/// soft cut-off.
pub const BOX: f64 = 14.0;

/// The model monomer: 46.0055 amu (NO2), a uniform sphere of diameter
/// sigma = 3.727 A.
pub fn monomer() -> MonomerModel {
    MonomerModel::sphere(46.0055, MODEL_SIGMA)
}

/// The MT19937 generator seeded with `seed`.
pub fn random(seed: u32) -> Generator {
    Generator::new(RandomGenerator::Mt19937, seed)
}

/// `per_edge^3` model monomers with their centres on a simple cubic
/// lattice filling a box of edge [`BOX`], random orientations and the
/// initial velocities of `temperature`.
pub fn lattice_gas(per_edge: usize, temperature: f64, seed: u32) -> MoleculeStore {
    cubic_gas(per_edge, BOX, temperature, seed)
}

/// [`lattice_gas`] in a box of edge `box_len`.
pub fn cubic_gas(per_edge: usize, box_len: f64, temperature: f64, seed: u32) -> MoleculeStore {
    let mut rng = random(seed);
    let mut store = MoleculeStore::new([box_len; 3], vec![monomer()]);
    let step = box_len / per_edge as f64;
    let at = |i: usize| (i as f64 + 0.5) * step;
    for n in 0..per_edge.pow(3) {
        let core = [
            at(n / (per_edge * per_edge)),
            at(n / per_edge % per_edge),
            at(n % per_edge),
        ];
        store.push(core, random_orientation(&mut rng), 0);
    }
    store.init_velocities(temperature, &mut rng);
    store
}

/// A smooth anisotropic pair potential of the centre displacement `R =
/// c_j - c_i` and the orientations,
///
/// ```text
/// U = s_0(R) + a_i a_j s_1(R),   a_i = n_i . R / r_c,   a_j = -n_j . R / r_c,
/// s(R) = epsilon (3 x^6 - 2 x^3),   x = 1 - R^2 / r_c^2,
/// ```
///
/// repulsive at short range with a well of `-epsilon_0 / 3`, made deeper
/// for facing orientations by the second term; every force and torque
/// vanishes smoothly at the cut-off `r_c`.
#[derive(Debug, Clone, Copy)]
pub struct SoftPatches {
    /// `epsilon_0` of the isotropic term in Kelvin.
    pub core_epsilon: f64,
    /// `epsilon_1` of the orientational term in Kelvin.
    pub patch_epsilon: f64,
    /// The cut-off in Angstrom.
    pub cutoff: f64,
}

impl Default for SoftPatches {
    fn default() -> SoftPatches {
        SoftPatches {
            core_epsilon: 300.0,
            patch_epsilon: 600.0,
            cutoff: 5.5,
        }
    }
}

impl SoftPatches {
    /// The force field of the time step.
    pub fn force_field(&self) -> impl FnMut(&MoleculeStore, &mut MonomerForces) -> f64 + '_ {
        |store, forces| self.add_forces(store, forces)
    }

    /// `s(R^2)` and `ds / d(R^2)` of depth `epsilon`.
    fn smooth(&self, epsilon: f64, r2: f64) -> (f64, f64) {
        let rc2 = self.cutoff * self.cutoff;
        let x = 1.0 - r2 / rc2;
        (
            epsilon * (3.0 * x.powi(6) - 2.0 * x.powi(3)),
            -epsilon * (18.0 * x.powi(5) - 6.0 * x * x) / rc2,
        )
    }

    /// Add the forces of every pair to `forces`; the energy.
    fn add_forces(&self, store: &MoleculeStore, forces: &mut MonomerForces) -> f64 {
        let rc2 = self.cutoff * self.cutoff;
        let inv_rc = 1.0 / self.cutoff;
        let mut energy = 0.0;
        for i in 0..store.len() {
            for j in i + 1..store.len() {
                let r = store.core_displacement(j, i);
                let r2 = norm2(r);
                if r2 >= rc2 {
                    continue;
                }
                let (n_i, n_j) = (store.orientation(i), store.orientation(j));
                let (a_i, a_j) = (dot(n_i, r) * inv_rc, -dot(n_j, r) * inv_rc);
                let (s0, ds0) = self.smooth(self.core_epsilon, r2);
                let (s1, ds1) = self.smooth(self.patch_epsilon, r2);
                energy += s0 + a_i * a_j * s1;
                // dU/dR: the force on centre i (R = c_j - c_i), minus it on j.
                let radial = 2.0 * (ds0 + a_i * a_j * ds1);
                let grad: [f64; 3] = std::array::from_fn(|k| {
                    radial * r[k] + s1 * inv_rc * (a_j * n_i[k] - a_i * n_j[k])
                });
                forces.centre[i] = add_scaled(forces.centre[i], 1.0, grad);
                forces.centre[j] = add_scaled(forces.centre[j], -1.0, grad);
                // -dU/dn_i and -dU/dn_j.
                forces.orientation[i] = add_scaled(forces.orientation[i], -s1 * a_j * inv_rc, r);
                forces.orientation[j] = add_scaled(forces.orientation[j], s1 * a_i * inv_rc, r);
            }
        }
        energy
    }
}

/// The PatchyLJ potential in its Lennard-Jones limit with the
/// parameters of [`crate::system::testing::argon`] (epsilon 119.8 K,
/// sigma 3.405 A, cut at 8.5 A and shifted there): the bond of the model
/// `w_1 = -3`, `Delta W = 7` on a patch of half a degree, so two patches
/// practically never face each other (a pair falls inside both cones
/// with probability `((1 - cos 0.75 deg) / 2)^2 ~ 2e-9`), every pair is
/// plain Lennard-Jones of the centres and the orientations feel no
/// torque.
pub fn lennard_jones_monomers() -> PatchyLj {
    let (sigma, epsilon) = (3.405, 119.8);
    PatchyLj::new(PatchyLjParams {
        patch_angle: 0.5,
        patch_width: 0.25,
        bond_cutoff: LJ_MINIMUM * sigma,
        cutoff: 8.5,
        tail: CoreTail::Shifted,
        ..PatchyLjParams::model_reduced(-3.0, 7.0)
            .expect("a tabulated model")
            .scaled(sigma, epsilon)
    })
    .expect("valid parameters")
}

/// The point particles of box 1 of `ens` as patchy monomers of the argon
/// mass (random orientations, spheres of diameter sigma): every centre
/// at its particle with its velocity, no rotation, under
/// [`lennard_jones_monomers`] with the forces of their positions. The
/// monomers follow the particles exactly.
pub fn argon_molecules(ens: &Ensemble, seed: u32) -> (MoleculeStore, PatchyForces) {
    let sys = &ens.systems[0];
    let model = MonomerModel::sphere(39.948, 3.405);
    let mut rng = random(seed);
    let mut store = MoleculeStore::new(sys.box_.length(), vec![model]);
    for (i, p) in sys.particles.iter().enumerate() {
        store.push(p.position(), random_orientation(&mut rng), 0);
        store.set_velocities(i, p.velocity(), [0.0; 3]);
    }
    let mut forces = PatchyForces::new(lennard_jones_monomers(), 2.0);
    store.compute_forces(&mut forces.force_field());
    (store, forces)
}
