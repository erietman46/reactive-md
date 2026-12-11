//! The fixtures of the rigid-rod tests: the toy rod, a lattice of
//! molecules and a soft bead-bead force field that stands in for the
//! real pair potential; a fluid of rods under a PatchyLJ toy, as a run
//! starts it; argon as rigid rods under the Lennard-Jones limit of the
//! PatchyLJ potential.

use super::molecules::{MoleculeStore, SiteForces, SiteModel, add_scaled, random_orientation};
use super::rod_forces::RodForces;
use crate::input::RandomGenerator;
use crate::potentials::{LJ_MINIMUM, PatchyLj, PatchyLjParams, RodTail, TOY_SIGMA};
use crate::random::Generator;
use crate::system::{Ensemble, dot, norm2};

/// The edge in Angstrom of the box of `count` rods at the reduced
/// density `density` (`rho* = N sigma^3 / V`, `sigma` of the toys).
pub fn rod_box(count: usize, density: f64) -> f64 {
    (count as f64 / density).cbrt() * TOY_SIGMA
}

/// `count` toy rods at the reduced density `density`, placed as a run
/// places them (cores at least 0.9 sigma apart, uniform orientations),
/// with the initial velocities of `temperature`, and the force pass of
/// the PatchyLJ toy D = 4, B = 3 (skin 2 A) with the forces of their
/// positions.
pub fn rod_fluid(
    count: usize,
    density: f64,
    temperature: f64,
    seed: u32,
) -> (MoleculeStore, RodForces) {
    patchy_fluid(4.0, 3.0, count, density, temperature, seed)
}

/// [`rod_fluid`] under the PatchyLJ toy `(depth, barrier)` of the
/// tabulated family (sigma and epsilon of the toys).
pub fn patchy_fluid(
    depth: f64,
    barrier: f64,
    count: usize,
    density: f64,
    temperature: f64,
    seed: u32,
) -> (MoleculeStore, RodForces) {
    let mut rng = random(seed);
    let mut store = MoleculeStore::new([rod_box(count, density); 3], vec![rod()]);
    store
        .insert_random_apart(count, 0, 0.9 * TOY_SIGMA, &mut rng)
        .expect("room for the molecules");
    store.init_velocities(temperature, &mut rng);
    let kernel = PatchyLj::toy(depth, barrier).expect("a tabulated toy");
    let mut forces = RodForces::new(kernel, 2.0);
    store.compute_site_forces(&mut forces.force_field());
    (store, forces)
}

/// The box edge of the test stores in Angstrom: at least twice the
/// soft cut-off plus two bond lengths, so the core minimum image gives
/// every site pair within the cut-off.
pub const BOX: f64 = 14.0;

/// The toy rod: 46.0055 amu (NO2) on two beads `2l = 0.5 sigma` apart
/// (sigma = 3.727 A).
pub fn rod() -> SiteModel {
    SiteModel::rod(46.0055, 0.25 * 3.727)
}

/// The MT19937 generator seeded with `seed`.
pub fn random(seed: u32) -> Generator {
    Generator::new(RandomGenerator::Mt19937, seed)
}

/// `per_edge^3` toy rods with their cores on a simple cubic lattice
/// filling a box of edge [`BOX`], random orientations and the initial
/// velocities of `temperature`.
pub fn lattice_gas(per_edge: usize, temperature: f64, seed: u32) -> MoleculeStore {
    cubic_gas(per_edge, BOX, temperature, seed)
}

/// [`lattice_gas`] in a box of edge `box_len`.
pub fn cubic_gas(per_edge: usize, box_len: f64, temperature: f64, seed: u32) -> MoleculeStore {
    let mut rng = random(seed);
    let model = rod();
    let mut store = MoleculeStore::new([box_len; 3], vec![model]);
    let step = box_len / per_edge as f64;
    let at = |i: usize| (i as f64 + 0.5) * step;
    for n in 0..per_edge.pow(3) {
        let core = [
            at(n / (per_edge * per_edge)),
            at(n / per_edge % per_edge),
            at(n % per_edge),
        ];
        let bond = random_orientation(&mut rng).map(|x| model.rod_length * x);
        store.push(core, bond, 0);
    }
    store.init_velocities(temperature, &mut rng);
    store
}

/// A smooth bead-bead pair potential between the beads of different
/// molecules, `U = epsilon (3 x^6 - 2 x^3)` with `x = 1 - r^2 / rc^2`:
/// repulsive at short range, a well of `-epsilon / 3`, and its force
/// and the derivative of that vanishing at the cut-off `rc`.
#[derive(Debug, Clone, Copy)]
pub struct SoftSites {
    /// The `epsilon` of the `B-B` pairs in Kelvin.
    pub core_epsilon: f64,
    /// The `epsilon` of the pairs with an `A` bead in Kelvin.
    pub patch_epsilon: f64,
    /// The cut-off in Angstrom.
    pub cutoff: f64,
}

impl Default for SoftSites {
    fn default() -> SoftSites {
        SoftSites {
            core_epsilon: 300.0,
            patch_epsilon: 150.0,
            cutoff: 4.5,
        }
    }
}

/// The force of `site` (0 bead `B`, 1 bead `A`) of molecule `i`.
fn site_force(forces: &mut SiteForces, site: usize, i: usize) -> &mut [f64; 3] {
    if site == 0 {
        &mut forces.b[i]
    } else {
        &mut forces.a[i]
    }
}

impl SoftSites {
    /// The force field of the time step.
    pub fn force_field(&self) -> impl FnMut(&MoleculeStore, &mut SiteForces) -> f64 + '_ {
        |store, forces| self.add_forces(store, forces)
    }

    /// Add the forces of every site pair to `forces`; the energy.
    fn add_forces(&self, store: &MoleculeStore, forces: &mut SiteForces) -> f64 {
        let rc2 = self.cutoff * self.cutoff;
        let mut energy = 0.0;
        for i in 0..store.len() {
            for j in i + 1..store.len() {
                let rij = store.core_displacement(i, j);
                let (d_i, d_j) = (store.bonds()[i], store.bonds()[j]);
                let offsets_i = [d_i.map(|x| -0.5 * x), d_i.map(|x| 0.5 * x)];
                let offsets_j = [d_j.map(|x| -0.5 * x), d_j.map(|x| 0.5 * x)];
                for (a, offset_i) in offsets_i.into_iter().enumerate() {
                    for (b, offset_j) in offsets_j.into_iter().enumerate() {
                        let r = add_scaled(add_scaled(rij, 1.0, offset_i), -1.0, offset_j);
                        let r2 = norm2(r);
                        if r2 >= rc2 {
                            continue;
                        }
                        let epsilon = if a + b == 0 {
                            self.core_epsilon
                        } else {
                            self.patch_epsilon
                        };
                        let x = 1.0 - r2 / rc2;
                        energy += epsilon * (3.0 * x.powi(6) - 2.0 * x.powi(3));
                        let du_dx = epsilon * (18.0 * x.powi(5) - 6.0 * x * x);
                        let f = r.map(|v| 2.0 * du_dx / rc2 * v);
                        let fi = site_force(forces, a, i);
                        *fi = add_scaled(*fi, 1.0, f);
                        let fj = site_force(forces, b, j);
                        *fj = add_scaled(*fj, -1.0, f);
                    }
                }
            }
        }
        energy
    }
}

/// The total angular momentum about the origin in amu Angstrom^2/fs,
/// from the unwrapped sites.
pub fn angular_momentum(store: &MoleculeStore) -> [f64; 3] {
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let mut total = [0.0; 3];
    for i in 0..store.len() {
        let m = store.model(i).bead_mass;
        let a = cross(store.bead_a_unwrapped(i), store.velocity_a(i));
        let b = cross(store.bead_b_unwrapped(i), store.velocity_b(i));
        total = add_scaled(total, m, a);
        total = add_scaled(total, m, b);
    }
    total
}

/// The largest residuals of the position constraint, `||D|^2 - (2l)^2|`,
/// and of the velocity constraint, `|D . (v_A - v_B)|`.
pub fn bond_residuals(store: &MoleculeStore) -> (f64, f64) {
    (0..store.len()).fold((0.0, 0.0), |(position, velocity), i| {
        let d = store.bonds()[i];
        let a = store.model(i).rod_length;
        let relative = add_scaled(store.velocity_a(i), -1.0, store.velocity_b(i));
        (
            f64::max(position, (norm2(d) - a * a).abs()),
            f64::max(velocity, dot(d, relative).abs()),
        )
    })
}

/// The PatchyLJ potential in its Lennard-Jones limit with the
/// parameters of [`crate::system::testing::argon`] (epsilon 119.8 K,
/// sigma 3.405 A, cut at 8.5 A and shifted there): the bond is the core
/// itself (`epsilon_b = epsilon`, `r_b = 2^(1/6) sigma`), so every pair
/// is plain Lennard-Jones of the centres (up to rounding) and the
/// orientations feel no force.
pub fn lennard_jones_rods() -> PatchyLj {
    let (sigma, epsilon) = (3.405, 119.8);
    PatchyLj::new(PatchyLjParams {
        sigma,
        epsilon,
        bond_epsilon: epsilon,
        bond_distance: LJ_MINIMUM * sigma,
        bond_width: 0.3 * sigma,
        patch_angle: 30.0,
        patch_width: 10.0,
        bond_cutoff: LJ_MINIMUM * sigma,
        cutoff: 8.5,
        tail: RodTail::Shifted,
    })
    .expect("valid parameters")
}

/// The point particles of box 1 of `ens` as rigid rods of the argon
/// mass (random orientations, `2l = 0.5 sigma`): every centre at its
/// particle, both beads at its velocity (no rotation), under
/// [`lennard_jones_rods`] with the forces of their positions. The
/// centre is the COM and the Lennard-Jones centre, so the rods follow the
/// particles exactly.
pub fn argon_molecules(ens: &Ensemble, seed: u32) -> (MoleculeStore, RodForces) {
    let sys = &ens.systems[0];
    let model = SiteModel::rod(39.948, 0.25 * 3.405);
    let mut rng = random(seed);
    let mut store = MoleculeStore::new(sys.box_.length(), vec![model]);
    for (i, p) in sys.particles.iter().enumerate() {
        let bond = random_orientation(&mut rng).map(|x| model.rod_length * x);
        store.push(p.position(), bond, 0);
        store.set_velocities(i, p.velocity(), p.velocity());
    }
    let mut forces = RodForces::new(lennard_jones_rods(), 2.0);
    store.compute_site_forces(&mut forces.force_field());
    (store, forces)
}
