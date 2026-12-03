//! The fixtures of the rigid-molecule tests: the NO2 site model, a
//! lattice of molecules and a soft site-site force field that stands in
//! for the real pair potential; a fluid of NO2 molecules under the
//! anchor potential, as a run starts it; argon as rigid molecules under
//! the Lennard-Jones limit of the anchor potential.

use super::anchor_forces::AnchorForces;
use super::molecules::{MoleculeStore, SiteForces, SiteModel, add_scaled, random_orientation};
use crate::input::RandomGenerator;
use crate::potentials::{Anchor, AnchorParams, AnchorTail, NO2_SIGMA};
use crate::random::Generator;
use crate::system::{Ensemble, dot, norm2};

/// The edge in Angstrom of the box of `count` NO2 molecules at the
/// reduced density `density` (`rho* = N sigma^3 / V`).
pub fn no2_box(count: usize, density: f64) -> f64 {
    (count as f64 / density).cbrt() * NO2_SIGMA
}

/// `count` NO2 molecules at the reduced density `density`, placed as a
/// run places them (cores at least 0.9 sigma apart, uniform
/// orientations), with the initial velocities of `temperature`, and the
/// force pass of the NO2 baseline anchor potential (skin 2 A) with the
/// forces of their positions.
pub fn no2_fluid(
    count: usize,
    density: f64,
    temperature: f64,
    seed: u32,
) -> (MoleculeStore, AnchorForces) {
    let mut rng = random(seed);
    let mut store = MoleculeStore::new([no2_box(count, density); 3], vec![no2()]);
    store
        .insert_random_apart(count, 0, 0.9 * NO2_SIGMA, &mut rng)
        .expect("room for the molecules");
    store.init_velocities(temperature, &mut rng);
    let mut forces = AnchorForces::new(Anchor::no2_baseline(), 2.0);
    store.compute_site_forces(&mut forces.force_field());
    (store, forces)
}

/// The box edge of the test stores in Angstrom: at least twice the
/// soft cut-off plus two bond lengths, so the core minimum image gives
/// every site pair within the cut-off.
pub const BOX: f64 = 14.0;

/// NO2: 46.0055 amu split equally over a core and a patch 0.325 sigma
/// apart (sigma = 3.727 A).
pub fn no2() -> SiteModel {
    SiteModel::equal_split(46.0055, 0.325 * 3.727)
}

/// NO2 with the production site masses (core 43.091656 u, patch
/// 2.913844 u: the rotational speed of the C2 axis, as the runs use
/// them), the patch 0.325 sigma from the core.
pub fn no2_production_masses() -> SiteModel {
    SiteModel {
        core_mass: 43.091_656,
        patch_mass: 2.913_844,
        bond_length: 0.325 * 3.727,
    }
}

/// The MT19937 generator seeded with `seed`.
pub fn random(seed: u32) -> Generator {
    Generator::new(RandomGenerator::Mt19937, seed)
}

/// `per_edge^3` NO2 molecules with their cores on a simple cubic lattice
/// filling a box of edge [`BOX`], random orientations and the initial
/// velocities of `temperature`.
pub fn lattice_gas(per_edge: usize, temperature: f64, seed: u32) -> MoleculeStore {
    cubic_gas(per_edge, BOX, temperature, seed)
}

/// [`lattice_gas`] in a box of edge `box_len`.
pub fn cubic_gas(per_edge: usize, box_len: f64, temperature: f64, seed: u32) -> MoleculeStore {
    let mut rng = random(seed);
    let model = no2();
    let mut store = MoleculeStore::new([box_len; 3], vec![model]);
    let step = box_len / per_edge as f64;
    let at = |i: usize| (i as f64 + 0.5) * step;
    for n in 0..per_edge.pow(3) {
        let core = [
            at(n / (per_edge * per_edge)),
            at(n / per_edge % per_edge),
            at(n % per_edge),
        ];
        let bond = random_orientation(&mut rng).map(|x| model.bond_length * x);
        store.push(core, bond, 0);
    }
    store.init_velocities(temperature, &mut rng);
    store
}

/// A smooth site-site pair potential between the sites of different
/// molecules, `U = epsilon (3 x^6 - 2 x^3)` with `x = 1 - r^2 / rc^2`:
/// repulsive at short range, a well of `-epsilon / 3`, and its force
/// and the derivative of that vanishing at the cut-off `rc`.
#[derive(Debug, Clone, Copy)]
pub struct SoftSites {
    /// The `epsilon` of the core-core pairs in Kelvin.
    pub core_epsilon: f64,
    /// The `epsilon` of the pairs with a patch in Kelvin.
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

/// The force of `site` (0 the core, 1 the patch) of molecule `i`.
fn site_force(forces: &mut SiteForces, site: usize, i: usize) -> &mut [f64; 3] {
    if site == 0 {
        &mut forces.core[i]
    } else {
        &mut forces.patch[i]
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
                let offsets_i = [[0.0; 3], store.bonds()[i]];
                let offsets_j = [[0.0; 3], store.bonds()[j]];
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
        let model = store.model(i);
        let core = cross(store.core_unwrapped(i), store.core_velocity(i));
        let patch = cross(store.patch_unwrapped(i), store.patch_velocity(i));
        total = add_scaled(total, model.core_mass, core);
        total = add_scaled(total, model.patch_mass, patch);
    }
    total
}

/// The largest residuals of the position constraint, `||d|^2 - a^2|`,
/// and of the velocity constraint, `|d . (v_p - v_c)|`.
pub fn bond_residuals(store: &MoleculeStore) -> (f64, f64) {
    (0..store.len()).fold((0.0, 0.0), |(position, velocity), i| {
        let d = store.bonds()[i];
        let a = store.model(i).bond_length;
        let relative = add_scaled(store.patch_velocity(i), -1.0, store.core_velocity(i));
        (
            f64::max(position, (norm2(d) - a * a).abs()),
            f64::max(velocity, dot(d, relative).abs()),
        )
    })
}

/// The anchor potential in its Lennard-Jones limit with the parameters of
/// [`crate::system::testing::argon`] (epsilon 119.8 K, sigma 3.405 A, cut
/// at 8.5 A and shifted there): the size and the depth of the meeting
/// patches those of the separated ones (`k0 = sigma`, `delta =
/// epsilon`), so the pair is plain Lennard-Jones of the cores and the
/// patches feel no force.
pub fn lennard_jones_anchor() -> Anchor {
    let mut params = AnchorParams::no2_reduced().scaled(3.405, 119.8);
    params.k0 = params.sigma;
    params.delta = params.epsilon;
    params.cutoff = 8.5;
    params.tail = AnchorTail::Shifted;
    Anchor::new(params).expect("the Lennard-Jones limit is a valid anchor potential")
}

/// The point particles of box 1 of `ens` as rigid molecules of the
/// argon mass with a light patch (0.01 of the 39.948 amu, 0.325 sigma
/// from the core, random orientations): every core at its particle, both
/// sites at its velocity (no rotation), under [`lennard_jones_anchor`]
/// with the forces of their positions. The centre of mass lies 2.5e-4
/// sigma from the core, so the molecules follow the particles up to that
/// offset and the small torque the core force exerts about it.
pub fn argon_molecules(ens: &Ensemble, seed: u32) -> (MoleculeStore, AnchorForces) {
    let sys = &ens.systems[0];
    let model = SiteModel {
        core_mass: 39.938,
        patch_mass: 0.01,
        bond_length: 0.325 * 3.405,
    };
    let mut rng = random(seed);
    let mut store = MoleculeStore::new(sys.box_.length(), vec![model]);
    for (i, p) in sys.particles.iter().enumerate() {
        let bond = random_orientation(&mut rng).map(|x| model.bond_length * x);
        store.push(p.position(), bond, 0);
        store.set_velocities(i, p.velocity(), p.velocity());
    }
    let mut forces = AnchorForces::new(lennard_jones_anchor(), 2.0);
    store.compute_site_forces(&mut forces.force_field());
    (store, forces)
}
