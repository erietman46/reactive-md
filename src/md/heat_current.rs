//! The microscopic heat current of a box, extensive (`J = V j_q`, the
//! heat flux times the volume) in Kelvin Angstrom / fs, for the point
//! particles of a [`System`] and the patchy monomers of a
//! [`MoleculeStore`] under the PatchyLJ potential: what the thermal
//! conductivity correlates (`crate::sampling::emd::thermal_conductivity`).
//!
//! **The energy of a monomer.** Monomer `i` is one rigid body of mass
//! `m` and moment of inertia `I` whose centre of mass `x_i` moves with the velocity `V_i` and
//! turning with the angular velocity `w_i` perpendicular to its patch
//! direction `n_i` (a linear rotor), which turns at `dn_i/dt = w_i x
//! n_i`. Its energy is
//!
//! ```text
//! e_i = k_i + 1/2 sum_{j != i} U_ij,      k_i = m |V_i|^2 / 2 + I |w_i|^2 / 2,
//! ```
//!
//! its kinetic energy (translation and rotation) and half the energy of
//! each of its pairs. The PatchyLJ energy `U(R, n_i, n_j)` depends on
//! the centre displacement and both orientations together; the
//! half-and-half split between the two monomers is the natural one.
//!
//! **The current.** The energy current is the time derivative of the
//! energy-weighted positions, `J = d/dt sum_i x_i e_i = sum_i V_i e_i +
//! sum_i x_i de_i/dt`. The pair `i, j` puts the force `f` on centre `i`
//! (`-f` on `j`) and the generalized forces `t_i = -dU/dn_i`, `t_j =
//! -dU/dn_j` on the orientations
//! ([`crate::potentials::PatchyLj::generalized_forces`]), the torques
//! `n x t`. Its power on `i`, the work of the force on the centre and of
//! the torque on the rotation, is
//!
//! ```text
//! P_ij = f . V_i + (n_i x t_i) . w_i = f . V_i + t_i . dn_i/dt,
//! ```
//!
//! and `P_ji = -f . V_j + t_j . dn_j/dt`. Then `de_i/dt = sum_j P_ij -
//! 1/2 sum_j (P_ij + P_ji) = 1/2 sum_j (P_ij - P_ji)`, since `dU_ij/dt =
//! -(P_ij + P_ji)`; summed with the positions, every pair appears twice:
//!
//! ```text
//! J = sum_i V_i e_i + 1/2 sum_{i<j} (x_i - x_j) (P_ij - P_ji)
//!   = sum_i V_i e_i - 1/2 sum_{i<j} X_ij [f . (V_i + V_j) + t_i . dn_i/dt - t_j . dn_j/dt],
//! ```
//!
//! with `X_ij = x_j - x_i` the displacement of the centres of mass.
//! In the core-and-dummy form (`crate::md::molecules`) the Lennard-Jones
//! centre `c_i = x_i - h n_i` is off the centre of mass: the force `f`
//! acts on `c_i`, which moves at `V_i - h dn_i/dt`, so that velocity
//! takes the place of `V_i` in the power (the convective term keeps
//! `V_i`), and `X_ij = c_j - c_i + h (n_j - n_i)`. This is the
//! molecular heat flux of rigid bodies with its torque term (Evans and
//! Murad; Marechal and Ryckaert), which [`PatchyForces::heat_current`]
//! evaluates. It is exact: `J` is the time derivative of `sum_i x_i e_i`
//! along the continuous dynamics, and that of the time step to `O(dt^2)`
//! (the finite-difference tests below).
//!
//! **The mass current.** The heat current is `J_q = J - h J_N` with `h`
//! the enthalpy per monomer and `J_N = sum_i V_i` the molecular current
//! (`1 / m` times the mass current) of the one component. The dynamics
//! conserves the total momentum `m sum_i V_i`, which the initial
//! velocities set to zero and the SVR thermostat (a scaling) keeps
//! there, so `J_N = 0`: no correction remains for a single component,
//! and `J_q = J`. Both currents take `e_i - e` in place of `e_i` (`e` the
//! mean energy of a monomer), which changes nothing at zero momentum and
//! keeps the current independent of the zero of the energy (the shift
//! constants, the tail) where rounding leaves a residual momentum. A
//! mixture would need the partial enthalpies of its components and the
//! zero-mass-flux conductivity of the coupled heat and mass transport;
//! the sampler takes one component.
//!
//! **The periodic box.** `sum_i x_i e_i` has no meaning in a periodic
//! box, but `J` has: it takes the minimum-image separations, which are
//! the unwrapped ones for every pair within the cut-off (the box holds
//! twice the cut-off).
//!
//! **Point particles** are monomers without rotation: `J = sum_i v_i e_i
//! + 1/2 sum_{i<j} r_ij (f_ij . (v_i + v_j))`, `r_ij = r_i - r_j` and
//! `f_ij` the force of `j` on `i`, the standard (Irving-Kirkwood) heat
//! current of a pair potential ([`System::md_heat_current`]).

use super::molecules::{MoleculeStore, add_scaled};
use super::patchy_forces::PatchyForces;
use crate::neighbors::{WalkMode, walk_pairs};
use crate::potentials::dispatch_kernels;
use crate::system::{System, dot, fixed_displacement, norm2};
use crate::units;

/// The sums of a heat-current pass.
#[derive(Debug, Default)]
struct CurrentSums {
    /// The current so far in Kelvin Angstrom / fs.
    current: [f64; 3],
    /// The total energy in Kelvin.
    energy: f64,
    /// `sum_i v_i` over the molecules (COM velocities) in Angstrom/fs.
    drift: [f64; 3],
    molecules: usize,
}

impl CurrentSums {
    /// Add a molecule of kinetic energy `kinetic` moving at `velocity`.
    fn add_molecule(&mut self, kinetic: f64, velocity: [f64; 3]) {
        self.current = add_scaled(self.current, kinetic, velocity);
        self.energy += kinetic;
        self.drift = add_scaled(self.drift, 1.0, velocity);
        self.molecules += 1;
    }

    /// Add a pair of energy `energy` whose members move at `v_i` and
    /// `v_j`, and its pair term `term` (the separation times the power).
    fn add_pair(&mut self, energy: f64, v_i: [f64; 3], v_j: [f64; 3], term: [f64; 3]) {
        let half = 0.5 * energy;
        self.current = add_scaled(add_scaled(self.current, half, v_i), half, v_j);
        self.current = add_scaled(self.current, 1.0, term);
        self.energy += energy;
    }

    /// The current with the mean energy per molecule taken off every
    /// molecule: `sum_i (e_i - e) v_i + pairs`.
    fn finish(self) -> [f64; 3] {
        let mean = self.energy / self.molecules.max(1) as f64;
        add_scaled(self.current, -mean, self.drift)
    }
}

impl System {
    /// The extensive heat current of the box in Kelvin Angstrom / fs
    /// (see the module documentation): a pass over the pairs, as after a
    /// force pass. The tail energy, a constant per particle, drops out.
    pub fn md_heat_current(&self) -> [f64; 3] {
        let mut sums = CurrentSums::default();
        for p in self.particles.iter() {
            sums.add_molecule(units::kinetic_kelvin(p.mass(), p.velocity()), p.velocity());
        }
        let s = self.particles.spacing();
        dispatch_kernels!(&self.pair_potentials, |kernel_of| {
            walk_pairs!(self, WalkMode::Auto, 1.0, |_i, _j, pi, pj| {
                // r = r_i - r_j; the force on i is c r (c = 0 beyond the
                // kernel's cut-off).
                let r = fixed_displacement(pi.fixed(), pj.fixed(), s);
                let (c, _, energy) =
                    kernel_of(pi.species(), pj.species()).forces_virial_energy(norm2(r));
                let (v_i, v_j) = (pi.velocity(), pj.velocity());
                let power = c * dot(r, add_scaled(v_i, 1.0, v_j));
                sums.add_pair(energy, v_i, v_j, r.map(|x| 0.5 * power * x));
            });
        });
        sums.finish()
    }
}

impl PatchyForces {
    /// The extensive heat current of the monomers of `store` in Kelvin
    /// Angstrom / fs, the molecular form of the module documentation: a
    /// pass over the pairs of the half list when it holds every pair
    /// within the cut-off (right after a force pass), else over all
    /// pairs.
    pub fn heat_current(&self, store: &MoleculeStore) -> [f64; 3] {
        let n = store.len();
        let velocities: Vec<[f64; 3]> = (0..n).map(|i| store.centre_of_mass_velocity(i)).collect();
        // The rates dn/dt = w x n of the orientations.
        let turns: Vec<[f64; 3]> = (0..n).map(|i| store.orientation_rate(i)).collect();
        // The core-and-dummy form: the Lennard-Jones centre `x - h n` moves
        // at `V - h dn/dt`, and the centres of mass lie `h n` from it.
        let offsets: Vec<f64> = (0..n).map(|i| store.core_offset(i)).collect();
        let core_velocities: Vec<[f64; 3]> = (0..n)
            .map(|i| add_scaled(velocities[i], -offsets[i], turns[i]))
            .collect();
        let mut sums = CurrentSums::default();
        for (i, &v) in velocities.iter().enumerate() {
            sums.add_molecule(monomer_kinetic_energy(store, i), v);
        }
        let mut pair = |i: usize, j: usize| {
            let (forces, r) = self.generalized_pair(store, i, j);
            if forces == crate::potentials::GeneralizedPair::default() {
                return;
            }
            let centres = add_scaled(core_velocities[i], 1.0, core_velocities[j]);
            let power =
                dot(forces.f, centres) + dot(forces.t_i, turns[i]) - dot(forces.t_j, turns[j]);
            // The separation of the centres of mass.
            let x_ij = add_scaled(
                add_scaled(r, offsets[j], store.orientation(j)),
                -offsets[i],
                store.orientation(i),
            );
            let term = x_ij.map(|x| -0.5 * power * x);
            sums.add_pair(forces.upot, velocities[i], velocities[j], term);
        };
        if self.list_reach(store) >= self.kernel().cutoff() {
            self.for_each_listed_pair(pair);
        } else {
            for i in 0..n {
                for j in i + 1..n {
                    pair(i, j);
                }
            }
        }
        sums.finish()
    }
}

/// The kinetic energy of monomer `i` in Kelvin, translation and
/// rotation.
fn monomer_kinetic_energy(store: &MoleculeStore, i: usize) -> f64 {
    let model = store.model(i);
    units::kinetic_kelvin(model.mass, store.centre_of_mass_velocity(i))
        + units::kinetic_kelvin(model.moment_of_inertia, store.angular_velocity(i))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::molecule_testing::{argon_molecules, monomer, random};
    use crate::md::molecules::{cross, random_orientation, unit};
    use crate::neighbors::MD_SKIN;
    use crate::potentials::PatchyLj;
    use crate::system::Ensemble;
    use crate::system::testing::{argon, ensemble};

    /// The heat current of the argon particles of box 1 of `ens`, written
    /// out from the textbook Lennard-Jones pair (epsilon 119.8 K, sigma
    /// 3.405 A, shifted to zero at 8.5 A) over every pair and its minimum
    /// image: `sum_i (e_i - e) v_i + 1/2 sum_{i<j} r_ij (f_ij . (v_i +
    /// v_j))`.
    fn textbook_lj_current(ens: &Ensemble) -> [f64; 3] {
        let (epsilon, sigma, cutoff) = (119.8, 3.405, 8.5);
        let u = |r: f64| 4.0 * epsilon * ((sigma / r).powi(12) - (sigma / r).powi(6));
        let du_dr =
            |r: f64| -24.0 * epsilon / r * (2.0 * (sigma / r).powi(12) - (sigma / r).powi(6));
        let sys = &ens.systems[0];
        let n = sys.npart();
        let length = sys.box_.length();
        let x: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.position()).collect();
        let v: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.velocity()).collect();
        let m = sys.particles.get(0).mass();
        let mut e: Vec<f64> = v.iter().map(|&v| units::kinetic_kelvin(m, v)).collect();
        let mut pairs = [0.0; 3];
        for i in 0..n {
            for j in i + 1..n {
                let r_ij: [f64; 3] = std::array::from_fn(|k| {
                    let d = x[i][k] - x[j][k];
                    d - length[k] * (d / length[k]).round()
                });
                let r = norm2(r_ij).sqrt();
                if r >= cutoff {
                    continue;
                }
                let energy = u(r) - u(cutoff);
                e[i] += 0.5 * energy;
                e[j] += 0.5 * energy;
                let f_ij = r_ij.map(|x| -du_dr(r) * x / r);
                let power = dot(f_ij, add_scaled(v[i], 1.0, v[j]));
                pairs = add_scaled(pairs, 0.5 * power, r_ij);
            }
        }
        let mean = e.iter().sum::<f64>() / n as f64;
        let mut current = pairs;
        for (e, v) in e.iter().zip(&v) {
            current = add_scaled(current, e - mean, *v);
        }
        current
    }

    #[test]
    fn the_point_particle_current_is_the_textbook_lennard_jones_one() {
        // Liquid argon (108 atoms in a 17 A box) after 50 NVE steps, so
        // the positions are no lattice and the velocities are mixed:
        // the pair walk of the code against the textbook formula over
        // all pairs, at the list level and the full scan alike.
        let mut ens = ensemble(&[argon()], &[&[108]], 17.0, 100.0, 7);
        ens.md = true;
        ens.systems[0].md_skin = Some(MD_SKIN);
        ens.init_velocities();
        ens.systems[0].compute_forces();
        for _ in 0..50 {
            ens.systems[0].nve_verlet_step(5.0);
        }
        let current = ens.systems[0].md_heat_current();
        let textbook = textbook_lj_current(&ens);
        let scale = norm2(textbook).sqrt();
        assert!(scale > 0.0);
        for k in 0..3 {
            assert!(
                (current[k] - textbook[k]).abs() < 1e-9 * scale,
                "{current:?} vs {textbook:?}"
            );
        }
    }

    #[test]
    fn the_molecular_current_reduces_to_the_point_one_in_the_lennard_jones_limit() {
        // The liquid argon above as monomers under the Lennard-Jones
        // limit of the PatchyLJ potential (the bond is the core) and no
        // rotation: the molecular current is the point-particle one up to
        // rounding.
        let mut ens = ensemble(&[argon()], &[&[108]], 17.0, 100.0, 7);
        ens.md = true;
        ens.systems[0].md_skin = Some(MD_SKIN);
        ens.init_velocities();
        ens.systems[0].compute_forces();
        for _ in 0..50 {
            ens.systems[0].nve_verlet_step(5.0);
        }
        let (store, forces) = argon_molecules(&ens, 3);
        let point = ens.systems[0].md_heat_current();
        let molecular = forces.heat_current(&store);
        assert!(
            relative_error(molecular, point) < 1e-3,
            "{molecular:?} vs {point:?}"
        );
    }

    /// The pair energies of `store` per monomer, half of each pair to
    /// either monomer, over all pairs under `kernel`.
    fn pair_energies(store: &MoleculeStore, kernel: &PatchyLj) -> Vec<f64> {
        let n = store.len();
        let forces = PatchyForces::new(*kernel, 2.0);
        let mut potential = vec![0.0; n];
        for i in 0..n {
            for j in i + 1..n {
                let u = forces.pair_energy(store, i, j);
                potential[i] += 0.5 * u;
                potential[j] += 0.5 * u;
            }
        }
        potential
    }

    /// `sum_i x_i e_i` with the unwrapped centres of mass.
    fn moment(store: &MoleculeStore, kernel: &PatchyLj) -> [f64; 3] {
        let mut moment = [0.0; 3];
        for (i, u) in pair_energies(store, kernel).iter().enumerate() {
            let e = u + monomer_kinetic_energy(store, i);
            moment = add_scaled(moment, e, store.centre_of_mass_unwrapped(i));
        }
        moment
    }

    /// The state of `store` advanced by one time step of `dt` fs
    /// (negative: backwards, by the reversed velocities) under `kernel`.
    fn advanced(store: &MoleculeStore, kernel: &PatchyLj, dt: f64) -> MoleculeStore {
        let mut moved = store.clone();
        if dt < 0.0 {
            moved.scale_velocities(-1.0);
        }
        let mut forces = PatchyForces::new(*kernel, 2.0);
        moved.md_step(dt.abs(), &mut forces.force_field());
        if dt < 0.0 {
            moved.scale_velocities(-1.0);
        }
        moved
    }

    /// The largest component of `a - b` relative to the largest of `b`.
    fn relative_error(a: [f64; 3], b: [f64; 3]) -> f64 {
        let scale = b.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        (0..3).fold(0.0_f64, |m, k| m.max((a[k] - b[k]).abs())) / scale
    }

    /// Assert the energy conservation identity: along the NVE dynamics,
    /// the central difference of `sum_i x_i e_i` over `+-h` is the
    /// current `J` of the state in between to `O(h^2)`, the time steps
    /// being time-reversible and of second order. The error falls by
    /// about four per halving of `h`, to below 1e-4 of `J`; without the
    /// torque term it misses. With `collisional`, a dense state, the
    /// convective part alone must miss the current too. Returns the
    /// rate at the smallest `h`.
    #[track_caller]
    fn assert_rate_of_the_moment(
        store: &MoleculeStore,
        forces: &PatchyForces,
        steps: [f64; 3],
        collisional: bool,
    ) -> [f64; 3] {
        let kernel = *forces.kernel();
        let current = forces.heat_current(store);
        let (mut errors, mut rate) = (Vec::new(), [0.0; 3]);
        for h in steps {
            let ahead = moment(&advanced(store, &kernel, h), &kernel);
            let behind = moment(&advanced(store, &kernel, -h), &kernel);
            rate = std::array::from_fn(|k| (ahead[k] - behind[k]) / (2.0 * h));
            errors.push(relative_error(current, rate));
        }
        eprintln!("relative errors {errors:?}");
        assert!(errors[2] < 1e-4, "{errors:?}");
        for w in errors.windows(2) {
            assert!(w[0] / w[1] > 3.0, "not O(h^2): {errors:?}");
        }
        // The convective part alone is no match.
        let mut convective = [0.0; 3];
        let potential = pair_energies(store, &kernel);
        let mean = (store.kinetic_energy() + potential.iter().sum::<f64>()) / store.len() as f64;
        for (i, u) in potential.iter().enumerate() {
            let e = u + monomer_kinetic_energy(store, i);
            convective = add_scaled(convective, e - mean, store.centre_of_mass_velocity(i));
        }
        if collisional {
            assert!(relative_error(convective, current) > 1e-2);
        }
        // The listed pairs and every pair give the same current.
        let all = PatchyForces::new(kernel, 2.0).heat_current(store);
        assert!(
            relative_error(current, all) < 1e-12,
            "{current:?} vs {all:?}"
        );
        rate
    }

    #[test]
    fn the_current_is_the_rate_of_the_energy_weighted_centres() {
        // A droplet of 27 monomers: the centres on a cubic lattice of
        // spacing 4.2 A (about 1.13 sigma) in the middle of a 60 A box,
        // random orientations and the velocities of 300 K, under the
        // PatchyLJ model w_1 = -3, Delta W = 7, after 200 steps of 0.4 fs. In a box
        // that large no pair within the cut-off straddles a face, so the
        // unwrapped positions and the minimum images agree.
        let mut rng = random(17);
        let mut store = MoleculeStore::new([60.0; 3], vec![monomer()]);
        for n in 0..27 {
            let at = |k: usize| 30.0 + 4.2 * (k as f64 - 1.0);
            let core = [at(n / 9), at(n / 3 % 3), at(n % 3)];
            store.push(core, random_orientation(&mut rng), 0);
        }
        store.init_velocities(300.0, &mut rng);
        let mut forces = PatchyForces::new(PatchyLj::model(-3.0, 7.0).unwrap(), 2.0);
        store.compute_forces(&mut forces.force_field());
        for _ in 0..200 {
            store.md_step(0.4, &mut forces.force_field());
        }
        store.compute_forces(&mut forces.force_field());
        assert_rate_of_the_moment(&store, &forces, [0.2, 0.1, 0.05], true);
    }

    #[test]
    fn the_patchy_lj_current_holds_the_torque_term() {
        // Deep bonds (the model w_1 = -10, Delta W = 9) with torques on
        // the orientations: 14 dimers at the bond length with their
        // patches facing, each tilted 27 degrees in a random direction, on a
        // loose lattice. Without the
        // torque term `t . dn/dt` the current misses the rate.
        let mut rng = random(29);
        let mut store = MoleculeStore::new([60.0; 3], vec![monomer()]);
        let kernel = PatchyLj::model(-10.0, 9.0).unwrap();
        let bond_length = kernel.params().bond_distance;
        for n in 0..14 {
            let at = |k: usize| 30.0 + 4.4 * (k as f64 - 1.0);
            let base = [at(n / 9), at(n / 3 % 3), at(n % 3) + 0.4 * at(n / 9) - 12.0];
            let axis = random_orientation(&mut rng);
            // Tilted by 27 degrees, inside the switching window 24 to 30
            // degrees of the patch, where g has a slope (within 24
            // degrees g = 1 and the torque vanishes).
            let mut tilt = |e: [f64; 3]| {
                let side = unit(cross(e, random_orientation(&mut rng)));
                add_scaled(e, 27f64.to_radians().tan(), side)
            };
            let half = 0.5 * bond_length;
            store.push(add_scaled(base, -half, axis), tilt(axis), 0);
            store.push(add_scaled(base, half, axis), tilt(axis.map(|x| -x)), 0);
        }
        store.init_velocities(262.17, &mut rng);
        let mut forces = PatchyForces::new(kernel, 2.0);
        store.compute_forces(&mut forces.force_field());
        for _ in 0..40 {
            store.md_step(0.25, &mut forces.force_field());
        }
        store.compute_forces(&mut forces.force_field());
        let mut bonded = 0;
        for i in 0..store.len() {
            for j in i + 1..store.len() {
                if forces.pair_bond_weight(&store, i, j) > 0.0 {
                    bonded += 1;
                }
            }
        }
        assert!(bonded > 0, "the droplet holds bonds");
        let rate = assert_rate_of_the_moment(&store, &forces, [0.001, 0.0005, 0.00025], false);
        // The torque term matters: the current without it misses the
        // rate by far more than the current does.
        let current = forces.heat_current(&store);
        let mut spinless = store.clone();
        for i in 0..store.len() {
            let v = store.centre_of_mass_velocity(i);
            spinless.set_velocities(i, v, [0.0; 3]);
        }
        let kinetic: f64 = (0..store.len())
            .map(|i| {
                units::kinetic_kelvin(store.model(i).moment_of_inertia, store.angular_velocity(i))
            })
            .sum();
        let without = forces.heat_current(&spinless);
        // Taking the rotation away changes the energies too: put the
        // convective part of the rotational energy back.
        let mut convective = [0.0; 3];
        let mean = kinetic / store.len() as f64;
        for i in 0..store.len() {
            let k =
                units::kinetic_kelvin(store.model(i).moment_of_inertia, store.angular_velocity(i));
            convective = add_scaled(convective, k - mean, store.centre_of_mass_velocity(i));
        }
        let without = add_scaled(without, 1.0, convective);
        let (with_error, without_error) =
            (relative_error(current, rate), relative_error(without, rate));
        eprintln!(
            "{bonded} bonds: error {with_error:e}, without the torque term {without_error:e}"
        );
        assert!(
            without_error > 5.0 * with_error,
            "{without_error} vs {with_error}"
        );
    }

    #[test]
    fn the_core_and_dummy_current_is_the_rate_of_the_energy_weighted_centres_of_mass() {
        // The bonded droplet of the torque test with the core-and-dummy
        // monomers (site A the Lennard-Jones centre, B at A + sigma n,
        // both of mass m / 2): the centres of mass lie sigma / 2 off the
        // cores, the core moves at V - h dn/dt, and the current is still
        // the rate of sum_i x_i e_i with x_i the centres of mass, through
        // the turning bonds and the collisions of the off-centre cores.
        use crate::md::MonomerModel;
        use crate::potentials::MODEL_SIGMA;
        let mut rng = random(31);
        let model = MonomerModel::core_and_dummy(monomer().mass, MODEL_SIGMA);
        let mut store = MoleculeStore::new([60.0; 3], vec![model]);
        let kernel = PatchyLj::model(-10.0, 9.0).unwrap();
        let bond_length = kernel.params().bond_distance;
        for n in 0..14 {
            let at = |k: usize| 30.0 + 4.4 * (k as f64 - 1.0);
            let base = [at(n / 9), at(n / 3 % 3), at(n % 3) + 0.4 * at(n / 9) - 12.0];
            let axis = random_orientation(&mut rng);
            let mut tilt = |e: [f64; 3]| {
                let side = unit(cross(e, random_orientation(&mut rng)));
                add_scaled(e, 27f64.to_radians().tan(), side)
            };
            let half = 0.5 * bond_length;
            store.push(add_scaled(base, -half, axis), tilt(axis), 0);
            store.push(add_scaled(base, half, axis), tilt(axis.map(|x| -x)), 0);
        }
        assert!((store.core_offset(0) - 0.5 * MODEL_SIGMA).abs() < 1e-12);
        store.init_velocities(262.17, &mut rng);
        let mut forces = PatchyForces::new(kernel, 2.0);
        store.compute_forces(&mut forces.force_field());
        for _ in 0..40 {
            store.md_step(0.25, &mut forces.force_field());
        }
        store.compute_forces(&mut forces.force_field());
        assert_rate_of_the_moment(&store, &forces, [0.008, 0.004, 0.002], false);
    }
}
