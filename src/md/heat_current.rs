//! The microscopic heat current of a box, extensive (`J = V j_q`, the
//! heat flux times the volume) in Kelvin Angstrom / fs, for the point
//! particles of a [`System`] and the rigid two-bead rods of a
//! [`MoleculeStore`] under a rod potential (KickAnchored or PatchyLJ): what the thermal
//! conductivity correlates (`crate::sampling::emd::thermal_conductivity`).
//!
//! **The energy of a molecule.** Molecule `i` has two beads `A`, `B`
//! (mass `M/2` each) whose midpoint is its centre of mass (COM) `x_i`
//! (also its Lennard-Jones centre) with the velocity `V_i`, and the
//! energy
//!
//! ```text
//! e_i = k_i + 1/2 sum_{j != i} U_ij,      k_i = M |v_A|^2 / 4 + M |v_B|^2 / 4,
//! ```
//!
//! the kinetic energy of its beads (translation and rotation) and half
//! the energy of each of its pairs. The KickAnchored energy `U(R, s)`
//! depends on the centre distance and the anchor distance together, so
//! it has no split into site-site terms; the half-and-half split between
//! the two molecules is the natural one. `f_a^(ij) = -dU_ij/dx_a` is the
//! force of the pair on site `a` (on the virtual sites: `f_c` on the
//! centre and `f_p` on the anchor of `i`, their negatives on those of
//! `j`; the same power as their spread onto the beads, the virtual sites
//! being linear in the beads), and `g_a` the constraint force (`+lambda
//! D` on bead `B`, `-lambda D` on bead `A`, `D = A - B`, see
//! `crate::md::rattle`).
//!
//! **The current.** The energy current is the time derivative of the
//! energy-weighted positions, `J = d/dt sum_i x_i e_i = sum_i V_i e_i +
//! sum_i x_i de_i/dt`. With the power of the forces of `j` on the sites
//! of `i`, `P_ij = sum_{a in i} f_a^(ij) . v_a`,
//!
//! ```text
//! de_i/dt = sum_{a in i} v_a . (f_a + g_a) + 1/2 sum_j dU_ij/dt
//!         = sum_j P_ij + 0 - 1/2 sum_j (P_ij + P_ji)
//!         = 1/2 sum_j (P_ij - P_ji),
//! ```
//!
//! since `dU_ij/dt = -(P_ij + P_ji)` and the constraint forces do no
//! work on their molecule: `v_B . (lambda D) - v_A . (lambda D) =
//! -lambda D . (v_A - v_B) = 0` by the velocity constraint. Summed with
//! the positions, every pair appears twice:
//!
//! ```text
//! J = sum_i V_i e_i + 1/2 sum_{i<j} (x_i - x_j) (P_ij - P_ji)
//!   = sum_i V_i e_i - 1/2 sum_{i<j} X_ij [f_c . (v_c,i + v_c,j) + f_p . (v_p,i + v_p,j)],
//! ```
//!
//! with `X_ij = x_j - x_i` the COM separation (the centre displacement),
//! `f_c`, `f_p` the forces of the pair on the centre and the anchor of
//! `i`, and `v_c = V`, `v_p = V + d (v_A - v_B)/2l` the velocities of
//! those virtual sites (`P_ij - P_ji = f_c . (v_c,i + v_c,j) + f_p .
//! (v_p,i + v_p,j)`). This is the molecular form, which
//! [`AnchorForces::heat_current`] evaluates. It is exact: `J` is the time
//! derivative of `sum_i x_i e_i` along the continuous dynamics, and that
//! of the RATTLE trajectory to `O(dt^2)` (the finite-difference test
//! below).
//!
//! **Generalized forces.** The pass evaluates the same power from the
//! generalized forces of the pair ([`crate::potentials::RodPotential::generalized_forces`]):
//! the force `f` on centre `i` (`-f` on `j`) and `t_i`, `t_j` on the
//! orientations `e = D / 2l`, whose rates are `(v_A - v_B) / 2l`:
//! `P_ij - P_ji = f . (V_i + V_j) + t_i . de_i/dt - t_j . de_j/dt`. For
//! KickAnchored (`f = f_c + f_p`, `t_i = d f_p = -t_j`) this is the
//! form above; PatchyLJ, whose orientation forces are not opposite, takes
//! it as it is.
//!
//! **The rotational term.** A rigid molecule moves its sites with `v_a =
//! V_i + w_i x (x_a - x_i)`, so `P_ij = F_ij . V_i + T_ij . w_i` with
//! `F_ij` the force and `T_ij` the torque about the COM of the pair on
//! `i`: the site powers are the translational power of the COM plus the
//! rotational power of the torque, the molecular heat flux with its
//! torque term (the form for rigid molecules of Evans and Murad, and of
//! Marechal and Ryckaert). The code sums the site powers, which needs
//! no angular velocity.
//!
//! **The constraint forces, and the site form.** In the molecular form
//! the constraint forces drop out: they act within a molecule whose
//! energy holds both sites, and they do no work on it. Attaching the
//! energies to the sites instead (`sum_a x_a e_a`, e.g. each kinetic
//! energy at its site and the potential share at the core) changes
//! `sum x e` by `sum_i sum_{a in i} (x_a - x_i) e_a`, which stays
//! bounded (`|x_a - x_i| <= l`): `J` changes by the time derivative of a
//! bounded quantity, so its Helfand moment by a bounded amount, and the
//! Green-Kubo integral is the same (the argument of `P_site` and `P_mol`
//! in `crate::md::pressure`). That site form, however, carries the
//! constraint forces, `sum_a x_a g_a . v_a = lambda (D . v_B) (x_B - x_A)
//! = -lambda (D . v_B) D` per molecule (`D . v_A = D . v_B`), with the
//! stiff multiplier `lambda`: the molecular form needs none, so it is
//! the one used (the test below checks both).
//!
//! **The mass current.** The heat current is `J_q = J - h J_N` with `h`
//! the enthalpy per molecule and `J_N = sum_i V_i` the molecular
//! current (`1 / M` times the mass current) of the one component. The
//! dynamics conserves the total momentum `M sum_i V_i`, which the
//! initial velocities set to zero and the SVR thermostat (a scaling)
//! keeps there, so `J_N = 0`: no correction remains for a single
//! component, and `J_q = J`. Both currents take `e_i - e` in place of
//! `e_i` (`e` the mean energy of a molecule), which changes nothing at
//! zero momentum and keeps the current independent of the zero of the
//! energy (the shift constants, the tail) where rounding leaves a
//! residual momentum. A mixture would need the partial enthalpies of its
//! components and the zero-mass-flux conductivity of the coupled heat
//! and mass transport; the sampler takes one component.
//!
//! **The periodic box.** `sum_i x_i e_i` has no meaning in a periodic
//! box, but `J` has: it takes the minimum-image separations, which are
//! the unwrapped ones for every pair within the cut-off (the box holds
//! twice the cut-off).
//!
//! **Point particles** are one-site molecules without a constraint:
//! `J = sum_i v_i e_i + 1/2 sum_{i<j} r_ij (f_ij . (v_i + v_j))`, `r_ij =
//! r_i - r_j` and `f_ij` the force of `j` on `i`, the standard
//! (Irving-Kirkwood) heat current of a pair potential
//! ([`System::md_heat_current`]).

use super::anchor_forces::AnchorForces;
use super::molecules::{MoleculeStore, add_scaled};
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

impl AnchorForces {
    /// The extensive heat current of the molecules of `store` in Kelvin
    /// Angstrom / fs, the molecular form of the module documentation: a
    /// pass over the pairs of the half list when it holds every pair
    /// within the cut-off (right after a force pass), else over all
    /// pairs.
    pub fn heat_current(&self, store: &MoleculeStore) -> [f64; 3] {
        let n = store.len();
        let velocities: Vec<[f64; 3]> = (0..n).map(|i| store.centre_of_mass_velocity(i)).collect();
        // The rates de/dt = (v_A - v_B) / 2l of the orientations.
        let turns: Vec<[f64; 3]> = (0..n)
            .map(|i| {
                let inv = 1.0 / store.model(i).rod_length;
                let (va, vb) = (store.velocity_a(i), store.velocity_b(i));
                std::array::from_fn(|k| inv * (va[k] - vb[k]))
            })
            .collect();
        let mut sums = CurrentSums::default();
        for (i, &v) in velocities.iter().enumerate() {
            sums.add_molecule(bead_kinetic_energy(store, i), v);
        }
        let mut pair = |i: usize, j: usize| {
            let (forces, r) = self.generalized_pair(store, i, j);
            if forces == crate::potentials::GeneralizedPair::default() {
                return;
            }
            let centres = add_scaled(velocities[i], 1.0, velocities[j]);
            let power =
                dot(forces.f, centres) + dot(forces.t_i, turns[i]) - dot(forces.t_j, turns[j]);
            let term = r.map(|x| -0.5 * power * x);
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

/// The kinetic energy of the beads of molecule `i` in Kelvin.
fn bead_kinetic_energy(store: &MoleculeStore, i: usize) -> f64 {
    let m = store.model(i).bead_mass;
    units::kinetic_kelvin(m, store.velocity_a(i)) + units::kinetic_kelvin(m, store.velocity_b(i))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::molecule_testing::{argon_molecules, no2, random};
    use crate::md::molecules::random_orientation;
    use crate::neighbors::MD_SKIN;
    use crate::potentials::{KickAnchored, PatchyLj, RodPotential};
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
        // The liquid argon above as rigid molecules under the
        // Lennard-Jones limit of the anchor potential, with a light patch
        // and no rotation: the molecular current is the point-particle one
        // up to the 2.5e-4 sigma offset of the centre of mass.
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

    /// A droplet of 27 NO2 molecules: the cores on a cubic lattice of
    /// spacing `4.2` A (about 1.13 sigma) in the middle of a 60 A box,
    /// random orientations and the velocities of 300 K, with the
    /// forces of the NO2 baseline anchor potential. In a box that large
    /// no pair within the cut-off straddles a face, so the unwrapped
    /// positions and the minimum images agree for the time it takes.
    fn droplet() -> (MoleculeStore, AnchorForces) {
        let mut rng = random(17);
        let model = no2();
        let mut store = MoleculeStore::new([60.0; 3], vec![model]);
        for n in 0..27 {
            let at = |k: usize| 30.0 + 4.2 * (k as f64 - 1.0);
            let core = [at(n / 9), at(n / 3 % 3), at(n % 3)];
            let bond = random_orientation(&mut rng).map(|x| model.rod_length * x);
            store.push(core, bond, 0);
        }
        store.init_velocities(300.0, &mut rng);
        let mut forces = AnchorForces::new(KickAnchored::no2_baseline(), 2.0);
        store.compute_site_forces(&mut forces.force_field());
        (store, forces)
    }

    /// The pair energies of `store` per molecule, half of each pair to
    /// either molecule, and the pair powers `P[i][j]` (the forces of `j`
    /// on the sites of `i` dotted into their velocities), over all pairs.
    fn energies_and_powers(
        store: &MoleculeStore,
        kernel: &KickAnchored,
    ) -> (Vec<f64>, Vec<Vec<f64>>) {
        let n = store.len();
        let forces = AnchorForces::new(*kernel, 2.0);
        let mut potential = vec![0.0; n];
        let mut power = vec![vec![0.0; n]; n];
        for i in 0..n {
            for j in i + 1..n {
                let (pair, _, _) = forces.pair_terms(store, i, j);
                potential[i] += 0.5 * pair.upot;
                potential[j] += 0.5 * pair.upot;
                power[i][j] = dot(pair.f_core, store.centre_of_mass_velocity(i))
                    + dot(pair.f_patch, forces.anchor_velocity(store, i));
                power[j][i] = -dot(pair.f_core, store.centre_of_mass_velocity(j))
                    - dot(pair.f_patch, forces.anchor_velocity(store, j));
            }
        }
        (potential, power)
    }

    /// `sum_i x_i e_i` with the unwrapped COMs (the molecular form).
    fn molecular_moment(store: &MoleculeStore, kernel: &KickAnchored) -> [f64; 3] {
        let (potential, _) = energies_and_powers(store, kernel);
        let mut moment = [0.0; 3];
        for (i, u) in potential.iter().enumerate() {
            let e = u + bead_kinetic_energy(store, i);
            moment = add_scaled(moment, e, store.centre_of_mass_unwrapped(i));
        }
        moment
    }

    /// The site form: `sum_a x_a e_a` with each kinetic energy at its bead
    /// and the potential share of a molecule at its bead `B`.
    fn site_moment(store: &MoleculeStore, kernel: &KickAnchored) -> [f64; 3] {
        let (potential, _) = energies_and_powers(store, kernel);
        let mut moment = [0.0; 3];
        for (i, u) in potential.iter().enumerate() {
            let m = store.model(i).bead_mass;
            let b = u + units::kinetic_kelvin(m, store.velocity_b(i));
            let a = units::kinetic_kelvin(m, store.velocity_a(i));
            moment = add_scaled(moment, b, store.bead_b_unwrapped(i));
            moment = add_scaled(moment, a, store.bead_a_unwrapped(i));
        }
        moment
    }

    /// The current of the site form, `sum_a v_a e_a + sum_a x_a de_a/dt`,
    /// written out per site from the powers (not the pair form), with
    /// the constraint forces of the multipliers `lambda` or without them.
    fn site_current(
        store: &MoleculeStore,
        kernel: &KickAnchored,
        lambda: Option<&[f64]>,
    ) -> [f64; 3] {
        let (potential, power) = energies_and_powers(store, kernel);
        let forces = store.forces();
        let mut current = [0.0; 3];
        for (i, u) in potential.iter().enumerate() {
            let m = store.model(i).bead_mass;
            let (v_b, v_a) = (store.velocity_b(i), store.velocity_a(i));
            let (x_b, x_a) = (store.bead_b_unwrapped(i), store.bead_a_unwrapped(i));
            let b = u + units::kinetic_kelvin(m, v_b);
            let a = units::kinetic_kelvin(m, v_a);
            current = add_scaled(add_scaled(current, b, v_b), a, v_a);
            // de/dt of the sites: the work of the forces, and the change
            // of the potential share, -1/2 sum_j (P_ij + P_ji).
            let d = store.bonds()[i];
            let constraint = lambda.map_or(0.0, |l| l[i]);
            let du: f64 = (0..store.len())
                .map(|j| -0.5 * (power[i][j] + power[j][i]))
                .sum();
            let b_rate = dot(v_b, add_scaled(forces.b[i], constraint, d)) + du;
            let a_rate = dot(v_a, add_scaled(forces.a[i], -constraint, d));
            current = add_scaled(add_scaled(current, b_rate, x_b), a_rate, x_a);
        }
        current
    }

    /// The state of `store` advanced by one RATTLE step of `dt` fs
    /// (negative: backwards, by the reversed velocities) under `kernel`.
    fn advanced(store: &MoleculeStore, kernel: &KickAnchored, dt: f64) -> MoleculeStore {
        let mut moved = store.clone();
        if dt < 0.0 {
            moved.scale_velocities(-1.0);
        }
        let mut forces = AnchorForces::new(*kernel, 2.0);
        moved.rattle_step(dt.abs(), &mut forces.force_field());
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

    #[test]
    fn the_molecular_current_is_the_rate_of_the_energy_weighted_centres_of_mass() {
        // The energy conservation identity: along the NVE dynamics, the
        // central difference of sum_i x_i e_i over +-h is the current J
        // of the state in between to O(h^2), the RATTLE steps being
        // time-reversible and of second order. A droplet of NO2 after
        // 200 steps of 0.5 fs, so the pairs interact; the error falls by
        // about four per halving of h, to below 1e-4 of J. Without the
        // pair term the current misses by far more.
        let (mut store, mut forces) = droplet();
        for _ in 0..200 {
            store.rattle_step(0.5, &mut forces.force_field());
        }
        store.compute_site_forces(&mut forces.force_field());
        let kernel = *forces.kernel().kick_anchored().unwrap();
        let current = forces.heat_current(&store);
        let mut errors = Vec::new();
        for h in [0.4, 0.2, 0.1] {
            let ahead = molecular_moment(&advanced(&store, &kernel, h), &kernel);
            let behind = molecular_moment(&advanced(&store, &kernel, -h), &kernel);
            let rate = std::array::from_fn(|k| (ahead[k] - behind[k]) / (2.0 * h));
            errors.push(relative_error(current, rate));
        }
        eprintln!("relative errors {errors:?}");
        assert!(errors[2] < 1e-4, "{errors:?}");
        for w in errors.windows(2) {
            assert!(w[0] / w[1] > 3.0, "not O(h^2): {errors:?}");
        }
        // The convective part alone is no match.
        let mut convective = [0.0; 3];
        let (potential, _) = energies_and_powers(&store, &kernel);
        let mean = (store.kinetic_energy() + potential.iter().sum::<f64>()) / store.len() as f64;
        for (i, u) in potential.iter().enumerate() {
            let e = u + bead_kinetic_energy(&store, i);
            convective = add_scaled(convective, e - mean, store.centre_of_mass_velocity(i));
        }
        assert!(relative_error(convective, current) > 1e-2);
    }

    /// `sum_i x_i e_i` of the molecular form under any rod potential,
    /// from the pair energies of the force pass.
    fn rod_moment(store: &MoleculeStore, kernel: &RodPotential) -> [f64; 3] {
        let forces = AnchorForces::new(*kernel, 2.0);
        let n = store.len();
        let mut moment = [0.0; 3];
        for i in 0..n {
            let u: f64 = (0..n)
                .filter(|&j| j != i)
                .map(|j| 0.5 * forces.pair_energy(store, i, j))
                .sum();
            let e = u + bead_kinetic_energy(store, i);
            moment = add_scaled(moment, e, store.centre_of_mass_unwrapped(i));
        }
        moment
    }

    #[test]
    fn the_patchy_lj_current_is_the_rate_of_the_energy_weighted_centres_of_mass() {
        // The identity of the molecular current under the PatchyLJ toy
        // D = 10, B = 10 (deep bonds, torques on the orientations): a
        // droplet of rods packed closer, so the patches meet.
        let mut rng = random(29);
        let model = no2();
        let mut store = MoleculeStore::new([60.0; 3], vec![model]);
        let bond_length = PatchyLj::toy(10.0, 10.0).unwrap().params().bond_distance;
        // 14 dimers with their patches facing (A of the first towards
        // the second's A), on a loose lattice, tilted at random.
        for n in 0..14 {
            let at = |k: usize| 30.0 + 4.4 * (k as f64 - 1.0);
            let base = [at(n / 9), at(n / 3 % 3), at(n % 3) + 0.4 * at(n / 9) - 12.0];
            let axis = random_orientation(&mut rng);
            let mut tilt = |e: [f64; 3]| {
                let t = random_orientation(&mut rng);
                let e = add_scaled(e, 0.15, t);
                e.map(|x| x / norm2(e).sqrt())
            };
            let half = 0.5 * bond_length;
            store.push(
                add_scaled(base, -half, axis),
                tilt(axis).map(|x| model.rod_length * x),
                0,
            );
            let back = axis.map(|x| -x);
            store.push(
                add_scaled(base, half, axis),
                tilt(back).map(|x| model.rod_length * x),
                0,
            );
        }
        store.init_velocities(262.17, &mut rng);
        let kernel = RodPotential::from(PatchyLj::toy(10.0, 10.0).unwrap());
        let mut forces = AnchorForces::new(kernel, 2.0);
        store.compute_site_forces(&mut forces.force_field());
        let mut bonded = 0;
        for _ in 0..40 {
            store.rattle_step(0.25, &mut forces.force_field());
        }
        store.compute_site_forces(&mut forces.force_field());
        for i in 0..store.len() {
            for j in i + 1..store.len() {
                if forces.pair_bond_weight(&store, i, j).unwrap() > 0.0 {
                    bonded += 1;
                }
            }
        }
        assert!(bonded > 0, "the droplet holds bonds");
        let current = forces.heat_current(&store);
        let advanced = |dt: f64| {
            let mut moved = store.clone();
            if dt < 0.0 {
                moved.scale_velocities(-1.0);
            }
            let mut forces = AnchorForces::new(kernel, 2.0);
            moved.rattle_step(dt.abs(), &mut forces.force_field());
            if dt < 0.0 {
                moved.scale_velocities(-1.0);
            }
            moved
        };
        let mut errors = Vec::new();
        for h in [0.1, 0.05, 0.025] {
            let ahead = rod_moment(&advanced(h), &kernel);
            let behind = rod_moment(&advanced(-h), &kernel);
            let rate = std::array::from_fn(|k| (ahead[k] - behind[k]) / (2.0 * h));
            errors.push(relative_error(current, rate));
        }
        eprintln!("PatchyLJ relative errors {errors:?}, {bonded} bonds");
        assert!(errors[2] < 1e-4, "{errors:?}");
        for w in errors.windows(2) {
            assert!(w[0] / w[1] > 3.0, "not O(h^2): {errors:?}");
        }
    }

    #[test]
    fn the_site_form_needs_the_constraint_forces() {
        // The same identity for the site form, sum_a x_a e_a: its current
        // holds the constraint forces, -lambda (d . v_c) d per molecule
        // with the multiplier of the continuous dynamics; without them it
        // misses. The list pass and the full pass agree on the molecular
        // current.
        let (mut store, mut forces) = droplet();
        for _ in 0..200 {
            store.rattle_step(0.5, &mut forces.force_field());
        }
        store.compute_site_forces(&mut forces.force_field());
        let kernel = *forces.kernel().kick_anchored().unwrap();
        let lambda: Vec<f64> = (0..store.len())
            .map(|i| store.continuous_multiplier(i))
            .collect();
        let with = site_current(&store, &kernel, Some(&lambda));
        let without = site_current(&store, &kernel, None);
        let h = 0.1;
        let ahead = site_moment(&advanced(&store, &kernel, h), &kernel);
        let behind = site_moment(&advanced(&store, &kernel, -h), &kernel);
        let rate = std::array::from_fn(|k| (ahead[k] - behind[k]) / (2.0 * h));
        assert!(relative_error(with, rate) < 1e-4, "{with:?} vs {rate:?}");
        assert!(
            relative_error(without, rate) > 1e-2,
            "{without:?} vs {rate:?}"
        );
        // The listed pairs and every pair give the same molecular current.
        let listed = forces.heat_current(&store);
        let all = AnchorForces::new(kernel, 2.0).heat_current(&store);
        assert!(relative_error(listed, all) < 1e-12, "{listed:?} vs {all:?}");
    }
}
