//! The NVE time step of the patchy monomers of [`MoleculeStore`]:
//! velocity Verlet for the centres and its rotational twin for the
//! orientations, a symplectic, time-reversible splitting of second order.
//!
//! A monomer is a linear rotor (see `molecules.rs`): its orientation `n`
//! moves on the unit sphere with the angular velocity `w = n x dn/dt`,
//! perpendicular to `n`, and the moment of inertia `I` about every axis
//! perpendicular to `n`; its angular momentum is `I w` and, without
//! torque, `n` turns on a great circle about the fixed axis `w` at the
//! constant rate `|w|`. The potential depends on the orientation `n`
//! alone (`U(R, n_i, n_j)`), and a change `dn = dphi x n` of it costs
//! `dU = -tau . dphi` with the torque `tau = n x t`, `t = -dU/dn` the
//! generalized force of the force pass (its part along `n` gives no
//! torque). The torque is perpendicular to `n`, so the kicks keep `w`
//! perpendicular to `n`, and so does the free turn about `w`. The
//! equations of motion
//!
//! ```text
//! m dV/dt = F,   dc/dt = V,   I dw/dt = n x t,   dn/dt = w x n
//! ```
//!
//! split into the kicks of the forces and the free flight, each solved
//! exactly. One step of `dt` reads
//!
//! 1. half kick: `V += dt/2 F / m`, `w += dt/2 (n x t) / I`;
//! 2. free flight: the centre drifts by `dt V` on the lattice, and `n`
//!    turns about `w^ = w / |w|` by the angle `|w| dt` (Rodrigues'
//!    rotation, exact for the free rotor: `w` stays put);
//! 3. the forces at the new positions;
//! 4. half kick with them.
//!
//! Both kicks and the flight are exact flows of parts of the
//! Hamiltonian, so the composition conserves the energy to `O(dt^2)`
//! without drift, conserves the total momentum exactly and the total
//! angular momentum of an isolated cluster to rounding (the pair forces
//! and torques conserve it), and retraces its path when the velocities
//! are reversed. The rotation keeps `|n| = 1` and `w . n = 0` to
//! rounding; after every turn `n` is renormalized and the rounding of `w`
//! along `n` taken off.
//!
//! **The two-site integrator** ([`RigidBody::Lincs`]). The same rigid
//! body as two point masses `m / 2` at `r+- = c +- (l / 2) n`, `l = 2
//! (I / m)^(1/2)` (so `I = m l^2 / 4`), held at the distance `l` by a
//! constraint: velocity Verlet of the sites with LINCS for the positions
//! and a projection for the velocities (RATTLE's second stage). The
//! potential depends on the centre `c = (r+ + r-) / 2` and `n = (r+ -
//! r-) / |r+ - r-|`, so by the chain rule (`dn/dr+- = +-(1 - n n) / l`)
//! the site forces are
//!
//! ```text
//! F+- = F / 2 +- (1 - n n) t / l,
//! ```
//!
//! whose sum is the centre force `F` and whose torque about the centre is
//! `n x t`. One step of `dt`:
//!
//! 1. half kick of the sites, `v+- += dt/2 F+- / (m / 2)`; in the centre
//!    and relative velocities `V += dt/2 F / m`, `v = v+ - v- = l w x n
//!    + 2 dt (1 - n n) t / (m l)`;
//! 2. unconstrained drift: `c += dt V`, `d = l n + dt v`;
//! 3. LINCS (B. Hess et al., J. Comput. Chem. 18, 1463 (1997)) along the
//!    old direction `B = n`: the projection `d -= (B . d - l) B`, then
//!    `iterations` corrections for the rotational lengthening, `p = (2
//!    l^2 - |d|^2)^(1/2)`, `d -= (B . d - p) B`. A monomer has one
//!    constraint and no coupling to others (the LINCS matrix `A` is
//!    zero, so the expansion order does not enter), and one correction
//!    restores `|d| = l` exactly; the equal masses leave the centre where
//!    the drift put it. Then `v = (d - l n) / dt` and `n = d / |d|`;
//! 4. the forces of the new positions;
//! 5. half kick, `V += dt/2 F / m`, `v += 2 dt (1 - n n) t / (m l)`;
//! 6. the velocity constraint: `v -= (v . n) n` (no stretch rate), and
//!    `w = n x v / l`.
//!
//! **The core on a site** ([`MonomerModel::core_offset`] `h != 0`, the
//! core-and-dummy form of `molecules.rs`). The equations above hold for
//! the centre of mass `X = c + h n` in place of `c`, with the generalized
//! force `t - h F` in place of `t` (the force on the orientation at a
//! fixed `X`): both integrators take them as they are, and the core
//! follows as `c += dt V - h (n_new - n_old)`. For LINCS the sites are
//! then `A = c` and `B = c + l n` (`h = l / 2`): the scheme is velocity
//! Verlet of `A` and `B` with the site forces of
//! `PatchyLj::site_forces` and exact RATTLE (the part of `F` along `n`
//! that `t - h F` differs by is taken off by the constraint).
//!
//! The kinetic energy of the sites is `m |V|^2 / 2 + I |w|^2 / 2`, the
//! same as the rotor's, so the thermostats and every sampler act on
//! `(c, n, V, w)` alike. Both integrators are symplectic, time-reversible
//! and of second order for the same equations of motion; the rotor turns
//! `n` exactly over a free step, the two-site scheme along the chord, so
//! their trajectories differ by `O(dt^2)`.

#[cfg(doc)]
use super::molecules::MonomerModel;
use super::molecules::{
    MoleculeStore, MonomerForces, RigidBody, add_scaled, cross, perpendicular, unit,
};
use crate::system::{dot, drift_lattice, norm2};

/// What one [`MoleculeStore::md_step`] reports.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MdStep {
    /// The potential energy in Kelvin the force pass returned.
    pub potential_energy: f64,
    /// The largest per-axis drift of a centre in Angstrom: what a
    /// neighbor list of the centres has to allow for.
    pub max_core_drift: f64,
}

/// `n` turned about the axis of `angle` (a rotation vector: the axis
/// times the angle in radians) by Rodrigues' formula, renormalized.
pub fn rotate(n: [f64; 3], angle: [f64; 3]) -> [f64; 3] {
    let theta2 = norm2(angle);
    if theta2 == 0.0 {
        return n;
    }
    let theta = theta2.sqrt();
    let k = angle.map(|x| x / theta);
    let (sin, cos) = theta.sin_cos();
    let kxn = cross(k, n);
    let along = dot(k, n) * (1.0 - cos);
    unit(std::array::from_fn(|q| {
        n[q] * cos + kxn[q] * sin + k[q] * along
    }))
}

impl MoleculeStore {
    /// One force pass: the forces start at zero and `force_field` adds
    /// the forces of the current positions (read through the store, e.g.
    /// [`MoleculeStore::core_displacement`] and
    /// [`MoleculeStore::orientations`]) and returns the potential energy
    /// in Kelvin, which this returns.
    pub fn compute_forces<F>(&mut self, force_field: &mut F) -> f64
    where
        F: FnMut(&MoleculeStore, &mut MonomerForces) -> f64,
    {
        // Taken out so the force pass can read the store while it fills
        // them; the arrays keep their capacity, so no step allocates.
        let mut forces = std::mem::take(&mut self.forces);
        forces.reset(self.len());
        let energy = force_field(self, &mut forces);
        self.forces = forces;
        // The pass took the drift since the pass before into account.
        self.core_drift = 0.0;
        energy
    }

    /// One time step of `dt` fs (see the module documentation), with the
    /// forces of `force_field` (as in [`MoleculeStore::compute_forces`]).
    /// Updates the centres, orientations, velocities and forces.
    ///
    /// # Panics
    ///
    /// Without the forces of the current positions (a first
    /// [`MoleculeStore::compute_forces`]), and when a molecule leaves the
    /// finite numbers (a blown-up step).
    pub fn md_step<F>(&mut self, dt: f64, force_field: &mut F) -> MdStep
    where
        F: FnMut(&MoleculeStore, &mut MonomerForces) -> f64,
    {
        self.try_md_step(dt, force_field).unwrap_or_else(|i| {
            panic!(
                "Error TimeStep !!! Molecule {i} left the finite numbers in a step of {dt} fs: the step blew up"
            )
        })
    }

    /// [`MoleculeStore::md_step`] that reports a blown-up molecule
    /// instead of panicking.
    ///
    /// # Errors
    ///
    /// `Err(i)` for the first molecule `i` whose velocity or angular
    /// velocity is not finite before its flight; the store is left
    /// part-way through the step, so the caller puts back a saved state.
    ///
    /// # Panics
    ///
    /// Without the forces of the current positions.
    pub fn try_md_step<F>(&mut self, dt: f64, force_field: &mut F) -> Result<MdStep, usize>
    where
        F: FnMut(&MoleculeStore, &mut MonomerForces) -> f64,
    {
        assert_eq!(
            self.forces.centre.len(),
            self.len(),
            "the time step needs the forces of the current positions"
        );
        let max_core_drift = match self.rigid_body {
            RigidBody::Rotor => {
                self.half_kick(dt);
                self.flight(dt)?
            }
            RigidBody::Lincs { iterations } => self.two_site_drift(dt, iterations)?,
        };
        let potential_energy = self.compute_forces(force_field);
        match self.rigid_body {
            RigidBody::Rotor => self.half_kick(dt),
            RigidBody::Lincs { .. } => self.two_site_kick(dt),
        }
        Ok(MdStep {
            potential_energy,
            max_core_drift,
        })
    }

    /// The integrator of the orientations.
    pub fn rigid_body(&self) -> RigidBody {
        self.rigid_body
    }

    /// Use `rigid_body` from the next time step on.
    pub fn set_rigid_body(&mut self, rigid_body: RigidBody) {
        self.rigid_body = rigid_body;
    }

    /// The two-site integrator: the largest relative deviation `| |d| -
    /// l | / l` of a site distance after LINCS in the last step (before
    /// the orientation is renormalized); 0 for the rotor.
    pub fn constraint_residual(&self) -> f64 {
        self.constraint_residual
    }

    /// The two-site integrator, steps 1-3 (see the module documentation):
    /// the half kick, the drift and LINCS. Returns the largest per-axis
    /// centre drift, or `Err(i)` for the first molecule `i` whose
    /// velocities are not finite.
    fn two_site_drift(&mut self, dt: f64, iterations: u32) -> Result<f64, usize> {
        let h = 0.5 * dt;
        let inv_length = self.length.map(|l| 1.0 / l);
        let inv_spacing = self.spacing.map(|s| 1.0 / s);
        self.relative_velocities.resize(self.len(), [0.0; 3]);
        let (mut max_drift, mut residual) = (0.0_f64, 0.0_f64);
        for i in 0..self.len() {
            let c = self.constants[self.species[i] as usize];
            let l = c.site_distance;
            let n = self.orientations[i];
            let v_centre = add_scaled(
                self.velocities[i],
                h * c.acceleration,
                self.forces.centre[i],
            );
            let t_perp = perpendicular(self.orientation_force(i), n);
            let v_rel = add_scaled(
                cross(self.angular_velocities[i], n).map(|x| l * x),
                2.0 * dt * c.acceleration / l,
                t_perp,
            );
            if !(v_centre.iter().chain(&v_rel).all(|x| x.is_finite())) {
                return Err(i);
            }
            self.velocities[i] = v_centre;
            let start = n.map(|x| l * x);
            let mut d = add_scaled(start, dt, v_rel);
            // LINCS along the old direction: the projection, then the
            // corrections for the rotational lengthening.
            d = add_scaled(d, -(dot(n, d) - l), n);
            for _ in 0..iterations {
                let p = (2.0 * l * l - norm2(d)).max(0.0).sqrt();
                d = add_scaled(d, -(dot(n, d) - p), n);
            }
            residual = residual.max((norm2(d).sqrt() - l).abs() / l);
            self.relative_velocities[i] = add_scaled(d, -1.0, start).map(|x| x / dt);
            let turned = unit(d);
            self.orientations[i] = turned;
            // The centre of mass drifts by dt V; the Lennard-Jones centre
            // `COM - h n` also follows the turn.
            for k in 0..3 {
                let dx = v_centre[k] * dt - c.core_offset * (turned[k] - n[k]);
                max_drift = max_drift.max(dx.abs());
                drift_lattice(
                    &mut self.cores[i][k],
                    &mut self.images[i][k],
                    dx,
                    self.length[k],
                    inv_length[k],
                    inv_spacing[k],
                );
            }
        }
        self.core_drift += max_drift;
        self.constraint_residual = residual;
        Ok(max_drift)
    }

    /// The two-site integrator, steps 5-6: the half kick with the forces
    /// of the new positions, the velocity constraint and the angular
    /// velocity `w = n x v / l`.
    fn two_site_kick(&mut self, dt: f64) {
        let h = 0.5 * dt;
        for i in 0..self.len() {
            let c = self.constants[self.species[i] as usize];
            let l = c.site_distance;
            let n = self.orientations[i];
            self.velocities[i] = add_scaled(
                self.velocities[i],
                h * c.acceleration,
                self.forces.centre[i],
            );
            let t_perp = perpendicular(self.orientation_force(i), n);
            let v_rel = add_scaled(
                self.relative_velocities[i],
                2.0 * dt * c.acceleration / l,
                t_perp,
            );
            let v_rel = perpendicular(v_rel, n);
            self.angular_velocities[i] = cross(n, v_rel).map(|x| x / l);
        }
    }

    /// Steps 1 and 4: `V += dt/2 F / m`, `w += dt/2 (n x t) / I`.
    fn half_kick(&mut self, dt: f64) {
        let h = 0.5 * dt;
        for i in 0..self.len() {
            let c = self.constants[self.species[i] as usize];
            self.velocities[i] = add_scaled(
                self.velocities[i],
                h * c.acceleration,
                self.forces.centre[i],
            );
            let torque = self.torque(i);
            self.angular_velocities[i] = add_scaled(
                self.angular_velocities[i],
                h * c.angular_acceleration,
                torque,
            );
        }
    }

    /// Step 2: the centres drift on the lattice by `dt V`, wrapped with
    /// the crossings in their images, and the orientations turn by `w
    /// dt`. Returns the largest per-axis centre drift, also added up for
    /// the force pass that follows
    /// ([`MoleculeStore::core_drift_since_forces`]), or `Err(i)` for a
    /// molecule `i` that left the finite numbers (the molecules before it
    /// moved, those after it did not).
    fn flight(&mut self, dt: f64) -> Result<f64, usize> {
        let inv_length = self.length.map(|l| 1.0 / l);
        let inv_spacing = self.spacing.map(|s| 1.0 / s);
        let mut max_drift = 0.0_f64;
        for i in 0..self.len() {
            let (v, w) = (self.velocities[i], self.angular_velocities[i]);
            if !(v.iter().chain(&w).all(|x| x.is_finite())) {
                return Err(i);
            }
            let old = self.orientations[i];
            let n = rotate(old, w.map(|x| x * dt));
            let h = self.core_offset(i);
            // The centre of mass drifts by dt V; the Lennard-Jones centre
            // `COM - h n` also follows the turn.
            for k in 0..3 {
                let dx = v[k] * dt - h * (n[k] - old[k]);
                max_drift = max_drift.max(dx.abs());
                drift_lattice(
                    &mut self.cores[i][k],
                    &mut self.images[i][k],
                    dx,
                    self.length[k],
                    inv_length[k],
                    inv_spacing[k],
                );
            }
            self.orientations[i] = n;
            self.angular_velocities[i] = perpendicular(w, n);
        }
        self.core_drift += max_drift;
        Ok(max_drift)
    }
}

#[cfg(test)]
mod core_dummy_tests;
#[cfg(test)]
mod two_site_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::molecule_testing::{BOX, SoftPatches, lattice_gas, monomer};

    /// A single monomer with its orientation along x, spinning at
    /// `angular` rad/fs while its centre moves at `drift` Angstrom/fs.
    fn spinner(angular: [f64; 3], drift: [f64; 3]) -> MoleculeStore {
        let mut store = MoleculeStore::new([BOX; 3], vec![monomer()]);
        store.push([2.0, 3.0, 4.0], [1.0, 0.0, 0.0], 0);
        store.set_velocities(0, drift, angular);
        store
    }

    /// No forces at all.
    fn free(_: &MoleculeStore, _: &mut MonomerForces) -> f64 {
        0.0
    }

    /// The angular speed of a thermal monomer at 300 K, `sqrt(kB T /
    /// I)`, in rad/fs.
    fn thermal_omega() -> f64 {
        crate::units::thermal_velocity(300.0, monomer().moment_of_inertia)
    }

    #[test]
    fn rodrigues_turns_by_the_angle_about_the_axis() {
        let n = rotate([1.0, 0.0, 0.0], [0.0, 0.0, 0.5 * std::f64::consts::PI]);
        for (x, y) in n.iter().zip([0.0, 1.0, 0.0]) {
            assert!((x - y).abs() < 1e-15, "{n:?}");
        }
        // A component of n along the axis stays.
        let tilted = unit([1.0, 0.0, 1.0]);
        let turned = rotate(tilted, [0.0, 0.0, 0.3]);
        assert!((turned[2] - tilted[2]).abs() < 1e-15);
        assert!((norm2(turned) - 1.0).abs() < 1e-15);
    }

    #[test]
    fn a_free_monomer_turns_exactly_and_keeps_its_energy_and_momenta() {
        // 1e5 steps of 1 fs: a free rotor turns by exactly |w| dt per
        // step about its fixed w, its kinetic energy, momentum and
        // angular momentum stay, and its centre crosses the box some 50
        // times. A spin along n is dropped.
        let omega = thermal_omega();
        let w = unit([0.0, -0.2, 1.0]).map(|x| omega * x);
        assert_eq!(
            spinner(add_scaled(w, 0.7, [1.0, 0.0, 0.0]), [0.0; 3]).angular_velocity(0),
            w
        );
        let drift = [0.01, -0.004, 0.002];
        let mut store = spinner(w, drift);
        store.compute_forces(&mut free);
        let kinetic = store.kinetic_energy();
        let n0 = store.orientation(0);
        let com0 = store.centre_of_mass_unwrapped(0);
        let steps: u32 = 100_000;
        for _ in 0..steps {
            store.md_step(1.0, &mut free);
        }
        assert!((store.kinetic_energy() - kinetic).abs() < 1e-12 * kinetic);
        for (a, b) in store.angular_velocity(0).iter().zip(w) {
            assert!(
                (a - b).abs() < 1e-12 * omega,
                "{:?}",
                store.angular_velocity(0)
            );
        }
        let expect = rotate(n0, w.map(|x| x * f64::from(steps)));
        for (a, b) in store.orientation(0).iter().zip(expect) {
            assert!(
                (a - b).abs() < 1e-9,
                "{:?} vs {expect:?}",
                store.orientation(0)
            );
        }
        let com = store.centre_of_mass_unwrapped(0);
        for k in 0..3 {
            let expect = com0[k] + f64::from(steps) * drift[k];
            assert!((com[k] - expect).abs() < 1e-9, "COM {com:?}");
        }
        assert!(store.images[0][0] >= 40, "images {:?}", store.images[0]);
        assert!(store.orientation_residual() < 1e-14);
    }

    #[test]
    fn interacting_monomers_conserve_momentum_and_angular_momentum() {
        // A cluster of four monomers in the middle of a large box (no
        // image interacts over these 4 ps): the pair forces and torques
        // conserve the total momentum and angular momentum to rounding,
        // and every angular velocity stays perpendicular to its
        // orientation.
        let soft = SoftPatches::default();
        let mut rng = crate::md::molecule_testing::random(4);
        let mut store = MoleculeStore::new([60.0; 3], vec![monomer()]);
        for core in [
            [30.0, 30.0, 30.0],
            [34.0, 30.0, 30.0],
            [32.0, 33.5, 30.0],
            [32.0, 31.0, 33.5],
        ] {
            let n = crate::md::molecules::random_orientation(&mut rng);
            store.push(core, n, 0);
        }
        store.init_velocities(300.0, &mut rng);
        store.compute_forces(&mut soft.force_field());
        let p0 = store.total_momentum();
        let l0 = store.total_angular_momentum();
        let scale = norm2(l0).sqrt().max(1.0);
        for _ in 0..2000 {
            store.md_step(2.0, &mut soft.force_field());
        }
        for (p, p0) in store.total_momentum().iter().zip(p0) {
            assert!((p - p0).abs() < 1e-13, "{p} vs {p0}");
        }
        let l = store.total_angular_momentum();
        for k in 0..3 {
            assert!((l[k] - l0[k]).abs() < 1e-9 * scale, "{l:?} vs {l0:?}");
        }
        for i in 0..store.len() {
            let s = dot(store.angular_velocity(i), store.orientation(i));
            assert!(s.abs() < 1e-14 * thermal_omega(), "w . n = {s}");
        }
    }

    /// The error of the total energy, `E(t) - E(0)` in Kelvin, after
    /// every step of `dt` fs for `time` fs of the soft-patch gas of
    /// [`lattice_gas`] at 300 K, and its kinetic energy at the start.
    fn energy_errors(dt: f64, time: f64) -> (Vec<f64>, f64) {
        let soft = SoftPatches::default();
        let mut store = lattice_gas(3, 300.0, 8);
        let kinetic = store.kinetic_energy();
        let e0 = store.compute_forces(&mut soft.force_field()) + kinetic;
        let errors = (0..(time / dt).round() as usize)
            .map(|_| {
                let potential = store.md_step(dt, &mut soft.force_field()).potential_energy;
                potential + store.kinetic_energy() - e0
            })
            .collect();
        (errors, kinetic)
    }

    /// The mean of `values`.
    fn mean(values: &[f64]) -> f64 {
        values.iter().sum::<f64>() / values.len() as f64
    }

    /// The largest magnitude of `values`.
    fn largest(values: &[f64]) -> f64 {
        values.iter().fold(0.0, |m, x| f64::max(m, x.abs()))
    }

    #[test]
    fn the_energy_error_is_second_order_in_the_time_step() {
        // Over the first picosecond, before the chaos of the gas parts
        // the trajectories of the three steps, halving the step quarters
        // the largest energy error.
        let worst: Vec<f64> = [1.0, 0.5, 0.25]
            .into_iter()
            .map(|dt| largest(&energy_errors(dt, 1000.0).0))
            .collect();
        for pair in worst.windows(2) {
            let ratio = pair[0] / pair[1];
            assert!((ratio - 4.0).abs() < 0.4, "error ratio {ratio} ({worst:?})");
        }
    }

    #[test]
    fn the_energy_error_does_not_drift() {
        // 20 ps of 1 fs: the energy error stays bounded, and the mean
        // error of the last 2 ps sits where that of the first 2 ps did.
        let (errors, kinetic) = energy_errors(1.0, 20_000.0);
        let block = errors.len() / 10;
        let drift = mean(&errors[errors.len() - block..]) - mean(&errors[..block]);
        assert!(
            largest(&errors) < 5e-5 * kinetic,
            "largest error {} of {kinetic}",
            largest(&errors)
        );
        assert!(
            drift.abs() < 1e-5 * kinetic,
            "drift {drift} K of {kinetic} K"
        );
    }

    #[test]
    fn reversed_velocities_retrace_the_trajectory() {
        let soft = SoftPatches::default();
        let mut store = lattice_gas(3, 300.0, 9);
        let start: Vec<([f64; 3], [f64; 3])> = (0..store.len())
            .map(|i| (store.core_unwrapped(i), store.orientation(i)))
            .collect();
        store.compute_forces(&mut soft.force_field());
        for _ in 0..500 {
            store.md_step(2.0, &mut soft.force_field());
        }
        store.scale_velocities(-1.0);
        for _ in 0..500 {
            store.md_step(2.0, &mut soft.force_field());
        }
        for (i, (core, n)) in start.iter().enumerate() {
            let (r, m) = (store.core_unwrapped(i), store.orientation(i));
            for k in 0..3 {
                assert!((r[k] - core[k]).abs() < 1e-9, "core {i}: {r:?} vs {core:?}");
                assert!(
                    (m[k] - n[k]).abs() < 1e-9,
                    "orientation {i}: {m:?} vs {n:?}"
                );
            }
        }
    }
}
