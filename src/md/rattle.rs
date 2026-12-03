//! The NVE time step of the rigid molecules of [`MoleculeStore`]:
//! velocity Verlet with one bond-length constraint per molecule, RATTLE
//! (H. C. Andersen, J. Comput. Phys. 52, 24 (1983)).
//!
//! The constraint of molecule `i` is `sigma = (|d|^2 - a^2) / 2 = 0` with
//! `d = p - r` the bond vector. Its force, `-lambda grad sigma`, is
//! `+lambda d` on the core and `-lambda d` on the patch: a positive
//! multiplier `lambda` (Kelvin/Angstrom^2) pulls the sites together. With
//! `m = m_c + m_p` and `m_red = m_c m_p / m`, one step of `dt` reads
//!
//! 1. half kick: `v_c += dt/2 f_c / m_c`, `v_p += dt/2 f_p / m_p`;
//! 2. drift: the unconstrained bond `d' = d + dt (v_p - v_c)`;
//! 3. position constraint (SHAKE): the constraint force along the old
//!    bond `d` moves the core by `+s (m_p/m) d` and the patch by `-s
//!    (m_c/m) d`, leaving the COM in place and the bond at `d' - s d`.
//!    `|d' - s d|^2 = a^2` is the quadratic
//!
//!    ```text
//!    |d|^2 s^2 - 2 b s + c = 0,   b = d' . d,   c = |d'|^2 - a^2,
//!    s = (b -/+ sqrt(b^2 - |d|^2 c)) / |d|^2.
//!    ```
//!
//!    The root with the minus sign is taken: it vanishes with the time
//!    step (`d' -> d` gives `b -> a^2`, `c -> 0`), while the other one,
//!    near 2, flips the bond through the COM. It is evaluated as `s = c /
//!    (b + sqrt(b^2 - |d|^2 c))`, free of the cancellation of the first
//!    form when `c` is small. A root with `b > 0` is missing only for a
//!    far too long step (a molecule turning by about 90 degrees or more),
//!    which stops the run. The velocities take the same correction over `dt`,
//!    `v_c += s (m_p/m) d / dt`, `v_p -= s (m_c/m) d / dt`, which is the
//!    half kick `dt/2 (-lambda d) / m_p` of the patch with
//!    `lambda_position = 2 s m_red / dt^2`;
//! 4. the forces at the new positions;
//! 5. half kick with them;
//! 6. velocity constraint (RATTLE): with `u = v_p - v_c`, `k = (d . u) /
//!    |d|^2`, `v_c += k (m_p/m) d` and `v_p -= k (m_c/m) d` leave `d . u
//!    = 0`; linear in the multiplier, so closed form too, and
//!    `lambda_velocity = 2 k m_red / dt`.
//!
//! Steps 3 and 6 divide by the actual `|d|^2` rather than `a^2`, so both
//! residuals vanish to rounding after every step. A molecule costs one
//! square root per step.
//!
//! **The constraint virial.** The constraint forces of a molecule are a
//! pair, so its contribution to the virial tensor is `(p - r) ⊗ f_patch
//! = -lambda d ⊗ d`. Each multiplier of the step carries half the
//! constraint impulse of a step, as each half kick carries half the
//! force impulse: `lambda_position` acts at the time level `t` of the
//! step's start (on `d(t)`), `lambda_velocity` at its end `t + dt` (on
//! `d(t + dt)`). Neither is the multiplier of the stored state: the
//! drift of step 2 enters `lambda_velocity` through the bond `d(t +
//! dt) - d(t)`, not through the velocities at `t + dt`, an `O(dt)`
//! difference. For a free rotor both equal `m_red w^2` in the limit of
//! small steps (the centripetal force, `w` the angular velocity).
//!
//! The constraint virial of the pressure
//! ([`MoleculeStore::constraint_virial`]) takes the multipliers of the
//! continuous dynamics at the stored positions, velocities and forces
//! instead ([`MoleculeStore::continuous_multiplier`]): the bond length
//! is constant, so `d . u = 0` and its time derivative `|u|^2 + d .
//! du/dt` vanish (`u = v_p - v_c`), and with `m_red du/dt = (m_c f_p -
//! m_p f_c) / m - lambda d` (the potential forces and the bond force
//! `-lambda d` on the patch, `+lambda d` on the core)
//!
//! ```text
//! lambda |d|^2 = m_red |u|^2 + d . (m_c f_p - m_p f_c) / m.
//! ```
//!
//! It is defined in every stored state, after a time step as after a
//! velocity rescaling of the thermostat or a fresh start, and makes the
//! site and the molecular pressure equal (`crate::md::pressure`).

use super::molecules::{MoleculeStore, SiteForces, add_scaled};
use crate::system::{dot, drift_lattice, norm2};
use crate::units;

/// What one [`MoleculeStore::rattle_step`] reports.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RattleStep {
    /// The potential energy in Kelvin the force pass returned.
    pub potential_energy: f64,
    /// The largest per-axis drift of a core in Angstrom: what a neighbor
    /// list of the cores has to allow for.
    pub max_core_drift: f64,
}

/// The shift `s` of the position constraint (step 3 of the module
/// documentation) that takes the unconstrained bond `free` back to the
/// length `sqrt(bond_length2)` along the old bond `d`: the bond becomes
/// `free - s d`. `None` without a root (a molecule turned by about 90
/// degrees or more in one step).
pub fn position_constraint_shift(d: [f64; 3], free: [f64; 3], bond_length2: f64) -> Option<f64> {
    let b = dot(free, d);
    let c = norm2(free) - bond_length2;
    let discriminant = b * b - norm2(d) * c;
    (b > 0.0 && discriminant >= 0.0).then(|| c / (b + discriminant.sqrt()))
}

impl MoleculeStore {
    /// One force pass: the forces start at zero and `force_field` adds
    /// the site forces in Kelvin/Angstrom of the current positions (read
    /// through the store, e.g. [`MoleculeStore::core_displacement`] and
    /// [`MoleculeStore::bonds`]) and returns the potential energy in
    /// Kelvin, which this returns.
    pub fn compute_site_forces<F>(&mut self, force_field: &mut F) -> f64
    where
        F: FnMut(&MoleculeStore, &mut SiteForces) -> f64,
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

    /// One RATTLE time step of `dt` fs (see the module documentation),
    /// with the site forces of `force_field` (as in
    /// [`MoleculeStore::compute_site_forces`]). Updates the cores, bonds,
    /// velocities, forces and multipliers.
    ///
    /// # Panics
    ///
    /// Without the forces of the current positions (a first
    /// [`MoleculeStore::compute_site_forces`]), and when a molecule turns
    /// by about 90 degrees or more in one step.
    pub fn rattle_step<F>(&mut self, dt: f64, force_field: &mut F) -> RattleStep
    where
        F: FnMut(&MoleculeStore, &mut SiteForces) -> f64,
    {
        self.try_rattle_step(dt, force_field).unwrap_or_else(|i| {
            panic!(
                "Error TimeStep !!! Molecule {i} turns too far in {dt} fs: the bond constraint has no solution"
            )
        })
    }

    /// [`MoleculeStore::rattle_step`] that reports a molecule turning too
    /// far instead of panicking (a hybrid Monte Carlo trial rejects then).
    ///
    /// # Errors
    ///
    /// `Err(i)` for the first molecule `i` whose position constraint has
    /// no root; the store is left part-way through the step, so the
    /// caller puts back a saved state.
    ///
    /// # Panics
    ///
    /// Without the forces of the current positions.
    pub fn try_rattle_step<F>(&mut self, dt: f64, force_field: &mut F) -> Result<RattleStep, usize>
    where
        F: FnMut(&MoleculeStore, &mut SiteForces) -> f64,
    {
        assert_eq!(
            self.forces.core.len(),
            self.len(),
            "the time step needs the forces of the current positions"
        );
        self.half_kick(dt);
        let max_core_drift = self.drift_with_position_constraint(dt)?;
        let potential_energy = self.compute_site_forces(force_field);
        self.half_kick(dt);
        self.constrain_velocities(dt);
        Ok(RattleStep {
            potential_energy,
            max_core_drift,
        })
    }

    /// The constraint virial tensor in Kelvin of the stored state, `-sum
    /// lambda d ⊗ d` with the multipliers of the continuous dynamics
    /// ([`MoleculeStore::continuous_multiplier`]); its trace is the
    /// scalar virial.
    ///
    /// # Panics
    ///
    /// Without the forces of the current positions.
    pub fn constraint_virial(&self) -> [[f64; 3]; 3] {
        assert_eq!(
            self.forces.core.len(),
            self.len(),
            "the constraint virial needs the forces of the current positions"
        );
        let mut virial = [[0.0; 3]; 3];
        for (i, d) in self.bonds.iter().enumerate() {
            let lambda = self.continuous_multiplier(i);
            for (row, &x) in virial.iter_mut().zip(d) {
                *row = add_scaled(*row, -lambda * x, *d);
            }
        }
        virial
    }

    /// The multiplier in Kelvin/Angstrom^2 of the bond constraint of
    /// molecule `i` in the continuous dynamics of the stored state,
    /// `lambda |d|^2 = m_red |u|^2 + d . (m_c f_p - m_p f_c) / m` (`u =
    /// v_p - v_c`, see the module documentation), with the forces of
    /// the last force pass.
    pub fn continuous_multiplier(&self, i: usize) -> f64 {
        let model = self.model(i);
        let d = self.bonds[i];
        let relative = add_scaled(self.patch_velocities[i], -1.0, self.core_velocities[i]);
        let rotation = model.reduced_mass() * norm2(relative) * units::AMU_A2_PER_FS2_IN_K;
        let forces = add_scaled(
            self.forces.patch[i].map(|f| f * model.core_mass / model.mass()),
            -model.patch_mass / model.mass(),
            self.forces.core[i],
        );
        (rotation + dot(d, forces)) / norm2(d)
    }

    /// The multipliers in Kelvin/Angstrom^2 of the position constraint
    /// of the last step, at the time level of its start.
    pub fn lambda_position(&self) -> &[f64] {
        &self.lambda_position
    }

    /// The multipliers in Kelvin/Angstrom^2 of the velocity constraint
    /// of the last step, at the time level of its end.
    pub fn lambda_velocity(&self) -> &[f64] {
        &self.lambda_velocity
    }

    /// Steps 1 and 5: `v += dt/2 f / m` on every site.
    fn half_kick(&mut self, dt: f64) {
        let h = 0.5 * dt;
        for i in 0..self.len() {
            let c = &self.constants[self.species[i] as usize];
            self.core_velocities[i] = add_scaled(
                self.core_velocities[i],
                h * c.core_acceleration,
                self.forces.core[i],
            );
            self.patch_velocities[i] = add_scaled(
                self.patch_velocities[i],
                h * c.patch_acceleration,
                self.forces.patch[i],
            );
        }
    }

    /// Steps 2 and 3: the drift with the position constraint solved in
    /// closed form; the cores drift on the lattice, wrapped with the
    /// crossings in their images. Returns the largest per-axis core
    /// drift, also added up for the force pass that follows
    /// ([`MoleculeStore::core_drift_since_forces`]), or `Err(i)` when
    /// the constraint of molecule `i` has no root (the molecules before
    /// it drifted, those after it did not).
    fn drift_with_position_constraint(&mut self, dt: f64) -> Result<f64, usize> {
        let inv_dt = 1.0 / dt;
        let inv_length = self.length.map(|l| 1.0 / l);
        let inv_spacing = self.spacing.map(|s| 1.0 / s);
        let mut max_drift = 0.0_f64;
        for i in 0..self.len() {
            let c = self.constants[self.species[i] as usize];
            let d = self.bonds[i];
            let relative = add_scaled(self.patch_velocities[i], -1.0, self.core_velocities[i]);
            let free = add_scaled(d, dt, relative);
            let s = position_constraint_shift(d, free, c.bond_length2).ok_or(i)?;
            self.bonds[i] = add_scaled(free, -s, d);
            self.core_velocities[i] =
                add_scaled(self.core_velocities[i], s * c.core_share * inv_dt, d);
            self.patch_velocities[i] =
                add_scaled(self.patch_velocities[i], -s * c.patch_share * inv_dt, d);
            self.lambda_position[i] = 2.0 * s * c.reduced_mass_kelvin * inv_dt * inv_dt;
            for k in 0..3 {
                let dx = self.core_velocities[i][k] * dt;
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
        Ok(max_drift)
    }

    /// Step 6: every relative velocity made perpendicular to its bond.
    fn constrain_velocities(&mut self, dt: f64) {
        for i in 0..self.len() {
            let k = self.project_velocities(i);
            let c = &self.constants[self.species[i] as usize];
            self.lambda_velocity[i] = 2.0 * k * c.reduced_mass_kelvin / dt;
        }
    }

    /// Remove the bond component of the relative site velocity of
    /// molecule `i` by the mass-weighted projection of step 6 (the COM
    /// velocity stays); returns its `k`.
    pub(super) fn project_velocities(&mut self, i: usize) -> f64 {
        let c = &self.constants[self.species[i] as usize];
        let d = self.bonds[i];
        let relative = add_scaled(self.patch_velocities[i], -1.0, self.core_velocities[i]);
        let k = dot(d, relative) / norm2(d);
        self.core_velocities[i] = add_scaled(self.core_velocities[i], k * c.core_share, d);
        self.patch_velocities[i] = add_scaled(self.patch_velocities[i], -k * c.patch_share, d);
        k
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::molecule_testing::{
        BOX, SoftSites, angular_momentum, bond_residuals, lattice_gas, no2,
    };

    /// A single NO2 molecule turning at `omega` rad/fs about the z axis
    /// (its bond along x) while its COM moves at `drift` Angstrom/fs.
    fn rotor(omega: f64, drift: [f64; 3]) -> MoleculeStore {
        let model = no2();
        let a = model.bond_length;
        let mut store = MoleculeStore::new([BOX; 3], vec![model]);
        store.push([2.0, 3.0, 4.0], [a, 0.0, 0.0], 0);
        // About the COM the core sits at -(m_p/m) a, the patch at
        // +(m_c/m) a along x; omega x (x, 0, 0) = (0, omega x, 0).
        let (core_arm, patch_arm) = (
            -a * model.patch_mass / model.mass(),
            a * model.core_mass / model.mass(),
        );
        store.set_velocities(
            0,
            add_scaled(drift, omega * core_arm, [0.0, 1.0, 0.0]),
            add_scaled(drift, omega * patch_arm, [0.0, 1.0, 0.0]),
        );
        store
    }

    /// No forces at all.
    fn free(_: &MoleculeStore, _: &mut SiteForces) -> f64 {
        0.0
    }

    /// The angular velocity of a thermal NO2 rotor at 300 K,
    /// `sqrt(kB T / I)`, in rad/fs.
    fn thermal_omega() -> f64 {
        (300.0 / (no2().moment_of_inertia() * crate::units::AMU_A2_PER_FS2_IN_K)).sqrt()
    }

    #[test]
    fn a_free_molecule_keeps_its_bond_energy_and_angular_momentum() {
        // 1e5 steps of 1 fs, about 60 turns, while the COM crosses the
        // box some 50 times.
        let drift = [0.01, -0.004, 0.002];
        let mut store = rotor(thermal_omega(), drift);
        store.compute_site_forces(&mut free);
        let a = no2().bond_length;
        let kinetic = store.kinetic_energy();
        let spin = angular_momentum(&store);
        let com0 = store.centre_of_mass_unwrapped(0);
        let steps: u32 = 100_000;
        for _ in 0..steps {
            store.rattle_step(1.0, &mut free);
            assert!((norm2(store.bonds()[0]).sqrt() - a).abs() < 1e-12);
        }
        assert!((store.kinetic_energy() - kinetic).abs() < 1e-12 * kinetic);
        for (l, l0) in angular_momentum(&store).iter().zip(spin) {
            assert!((l - l0).abs() < 1e-12 * norm2(spin).sqrt(), "{l} vs {l0}");
        }
        let com = store.centre_of_mass_unwrapped(0);
        for k in 0..3 {
            let expect = com0[k] + f64::from(steps) * drift[k];
            assert!((com[k] - expect).abs() < 1e-9, "COM {com:?}");
        }
        assert!(store.images[0][0] >= 40, "images {:?}", store.images[0]);
    }

    #[test]
    fn a_free_molecule_turns_with_the_analytic_period() {
        // A free rotor turns by exactly asin(omega dt) per RATTLE step,
        // so its period is 2 pi dt / asin(omega dt): the analytic 2 pi /
        // omega up to the second-order error (omega dt)^2 / 6.
        let (omega, dt) = (thermal_omega(), 2.0);
        let mut store = rotor(omega, [0.0; 3]);
        store.compute_site_forces(&mut free);
        let mut turned = 0.0;
        let steps: u32 = 20_000;
        for _ in 0..steps {
            let before = store.bonds()[0];
            store.rattle_step(dt, &mut free);
            let after = store.bonds()[0];
            let cross = before[0] * after[1] - before[1] * after[0];
            turned += cross.atan2(dot(before, after));
        }
        let per_step = turned / f64::from(steps);
        assert!((per_step - (omega * dt).asin()).abs() < 1e-14, "{per_step}");
        let period = 2.0 * std::f64::consts::PI * dt / per_step;
        let analytic = 2.0 * std::f64::consts::PI / omega;
        let second_order = (omega * dt).powi(2) / 6.0;
        assert!(((analytic / period - 1.0) - second_order).abs() < 1e-3 * second_order);
    }

    #[test]
    fn the_multipliers_of_a_free_rotor_are_its_centripetal_force() {
        // The multipliers of the step are m_red omega^2 (Kelvin/Angstrom^2)
        // to O(dt^2); the constraint virial of the stored state, that of
        // the continuous dynamics, is -I omega^2 = -2 Ekin(rotation) to
        // rounding.
        let omega = thermal_omega();
        let mut store = rotor(omega, [0.0; 3]);
        store.compute_site_forces(&mut free);
        store.rattle_step(0.5, &mut free);
        let model = no2();
        let centripetal = model.reduced_mass() * omega * omega * crate::units::AMU_A2_PER_FS2_IN_K;
        for lambda in [store.lambda_position()[0], store.lambda_velocity()[0]] {
            assert!(
                (lambda / centripetal - 1.0).abs() < 1e-5,
                "{lambda} vs {centripetal}"
            );
        }
        let virial = store.constraint_virial();
        let trace = virial[0][0] + virial[1][1] + virial[2][2];
        let rotation = store.rotational_kinetic_energy();
        assert!(
            (trace + 2.0 * rotation).abs() < 1e-14 * rotation,
            "{trace} vs {rotation}"
        );
    }

    #[test]
    fn both_constraints_hold_to_rounding_after_every_step() {
        let soft = SoftSites::default();
        let mut store = lattice_gas(3, 300.0, 5);
        store.compute_site_forces(&mut soft.force_field());
        for _ in 0..2000 {
            store.rattle_step(2.0, &mut soft.force_field());
            let (position, velocity) = bond_residuals(&store);
            assert!(position < 1e-14, "|d|^2 - a^2 = {position}");
            assert!(velocity < 1e-17, "d . (v_p - v_c) = {velocity}");
        }
    }

    #[test]
    fn site_forces_conserve_the_total_momentum() {
        let soft = SoftSites::default();
        let mut store = lattice_gas(3, 300.0, 6);
        // A total momentum that is not zero, so the check is relative.
        for i in 0..store.len() {
            let (vc, vp) = (store.core_velocity(i), store.patch_velocity(i));
            store.set_velocities(
                i,
                add_scaled(vc, 1.0, [1e-3; 3]),
                add_scaled(vp, 1.0, [1e-3; 3]),
            );
        }
        let p0 = store.total_momentum();
        store.compute_site_forces(&mut soft.force_field());
        for _ in 0..2000 {
            store.rattle_step(2.0, &mut soft.force_field());
        }
        for (p, p0) in store.total_momentum().iter().zip(p0) {
            assert!((p - p0).abs() < 1e-13 * p0.abs(), "{p} vs {p0}");
        }
    }

    /// The error of the total energy, `E(t) - E(0)` in Kelvin, after
    /// every step of `dt` fs for `time` fs of the soft-site gas of
    /// [`lattice_gas`] at 300 K, and its kinetic energy at the start.
    fn energy_errors(dt: f64, time: f64) -> (Vec<f64>, f64) {
        let soft = SoftSites::default();
        let mut store = lattice_gas(3, 300.0, 8);
        let kinetic = store.kinetic_energy();
        let e0 = store.compute_site_forces(&mut soft.force_field()) + kinetic;
        let errors = (0..(time / dt).round() as usize)
            .map(|_| {
                let potential = store
                    .rattle_step(dt, &mut soft.force_field())
                    .potential_energy;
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
        // 20 ps of 1 fs: the energy error stays bounded (a few 1e-6 of
        // the kinetic energy, as in the first picosecond), and the mean
        // error of the last 2 ps sits where that of the first 2 ps did.
        let (errors, kinetic) = energy_errors(1.0, 20_000.0);
        let block = errors.len() / 10;
        let drift = mean(&errors[errors.len() - block..]) - mean(&errors[..block]);
        assert!(
            largest(&errors) < 5e-6 * kinetic,
            "largest error {}",
            largest(&errors)
        );
        assert!(
            drift.abs() < 1e-6 * kinetic,
            "drift {drift} K of {kinetic} K"
        );
    }

    #[test]
    fn reversed_velocities_retrace_the_trajectory() {
        let soft = SoftSites::default();
        let mut store = lattice_gas(3, 300.0, 9);
        let start: Vec<([f64; 3], [f64; 3])> = (0..store.len())
            .map(|i| (store.core_unwrapped(i), store.bonds()[i]))
            .collect();
        store.compute_site_forces(&mut soft.force_field());
        for _ in 0..500 {
            store.rattle_step(2.0, &mut soft.force_field());
        }
        store.scale_velocities(-1.0);
        for _ in 0..500 {
            store.rattle_step(2.0, &mut soft.force_field());
        }
        for (i, (core, bond)) in start.iter().enumerate() {
            let (r, d) = (store.core_unwrapped(i), store.bonds()[i]);
            for k in 0..3 {
                assert!(
                    (r[k] - core[k]).abs() < 1e-10,
                    "core {i}: {r:?} vs {core:?}"
                );
                assert!(
                    (d[k] - bond[k]).abs() < 1e-10,
                    "bond {i}: {d:?} vs {bond:?}"
                );
            }
        }
    }
}
