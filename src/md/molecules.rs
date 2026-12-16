//! Patchy monomers for molecular dynamics, the molecules of the PatchyLJ
//! model (`crate::potentials::patchy_lj`): one Lennard-Jones bead of mass
//! `m` with a unit orientation vector `n`, the direction of its one patch.
//! The patch is no site of its own: the pair energy depends on the
//! centre distance and the two patch angles only.
//!
//! The configuration of a monomer is its centre and its orientation `n`
//! on the unit sphere: five coordinates, the mechanics of a linear rotor
//! with the moment of inertia `I` about every axis perpendicular to `n`.
//! The angular velocity `w = n x dn/dt` is perpendicular to `n`, and the
//! rotational kinetic energy is `I |dn/dt|^2 / 2 = I |w|^2 / 2`. A spin
//! about the patch axis is no part of the model: the potential cannot
//! turn the patch about itself, so such a spin would be a constant of
//! the motion that never exchanges energy with the rest, and a global
//! thermostat could never bring it to temperature.
//!
//! [`MoleculeStore`] keeps one array per property, as `ParticleStore`
//! does for the point particles, which it leaves alone: the centre on the
//! fixed-point lattice of the box with its image counts (the convention
//! of the point particles; called the *core* throughout, so bond
//! criteria, neighbor lists and cells refer to the centres), the
//! orientation `n`, the centre (COM) velocity `V`, the angular velocity
//! `w` (rad/fs, kept perpendicular to `n`), and the force on the centre
//! and the generalized force on the orientation of the last force pass.
//!
//! **The core-and-dummy form** ([`MonomerModel::core_and_dummy`], input
//! `Monomer.Sites = CoreAndDummy`): the Lennard-Jones centre is site `A`
//! of two point masses `m / 2`, the dummy site `B = A + l n` marks the
//! patch, so the centre of mass is `X = A + h n` with `h = l / 2`
//! ([`MonomerModel::core_offset`]) and `I = m l^2 / 4`. The store still
//! keeps the core `A` (the potential, the lists and the bond criteria
//! refer to it) with `n`, while `V` and `w` are the velocity of the
//! centre of mass and the angular velocity about it. The mechanics runs
//! on `(X, n)`: the force on `X` is the force `F` on the core, and at a
//! fixed `X` a turn `dn` moves the core by `-h dn`, so the generalized
//! force on the orientation is `t - h F` and the torque about the centre
//! of mass `n x (t - h F)` ([`MoleculeStore::torque`]). The time step
//! moves the core by `dt V - h (n_new - n_old)`. The kinetic energy keeps
//! its form, the momenta are those of the centres of mass
//! ([`MoleculeStore::total_angular_momentum`]), and the virial and the
//! heat current refer to the centres of mass (`patchy_forces.rs`,
//! `heat_current.rs`). The equilibrium does not depend on `h`.
//!
//! The kinetic energy `sum m |V|^2 / 2 + I |w|^2 / 2` and its `5 N - 3`
//! degrees of freedom are in `kinetic.rs`, the time step in
//! `integrator.rs`, the SVR thermostat in `nvt_svr.rs`.

use crate::random::{standard_normal, uniform};
use crate::system::{
    Fixed, dot, drift_lattice, fixed_displacement, fixed_distance2, from_lattice, lattice_spacing,
    norm2, to_lattice, unwrap_position,
};
use crate::units;
use rand::RngExt;

/// The draws of a core [`MoleculeStore::insert_random_apart`] makes
/// before it gives up.
pub const PLACEMENT_ATTEMPTS: usize = 10_000;

/// The moment of inertia of a uniform sphere of diameter `d` in units of
/// `m d^2`: `(2/5) m (d/2)^2 = m d^2 / 10`.
pub const SPHERE_INERTIA: f64 = 0.1;

/// The mass and the moment of inertia of one species of patchy monomer,
/// and where its Lennard-Jones centre lies.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MonomerModel {
    /// The mass `m` in amu.
    pub mass: f64,
    /// The moment of inertia `I` in amu Angstrom^2 about every axis
    /// through the centre of mass perpendicular to the patch axis.
    pub moment_of_inertia: f64,
    /// The distance `h` in Angstrom from the centre of mass to the
    /// Lennard-Jones centre, which lies at `COM - h n`: 0 for a monomer
    /// whose centre is its centre of mass (the sphere, the symmetric two
    /// sites), `l / 2` for the core-and-dummy form (site `A` the centre,
    /// site `B` at `A + l n`, both of mass `m / 2`).
    pub core_offset: f64,
}

impl MonomerModel {
    /// The monomer of mass `mass` amu and moment of inertia
    /// `moment_of_inertia` amu Angstrom^2.
    pub fn new(mass: f64, moment_of_inertia: f64) -> MonomerModel {
        MonomerModel {
            mass,
            moment_of_inertia,
            core_offset: 0.0,
        }
    }

    /// A uniform sphere of mass `mass` amu and diameter `diameter`
    /// Angstrom: `I = m d^2 / 10`.
    pub fn sphere(mass: f64, diameter: f64) -> MonomerModel {
        MonomerModel::new(mass, SPHERE_INERTIA * mass * diameter * diameter)
    }

    /// Two point masses `mass / 2` a distance `site_distance` Angstrom
    /// apart, at `c -+ (l / 2) n` about the centre: `I = m l^2 / 4`.
    pub fn two_site(mass: f64, site_distance: f64) -> MonomerModel {
        MonomerModel::new(mass, 0.25 * mass * site_distance * site_distance)
    }

    /// Two point masses `mass / 2`, the Lennard-Jones centre `A` and a
    /// dummy site `B = A + l n` that marks the patch, `l = site_distance`
    /// Angstrom: `I = m l^2 / 4` about the centre of mass `A + (l / 2) n`.
    pub fn core_and_dummy(mass: f64, site_distance: f64) -> MonomerModel {
        MonomerModel::two_site(mass, site_distance).with_core_on_a_site()
    }

    /// This monomer with its Lennard-Jones centre on one of its two
    /// sites (`A`) instead of at their centre of mass: `core_offset = l /
    /// 2` with `l` = [`MonomerModel::site_distance`].
    #[must_use]
    pub fn with_core_on_a_site(self) -> MonomerModel {
        MonomerModel {
            core_offset: 0.5 * self.site_distance(),
            ..self
        }
    }

    /// The distance `l = 2 (I / m)^(1/2)` in Angstrom of the two point
    /// masses `m / 2` with the moment of inertia of this monomer: the
    /// constraint length of the two-site (LINCS) integrator.
    pub fn site_distance(&self) -> f64 {
        2.0 * (self.moment_of_inertia / self.mass).sqrt()
    }
}

/// The constants of a [`MonomerModel`] the time step uses, computed once.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct StepConstants {
    /// The acceleration in Angstrom/fs^2 of the centre per Kelvin/Angstrom
    /// of force, `1 / m` in these units.
    pub(super) acceleration: f64,
    /// The angular acceleration in rad/fs^2 per Kelvin of torque, `1 / I`
    /// in these units.
    pub(super) angular_acceleration: f64,
    /// The distance `l` of the two point masses of the two-site
    /// integrator in Angstrom ([`MonomerModel::site_distance`]).
    pub(super) site_distance: f64,
    /// [`MonomerModel::core_offset`] in Angstrom.
    pub(super) core_offset: f64,
}

impl StepConstants {
    fn of(model: &MonomerModel) -> StepConstants {
        StepConstants {
            acceleration: units::acceleration(1.0, model.mass),
            angular_acceleration: units::acceleration(1.0, model.moment_of_inertia),
            site_distance: model.site_distance(),
            core_offset: model.core_offset,
        }
    }
}

/// How the time step moves the orientations (`integrator.rs`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum RigidBody {
    /// The linear rotor: the orientation turns about the angular velocity
    /// by Rodrigues' rotation, exact for the free rotor.
    #[default]
    Rotor,
    /// Two point masses `m / 2` at `c -+ (l / 2) n` held at the distance
    /// `l` by LINCS (with `iterations` corrections for the rotational
    /// lengthening) and a velocity projection: velocity Verlet of the two
    /// sites with the constraint.
    Lincs {
        /// The corrections for the rotational lengthening after the
        /// projection (LINCS `nIter`); one is exact for the single
        /// constraint of a monomer.
        iterations: u32,
    },
}

/// The forces of a force pass, one per molecule (see
/// [`MoleculeStore::compute_forces`]): the force on the centre in
/// Kelvin/Angstrom and the generalized force `t = -dU/dn` on the
/// orientation in Kelvin, whose torque is `n x t`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct MonomerForces {
    /// The force on the centre of every molecule.
    pub centre: Vec<[f64; 3]>,
    /// The generalized force `-dU/dn` on the orientation of every
    /// molecule (its part along `n` does nothing).
    pub orientation: Vec<[f64; 3]>,
}

impl MonomerForces {
    /// Zero forces for `len` molecules, keeping the capacity.
    pub(super) fn reset(&mut self, len: usize) {
        for forces in [&mut self.centre, &mut self.orientation] {
            forces.clear();
            forces.resize(len, [0.0; 3]);
        }
    }
}

/// The patchy monomers of a box, one array per property (all of one
/// length, except the forces), with the box edges their cores are
/// fractions of.
#[derive(Debug, Clone, PartialEq)]
pub struct MoleculeStore {
    /// The model of every species (index: the species).
    models: Vec<MonomerModel>,
    /// The constants of the time step of every species.
    pub(super) constants: Vec<StepConstants>,
    /// The species of every molecule.
    pub(super) species: Vec<u32>,
    /// The centres (cores) as lattice points (see [`Fixed`]).
    pub(super) cores: Vec<[Fixed; 3]>,
    /// The box crossings of the centres.
    pub(super) images: Vec<[isize; 3]>,
    /// The unit orientations `n` (the patch directions).
    pub(super) orientations: Vec<[f64; 3]>,
    /// The centre (COM) velocities in Angstrom/fs.
    pub(super) velocities: Vec<[f64; 3]>,
    /// The angular velocities in rad/fs.
    pub(super) angular_velocities: Vec<[f64; 3]>,
    /// The forces of the last force pass; empty before it and after an
    /// insertion.
    pub(super) forces: MonomerForces,
    /// The integrator of the orientations.
    pub(super) rigid_body: RigidBody,
    /// The two-site integrator: the relative velocity `v+ - v-` of the
    /// two sites at the half step, between the drift and the second kick.
    pub(super) relative_velocities: Vec<[f64; 3]>,
    /// The two-site integrator: the largest relative deviation
    /// `| |d| - l | / l` of a site distance after LINCS in the last step,
    /// before the orientation is renormalized.
    pub(super) constraint_residual: f64,
    /// The sum of the largest per-axis drifts of a core in the time
    /// steps since the last force pass in Angstrom: the force pass reads
    /// it to tell whether its neighbor list of the cores is still fresh,
    /// and resets it.
    pub(super) core_drift: f64,
    /// The box edges in Angstrom, the lattice spacing and the largest
    /// coordinate below each edge.
    pub(super) length: [f64; 3],
    pub(super) spacing: [f64; 3],
    top: [f64; 3],
}

/// `y + alpha x`.
#[inline]
pub(super) fn add_scaled(y: [f64; 3], alpha: f64, x: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|k| y[k] + alpha * x[k])
}

/// `w` less its part along the unit vector `n`: `w - (w . n) n`.
pub fn perpendicular(w: [f64; 3], n: [f64; 3]) -> [f64; 3] {
    add_scaled(w, -dot(w, n), n)
}

/// The cross product `a x b`.
#[inline]
pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `x / |x|`.
#[inline]
pub fn unit(x: [f64; 3]) -> [f64; 3] {
    let inv = 1.0 / norm2(x).sqrt();
    x.map(|v| v * inv)
}

/// A direction drawn uniformly on the unit sphere: `cos(theta)` uniform
/// in (-1, 1) and `phi` in (0, 2 pi), two draws.
pub fn random_orientation<R: RngExt + ?Sized>(rng: &mut R) -> [f64; 3] {
    let z = 2.0 * uniform(rng) - 1.0;
    let phi = 2.0 * std::f64::consts::PI * uniform(rng);
    let s = (1.0 - z * z).sqrt();
    [s * phi.cos(), s * phi.sin(), z]
}

impl MoleculeStore {
    /// An empty store for a box of edges `length` in Angstrom with the
    /// species `models`.
    pub fn new(length: [f64; 3], models: Vec<MonomerModel>) -> MoleculeStore {
        let constants = models.iter().map(StepConstants::of).collect();
        let spacing = lattice_spacing(length);
        MoleculeStore {
            models,
            constants,
            species: Vec::new(),
            cores: Vec::new(),
            images: Vec::new(),
            orientations: Vec::new(),
            velocities: Vec::new(),
            angular_velocities: Vec::new(),
            forces: MonomerForces::default(),
            rigid_body: RigidBody::default(),
            relative_velocities: Vec::new(),
            constraint_residual: 0.0,
            core_drift: 0.0,
            length,
            spacing,
            top: length.map(f64::next_down),
        }
    }

    /// Append a molecule of `species` at rest, its centre at `core`
    /// (wrapped into the box, the crossings in its images) and its
    /// orientation along `orientation` (normalized). Drops the forces, as
    /// `ParticleStore::push` does.
    ///
    /// # Panics
    ///
    /// For a species without a model.
    pub fn push(&mut self, core: [f64; 3], orientation: [f64; 3], species: usize) {
        assert!(species < self.models.len(), "no model for {species}");
        let mut q = [0; 3];
        let mut image = [0; 3];
        for k in 0..3 {
            (q[k], image[k]) = to_lattice(core[k], self.length[k]);
        }
        self.species.push(species as u32);
        self.cores.push(q);
        self.images.push(image);
        self.orientations.push(unit(orientation));
        self.velocities.push([0.0; 3]);
        self.angular_velocities.push([0.0; 3]);
        self.forces = MonomerForces::default();
    }

    /// Append `count` molecules of `species` at rest, the cores uniform
    /// in the box (three draws) and the orientations uniform on the
    /// sphere (two draws); no overlap is removed.
    pub fn insert_random<R: RngExt + ?Sized>(&mut self, count: usize, species: usize, rng: &mut R) {
        for _ in 0..count {
            let core = self.length.map(|l| uniform(rng) * l);
            let n = random_orientation(rng);
            self.push(core, n, species);
        }
    }

    /// [`MoleculeStore::insert_random`] without overlaps: a core drawn
    /// closer than `min_distance` (minimum image) to a core already in
    /// the box is drawn again, at most [`PLACEMENT_ATTEMPTS`] times per
    /// molecule, before its orientation is drawn.
    ///
    /// # Errors
    ///
    /// `Error Overlap !!! ...` when a molecule finds no place: the box is
    /// too full for `min_distance`.
    pub fn insert_random_apart<R: RngExt + ?Sized>(
        &mut self,
        count: usize,
        species: usize,
        min_distance: f64,
        rng: &mut R,
    ) -> Result<(), String> {
        let min_distance2 = min_distance * min_distance;
        for placed in 0..count {
            let core = (0..PLACEMENT_ATTEMPTS)
                .map(|_| self.length.map(|l| uniform(rng) * l))
                .find(|&core| {
                    let q = std::array::from_fn(|k| to_lattice(core[k], self.length[k]).0);
                    self.cores
                        .iter()
                        .all(|&other| fixed_distance2(q, other, self.spacing) >= min_distance2)
                })
                .ok_or_else(|| {
                    format!(
                        "Error Overlap !!! No place for molecule {} of {count} at least {min_distance} A from every other core in {PLACEMENT_ATTEMPTS} draws: the box is too full",
                        placed + 1
                    )
                })?;
            let n = random_orientation(rng);
            self.push(core, n, species);
        }
        Ok(())
    }

    /// The sum of the largest per-axis drifts of a core in the time
    /// steps since the last force pass in Angstrom (0 right after one):
    /// a bound of the per-axis displacement of every core since then.
    pub fn core_drift_since_forces(&self) -> f64 {
        self.core_drift
    }

    /// The number of molecules.
    pub fn len(&self) -> usize {
        self.cores.len()
    }

    /// Whether the store holds no molecule.
    pub fn is_empty(&self) -> bool {
        self.cores.is_empty()
    }

    /// The box edges in Angstrom.
    pub fn length(&self) -> [f64; 3] {
        self.length
    }

    /// The lattice spacing per axis in Angstrom (the Cartesian core is
    /// `q * spacing`).
    pub fn spacing(&self) -> [f64; 3] {
        self.spacing
    }

    /// The model of molecule `i`.
    pub fn model(&self, i: usize) -> &MonomerModel {
        &self.models[self.species[i] as usize]
    }

    /// The species of molecule `i`.
    pub fn species(&self, i: usize) -> usize {
        self.species[i] as usize
    }

    /// The cores as lattice points, one per molecule.
    pub fn cores(&self) -> &[[Fixed; 3]] {
        &self.cores
    }

    /// The unit orientations `n`, one per molecule.
    pub fn orientations(&self) -> &[[f64; 3]] {
        &self.orientations
    }

    /// The orientation `n` of molecule `i`.
    pub fn orientation(&self, i: usize) -> [f64; 3] {
        self.orientations[i]
    }

    /// The core of molecule `i` in Angstrom, inside the box `[0, L)`.
    pub fn core_position(&self, i: usize) -> [f64; 3] {
        std::array::from_fn(|k| from_lattice(self.cores[i][k], self.spacing[k], self.top[k]))
    }

    /// The unwrapped core of molecule `i`.
    pub fn core_unwrapped(&self, i: usize) -> [f64; 3] {
        unwrap_position(self.core_position(i), self.images[i], self.length)
    }

    /// The box crossings of the core of molecule `i`.
    pub fn core_image(&self, i: usize) -> [isize; 3] {
        self.images[i]
    }

    /// Set the box crossings of the core of molecule `i` (a restart
    /// continues those of the run that wrote it).
    pub fn set_core_image(&mut self, i: usize, image: [isize; 3]) {
        self.images[i] = image;
    }

    /// The unwrapped COM of molecule `i`: its centre, or `core_offset`
    /// further along the patch for the core-and-dummy form.
    pub fn centre_of_mass_unwrapped(&self, i: usize) -> [f64; 3] {
        add_scaled(
            self.core_unwrapped(i),
            self.core_offset(i),
            self.orientations[i],
        )
    }

    /// [`MonomerModel::core_offset`] of molecule `i` in Angstrom.
    pub fn core_offset(&self, i: usize) -> f64 {
        self.constants[self.species[i] as usize].core_offset
    }

    /// The generalized force on the orientation at a fixed centre of mass,
    /// `t - h F` of the last force pass (`t = -dU/dn` at a fixed
    /// Lennard-Jones centre, `F` the force on it, `h` the core offset):
    /// its torque `n x (t - h F)` is the torque about the centre of mass.
    pub(super) fn orientation_force(&self, i: usize) -> [f64; 3] {
        add_scaled(
            self.forces.orientation[i],
            -self.core_offset(i),
            self.forces.centre[i],
        )
    }

    /// The minimum-image centre-centre displacement `c_i - c_j`.
    pub fn core_displacement(&self, i: usize, j: usize) -> [f64; 3] {
        fixed_displacement(self.cores[i], self.cores[j], self.spacing)
    }

    /// The lattice point of the Cartesian position `position` wrapped
    /// into the box: where a Monte Carlo jump puts a core.
    pub fn lattice_point(&self, position: [f64; 3]) -> [Fixed; 3] {
        std::array::from_fn(|k| to_lattice(position[k], self.length[k]).0)
    }

    /// The core of molecule `i` moved by `d` Angstrom per axis, wrapped
    /// by the integer overflow, and the box crossings of the move: a
    /// trial displacement. The lattice rounding is ties to even, so `-d`
    /// undoes `d` exactly and the proposal stays symmetric.
    pub fn displaced_core(&self, i: usize, d: [f64; 3]) -> ([Fixed; 3], [isize; 3]) {
        let mut core = self.cores[i];
        let mut crossings = [0; 3];
        for k in 0..3 {
            let l = self.length[k];
            drift_lattice(
                &mut core[k],
                &mut crossings[k],
                d[k],
                l,
                1.0 / l,
                1.0 / self.spacing[k],
            );
        }
        (core, crossings)
    }

    /// Put molecule `i` at the lattice point `core`, adding `crossings`
    /// to its image counts, with the orientation `orientation` (a unit
    /// vector): an accepted Monte Carlo move. The velocities are left
    /// alone (a molecular dynamics run after Monte Carlo draws new
    /// velocities); the forces are dropped, as by [`MoleculeStore::push`].
    pub fn move_molecule(
        &mut self,
        i: usize,
        core: [Fixed; 3],
        crossings: [isize; 3],
        orientation: [f64; 3],
    ) {
        self.cores[i] = core;
        for (image, k) in self.images[i].iter_mut().zip(crossings) {
            *image += k;
        }
        self.orientations[i] = orientation;
        self.angular_velocities[i] = perpendicular(self.angular_velocities[i], orientation);
        self.forces = MonomerForces::default();
    }

    /// The COM velocity `V` of molecule `i` in Angstrom/fs.
    pub fn centre_of_mass_velocity(&self, i: usize) -> [f64; 3] {
        self.velocities[i]
    }

    /// The angular velocity `w` of molecule `i` in rad/fs.
    pub fn angular_velocity(&self, i: usize) -> [f64; 3] {
        self.angular_velocities[i]
    }

    /// The rate `dn/dt = w x n` of the orientation of molecule `i` in
    /// 1/fs.
    pub fn orientation_rate(&self, i: usize) -> [f64; 3] {
        cross(self.angular_velocities[i], self.orientations[i])
    }

    /// Set the COM velocity `velocity` (Angstrom/fs) and the angular
    /// velocity `angular` (rad/fs) of molecule `i`; the part of
    /// `angular` along the orientation, a spin the model has not, is
    /// dropped.
    pub fn set_velocities(&mut self, i: usize, velocity: [f64; 3], angular: [f64; 3]) {
        self.velocities[i] = velocity;
        self.angular_velocities[i] = perpendicular(angular, self.orientations[i]);
    }

    /// Scale every centre velocity by `alpha` (a zero total momentum stays zero).
    pub fn scale_translation(&mut self, alpha: f64) {
        for v in &mut self.velocities {
            *v = v.map(|x| alpha * x);
        }
    }

    /// Scale every angular velocity by `alpha`.
    pub fn scale_rotation(&mut self, alpha: f64) {
        for w in &mut self.angular_velocities {
            *w = w.map(|x| alpha * x);
        }
    }

    /// Multiply every velocity and angular velocity by `alpha`.
    pub fn scale_velocities(&mut self, alpha: f64) {
        for v in self
            .velocities
            .iter_mut()
            .chain(&mut self.angular_velocities)
        {
            *v = v.map(|x| alpha * x);
        }
    }

    /// The total momentum in amu Angstrom/fs.
    pub fn total_momentum(&self) -> [f64; 3] {
        let mut momentum = [0.0; 3];
        for i in 0..self.len() {
            momentum = add_scaled(momentum, self.model(i).mass, self.velocities[i]);
        }
        momentum
    }

    /// The total angular momentum in amu Angstrom^2/fs about the COM of
    /// the box, from the unwrapped centres of mass: the orbital part `sum m
    /// (x - X) x (V - V_box)` plus the rotations `sum I w`. Conserved without
    /// periodic images in play (an isolated pair or cluster in a large
    /// box).
    pub fn total_angular_momentum(&self) -> [f64; 3] {
        let n = self.len();
        let (mut mass, mut x0) = (0.0, [0.0; 3]);
        for i in 0..n {
            let m = self.model(i).mass;
            mass += m;
            x0 = add_scaled(x0, m, self.centre_of_mass_unwrapped(i));
        }
        if mass <= 0.0 {
            return [0.0; 3];
        }
        let x0 = x0.map(|x| x / mass);
        let v0 = self.total_momentum().map(|p| p / mass);
        let mut l = [0.0; 3];
        for i in 0..n {
            let model = self.model(i);
            let r = add_scaled(self.centre_of_mass_unwrapped(i), -1.0, x0);
            let u = add_scaled(self.velocities[i], -1.0, v0);
            l = add_scaled(l, model.mass, cross(r, u));
            l = add_scaled(l, model.moment_of_inertia, self.angular_velocities[i]);
        }
        l
    }

    /// The forces of the last force pass (empty before it).
    pub fn forces(&self) -> &MonomerForces {
        &self.forces
    }

    /// The torque about the centre of mass on molecule `i` in Kelvin of
    /// the last force pass: `n x t`, and `n x (t - h F)` with the core
    /// offset `h` ([`MonomerModel::core_offset`]).
    pub fn torque(&self, i: usize) -> [f64; 3] {
        cross(self.orientations[i], self.orientation_force(i))
    }

    /// The initial velocities at `temperature` Kelvin: every COM velocity
    /// and angular velocity drawn from the Maxwell-Boltzmann distribution
    /// of its mass and moment of inertia, the total momentum removed, and
    /// the kinetic energy rescaled to `(5 N - 3) T / 2`, the temperature
    /// of [`MoleculeStore::kinetic_dof`].
    pub fn init_velocities<R: RngExt + ?Sized>(&mut self, temperature: f64, rng: &mut R) {
        self.draw_velocities(temperature, rng);
        let kinetic = self.kinetic_energy();
        if kinetic > 0.0 {
            let target = 0.5 * self.kinetic_dof() as f64 * temperature;
            self.scale_velocities((target / kinetic).sqrt());
        }
    }

    /// The velocities of [`MoleculeStore::init_velocities`] without the
    /// rescaling: every COM velocity and angular velocity Maxwell-Boltzmann
    /// at `temperature` Kelvin (per molecule `V` then `w`, x, y, z; `w`
    /// then projected perpendicular to `n`, which leaves the
    /// Maxwell-Boltzmann distribution of its two components in the
    /// plane), then the total momentum removed: Boltzmann on the `5 N -
    /// 3` degrees of freedom.
    pub fn draw_velocities<R: RngExt + ?Sized>(&mut self, temperature: f64, rng: &mut R) {
        for i in 0..self.len() {
            let model = *self.model(i);
            let width = units::thermal_velocity(temperature, model.mass);
            let turn = units::thermal_velocity(temperature, model.moment_of_inertia);
            self.velocities[i] = std::array::from_fn(|_| width * standard_normal(rng));
            let w = std::array::from_fn(|_| turn * standard_normal(rng));
            self.angular_velocities[i] = perpendicular(w, self.orientations[i]);
        }
        self.remove_momentum();
    }

    /// Subtract the COM velocity of the box from every centre.
    fn remove_momentum(&mut self) {
        let mass: f64 = (0..self.len()).map(|i| self.model(i).mass).sum();
        if mass > 0.0 {
            let drift = self.total_momentum().map(|p| p / mass);
            for v in &mut self.velocities {
                *v = add_scaled(*v, -1.0, drift);
            }
        }
    }

    /// The largest `| |n_i| - 1 |`: the rounding the orientations carry.
    pub fn orientation_residual(&self) -> f64 {
        self.orientations
            .iter()
            .map(|&n| (dot(n, n).sqrt() - 1.0).abs())
            .fold(0.0, f64::max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::molecule_testing::{BOX, monomer, random};

    #[test]
    fn the_model_monomer_is_a_uniform_sphere_of_diameter_sigma() {
        let model = monomer();
        assert!((model.mass - 46.0055).abs() < 1e-12);
        let sigma = 3.727;
        assert!((model.moment_of_inertia - 0.1 * 46.0055 * sigma * sigma).abs() < 1e-9);
    }

    #[test]
    fn push_wraps_the_centre_and_normalizes_the_orientation() {
        let mut store = MoleculeStore::new([BOX; 3], vec![MonomerModel::new(40.0, 10.0)]);
        // A centre outside the box wraps and counts the crossing.
        store.push([BOX + 1.0, 3.0, 5.0], [0.0, 0.0, -2.0], 0);
        assert_eq!(store.images[0], [1, 0, 0]);
        assert!((store.core_position(0)[0] - 1.0).abs() < 1e-12);
        assert!((store.core_unwrapped(0)[0] - (BOX + 1.0)).abs() < 1e-12);
        assert_eq!(store.orientation(0), [0.0, 0.0, -1.0]);
    }

    #[test]
    fn random_orientations_are_uniform_on_the_sphere() {
        let mut rng = random(7);
        let n: u32 = 200_000;
        let mut mean = [0.0; 3];
        let mut second = [0.0; 3];
        for _ in 0..n {
            let u = random_orientation(&mut rng);
            assert!((norm2(u) - 1.0).abs() < 1e-12);
            for k in 0..3 {
                mean[k] += u[k] / f64::from(n);
                second[k] += u[k] * u[k] / f64::from(n);
            }
        }
        for k in 0..3 {
            assert!(mean[k].abs() < 0.005, "mean {mean:?}");
            assert!((second[k] - 1.0 / 3.0).abs() < 0.005, "second {second:?}");
        }
    }

    #[test]
    fn initial_velocities_have_no_momentum_and_the_target_temperature() {
        let mut rng = random(11);
        let mut store = MoleculeStore::new([BOX; 3], vec![monomer()]);
        store.insert_random(100, 0, &mut rng);
        store.init_velocities(300.0, &mut rng);
        assert!((store.temperature() - 300.0).abs() < 1e-9);
        for p in store.total_momentum() {
            assert!(p.abs() < 1e-13, "momentum {p}");
        }
    }

    #[test]
    fn drawn_velocities_share_the_energy_over_translation_and_rotation() {
        // 3 translational and 3 rotational degrees of freedom per
        // monomer: the two temperatures agree within the sampling noise.
        let mut rng = random(12);
        let mut store = MoleculeStore::new([BOX; 3], vec![monomer()]);
        store.insert_random(20_000, 0, &mut rng);
        store.draw_velocities(300.0, &mut rng);
        let (trans, rot) = (
            store.translational_temperature(),
            store.rotational_temperature(),
        );
        assert!((trans / 300.0 - 1.0).abs() < 0.02, "{trans}");
        assert!((rot / 300.0 - 1.0).abs() < 0.02, "{rot}");
    }
}
