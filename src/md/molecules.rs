//! Two-site rigid linear molecules for molecular dynamics: a core at
//! `r_i` and a patch at `p_i = r_i + d_i`, held at the bond length
//! `a = |d_i|` by one constraint per molecule (the RATTLE time step of
//! `rattle.rs`). Both sites carry positive masses `m_c` and `m_p`, `m =
//! m_c + m_p`; the centre of mass (COM) is `(m_c r + m_p p) / m` and the
//! orientation `n_i = d_i / a`. Bond criteria and fitted geometries
//! refer to core-core distances ([`MoleculeStore::core_displacement`]),
//! not to the COM.
//!
//! [`MoleculeStore`] keeps one array per property, as `ParticleStore`
//! does for the point particles, which it leaves alone: the core on the
//! fixed-point lattice of the box with its image counts (the convention
//! of the point particles), the bond vector `d = p - r` as a plain
//! unwrapped vector (so the constraint never sees a periodic jump and a
//! patch needs no wrap of its own), the site velocities and forces, and
//! the constraint multipliers of the last time step.
//!
//! The kinetic energy and its `5 N - 3` degrees of freedom are in
//! `kinetic.rs`, the SVR thermostat in `nvt_svr.rs`.

use crate::random::{standard_normal, uniform};
use crate::system::{
    Fixed, drift_lattice, fixed_displacement, fixed_distance2, from_lattice, lattice_spacing,
    to_lattice, unwrap_position,
};
use crate::units;
use rand::RngExt;

/// The draws of a core [`MoleculeStore::insert_random_apart`] makes
/// before it gives up.
pub const PLACEMENT_ATTEMPTS: usize = 10_000;

/// The two sites of one species of rigid molecule.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SiteModel {
    /// The core mass `m_c` in amu.
    pub core_mass: f64,
    /// The patch mass `m_p` in amu.
    pub patch_mass: f64,
    /// The core-patch distance `a` in Angstrom.
    pub bond_length: f64,
}

impl SiteModel {
    /// The molecule of mass `mass` amu split equally over its sites: for
    /// a given total mass the equal split maximises the moment of
    /// inertia `m_c m_p a^2 / m`.
    pub fn equal_split(mass: f64, bond_length: f64) -> SiteModel {
        SiteModel {
            core_mass: 0.5 * mass,
            patch_mass: 0.5 * mass,
            bond_length,
        }
    }

    /// The molecular mass `m = m_c + m_p` in amu.
    pub fn mass(&self) -> f64 {
        self.core_mass + self.patch_mass
    }

    /// The reduced mass `m_c m_p / m` in amu.
    pub fn reduced_mass(&self) -> f64 {
        self.core_mass * self.patch_mass / self.mass()
    }

    /// The moment of inertia `m_c m_p a^2 / m` in amu Angstrom^2 about
    /// any axis through the COM perpendicular to the bond.
    pub fn moment_of_inertia(&self) -> f64 {
        self.reduced_mass() * self.bond_length * self.bond_length
    }
}

/// The constants of a [`SiteModel`] the time step uses, computed once.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct StepConstants {
    /// `a^2` in Angstrom^2.
    pub(super) bond_length2: f64,
    /// `m_p / m`: a constraint change `-s d` of the bond moves the core
    /// by `+core_share s d`...
    pub(super) core_share: f64,
    /// ...and the patch by `-patch_share s d` (`m_c / m`), so the COM
    /// stays.
    pub(super) patch_share: f64,
    /// The acceleration in Angstrom/fs^2 of the core per Kelvin/Angstrom
    /// of force, `1 / m_c` in these units.
    pub(super) core_acceleration: f64,
    /// The same for the patch.
    pub(super) patch_acceleration: f64,
    /// The reduced mass in Kelvin fs^2 / Angstrom^2: the multipliers in
    /// Kelvin/Angstrom^2 from the constraint displacements.
    pub(super) reduced_mass_kelvin: f64,
}

impl StepConstants {
    fn of(model: &SiteModel) -> StepConstants {
        let mass = model.mass();
        StepConstants {
            bond_length2: model.bond_length * model.bond_length,
            core_share: model.patch_mass / mass,
            patch_share: model.core_mass / mass,
            core_acceleration: units::acceleration(1.0, model.core_mass),
            patch_acceleration: units::acceleration(1.0, model.patch_mass),
            reduced_mass_kelvin: model.reduced_mass() * units::AMU_A2_PER_FS2_IN_K,
        }
    }
}

/// The forces on the sites in Kelvin/Angstrom, one per molecule and
/// site, as a force pass fills them (see
/// [`MoleculeStore::compute_site_forces`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SiteForces {
    /// The force on the core of every molecule.
    pub core: Vec<[f64; 3]>,
    /// The force on the patch of every molecule.
    pub patch: Vec<[f64; 3]>,
}

impl SiteForces {
    /// Zero forces for `len` molecules, keeping the capacity.
    pub(super) fn reset(&mut self, len: usize) {
        for forces in [&mut self.core, &mut self.patch] {
            forces.clear();
            forces.resize(len, [0.0; 3]);
        }
    }
}

/// The rigid molecules of a box, one array per property (all of one
/// length, except the forces), with the box edges their cores are
/// fractions of.
#[derive(Debug, Clone, PartialEq)]
pub struct MoleculeStore {
    /// The site model of every species (index: the species).
    models: Vec<SiteModel>,
    /// The constants of the time step of every species.
    pub(super) constants: Vec<StepConstants>,
    /// The species of every molecule.
    pub(super) species: Vec<u32>,
    /// The cores as lattice points (see [`Fixed`]).
    pub(super) cores: Vec<[Fixed; 3]>,
    /// The box crossings of the cores.
    pub(super) images: Vec<[isize; 3]>,
    /// The bond vectors `d = p - r` in Angstrom, unwrapped.
    pub(super) bonds: Vec<[f64; 3]>,
    /// The site velocities in Angstrom/fs.
    pub(super) core_velocities: Vec<[f64; 3]>,
    pub(super) patch_velocities: Vec<[f64; 3]>,
    /// The site forces of the last force pass; empty before it and
    /// after an insertion.
    pub(super) forces: SiteForces,
    /// The multipliers in Kelvin/Angstrom^2 of the position and the
    /// velocity constraint of the last time step (see `rattle.rs`).
    pub(super) lambda_position: Vec<f64>,
    pub(super) lambda_velocity: Vec<f64>,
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
    pub fn new(length: [f64; 3], models: Vec<SiteModel>) -> MoleculeStore {
        let constants = models.iter().map(StepConstants::of).collect();
        let spacing = lattice_spacing(length);
        MoleculeStore {
            models,
            constants,
            species: Vec::new(),
            cores: Vec::new(),
            images: Vec::new(),
            bonds: Vec::new(),
            core_velocities: Vec::new(),
            patch_velocities: Vec::new(),
            forces: SiteForces::default(),
            lambda_position: Vec::new(),
            lambda_velocity: Vec::new(),
            core_drift: 0.0,
            length,
            spacing,
            top: length.map(f64::next_down),
        }
    }

    /// Append a molecule of `species` at rest, its core at `core`
    /// (wrapped into the box, the crossings in its images) and its patch
    /// at `core + bond`; the bond vector is kept as given. Drops the
    /// forces, as `ParticleStore::push` does.
    ///
    /// # Panics
    ///
    /// For a species without a model.
    pub fn push(&mut self, core: [f64; 3], bond: [f64; 3], species: usize) {
        assert!(species < self.models.len(), "no site model for {species}");
        let mut q = [0; 3];
        let mut image = [0; 3];
        for k in 0..3 {
            (q[k], image[k]) = to_lattice(core[k], self.length[k]);
        }
        self.species.push(species as u32);
        self.cores.push(q);
        self.images.push(image);
        self.bonds.push(bond);
        self.core_velocities.push([0.0; 3]);
        self.patch_velocities.push([0.0; 3]);
        self.lambda_position.push(0.0);
        self.lambda_velocity.push(0.0);
        self.forces = SiteForces::default();
    }

    /// Append `count` molecules of `species` at rest, the cores uniform
    /// in the box (three draws) and the orientations uniform on the
    /// sphere (two draws); no overlap is removed.
    pub fn insert_random<R: RngExt + ?Sized>(&mut self, count: usize, species: usize, rng: &mut R) {
        let a = self.models[species].bond_length;
        for _ in 0..count {
            let core = self.length.map(|l| uniform(rng) * l);
            let n = random_orientation(rng);
            self.push(core, n.map(|x| a * x), species);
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
        let a = self.models[species].bond_length;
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
            self.push(core, n.map(|x| a * x), species);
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

    /// The site model of molecule `i`.
    pub fn model(&self, i: usize) -> &SiteModel {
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

    /// The bond vectors `d = p - r`, one per molecule.
    pub fn bonds(&self) -> &[[f64; 3]] {
        &self.bonds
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

    /// The unwrapped patch `r + d` of molecule `i`.
    pub fn patch_unwrapped(&self, i: usize) -> [f64; 3] {
        add_scaled(self.core_unwrapped(i), 1.0, self.bonds[i])
    }

    /// The unwrapped COM `r + (m_p / m) d` of molecule `i`.
    pub fn centre_of_mass_unwrapped(&self, i: usize) -> [f64; 3] {
        let model = self.model(i);
        let patch_fraction = model.patch_mass / model.mass();
        add_scaled(self.core_unwrapped(i), patch_fraction, self.bonds[i])
    }

    /// The orientation `n = d / a` of molecule `i`.
    pub fn orientation(&self, i: usize) -> [f64; 3] {
        let a = self.model(i).bond_length;
        self.bonds[i].map(|x| x / a)
    }

    /// The minimum-image core-core displacement `r_i - r_j`: with the
    /// bond vectors, every site-site displacement (`r_i + d_i - r_j` for
    /// the patch of `i` and the core of `j`, and so on) without a wrap
    /// of the patches.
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
    /// to its image counts, with the bond vector `bond`: an accepted
    /// Monte Carlo move. The velocities and multipliers are left alone
    /// (a molecular dynamics run after Monte Carlo draws new
    /// velocities); the forces are dropped, as by [`MoleculeStore::push`].
    pub fn move_molecule(
        &mut self,
        i: usize,
        core: [Fixed; 3],
        crossings: [isize; 3],
        bond: [f64; 3],
    ) {
        self.cores[i] = core;
        for (image, k) in self.images[i].iter_mut().zip(crossings) {
            *image += k;
        }
        self.bonds[i] = bond;
        self.forces = SiteForces::default();
    }

    /// The core velocity of molecule `i` in Angstrom/fs.
    pub fn core_velocity(&self, i: usize) -> [f64; 3] {
        self.core_velocities[i]
    }

    /// The patch velocity of molecule `i` in Angstrom/fs.
    pub fn patch_velocity(&self, i: usize) -> [f64; 3] {
        self.patch_velocities[i]
    }

    /// The COM velocity `(m_c v_c + m_p v_p) / m` of molecule `i`.
    pub fn centre_of_mass_velocity(&self, i: usize) -> [f64; 3] {
        let model = self.model(i);
        let (vc, vp) = (self.core_velocities[i], self.patch_velocities[i]);
        std::array::from_fn(|k| (model.core_mass * vc[k] + model.patch_mass * vp[k]) / model.mass())
    }

    /// Set the site velocities of molecule `i`; they should satisfy the
    /// velocity constraint `d . (v_p - v_c) = 0`.
    pub fn set_velocities(&mut self, i: usize, core: [f64; 3], patch: [f64; 3]) {
        self.core_velocities[i] = core;
        self.patch_velocities[i] = patch;
    }

    /// Multiply every site velocity by `alpha` (the constraint holds on).
    pub fn scale_velocities(&mut self, alpha: f64) {
        for v in self
            .core_velocities
            .iter_mut()
            .chain(&mut self.patch_velocities)
        {
            *v = v.map(|x| alpha * x);
        }
    }

    /// The total momentum in amu Angstrom/fs.
    pub fn total_momentum(&self) -> [f64; 3] {
        let mut momentum = [0.0; 3];
        for i in 0..self.len() {
            let model = self.model(i);
            momentum = add_scaled(momentum, model.core_mass, self.core_velocities[i]);
            momentum = add_scaled(momentum, model.patch_mass, self.patch_velocities[i]);
        }
        momentum
    }

    /// The forces of the last force pass (empty before it).
    pub fn forces(&self) -> &SiteForces {
        &self.forces
    }

    /// The initial velocities at `temperature` Kelvin: every site
    /// velocity drawn from the Maxwell-Boltzmann distribution of its
    /// mass (core then patch, x, y, z), its bond component removed by
    /// the mass-weighted projection of the velocity constraint, the
    /// total momentum removed, and the kinetic energy rescaled to
    /// `(5 N - 3) T / 2`, the temperature of
    /// [`MoleculeStore::kinetic_dof`].
    pub fn init_velocities<R: RngExt + ?Sized>(&mut self, temperature: f64, rng: &mut R) {
        self.draw_velocities(temperature, rng);
        let kinetic = self.kinetic_energy();
        if kinetic > 0.0 {
            let target = 0.5 * self.kinetic_dof() as f64 * temperature;
            self.scale_velocities((target / kinetic).sqrt());
        }
    }

    /// The velocities of [`MoleculeStore::init_velocities`] without the
    /// rescaling: every site velocity Maxwell-Boltzmann at `temperature`
    /// Kelvin (core then patch, x, y, z), the bond component removed by
    /// the mass-weighted projection and then the total momentum. Both
    /// projections are orthogonal in the mass metric and commute (the
    /// bond directions they remove carry no momentum, and a common shift
    /// of every site keeps the bonds), so the velocities are exactly
    /// Boltzmann on the `5 N - 3` constrained degrees of freedom: the
    /// momenta of a hybrid Monte Carlo trial.
    pub fn draw_velocities<R: RngExt + ?Sized>(&mut self, temperature: f64, rng: &mut R) {
        for i in 0..self.len() {
            let model = *self.model(i);
            let core = units::thermal_velocity(temperature, model.core_mass);
            let patch = units::thermal_velocity(temperature, model.patch_mass);
            self.core_velocities[i] = std::array::from_fn(|_| core * standard_normal(rng));
            self.patch_velocities[i] = std::array::from_fn(|_| patch * standard_normal(rng));
            self.project_velocities(i);
        }
        self.remove_momentum();
    }

    /// Subtract the COM velocity of the box from every site: the same
    /// shift on both sites keeps the velocity constraint.
    fn remove_momentum(&mut self) {
        let mass: f64 = (0..self.len()).map(|i| self.model(i).mass()).sum();
        if mass > 0.0 {
            let drift = self.total_momentum().map(|p| p / mass);
            for v in self
                .core_velocities
                .iter_mut()
                .chain(&mut self.patch_velocities)
            {
                *v = add_scaled(*v, -1.0, drift);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::molecule_testing::{BOX, no2, random};
    use crate::system::{dot, norm2};

    #[test]
    fn the_equal_split_carries_the_no2_mass_and_inertia() {
        let model = no2();
        assert_eq!(model.core_mass, model.patch_mass);
        assert!((model.mass() - 46.0055).abs() < 1e-12);
        let a = 0.325 * 3.727;
        let inertia = 0.25 * 46.0055 * a * a;
        assert!((model.moment_of_inertia() - inertia).abs() < 1e-12);
    }

    #[test]
    fn sites_and_the_centre_of_mass_follow_the_bond_vector() {
        let model = SiteModel {
            core_mass: 30.0,
            patch_mass: 10.0,
            bond_length: 2.0,
        };
        let mut store = MoleculeStore::new([BOX; 3], vec![model]);
        // A core outside the box wraps and counts the crossing; the bond
        // vector stays as given, the patch beyond the box edge.
        store.push([BOX + 1.0, 3.0, 5.0], [0.0, 0.0, -2.0], 0);
        assert_eq!(store.images[0], [1, 0, 0]);
        assert!((store.core_position(0)[0] - 1.0).abs() < 1e-12);
        let patch = store.patch_unwrapped(0);
        let com = store.centre_of_mass_unwrapped(0);
        for (x, y) in patch.iter().zip([BOX + 1.0, 3.0, 3.0]) {
            assert!((x - y).abs() < 1e-12);
        }
        // The COM sits m_p / m = 1/4 of the way from the core.
        assert!((com[2] - 4.5).abs() < 1e-12, "{com:?}");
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
    fn initial_velocities_obey_the_constraint_at_the_target_temperature() {
        let mut rng = random(11);
        let mut store = MoleculeStore::new([BOX; 3], vec![no2()]);
        store.insert_random(100, 0, &mut rng);
        store.init_velocities(300.0, &mut rng);
        assert!((store.temperature() - 300.0).abs() < 1e-9);
        for p in store.total_momentum() {
            assert!(p.abs() < 1e-14, "momentum {p}");
        }
        for i in 0..store.len() {
            let u = add_scaled(store.patch_velocity(i), -1.0, store.core_velocity(i));
            assert!(dot(store.bonds()[i], u).abs() < 1e-17);
        }
    }
}
