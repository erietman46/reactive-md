//! Two-bead rigid rods for molecular dynamics, the molecules of the
//! KickAnchored model (`crate::potentials::kick_anchored`): two beads `A`
//! and `B` of mass `m/2` each, held at the distance `2l = |A - B|` by one
//! constraint per molecule (the RATTLE time step of `rattle.rs`). The
//! rod centre `c = (A + B)/2` is the centre of mass (COM) and the
//! Lennard-Jones centre of the pair potential; the anchor `c + d e` (`e =
//! (A - B)/2l`) is a massless virtual site the potential places itself.
//!
//! [`MoleculeStore`] keeps one array per property, as `ParticleStore`
//! does for the point particles, which it leaves alone: the centre on the
//! fixed-point lattice of the box with its image counts (the convention
//! of the point particles; called the *core* throughout, the LJ centre,
//! so bond criteria, neighbor lists and cells refer to the centres), the
//! rod vector `D = A - B` as a plain unwrapped vector (so the constraint
//! never sees a periodic jump and a bead needs no wrap of its own), the
//! bead velocities and forces, and the constraint multipliers of the
//! last time step. The beads sit at `c + D/2` (`A`) and `c - D/2` (`B`).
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

/// The two beads of one species of rigid rod.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SiteModel {
    /// The mass `m/2` of each bead in amu.
    pub bead_mass: f64,
    /// The bead distance `2l = |A - B|` in Angstrom.
    pub rod_length: f64,
}

impl SiteModel {
    /// The rod of mass `mass` amu and half length `half_length` Angstrom:
    /// `m/2` on each bead, `2l` between them.
    pub fn rod(mass: f64, half_length: f64) -> SiteModel {
        SiteModel {
            bead_mass: 0.5 * mass,
            rod_length: 2.0 * half_length,
        }
    }

    /// The molecular mass `m` in amu.
    pub fn mass(&self) -> f64 {
        2.0 * self.bead_mass
    }

    /// The half length `l` in Angstrom.
    pub fn half_length(&self) -> f64 {
        0.5 * self.rod_length
    }

    /// The reduced mass `m/4` of the two beads in amu.
    pub fn reduced_mass(&self) -> f64 {
        0.5 * self.bead_mass
    }

    /// The moment of inertia `m l^2` in amu Angstrom^2 about any axis
    /// through the centre perpendicular to the rod.
    pub fn moment_of_inertia(&self) -> f64 {
        self.reduced_mass() * self.rod_length * self.rod_length
    }
}

/// The constants of a [`SiteModel`] the time step uses, computed once.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct StepConstants {
    /// `(2l)^2` in Angstrom^2.
    pub(super) bond_length2: f64,
    /// The acceleration in Angstrom/fs^2 of a bead per Kelvin/Angstrom of
    /// force, `2 / m` in these units.
    pub(super) bead_acceleration: f64,
    /// The reduced mass `m/4` in Kelvin fs^2 / Angstrom^2: the
    /// multipliers in Kelvin/Angstrom^2 from the constraint
    /// displacements.
    pub(super) reduced_mass_kelvin: f64,
}

impl StepConstants {
    fn of(model: &SiteModel) -> StepConstants {
        StepConstants {
            bond_length2: model.rod_length * model.rod_length,
            bead_acceleration: units::acceleration(1.0, model.bead_mass),
            reduced_mass_kelvin: model.reduced_mass() * units::AMU_A2_PER_FS2_IN_K,
        }
    }
}

/// The forces on the beads in Kelvin/Angstrom, one per molecule and
/// bead, as a force pass fills them (see
/// [`MoleculeStore::compute_site_forces`]): the forces of the pair
/// potential on the virtual sites spread onto the beads.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SiteForces {
    /// The force on bead `A` of every molecule.
    pub a: Vec<[f64; 3]>,
    /// The force on bead `B` of every molecule.
    pub b: Vec<[f64; 3]>,
}

impl SiteForces {
    /// Zero forces for `len` molecules, keeping the capacity.
    pub(super) fn reset(&mut self, len: usize) {
        for forces in [&mut self.a, &mut self.b] {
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
    /// The rod centres (cores) as lattice points (see [`Fixed`]).
    pub(super) cores: Vec<[Fixed; 3]>,
    /// The box crossings of the centres.
    pub(super) images: Vec<[isize; 3]>,
    /// The rod vectors `D = A - B` in Angstrom, unwrapped.
    pub(super) bonds: Vec<[f64; 3]>,
    /// The bead velocities in Angstrom/fs.
    pub(super) velocities_a: Vec<[f64; 3]>,
    pub(super) velocities_b: Vec<[f64; 3]>,
    /// The bead forces of the last force pass; empty before it and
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
            velocities_a: Vec::new(),
            velocities_b: Vec::new(),
            forces: SiteForces::default(),
            lambda_position: Vec::new(),
            lambda_velocity: Vec::new(),
            core_drift: 0.0,
            length,
            spacing,
            top: length.map(f64::next_down),
        }
    }

    /// Append a molecule of `species` at rest, its centre at `core`
    /// (wrapped into the box, the crossings in its images) and its rod
    /// vector `bond = A - B` kept as given (the beads at `core +- bond/2`). Drops the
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
        self.velocities_a.push([0.0; 3]);
        self.velocities_b.push([0.0; 3]);
        self.lambda_position.push(0.0);
        self.lambda_velocity.push(0.0);
        self.forces = SiteForces::default();
    }

    /// Append `count` molecules of `species` at rest, the cores uniform
    /// in the box (three draws) and the orientations uniform on the
    /// sphere (two draws); no overlap is removed.
    pub fn insert_random<R: RngExt + ?Sized>(&mut self, count: usize, species: usize, rng: &mut R) {
        let a = self.models[species].rod_length;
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
        let a = self.models[species].rod_length;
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

    /// The rod vectors `D = A - B`, one per molecule.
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

    /// The unwrapped bead `A = c + D/2` of molecule `i`.
    pub fn bead_a_unwrapped(&self, i: usize) -> [f64; 3] {
        add_scaled(self.core_unwrapped(i), 0.5, self.bonds[i])
    }

    /// The unwrapped bead `B = c - D/2` of molecule `i`.
    pub fn bead_b_unwrapped(&self, i: usize) -> [f64; 3] {
        add_scaled(self.core_unwrapped(i), -0.5, self.bonds[i])
    }

    /// The unwrapped COM of molecule `i`: its centre (the beads have equal
    /// masses).
    pub fn centre_of_mass_unwrapped(&self, i: usize) -> [f64; 3] {
        self.core_unwrapped(i)
    }

    /// The unwrapped anchor `c + d e` of molecule `i` at the anchor offset
    /// `d` Angstrom (a parameter of the potential).
    pub fn anchor_unwrapped(&self, i: usize, d: f64) -> [f64; 3] {
        add_scaled(self.core_unwrapped(i), d, self.orientation(i))
    }

    /// The orientation `e = D / 2l` of molecule `i`.
    pub fn orientation(&self, i: usize) -> [f64; 3] {
        let a = self.model(i).rod_length;
        self.bonds[i].map(|x| x / a)
    }

    /// The minimum-image centre-centre displacement `c_i - c_j`: with the
    /// rod vectors, every site-site displacement (`c_i + D_i/2 - c_j` for
    /// bead `A` of `i` and the centre of `j`, and so on) without a wrap
    /// of the beads.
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

    /// The velocity of bead `A` of molecule `i` in Angstrom/fs.
    pub fn velocity_a(&self, i: usize) -> [f64; 3] {
        self.velocities_a[i]
    }

    /// The velocity of bead `B` of molecule `i` in Angstrom/fs.
    pub fn velocity_b(&self, i: usize) -> [f64; 3] {
        self.velocities_b[i]
    }

    /// The COM velocity `(v_A + v_B) / 2` of molecule `i`.
    pub fn centre_of_mass_velocity(&self, i: usize) -> [f64; 3] {
        let (va, vb) = (self.velocities_a[i], self.velocities_b[i]);
        std::array::from_fn(|k| 0.5 * (va[k] + vb[k]))
    }

    /// Set the bead velocities of molecule `i`; they should satisfy the
    /// velocity constraint `D . (v_A - v_B) = 0`.
    pub fn set_velocities(&mut self, i: usize, a: [f64; 3], b: [f64; 3]) {
        self.velocities_a[i] = a;
        self.velocities_b[i] = b;
    }

    /// Multiply every bead velocity by `alpha` (the constraint holds on).
    pub fn scale_velocities(&mut self, alpha: f64) {
        for v in self.velocities_a.iter_mut().chain(&mut self.velocities_b) {
            *v = v.map(|x| alpha * x);
        }
    }

    /// The total momentum in amu Angstrom/fs.
    pub fn total_momentum(&self) -> [f64; 3] {
        let mut momentum = [0.0; 3];
        for i in 0..self.len() {
            let m = self.model(i).bead_mass;
            momentum = add_scaled(momentum, m, self.velocities_a[i]);
            momentum = add_scaled(momentum, m, self.velocities_b[i]);
        }
        momentum
    }

    /// The forces of the last force pass (empty before it).
    pub fn forces(&self) -> &SiteForces {
        &self.forces
    }

    /// The initial velocities at `temperature` Kelvin: every bead
    /// velocity drawn from the Maxwell-Boltzmann distribution of its
    /// mass (A then B, x, y, z), its bond component removed by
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
    /// rescaling: every bead velocity Maxwell-Boltzmann at `temperature`
    /// Kelvin (A then B, x, y, z), the bond component removed by
    /// the mass-weighted projection and then the total momentum. Both
    /// projections are orthogonal in the mass metric and commute (the
    /// bond directions they remove carry no momentum, and a common shift
    /// of every site keeps the bonds), so the velocities are exactly
    /// Boltzmann on the `5 N - 3` constrained degrees of freedom: the
    /// momenta of a hybrid Monte Carlo trial.
    pub fn draw_velocities<R: RngExt + ?Sized>(&mut self, temperature: f64, rng: &mut R) {
        for i in 0..self.len() {
            let model = *self.model(i);
            let width = units::thermal_velocity(temperature, model.bead_mass);
            self.velocities_a[i] = std::array::from_fn(|_| width * standard_normal(rng));
            self.velocities_b[i] = std::array::from_fn(|_| width * standard_normal(rng));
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
            for v in self.velocities_a.iter_mut().chain(&mut self.velocities_b) {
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
    fn the_rod_carries_the_no2_mass_and_inertia() {
        let model = no2();
        assert!((model.mass() - 46.0055).abs() < 1e-12);
        let l = 0.25 * 3.727;
        assert!((model.half_length() - l).abs() < 1e-12);
        assert!((model.moment_of_inertia() - 46.0055 * l * l).abs() < 1e-12);
    }

    #[test]
    fn beads_and_the_centre_follow_the_rod_vector() {
        let model = SiteModel::rod(40.0, 1.0);
        let mut store = MoleculeStore::new([BOX; 3], vec![model]);
        // A centre outside the box wraps and counts the crossing; the rod
        // vector stays as given, a bead beyond the box edge.
        store.push([BOX + 1.0, 3.0, 5.0], [0.0, 0.0, -2.0], 0);
        assert_eq!(store.images[0], [1, 0, 0]);
        assert!((store.core_position(0)[0] - 1.0).abs() < 1e-12);
        let (a, b) = (store.bead_a_unwrapped(0), store.bead_b_unwrapped(0));
        for (x, y) in a.iter().zip([BOX + 1.0, 3.0, 4.0]) {
            assert!((x - y).abs() < 1e-12);
        }
        for (x, y) in b.iter().zip([BOX + 1.0, 3.0, 6.0]) {
            assert!((x - y).abs() < 1e-12);
        }
        let anchor = store.anchor_unwrapped(0, 0.1);
        assert!((anchor[2] - 4.9).abs() < 1e-12, "{anchor:?}");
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
            let u = add_scaled(store.velocity_a(i), -1.0, store.velocity_b(i));
            assert!(dot(store.bonds()[i], u).abs() < 1e-16);
        }
    }
}
