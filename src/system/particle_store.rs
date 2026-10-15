//! The particles of a box ([`ParticleStore`]): one store with one array per
//! property, all private to this module. The rest of the code reads and
//! changes one particle at a time through the views [`ParticleRef`] and
//! [`ParticleMut`], moves whole particles in and out as the owned
//! [`Particle`], reads whole arrays as slices, and changes all of them at
//! once through the bulk methods, which keep the arrays aligned.
//!
//! A position is stored as a fixed-point lattice point per axis
//! ([`Fixed`]), a fraction of the box edge: the store keeps the edges,
//! the views give Cartesian positions in `[0, L)`, and every write
//! lands on the lattice without a branch, its whole boxes in the image
//! counts.

use super::Particle;
use super::simulation_box::{Fixed, drift_lattice, from_lattice, lattice_spacing, to_lattice};
use crate::units;

/// The whole particles of a box and their forces, one array per property
/// (all of one length, except `forces`), and the box edges the positions
/// are fractions of.
#[derive(Debug, Clone, PartialEq)]
pub struct ParticleStore {
    /// The lattice points (see [`Fixed`]).
    positions: Vec<[Fixed; 3]>,
    velocities: Vec<[f64; 3]>,
    images: Vec<[isize; 3]>,
    masses: Vec<f64>,
    species: Vec<u32>,
    cn_old: Vec<f64>,
    cn_new: Vec<f64>,
    /// The forces of the last force pass in Kelvin/Angstrom, one per
    /// particle; empty before the first pass. Insertions and removals
    /// keep them aligned once there.
    forces: Vec<[f64; 3]>,
    /// The box edges in Angstrom, the lattice spacing and the largest
    /// coordinate below each edge.
    length: [f64; 3],
    spacing: [f64; 3],
    top: [f64; 3],
}

/// One particle of a [`ParticleStore`] store, read only.
#[derive(Debug, Clone, Copy)]
pub struct ParticleRef<'a> {
    store: &'a ParticleStore,
    index: usize,
    /// The lattice point and the species, read once when the view is
    /// made: the walks read them for every candidate without a further
    /// index check.
    fixed: [Fixed; 3],
    species: usize,
}

/// One particle of a [`ParticleStore`] store, writable.
#[derive(Debug)]
pub struct ParticleMut<'a> {
    store: &'a mut ParticleStore,
    index: usize,
}

impl ParticleRef<'_> {
    /// The index of the particle in its box.
    pub fn index(self) -> usize {
        self.index
    }

    /// The position in Angstrom, inside the primary box `[0, L)`.
    #[inline]
    pub fn position(self) -> [f64; 3] {
        self.store.cartesian(self.fixed)
    }

    /// The position as a lattice point (see [`Fixed`]): the minimum
    /// image with another one is [`crate::system::fixed_displacement`].
    #[inline]
    pub fn fixed(self) -> [Fixed; 3] {
        self.fixed
    }

    /// The velocity in Angstrom/fs.
    #[inline]
    pub fn velocity(self) -> [f64; 3] {
        self.store.velocities[self.index]
    }

    /// The box crossings per axis since the particle was created.
    #[inline]
    pub fn image(self) -> [isize; 3] {
        self.store.images[self.index]
    }

    /// The mass in amu.
    #[inline]
    pub fn mass(self) -> f64 {
        self.store.masses[self.index]
    }

    /// The index of the species (component).
    #[inline]
    pub fn species(self) -> usize {
        self.species
    }

    /// The committed coordination number (Kick potentials).
    #[inline]
    pub fn cn_old(self) -> f64 {
        self.store.cn_old[self.index]
    }

    /// The trial coordination number of the move in progress.
    #[inline]
    pub fn cn_new(self) -> f64 {
        self.store.cn_new[self.index]
    }

    /// The force of the last force pass in Kelvin/Angstrom.
    ///
    /// # Panics
    ///
    /// Before the first force pass.
    #[inline]
    pub fn force(self) -> [f64; 3] {
        self.store.forces[self.index]
    }

    /// The unwrapped position in a box of edges `bl` (see
    /// [`Particle::unwrapped`]).
    pub fn unwrapped(self, bl: [f64; 3]) -> [f64; 3] {
        let (position, image) = (self.position(), self.image());
        [0, 1, 2].map(|k| position[k] + bl[k] * image[k] as f64)
    }

    /// The particle as an owned value.
    pub fn to_particle(self) -> Particle {
        self.store.particle(self.index)
    }
}

impl ParticleMut<'_> {
    /// The position in Angstrom, inside the primary box `[0, L)`.
    #[inline]
    pub fn position(&self) -> [f64; 3] {
        self.store.cartesian(self.store.positions[self.index])
    }

    /// The velocity in Angstrom/fs.
    #[inline]
    pub fn velocity(&self) -> [f64; 3] {
        self.store.velocities[self.index]
    }

    /// The box crossings per axis.
    #[inline]
    pub fn image(&self) -> [isize; 3] {
        self.store.images[self.index]
    }

    /// The mass in amu.
    #[inline]
    pub fn mass(&self) -> f64 {
        self.store.masses[self.index]
    }

    /// The index of the species (component).
    #[inline]
    pub fn species(&self) -> usize {
        self.store.species[self.index] as usize
    }

    /// The committed coordination number.
    #[inline]
    pub fn cn_old(&self) -> f64 {
        self.store.cn_old[self.index]
    }

    /// The trial coordination number.
    #[inline]
    pub fn cn_new(&self) -> f64 {
        self.store.cn_new[self.index]
    }

    /// The force of the last force pass in Kelvin/Angstrom.
    ///
    /// # Panics
    ///
    /// Before the first force pass.
    #[inline]
    pub fn force(&self) -> [f64; 3] {
        self.store.forces[self.index]
    }

    /// Set the position to the lattice point of `position`, wrapped into
    /// the primary box without changing the image counts (a position
    /// inside the box; see [`ParticleMut::move_to`] for one that may lie
    /// outside).
    #[inline]
    pub fn set_position(&mut self, position: [f64; 3]) {
        let s = &mut *self.store;
        s.positions[self.index] = std::array::from_fn(|k| to_lattice(position[k], s.length[k]).0);
    }

    /// The lattice point of the position (see [`Fixed`]).
    #[inline]
    pub fn fixed(&self) -> [Fixed; 3] {
        self.store.positions[self.index]
    }

    /// Set the position to the lattice point `q`, keeping the image
    /// counts.
    #[inline]
    pub fn set_fixed(&mut self, q: [Fixed; 3]) {
        self.store.positions[self.index] = q;
    }

    /// Set the position to the lattice point of `position`, wrapped into
    /// the primary box, adding the crossings to the image counts.
    pub fn move_to(&mut self, position: [f64; 3]) {
        let s = &mut *self.store;
        let length = s.length;
        let (q, image) = (&mut s.positions[self.index], &mut s.images[self.index]);
        for (((q, image), x), l) in q.iter_mut().zip(image).zip(position).zip(length) {
            let (point, boxes) = to_lattice(x, l);
            *q = point;
            *image = image.saturating_add(boxes);
        }
    }

    /// Set the velocity.
    #[inline]
    pub fn set_velocity(&mut self, velocity: [f64; 3]) {
        self.store.velocities[self.index] = velocity;
    }

    /// The velocity, writable.
    #[inline]
    pub fn velocity_mut(&mut self) -> &mut [f64; 3] {
        &mut self.store.velocities[self.index]
    }

    /// Set the image counts.
    #[inline]
    pub fn set_image(&mut self, image: [isize; 3]) {
        self.store.images[self.index] = image;
    }

    /// The image counts, writable.
    #[inline]
    pub fn image_mut(&mut self) -> &mut [isize; 3] {
        &mut self.store.images[self.index]
    }

    /// Set the committed coordination number.
    #[inline]
    pub fn set_cn_old(&mut self, cn: f64) {
        self.store.cn_old[self.index] = cn;
    }

    /// Set the trial coordination number.
    #[inline]
    pub fn set_cn_new(&mut self, cn: f64) {
        self.store.cn_new[self.index] = cn;
    }
}

impl ParticleStore {
    /// An empty store for a box of edges `length` in Angstrom.
    pub fn new(length: [f64; 3]) -> ParticleStore {
        ParticleStore {
            positions: Vec::new(),
            velocities: Vec::new(),
            images: Vec::new(),
            masses: Vec::new(),
            species: Vec::new(),
            cn_old: Vec::new(),
            cn_new: Vec::new(),
            forces: Vec::new(),
            length,
            spacing: lattice_spacing(length),
            top: length.map(f64::next_down),
        }
    }

    /// The store of `particles` (in order) in a box of edges `length`.
    pub fn from_particles(particles: Vec<Particle>, length: [f64; 3]) -> ParticleStore {
        let mut store = ParticleStore::new(length);
        for particle in particles {
            store.push(particle);
        }
        store
    }

    /// Set the box edges to `length`: the lattice points stay, so every
    /// position scales with the box. Only `System` calls it, with the
    /// edges of its box.
    pub(super) fn set_box(&mut self, length: [f64; 3]) {
        self.length = length;
        self.spacing = lattice_spacing(length);
        self.top = length.map(f64::next_down);
    }

    /// The lattice point of the Cartesian `position`, wrapped into the
    /// box (its whole boxes dropped), without a branch: a probe at a
    /// position that is no particle's.
    #[inline]
    pub fn lattice_point(&self, position: [f64; 3]) -> [Fixed; 3] {
        std::array::from_fn(|k| to_lattice(position[k], self.length[k]).0)
    }

    /// The lattice point `q` moved by `d` (Angstrom per axis), wrapped by
    /// the integer overflow, and the box crossings of the move, without a
    /// branch ([`drift_lattice`]): a trial displacement.
    pub fn displaced(&self, q: [Fixed; 3], d: [f64; 3]) -> ([Fixed; 3], [isize; 3]) {
        let mut moved = q;
        let mut crossings = [0; 3];
        for (((q, c), dx), (l, s)) in moved
            .iter_mut()
            .zip(&mut crossings)
            .zip(d)
            .zip(self.length.into_iter().zip(self.spacing))
        {
            drift_lattice(q, c, dx, l, 1.0 / l, 1.0 / s);
        }
        (moved, crossings)
    }

    /// The Cartesian position of the lattice point `q`, in `[0, L)`.
    #[inline]
    pub fn position_of(&self, q: [Fixed; 3]) -> [f64; 3] {
        self.cartesian(q)
    }

    /// The Cartesian position of the lattice point `q`, in `[0, L)`.
    #[inline]
    fn cartesian(&self, q: [Fixed; 3]) -> [f64; 3] {
        std::array::from_fn(|k| from_lattice(q[k], self.spacing[k], self.top[k]))
    }

    /// The number of particles.
    #[inline]
    pub fn len(&self) -> usize {
        self.positions.len()
    }

    /// Whether the store holds no particle.
    pub fn is_empty(&self) -> bool {
        self.positions.is_empty()
    }

    /// Particle `index`, read only.
    #[inline]
    pub fn get(&self, index: usize) -> ParticleRef<'_> {
        ParticleRef {
            store: self,
            index,
            fixed: self.positions[index],
            species: self.species[index] as usize,
        }
    }

    /// Particle `index`, writable.
    #[inline]
    pub fn get_mut(&mut self, index: usize) -> ParticleMut<'_> {
        ParticleMut { store: self, index }
    }

    /// Every particle in order, read only.
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = ParticleRef<'_>> + ExactSizeIterator {
        self.positions.iter().zip(&self.species).enumerate().map(
            move |(index, (&fixed, &species))| ParticleRef {
                store: self,
                index,
                fixed,
                species: species as usize,
            },
        )
    }

    /// Particle `index` as an owned value.
    fn particle(&self, index: usize) -> Particle {
        Particle {
            position: self.cartesian(self.positions[index]),
            velocity: self.velocities[index],
            image: self.images[index],
            mass: self.masses[index],
            species: self.species[index] as usize,
            cn_old: self.cn_old[index],
            cn_new: self.cn_new[index],
        }
    }

    /// Append `particle` (with a zero force once forces exist), its
    /// position on the lattice and wrapped into the box, the crossings
    /// added to its image counts. It moves in by value, as a particle
    /// leaves by value in [`ParticleStore::swap_remove`].
    #[allow(clippy::needless_pass_by_value)]
    pub fn push(&mut self, particle: Particle) {
        if !self.forces.is_empty() && self.forces.len() == self.len() {
            self.forces.push([0.0; 3]);
        }
        let Particle {
            position,
            velocity,
            image,
            mass,
            species,
            cn_old,
            cn_new,
        } = particle;
        let mut q = [0; 3];
        let mut image = image;
        for k in 0..3 {
            let (point, boxes) = to_lattice(position[k], self.length[k]);
            q[k] = point;
            image[k] = image[k].saturating_add(boxes);
        }
        self.positions.push(q);
        self.velocities.push(velocity);
        self.images.push(image);
        self.masses.push(mass);
        self.species.push(species as u32);
        self.cn_old.push(cn_old);
        self.cn_new.push(cn_new);
    }

    /// Remove particle `index`, moving the last particle (with its
    /// force) into its slot.
    pub fn swap_remove(&mut self, index: usize) -> Particle {
        if self.forces.len() == self.len() && index < self.forces.len() {
            self.forces.swap_remove(index);
        }
        let q = self.positions.swap_remove(index);
        Particle {
            position: self.cartesian(q),
            velocity: self.velocities.swap_remove(index),
            image: self.images.swap_remove(index),
            mass: self.masses.swap_remove(index),
            species: self.species.swap_remove(index) as usize,
            cn_old: self.cn_old.swap_remove(index),
            cn_new: self.cn_new.swap_remove(index),
        }
    }

    /// Remove every particle and the forces.
    pub fn clear(&mut self) {
        self.truncate(0);
    }

    /// Keep the first `len` particles (and their forces).
    pub fn truncate(&mut self, len: usize) {
        self.positions.truncate(len);
        self.velocities.truncate(len);
        self.images.truncate(len);
        self.masses.truncate(len);
        self.species.truncate(len);
        self.cn_old.truncate(len);
        self.cn_new.truncate(len);
        self.forces.truncate(len);
    }

    /// The particles as owned values, in order.
    pub fn to_vec(&self) -> Vec<Particle> {
        (0..self.len()).map(|index| self.particle(index)).collect()
    }

    /// The lattice points of the positions, one per particle (see
    /// [`Fixed`]; the Cartesian position is `q * spacing`).
    pub fn fixed_positions(&self) -> &[[Fixed; 3]] {
        &self.positions
    }

    /// The lattice spacing per axis in Angstrom.
    pub fn spacing(&self) -> [f64; 3] {
        self.spacing
    }

    /// The velocities, one per particle.
    pub fn velocities(&self) -> &[[f64; 3]] {
        &self.velocities
    }

    /// The image counts, one per particle.
    pub fn images(&self) -> &[[isize; 3]] {
        &self.images
    }

    /// The masses, one per particle.
    pub fn masses(&self) -> &[f64] {
        &self.masses
    }

    /// The species indices, one per particle.
    pub fn species_ids(&self) -> &[u32] {
        &self.species
    }

    /// Every lattice point with its image counts, in order.
    pub fn save_positions_images(&self) -> Vec<([Fixed; 3], [isize; 3])> {
        self.positions
            .iter()
            .copied()
            .zip(self.images.iter().copied())
            .collect()
    }

    /// Set the positions and image counts to `state` (from
    /// [`ParticleStore::save_positions_images`]).
    pub fn restore_positions_images(&mut self, state: &[([Fixed; 3], [isize; 3])]) {
        for ((p, i), &(position, image)) in
            self.positions.iter_mut().zip(&mut self.images).zip(state)
        {
            *p = position;
            *i = image;
        }
    }

    /// Set every velocity to zero.
    pub fn zero_velocities(&mut self) {
        self.velocities.fill([0.0; 3]);
    }

    /// Multiply every velocity by `alpha`.
    pub fn scale_velocities(&mut self, alpha: f64) {
        for velocity in &mut self.velocities {
            for v in velocity {
                *v *= alpha;
            }
        }
    }

    /// Set the committed and the trial coordination number of every
    /// particle to `counts`.
    pub fn set_coordination(&mut self, counts: &[f64]) {
        for ((old, new), &n) in self.cn_old.iter_mut().zip(&mut self.cn_new).zip(counts) {
            *old = n;
            *new = n;
        }
    }

    /// The forces of the last force pass, one per particle (empty before
    /// the first).
    pub fn forces(&self) -> &[[f64; 3]] {
        &self.forces
    }

    /// Take the forces out, leaving none: a force pass fills them while
    /// it walks the particles, then hands them back with
    /// [`ParticleStore::put_forces`].
    pub fn take_forces(&mut self) -> Vec<[f64; 3]> {
        std::mem::take(&mut self.forces)
    }

    /// Set the forces to `forces`, one per particle.
    ///
    /// # Panics
    ///
    /// When their number is not the number of particles.
    pub fn put_forces(&mut self, forces: Vec<[f64; 3]>) {
        assert_eq!(forces.len(), self.len(), "one force per particle");
        self.forces = forces;
    }

    /// The first half of a velocity-Verlet step of `dt` fs for every
    /// particle with a force (all of them after the first force pass):
    /// the half kick `v += dt/2 a` with the stored forces, then the drift
    /// `x += v dt` on the lattice, wrapped by the integer overflow with
    /// the crossings in the images, without a branch
    /// ([`drift_lattice`]). Returns the largest per-axis drift `|v dt|`.
    pub fn kick_drift(&mut self, dt: f64) -> f64 {
        let (l, s) = (self.length, self.spacing);
        let inv_l = l.map(|x| 1.0 / x);
        let inv_s = s.map(|x| 1.0 / x);
        let mut step = 0.0_f64;
        for ((((position, velocity), image), &mass), force) in self
            .positions
            .iter_mut()
            .zip(&mut self.velocities)
            .zip(&mut self.images)
            .zip(&self.masses)
            .zip(&self.forces)
        {
            for k in 0..3 {
                velocity[k] += 0.5 * dt * units::acceleration(force[k], mass);
                let dx = velocity[k] * dt;
                step = step.max(dx.abs());
                drift_lattice(
                    &mut position[k],
                    &mut image[k],
                    dx,
                    l[k],
                    inv_l[k],
                    inv_s[k],
                );
            }
        }
        step
    }

    /// The second half kick of a velocity-Verlet step of `dt` fs: `v +=
    /// dt/2 a` with the stored forces.
    pub fn kick(&mut self, dt: f64) {
        for ((velocity, &mass), force) in self
            .velocities
            .iter_mut()
            .zip(&self.masses)
            .zip(&self.forces)
        {
            for (v, &f) in velocity.iter_mut().zip(force) {
                *v += 0.5 * dt * units::acceleration(f, mass);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The box of the test stores: the positions below are exact
    /// lattice points of it.
    const L: f64 = 16.0;

    fn particle(x: f64, species: usize) -> Particle {
        Particle {
            position: [x, 2.0 * x, 3.0 * x],
            velocity: [x, -x, 0.5 * x],
            image: [1, 0, -1],
            mass: 1.0 + x,
            species,
            cn_old: x,
            cn_new: x,
        }
    }

    fn store(n: usize) -> ParticleStore {
        ParticleStore::from_particles(
            (0..n)
                .map(|i| particle(i as f64, i % 2))
                .collect::<Vec<_>>(),
            [L; 3],
        )
    }

    #[test]
    fn the_views_read_and_write_one_particle() {
        let mut s = store(3);
        let p = s.get(1);
        assert_eq!(p.index(), 1);
        assert_eq!(p.position(), [1.0, 2.0, 3.0]);
        assert_eq!(p.velocity(), [1.0, -1.0, 0.5]);
        assert_eq!((p.image(), p.mass(), p.species()), ([1, 0, -1], 2.0, 1));
        assert_eq!((p.cn_old(), p.cn_new()), (1.0, 1.0));
        assert_eq!(p.to_particle(), particle(1.0, 1));
        let mut m = s.get_mut(2);
        m.set_position([0.5; 3]);
        m.velocity_mut()[0] = 9.0;
        m.set_image([0; 3]);
        m.set_cn_new(4.0);
        assert_eq!(s.get(2).position(), [0.5; 3]);
        assert_eq!(s.get(2).velocity()[0], 9.0);
        assert_eq!((s.get(2).image(), s.get(2).cn_new()), ([0; 3], 4.0));
        assert_eq!(
            s.iter().map(ParticleRef::index).collect::<Vec<_>>(),
            [0, 1, 2]
        );
    }

    #[test]
    fn push_and_swap_remove_keep_the_particles_and_forces_aligned() {
        let mut s = store(4);
        // No forces before the first force pass: none are added.
        s.push(particle(4.0, 0));
        assert_eq!(s.forces(), &[] as &[[f64; 3]]);
        let n = s.len();
        s.put_forces((0..n).map(|i| [i as f64; 3]).collect());
        s.push(particle(5.0, 1));
        assert_eq!(s.forces().len(), s.len());
        assert_eq!(s.get(5).force(), [0.0; 3]);
        // Removing particle 1 moves the last one, with its force, there.
        let removed = s.swap_remove(1);
        assert_eq!(removed, particle(1.0, 1));
        assert_eq!(s.get(1).to_particle(), particle(5.0, 1));
        assert_eq!(s.get(1).force(), [0.0; 3]);
        assert_eq!(s.get(2).force(), [2.0; 3]);
        assert_eq!(s.forces().len(), s.len());
        s.truncate(2);
        assert_eq!((s.len(), s.forces().len()), (2, 2));
    }

    #[test]
    fn the_round_trips_are_exact() {
        let s = store(5);
        let owned = s.to_vec();
        assert_eq!(ParticleStore::from_particles(owned.clone(), [L; 3]), s);
        let mut t = ParticleStore::new([L; 3]);
        for p in s.iter() {
            t.push(p.to_particle());
        }
        assert_eq!(t, s);
        let mut u = store(2);
        u.clone_from(&s);
        assert_eq!(u, s.clone());
    }

    #[test]
    fn writes_outside_the_box_wrap_into_the_images() {
        // A push and a move to positions outside the box land in [0, L)
        // with the whole boxes in the images: the unwrapped position is
        // the one written.
        let mut s = ParticleStore::new([10.0; 3]);
        s.push(Particle {
            image: [0; 3],
            ..particle(0.0, 0)
        });
        let target = [12.5, -0.5, 39.99];
        s.get_mut(0).move_to(target);
        let p = s.get(0);
        assert_eq!(p.image(), [1, -1, 3]);
        for ((x, u), t) in p.position().iter().zip(p.unwrapped([10.0; 3])).zip(target) {
            assert!((0.0..10.0).contains(x));
            assert!((u - t).abs() < 1e-12);
        }
        // `set_position` wraps too but keeps the images.
        s.get_mut(0).set_position([10.0, 2.0, -1e-30]);
        assert_eq!(s.get(0).image(), [1, -1, 3]);
        assert_eq!(s.get(0).position()[..2], [0.0, 2.0]);
        assert!(s.get(0).position()[2] < 10.0);
    }

    #[test]
    fn a_new_box_scales_every_position() {
        let mut s = store(3);
        s.set_box([2.0 * L; 3]);
        assert_eq!(s.get(2).position(), [4.0, 8.0, 12.0]);
        assert_eq!(s.spacing(), lattice_spacing([2.0 * L; 3]));
    }

    #[test]
    fn kick_drift_and_kick_are_the_verlet_steps_on_the_lattice() {
        // The half kick, then the drift on the lattice: every unwrapped
        // position moves by v dt (to a lattice spacing), the positions
        // stay in the box, the crossings go to the images.
        let dt = 2.0;
        let mut s = store(6);
        s.put_forces(
            (0..6)
                .map(f64::from)
                .map(|x| [1e4 * x, -2e4, 3e3 * (x - 2.5)])
                .collect(),
        );
        let before = s.clone();
        let step = s.kick_drift(dt);
        let mut largest = 0.0_f64;
        for (p, q) in before.iter().zip(s.iter()) {
            for k in 0..3 {
                let v = p.velocity()[k] + 0.5 * dt * units::acceleration(p.force()[k], p.mass());
                assert_eq!(q.velocity()[k], v);
                largest = largest.max((v * dt).abs());
                let moved = q.unwrapped([L; 3])[k] - p.unwrapped([L; 3])[k];
                assert!((moved - v * dt).abs() < 1e-12, "{moved} vs {}", v * dt);
                assert!((0.0..L).contains(&q.position()[k]));
            }
        }
        assert_eq!(step, largest);
        assert_ne!(s.images(), before.images(), "no particle crossed a face");
        let v = s.velocities().to_vec();
        s.kick(dt);
        for (p, v) in s.iter().zip(&v) {
            for ((now, before), f) in p.velocity().iter().zip(v).zip(p.force()) {
                let a = units::acceleration(f, p.mass());
                assert_eq!(*now, before + 0.5 * dt * a);
            }
        }
        // Without forces (before the first force pass) nothing moves.
        let mut fresh = store(2);
        assert_eq!(fresh.kick_drift(dt), 0.0);
        fresh.kick(dt);
        assert_eq!(fresh, store(2));
    }

    #[test]
    fn the_bulk_methods_change_every_particle() {
        let mut s = store(3);
        let state = s.save_positions_images();
        s.get_mut(2).set_image([7; 3]);
        s.get_mut(1).set_position([5.0; 3]);
        s.restore_positions_images(&state);
        assert_eq!(s.save_positions_images(), state);
        assert_eq!(s, store(3));
        s.scale_velocities(-1.0);
        assert_eq!(s.get(1).velocity(), [-1.0, 1.0, -0.5]);
        s.zero_velocities();
        assert!(s.iter().all(|p| p.velocity() == [0.0; 3]));
        s.set_coordination(&[3.0, 4.0, 5.0]);
        assert_eq!((s.get(2).cn_old(), s.get(2).cn_new()), (5.0, 5.0));
        let forces = s.take_forces();
        assert_eq!(forces, Vec::<[f64; 3]>::new());
        s.put_forces(vec![[1.0; 3]; 3]);
        assert_eq!(s.forces().len(), 3);
        s.clear();
        assert!(s.is_empty() && s.forces().is_empty());
    }
}
