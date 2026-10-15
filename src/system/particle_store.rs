//! The particles of a box ([`ParticleStore`]): one store with one array per
//! property, all private to this module. The rest of the code reads and
//! changes one particle at a time through the views [`ParticleRef`] and
//! [`ParticleMut`], moves whole particles in and out as the owned
//! [`Particle`], reads whole arrays as slices, and changes all of them at
//! once through the bulk methods, which keep the arrays aligned.

use super::{Particle, wrap_into_box};
use crate::units;

/// The whole particles of a box and their forces, one array per property
/// (all of one length, except `forces`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ParticleStore {
    positions: Vec<[f64; 3]>,
    velocities: Vec<[f64; 3]>,
    images: Vec<[i32; 3]>,
    masses: Vec<f64>,
    species: Vec<u32>,
    cn_old: Vec<f64>,
    cn_new: Vec<f64>,
    /// The forces of the last force pass in Kelvin/Angstrom, one per
    /// particle; empty before the first pass. Insertions and removals
    /// keep them aligned once there.
    forces: Vec<[f64; 3]>,
}

/// One particle of a [`ParticleStore`] store, read only.
#[derive(Debug, Clone, Copy)]
pub struct ParticleRef<'a> {
    store: &'a ParticleStore,
    index: usize,
    /// The position and the species, read once when the view is made:
    /// the walks read them for every candidate without a further index
    /// check.
    position: [f64; 3],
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
        self.position
    }

    /// The velocity in Angstrom/fs.
    #[inline]
    pub fn velocity(self) -> [f64; 3] {
        self.store.velocities[self.index]
    }

    /// The box crossings per axis since the particle was created.
    #[inline]
    pub fn image(self) -> [i32; 3] {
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
        let image = self.image();
        [0, 1, 2].map(|k| self.position[k] + bl[k] * f64::from(image[k]))
    }

    /// The particle as an owned value.
    pub fn to_particle(self) -> Particle {
        self.store.particle(self.index)
    }
}

impl ParticleMut<'_> {
    /// The position in Angstrom.
    #[inline]
    pub fn position(&self) -> [f64; 3] {
        self.store.positions[self.index]
    }

    /// The velocity in Angstrom/fs.
    #[inline]
    pub fn velocity(&self) -> [f64; 3] {
        self.store.velocities[self.index]
    }

    /// The box crossings per axis.
    #[inline]
    pub fn image(&self) -> [i32; 3] {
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

    /// Set the position (inside the primary box; see
    /// [`ParticleMut::move_to`] for one that may lie outside).
    #[inline]
    pub fn set_position(&mut self, position: [f64; 3]) {
        self.store.positions[self.index] = position;
    }

    /// Set the position to `position` wrapped into the primary box of
    /// edges `bl`, adding the crossings to the image counts.
    pub fn move_to(&mut self, position: [f64; 3], bl: [f64; 3]) {
        let s = &mut *self.store;
        s.positions[self.index] = position;
        wrap_into_box(&mut s.positions[self.index], &mut s.images[self.index], bl);
    }

    /// The position, writable (inside the primary box).
    #[inline]
    pub fn position_mut(&mut self) -> &mut [f64; 3] {
        &mut self.store.positions[self.index]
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
    pub fn set_image(&mut self, image: [i32; 3]) {
        self.store.images[self.index] = image;
    }

    /// The image counts, writable.
    #[inline]
    pub fn image_mut(&mut self) -> &mut [i32; 3] {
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
    /// An empty store.
    pub fn new() -> ParticleStore {
        ParticleStore::default()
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
            position: self.positions[index],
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
            move |(index, (&position, &species))| ParticleRef {
                store: self,
                index,
                position,
                species: species as usize,
            },
        )
    }

    /// Particle `index` as an owned value.
    fn particle(&self, index: usize) -> Particle {
        Particle {
            position: self.positions[index],
            velocity: self.velocities[index],
            image: self.images[index],
            mass: self.masses[index],
            species: self.species[index] as usize,
            cn_old: self.cn_old[index],
            cn_new: self.cn_new[index],
        }
    }

    /// Append `particle` (with a zero force once forces exist). It moves
    /// in by value, as a particle leaves by value in
    /// [`ParticleStore::swap_remove`].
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
        self.positions.push(position);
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
        Particle {
            position: self.positions.swap_remove(index),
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

    /// The positions, one per particle.
    pub fn positions(&self) -> &[[f64; 3]] {
        &self.positions
    }

    /// The velocities, one per particle.
    pub fn velocities(&self) -> &[[f64; 3]] {
        &self.velocities
    }

    /// The image counts, one per particle.
    pub fn images(&self) -> &[[i32; 3]] {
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

    /// Wrap every position into the primary box of edges `bl`, counting
    /// the crossings in the images.
    pub fn wrap_positions(&mut self, bl: [f64; 3]) {
        for (position, image) in self.positions.iter_mut().zip(&mut self.images) {
            wrap_into_box(position, image, bl);
        }
    }

    /// Multiply every position by `scale` (a volume move).
    pub fn scale_positions(&mut self, scale: f64) {
        for position in &mut self.positions {
            for c in position {
                *c *= scale;
            }
        }
    }

    /// Every position, in order.
    pub fn save_positions(&self) -> Vec<[f64; 3]> {
        self.positions.clone()
    }

    /// Set the positions to `positions` (from [`ParticleStore::save_positions`]).
    pub fn restore_positions(&mut self, positions: &[[f64; 3]]) {
        for (p, &position) in self.positions.iter_mut().zip(positions) {
            *p = position;
        }
    }

    /// Every position with its image counts, in order.
    pub fn save_positions_images(&self) -> Vec<([f64; 3], [i32; 3])> {
        self.positions
            .iter()
            .copied()
            .zip(self.images.iter().copied())
            .collect()
    }

    /// Set the positions and image counts to `state` (from
    /// [`ParticleStore::save_positions_images`]).
    pub fn restore_positions_images(&mut self, state: &[([f64; 3], [i32; 3])]) {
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
    /// `x += v dt`, wrapped into the primary box of edges `bl` with the
    /// crossings added to the images. Returns the largest per-axis drift
    /// `|v dt|`.
    pub fn kick_drift(&mut self, dt: f64, bl: [f64; 3]) -> f64 {
        let mut step = 0.0_f64;
        for ((((position, velocity), image), &mass), force) in self
            .positions
            .iter_mut()
            .zip(&mut self.velocities)
            .zip(&mut self.images)
            .zip(&self.masses)
            .zip(&self.forces)
        {
            for ((x, v), &f) in position.iter_mut().zip(velocity.iter_mut()).zip(force) {
                *v += 0.5 * dt * units::acceleration(f, mass);
                *x += *v * dt;
                step = step.max((*v * dt).abs());
            }
            wrap_drift(position, image, bl);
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

/// [`wrap_into_box`] for a drifted position, with the same result: a
/// coordinate less than one edge outside the box moves by one edge.
/// Above the box, `x - bl` is exact (Sterbenz, `bl <= x < 2 bl`), as is
/// the remainder of `wrap_into_box`; below it, `x + bl` rounds as the
/// remainder does, and a sum rounded up to `bl` becomes 0 with the image
/// unchanged. Coordinates farther out (and NaN) take `wrap_into_box`.
#[inline]
fn wrap_drift(position: &mut [f64; 3], image: &mut [i32; 3], bl: [f64; 3]) {
    let mut far = false;
    for ((x, img), bl) in position.iter_mut().zip(image.iter_mut()).zip(bl) {
        if *x >= bl && *x < 2.0 * bl {
            *x -= bl;
            *img = img.saturating_add(1);
        } else if *x < 0.0 && *x > -bl {
            let w = *x + bl;
            if w < bl {
                *x = w;
                *img = img.saturating_sub(1);
            } else {
                *x = 0.0;
            }
        } else if !(0.0..bl).contains(x) {
            far = true;
        }
    }
    if far {
        wrap_into_box(position, image, bl);
    }
}

impl From<Vec<Particle>> for ParticleStore {
    fn from(particles: Vec<Particle>) -> ParticleStore {
        let mut store = ParticleStore::new();
        for particle in particles {
            store.push(particle);
        }
        store
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
        ParticleStore::from(
            (0..n)
                .map(|i| particle(i as f64, i % 2))
                .collect::<Vec<_>>(),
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
        assert_eq!(ParticleStore::from(owned.clone()), s);
        let mut t = ParticleStore::new();
        for p in s.iter() {
            t.push(p.to_particle());
        }
        assert_eq!(t, s);
        let mut u = store(2);
        u.clone_from(&s);
        assert_eq!(u, s.clone());
    }

    #[test]
    fn move_to_wraps_like_wrap_into_box() {
        let bl = [10.0, 10.0, 10.0];
        let mut s = store(1);
        let target = [12.5, -0.5, 9.99];
        s.get_mut(0).move_to(target, bl);
        let (mut position, mut image) = (target, [1, 0, -1]);
        wrap_into_box(&mut position, &mut image, bl);
        assert_eq!((s.get(0).position(), s.get(0).image()), (position, image));
    }

    #[test]
    fn the_drift_wrap_matches_wrap_into_box_bit_for_bit() {
        // Inside, just outside, one edge out, exactly on the edges, far
        // out, and a negative coordinate whose `x + bl` rounds up to `bl`.
        let bl = 7.3;
        let tiny = -1e-17;
        assert_eq!(tiny + bl, bl);
        let xs = [
            0.0,
            -0.0,
            1.2,
            bl - 1e-12,
            bl,
            bl + 0.4,
            2.0 * bl - 1e-12,
            2.0 * bl,
            3.7 * bl,
            -0.3,
            -bl + 1e-12,
            -bl,
            -2.5 * bl,
            tiny,
            f64::NAN,
        ];
        for &x in &xs {
            let (mut a, mut ia) = ([x, 1.0, x], [3, 0, -2]);
            let (mut b, mut ib) = (a, ia);
            wrap_drift(&mut a, &mut ia, [bl; 3]);
            wrap_into_box(&mut b, &mut ib, [bl; 3]);
            assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits), "x = {x}");
            assert_eq!(ia, ib, "x = {x}");
        }
    }

    #[test]
    fn kick_drift_and_kick_are_the_per_particle_verlet_steps() {
        // Against the half kick, drift and `move_to` of every particle:
        // bit-identical, with positions crossing the faces of the box.
        let bl = [3.0, 4.0, 5.0];
        let dt = 2.0;
        let mut s = store(6);
        s.wrap_positions(bl);
        s.put_forces(
            (0..6)
                .map(f64::from)
                .map(|x| [1e4 * x, -2e4, 3e3 * (x - 2.5)])
                .collect(),
        );
        let images = s.images().to_vec();
        let mut expected = s.clone();
        let mut step = 0.0_f64;
        for i in 0..6 {
            let mut p = expected.get_mut(i);
            let (mut v, mut x) = (p.velocity(), p.position());
            for ((v, x), f) in v.iter_mut().zip(x.iter_mut()).zip(p.force()) {
                *v += 0.5 * dt * units::acceleration(f, p.mass());
                *x += *v * dt;
                step = step.max((*v * dt).abs());
            }
            p.set_velocity(v);
            p.move_to(x, bl);
        }
        assert_eq!(s.kick_drift(dt, bl), step);
        assert_ne!(s.images(), images, "no particle crossed a face");
        assert_eq!(s, expected);
        for i in 0..6 {
            let mut p = expected.get_mut(i);
            let mut v = p.velocity();
            for (v, f) in v.iter_mut().zip(p.force()) {
                *v += 0.5 * dt * units::acceleration(f, p.mass());
            }
            p.set_velocity(v);
        }
        s.kick(dt);
        assert_eq!(s, expected);
        // Without forces (before the first force pass) nothing moves.
        let mut fresh = store(2);
        assert_eq!(fresh.kick_drift(dt, bl), 0.0);
        fresh.kick(dt);
        assert_eq!(fresh, store(2));
    }

    #[test]
    fn the_bulk_methods_change_every_particle() {
        let mut s = store(3);
        let saved = s.save_positions();
        let state = s.save_positions_images();
        s.scale_positions(2.0);
        assert_eq!(s.get(1).position(), [2.0, 4.0, 6.0]);
        s.restore_positions(&saved);
        assert_eq!(s.save_positions(), saved);
        s.get_mut(2).set_image([7; 3]);
        s.restore_positions_images(&state);
        assert_eq!(s.save_positions_images(), state);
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
