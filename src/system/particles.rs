//! The particles of a box ([`Particles`]): one store whose data is
//! private to this module. The rest of the code reads and changes one
//! particle at a time through the views [`ParticleRef`] and
//! [`ParticleMut`], moves whole particles in and out as the owned
//! [`Particle`], and changes all of them at once through the bulk
//! methods, which keep the particles and their forces aligned.

use super::{Particle, wrap_into_box};

/// The whole particles of a box and their forces.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Particles {
    particles: Vec<Particle>,
    /// The forces of the last force pass in Kelvin/Angstrom, one per
    /// particle; empty before the first pass. Insertions and removals
    /// keep them aligned once there.
    forces: Vec<[f64; 3]>,
}

/// One particle of a [`Particles`] store, read only.
#[derive(Debug, Clone, Copy)]
pub struct ParticleRef<'a> {
    store: &'a Particles,
    index: usize,
    /// The particle itself, found once when the view is made: the reads
    /// of the walks need no further index check.
    particle: &'a Particle,
}

/// One particle of a [`Particles`] store, writable.
#[derive(Debug)]
pub struct ParticleMut<'a> {
    store: &'a mut Particles,
    index: usize,
}

impl<'a> ParticleRef<'a> {
    #[inline]
    fn particle(self) -> &'a Particle {
        self.particle
    }

    /// The index of the particle in its box.
    pub fn index(self) -> usize {
        self.index
    }

    /// The position in Angstrom, inside the primary box `[0, L)`.
    #[inline]
    pub fn position(self) -> [f64; 3] {
        self.particle().position
    }

    /// The velocity in Angstrom/fs.
    #[inline]
    pub fn velocity(self) -> [f64; 3] {
        self.particle().velocity
    }

    /// The box crossings per axis since the particle was created.
    #[inline]
    pub fn image(self) -> [i32; 3] {
        self.particle().image
    }

    /// The mass in amu.
    #[inline]
    pub fn mass(self) -> f64 {
        self.particle().mass
    }

    /// The index of the species (component).
    #[inline]
    pub fn species(self) -> usize {
        self.particle().species
    }

    /// The committed coordination number (Kick potentials).
    #[inline]
    pub fn cn_old(self) -> f64 {
        self.particle().cn_old
    }

    /// The trial coordination number of the move in progress.
    #[inline]
    pub fn cn_new(self) -> f64 {
        self.particle().cn_new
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
        self.particle().unwrapped(bl)
    }

    /// The particle as an owned value.
    pub fn to_particle(self) -> Particle {
        self.particle().clone()
    }
}

impl ParticleMut<'_> {
    #[inline]
    fn particle(&self) -> &Particle {
        &self.store.particles[self.index]
    }

    #[inline]
    fn particle_mut(&mut self) -> &mut Particle {
        &mut self.store.particles[self.index]
    }

    /// The position in Angstrom.
    #[inline]
    pub fn position(&self) -> [f64; 3] {
        self.particle().position
    }

    /// The velocity in Angstrom/fs.
    #[inline]
    pub fn velocity(&self) -> [f64; 3] {
        self.particle().velocity
    }

    /// The box crossings per axis.
    #[inline]
    pub fn image(&self) -> [i32; 3] {
        self.particle().image
    }

    /// The mass in amu.
    #[inline]
    pub fn mass(&self) -> f64 {
        self.particle().mass
    }

    /// The index of the species (component).
    #[inline]
    pub fn species(&self) -> usize {
        self.particle().species
    }

    /// The committed coordination number.
    #[inline]
    pub fn cn_old(&self) -> f64 {
        self.particle().cn_old
    }

    /// The trial coordination number.
    #[inline]
    pub fn cn_new(&self) -> f64 {
        self.particle().cn_new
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
        self.particle_mut().position = position;
    }

    /// Set the position to `position` wrapped into the primary box of
    /// edges `bl`, adding the crossings to the image counts.
    pub fn move_to(&mut self, position: [f64; 3], bl: [f64; 3]) {
        let p = self.particle_mut();
        p.position = position;
        wrap_into_box(&mut p.position, &mut p.image, bl);
    }

    /// The position, writable (inside the primary box).
    #[inline]
    pub fn position_mut(&mut self) -> &mut [f64; 3] {
        &mut self.particle_mut().position
    }

    /// Set the velocity.
    #[inline]
    pub fn set_velocity(&mut self, velocity: [f64; 3]) {
        self.particle_mut().velocity = velocity;
    }

    /// The velocity, writable.
    #[inline]
    pub fn velocity_mut(&mut self) -> &mut [f64; 3] {
        &mut self.particle_mut().velocity
    }

    /// Set the image counts.
    #[inline]
    pub fn set_image(&mut self, image: [i32; 3]) {
        self.particle_mut().image = image;
    }

    /// The image counts, writable.
    #[inline]
    pub fn image_mut(&mut self) -> &mut [i32; 3] {
        &mut self.particle_mut().image
    }

    /// Set the committed coordination number.
    #[inline]
    pub fn set_cn_old(&mut self, cn: f64) {
        self.particle_mut().cn_old = cn;
    }

    /// Set the trial coordination number.
    #[inline]
    pub fn set_cn_new(&mut self, cn: f64) {
        self.particle_mut().cn_new = cn;
    }
}

impl Particles {
    /// An empty store.
    pub fn new() -> Particles {
        Particles::default()
    }

    /// The number of particles.
    #[inline]
    pub fn len(&self) -> usize {
        self.particles.len()
    }

    /// Whether the store holds no particle.
    pub fn is_empty(&self) -> bool {
        self.particles.is_empty()
    }

    /// Particle `index`, read only.
    #[inline]
    pub fn get(&self, index: usize) -> ParticleRef<'_> {
        ParticleRef {
            store: self,
            index,
            particle: &self.particles[index],
        }
    }

    /// Particle `index`, writable.
    #[inline]
    pub fn get_mut(&mut self, index: usize) -> ParticleMut<'_> {
        ParticleMut { store: self, index }
    }

    /// Every particle in order, read only.
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = ParticleRef<'_>> + ExactSizeIterator {
        self.particles
            .iter()
            .enumerate()
            .map(move |(index, particle)| ParticleRef {
                store: self,
                index,
                particle,
            })
    }

    /// Append `particle` (with a zero force once forces exist).
    pub fn push(&mut self, particle: Particle) {
        if !self.forces.is_empty() && self.forces.len() == self.particles.len() {
            self.forces.push([0.0; 3]);
        }
        self.particles.push(particle);
    }

    /// Remove particle `index`, moving the last particle (with its
    /// force) into its slot.
    pub fn swap_remove(&mut self, index: usize) -> Particle {
        if self.forces.len() == self.particles.len() && index < self.forces.len() {
            self.forces.swap_remove(index);
        }
        self.particles.swap_remove(index)
    }

    /// Remove every particle and the forces.
    pub fn clear(&mut self) {
        self.particles.clear();
        self.forces.clear();
    }

    /// Keep the first `len` particles (and their forces).
    pub fn truncate(&mut self, len: usize) {
        self.particles.truncate(len);
        self.forces.truncate(len);
    }

    /// The particles as owned values, in order.
    pub fn to_vec(&self) -> Vec<Particle> {
        self.particles.clone()
    }

    /// Wrap every position into the primary box of edges `bl`, counting
    /// the crossings in the images.
    pub fn wrap_positions(&mut self, bl: [f64; 3]) {
        for p in &mut self.particles {
            wrap_into_box(&mut p.position, &mut p.image, bl);
        }
    }

    /// Multiply every position by `scale` (a volume move).
    pub fn scale_positions(&mut self, scale: f64) {
        for p in &mut self.particles {
            for c in &mut p.position {
                *c *= scale;
            }
        }
    }

    /// Every position, in order.
    pub fn save_positions(&self) -> Vec<[f64; 3]> {
        self.particles.iter().map(|p| p.position).collect()
    }

    /// Set the positions to `positions` (from [`Particles::save_positions`]).
    pub fn restore_positions(&mut self, positions: &[[f64; 3]]) {
        for (p, &position) in self.particles.iter_mut().zip(positions) {
            p.position = position;
        }
    }

    /// Every position with its image counts, in order.
    pub fn save_positions_images(&self) -> Vec<([f64; 3], [i32; 3])> {
        self.particles
            .iter()
            .map(|p| (p.position, p.image))
            .collect()
    }

    /// Set the positions and image counts to `state` (from
    /// [`Particles::save_positions_images`]).
    pub fn restore_positions_images(&mut self, state: &[([f64; 3], [i32; 3])]) {
        for (p, &(position, image)) in self.particles.iter_mut().zip(state) {
            p.position = position;
            p.image = image;
        }
    }

    /// Set every velocity to zero.
    pub fn zero_velocities(&mut self) {
        for p in &mut self.particles {
            p.velocity = [0.0; 3];
        }
    }

    /// Multiply every velocity by `alpha`.
    pub fn scale_velocities(&mut self, alpha: f64) {
        for p in &mut self.particles {
            for v in &mut p.velocity {
                *v *= alpha;
            }
        }
    }

    /// Set the committed and the trial coordination number of every
    /// particle to `counts`.
    pub fn set_coordination(&mut self, counts: &[f64]) {
        for (p, &n) in self.particles.iter_mut().zip(counts) {
            p.cn_old = n;
            p.cn_new = n;
        }
    }

    /// The forces of the last force pass, one per particle (empty before
    /// the first).
    pub fn forces(&self) -> &[[f64; 3]] {
        &self.forces
    }

    /// Take the forces out, leaving none: a force pass fills them while
    /// it walks the particles, then hands them back with
    /// [`Particles::put_forces`].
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
}

impl From<Vec<Particle>> for Particles {
    fn from(particles: Vec<Particle>) -> Particles {
        Particles {
            particles,
            forces: Vec::new(),
        }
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

    fn store(n: usize) -> Particles {
        Particles::from(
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
        assert_eq!(Particles::from(owned.clone()), s);
        let mut t = Particles::new();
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
