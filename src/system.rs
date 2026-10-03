//! Object-oriented port of `FORTRAN/Source/commons.inc`: the global
//! simulation state.
//!
//! The FORTRAN code shares flat arrays (`Rx`, `Ry`, `Rz`, `Ibox`, `Box`,
//! ...) between all subroutines through the common block `/Mycomms/`. Here
//! that state is packaged into objects:
//!
//! - [`Ensemble`]: the overarching simulation, holding one [`System`] per
//!   simulation box plus the settings shared by all of them (temperature,
//!   component name, RNG).
//! - [`System`]: one simulation box with its particles and its energy
//!   and virial.
//! - [`SimulationBox`]: the geometry of one box (lengths x, y, z).
//! - [`Particle`]: all particle-specific properties (name, position, mass).
//!
//! The particles of a system are kept in one contiguous, packed
//! `Vec<Particle>` (an array of structs). That is less efficient to
//! vectorize than the flat FORTRAN arrays, but the data packaging is
//! easier to maintain.
//!
//! All box and particle indices are 0-based in this port (the FORTRAN code
//! is 1-based): systems run over `0..nbox`, particles over
//! `0..system.npart()`.
//!
//! The MT19937 random number generator is the one deliberate difference
//! with the FORTRAN code: instead of `randomnumber.f` / `ran_uniform.f` we
//! use the `rand_mt` crate through the `rand` crate.

use crate::selectint::selectint;
use rand::RngExt;
use rand_mt::Mt;

/// Maximum number of particles (`Parameter (Maxpart = 512)`).
pub const MAXPART: usize = 512;

/// One particle: all particle-specific properties.
#[derive(Debug, Clone)]
pub struct Particle {
    /// Name of the component this particle belongs to.
    pub name: String,
    /// Position `(x, y, z)`.
    pub position: [f64; 3],
    /// Mass (Lennard-Jones units: 1.0).
    pub mass: f64,
}

impl Particle {
    /// A particle of component `name` at `position`, with unit mass.
    pub fn new(name: &str, position: [f64; 3]) -> Particle {
        Particle {
            name: name.to_string(),
            position,
            mass: 1.0,
        }
    }
}

/// The simulation box of a system (the FORTRAN array `Box`).
#[derive(Debug, Clone)]
pub struct SimulationBox {
    /// Box lengths `(x, y, z)`. The simulation is cubic, so all three are
    /// equal; they are kept as an array to make the three lengths explicit.
    pub lengths: [f64; 3],
}

impl SimulationBox {
    /// A cubic box with `length` in all three directions.
    pub fn new(length: f64) -> SimulationBox {
        SimulationBox {
            lengths: [length; 3],
        }
    }

    /// The box length (`x = y = z`; only meaningful for a cubic box).
    pub fn length(&self) -> f64 {
        self.lengths[0]
    }

    /// The box volume `x * y * z` (FORTRAN `Box**3`).
    pub fn volume(&self) -> f64 {
        self.lengths[0] * self.lengths[1] * self.lengths[2]
    }

    /// Change the length of the cubic box in all three directions.
    pub fn set_length(&mut self, length: f64) {
        self.lengths = [length; 3];
    }
}

/// One simulation box with its particles: the per-box slice of the common
/// block `/Mycomms/`. A system contains exactly one [`SimulationBox`].
#[derive(Debug, Clone)]
pub struct System {
    /// System (box) id: the 0-based index of this system in the ensemble.
    pub id: usize,
    /// The single simulation box of this system.
    pub box_: SimulationBox,
    /// The particles of this system, in one contiguous packed array
    /// (FORTRAN `Rx`/`Ry`/`Rz`/`Ibox` for this box).
    pub particles: Vec<Particle>,
    /// Cut-off energy (`Ecut`): Lennard-Jones potential at the cut-off.
    pub ecut: f64,
    /// Cut-off radius squared (`Rcutsq`).
    pub rcutsq: f64,
    /// Total energy of the system (`Etotal`).
    pub etotal: f64,
    /// Total virial of the system (`Vtotal`).
    pub vtotal: f64,
}

impl System {
    /// An empty system with id `id` and a cubic box of edge `length`.
    /// The cut-off must be set with [`System::set_lj_cutoff`].
    pub fn new(id: usize, length: f64) -> System {
        System {
            id,
            box_: SimulationBox::new(length),
            particles: Vec::new(),
            ecut: 0.0,
            rcutsq: 0.0,
            etotal: 0.0,
            vtotal: 0.0,
        }
    }

    /// Number of particles in this system (`Npbox`).
    pub fn npart(&self) -> usize {
        self.particles.len()
    }

    /// Add a particle to this system.
    pub fn add_particle(&mut self, particle: Particle) {
        self.particles.push(particle);
    }

    /// Remove the particle with local index `index`, moving the last
    /// particle into its slot so the array stays contiguous, and return
    /// the removed particle.
    pub fn remove_particle(&mut self, index: usize) -> Particle {
        self.particles.swap_remove(index)
    }

    /// Number density: particles per unit of volume.
    pub fn density(&self) -> f64 {
        self.npart() as f64 / self.box_.volume()
    }

    /// Set the cut-off radius and cut-off energy as in `mc.f`:
    /// `Rcutsq = (2.5)^2`, `Ecut = 4*inv6*(inv6 - 1)` with `inv6 = 1/2.5^6`
    /// (the shifted Lennard-Jones potential at the cut-off).
    pub fn set_lj_cutoff(&mut self) {
        self.rcutsq = 2.5f64 * 2.5;
        let inv6 = 1.0 / self.rcutsq.powi(3);
        self.ecut = 4.0 * inv6 * (inv6 - 1.0);
    }
}

/// The overarching simulation: one [`System`] per simulation box, plus the
/// settings shared by all systems.
pub struct Ensemble {
    /// The simulation boxes (`Nbox`: 2 for the Gibbs ensemble, 1 for the
    /// others); the number of boxes is `systems.len()`.
    pub systems: Vec<System>,
    /// Name of the single component: the name of every particle.
    pub component_name: String,
    /// 1 / temperature (`Beta`).
    pub beta: f64,
    /// Random number generator (MT19937 via the `rand_mt` crate).
    pub rng: Mt,
}

impl Ensemble {
    /// An ensemble with one empty system per entry of `box_lengths`, at
    /// temperature `temp`, with RNG `seed` and a single component
    /// `component_name`. The cut-off must be set with
    /// [`Ensemble::set_lj_cutoff`].
    pub fn new(nbox_lengths: &[f64], temp: f64, seed: u32, component_name: &str) -> Ensemble {
        Ensemble {
            systems: nbox_lengths
                .iter()
                .enumerate()
                .map(|(id, &length)| System::new(id, length))
                .collect(),
            component_name: component_name.to_string(),
            beta: 1.0 / temp,
            rng: Mt::new(seed),
        }
    }

    /// Number of simulation boxes (`Nbox`).
    pub fn nbox(&self) -> usize {
        self.systems.len()
    }

    /// Total number of particles over all systems (`Npart`).
    pub fn npart(&self) -> usize {
        self.systems.iter().map(|s| s.npart()).sum()
    }

    /// Set the Lennard-Jones cut-off of every system (see
    /// [`System::set_lj_cutoff`]).
    pub fn set_lj_cutoff(&mut self) {
        for sys in &mut self.systems {
            sys.set_lj_cutoff();
        }
    }

    /// Uniform random number in [0, 1): the port of `Randomnumber()` /
    /// `Ran_Uniform()`, now backed by MT19937.
    pub fn random(&mut self) -> f64 {
        self.rng.random()
    }

    /// Map a global particle index (counted over all systems) to
    /// `(system index, index within that system)`.
    pub fn locate(&self, global: usize) -> (usize, usize) {
        let mut remaining = global;
        for (i, sys) in self.systems.iter().enumerate() {
            if remaining < sys.particles.len() {
                return (i, remaining);
            }
            remaining -= sys.particles.len();
        }
        // Unreachable for global < self.npart().
        (
            self.systems.len() - 1,
            self.systems.last().map(|s| s.npart()).unwrap_or(0),
        )
    }

    /// Select a random particle from all systems (the FORTRAN
    /// `Ipart = 1 + Int(Dble(Npart)*Randomnumber())`), returning
    /// `(system index, index within that system)`. Only call this on a
    /// non-empty ensemble.
    pub fn select_particle(&mut self) -> (usize, usize) {
        let total = self.npart();
        let global = selectint(&mut self.rng, total);
        self.locate(global)
    }
}

/// Test helpers shared by the unit tests of the other modules.
#[cfg(test)]
pub(crate) mod testing {
    use super::*;

    /// The first `npart` points of a simple cubic lattice in a box of
    /// edge `box_len`.
    fn lattice(npart: usize, box_len: f64) -> Vec<[f64; 3]> {
        let n = (npart as f64).cbrt().ceil() as usize;
        let step = box_len / n as f64;
        let mut positions = Vec::new();
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    if positions.len() < npart {
                        positions.push([
                            (ix as f64 + 0.5) * step,
                            (iy as f64 + 0.5) * step,
                            (iz as f64 + 0.5) * step,
                        ]);
                    }
                }
            }
        }
        positions
    }

    /// A single-box ensemble with `npart` particles on a simple cubic
    /// lattice, box of edge `box_len`, temperature `temp`, RNG `seed`.
    pub fn test_ensemble(npart: usize, box_len: f64, temp: f64, seed: u32) -> Ensemble {
        let mut e = Ensemble::new(&[box_len], temp, seed, "LJ");
        e.set_lj_cutoff();
        for position in lattice(npart, box_len) {
            e.systems[0].add_particle(Particle::new("LJ", position));
        }
        e
    }

    /// A two-box (Gibbs) ensemble with `n0` particles in box 0 and `n1`
    /// particles in box 1, both boxes of edge `box_len`, temperature
    /// `temp`, RNG `seed`.
    pub fn test_gibbs_ensemble(
        n0: usize,
        n1: usize,
        box_len: f64,
        temp: f64,
        seed: u32,
    ) -> Ensemble {
        let mut e = Ensemble::new(&[box_len, box_len], temp, seed, "LJ");
        e.set_lj_cutoff();
        for position in lattice(n0, box_len) {
            e.systems[0].add_particle(Particle::new("LJ", position));
        }
        for position in lattice(n1, box_len) {
            e.systems[1].add_particle(Particle::new("LJ", position));
        }
        e
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};

    #[test]
    fn particle_new_sets_the_properties() {
        let p = Particle::new("LJ", [1.0, 2.0, 3.0]);
        assert_eq!(p.name, "LJ");
        assert_eq!(p.position, [1.0, 2.0, 3.0]);
        assert_eq!(p.mass, 1.0);
    }

    #[test]
    fn simulation_box_is_cubic_and_computes_volume() {
        let mut b = SimulationBox::new(8.0);
        assert_eq!(b.lengths, [8.0; 3]);
        assert_eq!(b.length(), 8.0);
        assert_eq!(b.volume(), 512.0);
        b.set_length(9.0);
        assert_eq!(b.lengths, [9.0; 3]);
        assert_eq!(b.volume(), 729.0);
    }

    #[test]
    fn system_starts_empty_and_counts_particles() {
        let mut s = System::new(1, 8.0);
        assert_eq!(s.id, 1);
        assert_eq!(s.npart(), 0);
        assert_eq!(s.etotal, 0.0);
        assert_eq!(s.vtotal, 0.0);
        s.add_particle(Particle::new("LJ", [0.0; 3]));
        s.add_particle(Particle::new("LJ", [1.0; 3]));
        assert_eq!(s.npart(), 2);
        assert_eq!(s.density(), 2.0 / 512.0);
    }

    #[test]
    fn remove_particle_keeps_the_array_contiguous() {
        let mut s = System::new(0, 8.0);
        for i in 0..3 {
            s.add_particle(Particle::new("LJ", [i as f64; 3]));
        }
        let removed = s.remove_particle(0);
        assert_eq!(removed.position, [0.0; 3]);
        assert_eq!(s.npart(), 2);
        // The last particle moved into the removed slot.
        assert_eq!(s.particles[0].position, [2.0; 3]);
        assert_eq!(s.particles[1].position, [1.0; 3]);
    }

    #[test]
    fn ensemble_holds_one_system_per_box() {
        let e = Ensemble::new(&[8.0, 9.0], 0.5, 42, "LJ");
        assert_eq!(e.nbox(), 2);
        assert_eq!(e.npart(), 0);
        assert_eq!(e.systems[0].id, 0);
        assert_eq!(e.systems[1].id, 1);
        assert_eq!(e.systems[0].box_.length(), 8.0);
        assert_eq!(e.systems[1].box_.length(), 9.0);
        assert_eq!(e.component_name, "LJ");
        assert_eq!(e.beta, 2.0);
    }

    #[test]
    fn locate_maps_global_indices_to_systems() {
        let e = test_gibbs_ensemble(3, 2, 8.0, 1.0, 1);
        assert_eq!(e.npart(), 5);
        assert_eq!(e.locate(0), (0, 0));
        assert_eq!(e.locate(2), (0, 2));
        assert_eq!(e.locate(3), (1, 0));
        assert_eq!(e.locate(4), (1, 1));
    }

    #[test]
    fn lj_cutoff_matches_fortran() {
        // mc.f: Rcutsq = (2.5d0)**2, Ecut = Rcutsq**3; Ecut = 1/Ecut;
        //      Ecut = 4*Ecut*(Ecut-1)
        let mut e = Ensemble::new(&[8.0], 1.0, 0, "LJ");
        e.set_lj_cutoff();
        assert_eq!(e.systems[0].rcutsq, 6.25);
        let inv6 = 1.0f64 / 2.5f64.powi(6);
        assert_eq!(e.systems[0].ecut, 4.0 * inv6 * (inv6 - 1.0));
        // The Lennard-Jones potential at the cut-off radius.
        assert!((e.systems[0].ecut - 4.0 * (inv6 * inv6 - inv6)).abs() < 1e-15);
    }

    #[test]
    fn random_is_in_unit_interval_and_reproducible() {
        let mut a = test_ensemble(0, 8.0, 1.0, 123);
        let mut b = test_ensemble(0, 8.0, 1.0, 123);
        for _ in 0..1000 {
            let x = a.random();
            let y = b.random();
            assert_eq!(x, y);
            assert!((0.0..1.0).contains(&x));
        }
        let mut c = test_ensemble(0, 8.0, 1.0, 124);
        assert_ne!(a.random(), c.random());
    }

    #[test]
    fn random_matches_direct_mt19937_stream() {
        let mut e = test_ensemble(0, 8.0, 2.0, 7);
        let mut mt = Mt::new(7);
        for _ in 0..10 {
            let direct: f64 = mt.random();
            assert_eq!(e.random(), direct);
        }
    }
}
