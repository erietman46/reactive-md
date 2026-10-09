//! Object-oriented port of `FORTRAN_SMIT_VLUGT/Source/commons.inc`: the global
//! simulation state.
//!
//! The FORTRAN code shares flat arrays (`Rx`, `Ry`, `Rz`, `Ibox`, `Box`,
//! ...) between all subroutines through the common block `/Mycomms/`. Here
//! that state is packaged into objects:
//!
//! - [`Ensemble`]: the overarching simulation, holding one [`System`] per
//!   simulation box plus the settings shared by all of them (temperature,
//!   the simulated [`Component`], RNG).
//! - [`System`]: one simulation box with its particles and its energy
//!   and virial.
//! - [`SimulationBox`]: the geometry of one box (lengths x, y, z).
//! - [`Particle`]: all particle-specific properties (name, position, mass,
//!   force field); [`Component`] is the template of the particles of one
//!   species.
//!
//! One file per type: `particle.rs` (Particle, Component),
//! `simulation_box.rs`, `ensemble.rs` and this file (System); the test
//! fixtures shared by the whole crate are in `testing.rs`.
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
//! The force field types a particle carries (`ForceField`,
//! `LennardJones`, `WangFrenkel` and the precomputed `PairPotential`
//! kernel) live in [`crate::potentials`], one module per potential.
//!
//! The MT19937 random number generator is the one deliberate difference
//! with the FORTRAN code: instead of `randomnumber.f` / `ran_uniform.f` we
//! use the `rand_mt` crate through the `rand` crate.
//!
//! Units are the RASPA3 unit system (see [`crate::units`]): lengths in
//! Angstrom, mass in amu, temperature in Kelvin, and energies in Kelvin
//! through the Boltzmann constant.

mod ensemble;
mod particle;
mod simulation_box;
#[cfg(test)]
pub(crate) mod testing;

pub use ensemble::Ensemble;
pub use particle::{Component, Particle};
pub use simulation_box::{SimulationBox, distance, distance2, wrap_into_box};

use crate::coordination::CoordinationPenalty;
use crate::neighbors::VerletList;
use crate::potentials::{ForceField, PairPotential};

/// The acceptance statistics of the trial moves of one system, per move
/// type: `[accepted, attempted]` counts (the FORTRAN `Av1`/`Av2`, here
/// kept per box - only the move itself knows which system it touched).
/// The moves count a trial only when it is actually attempted (an empty
/// donor box or a negative trial volume returns before the count).
///
/// - `translation`: the translation moves of the particles of this
///   box;
/// - `swap`: the Gibbs particle swaps, attributed to the donor box;
/// - `insertion` / `removal`: the muVT insertions and removals of this
///   (single) box, reported next to their combined `swap` rate;
/// - `volume`: the volume moves - NpT (this box) and Gibbs (the joint
///   exchange of both boxes, counted in each).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Acceptance {
    pub translation: [f64; 2],
    pub swap: [f64; 2],
    pub insertion: [f64; 2],
    pub removal: [f64; 2],
    pub volume: [f64; 2],
}

impl Acceptance {
    /// The acceptance fraction of one move type: accepted / attempted,
    /// 0 when nothing was attempted (the `0.5f64.max(...)` guard of the
    /// FORTRAN-style report).
    pub fn rate(count: &[f64; 2]) -> f64 {
        count[0] / 0.5f64.max(count[1])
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
    ///
    /// The array lives on the heap and grows dynamically (geometrically,
    /// so appends are amortized O(1) and the buffer stays contiguous -
    /// the same cache behavior as a fixed-size array, without the
    /// FORTRAN `Parameter (Maxpart = 512)` limit).
    pub particles: Vec<Particle>,
    /// The precomputed species pair-potential table (entry `(i, j)` is
    /// the kernel of species `i` and `j`): the same table is shared by
    /// every system, built once from the components at construction.
    pub pair_potentials: Vec<Vec<PairPotential>>,
    /// The Verlet neighbor list of this system (see `crate::neighbors`):
    /// derived, rebuildable state - the positions above stay the single
    /// source of truth. Rebuilt lazily: a dirty or stale list is
    /// rebuilt by the next `ensure_neighbor_list`.
    pub verlet: VerletList,
    /// The Verlet list of the coordination switch (Kick potentials
    /// only): the same maintenance as `verlet`, with the switch cut-off
    /// in place of the pair cut-off - a much shorter list, which the
    /// coordination counts walk (see `crate::neighbors`).
    pub verlet_coord: VerletList,
    /// Total energy of the system in Kelvin (`Etotal`).
    pub etotal: f64,
    /// Total virial of the system in Kelvin (`Vtotal`).
    pub vtotal: f64,
    /// The coordination penalty of a Kick component (`None` for every
    /// other potential): the many-body term of `crate::coordination`.
    pub coordination: Option<CoordinationPenalty>,
    /// The coordination virial of the committed configuration, refreshed
    /// once per cycle (0 without a coordination penalty). The pressure
    /// uses `vtotal + vcoord`.
    pub vcoord: f64,
    /// The particles whose trial coordination (`cn_new`) the move in
    /// progress has set: committed or restored when it ends.
    pub cn_touched: Vec<usize>,
    /// The fastest walk level the dynamic selection of
    /// `crate::neighbors::walk` may pick (the input's `MaxWalkLevel`):
    /// `List` (the default) allows everything, `Grid` forbids the list
    /// gather, `FullScan` forbids every structure - the
    /// pre-acceleration behavior, under which no list or grid is built
    /// at all. A forced [`WalkMode`](crate::neighbors::WalkMode) is
    /// explicit and unaffected.
    pub max_walk_level: crate::neighbors::WalkLevel,
    /// The acceptance statistics of the trial moves of this box, per
    /// move type (see [`Acceptance`]): the per-box split of the run's
    /// `Av1`/`Av2` totals.
    pub stats: Acceptance,
    /// The maximum displacement of the translation moves per species in
    /// Angstrom (Brick `Delta_Translation(Ib,Tm)`): adjusted towards 50%
    /// acceptance during the initialization cycles (see
    /// `crate::moves::update_deltas`). The largest of them sets the
    /// Verlet-list skin policy of every probe of this box.
    pub delta_translation: Vec<f64>,
    /// The maximum volume change of the volume moves in cubic Angstrom
    /// (Brick `Delta_Volume(Ib)`); the Gibbs move draws with box 1's.
    pub delta_volume: f64,
    /// `[accepted, attempted]` translations per species since the last
    /// step-size update (Brick `AcceptTranslation`/`TrialTranslation`).
    pub window_translation: Vec<[f64; 2]>,
    /// `[accepted, attempted]` volume moves since the last step-size
    /// update (Brick `AcceptVolume`/`TrialVolume`).
    pub window_volume: [f64; 2],
}

impl System {
    /// An empty system with id `id` and a cubic box of edge `length`,
    /// simulating the species `components`.
    pub fn new(id: usize, length: f64, components: &[Component]) -> System {
        System {
            id,
            box_: SimulationBox::new(length),
            particles: Vec::new(),
            pair_potentials: PairPotential::table(components),
            verlet: VerletList::default(),
            verlet_coord: VerletList::default(),
            etotal: 0.0,
            vtotal: 0.0,
            coordination: match components {
                [
                    Component {
                        force_field: ForceField::Kick(k),
                        ..
                    },
                ] => Some(k.coordination),
                _ => None,
            },
            vcoord: 0.0,
            cn_touched: Vec::new(),
            max_walk_level: crate::neighbors::WalkLevel::List,
            stats: Acceptance::default(),
            // 0.5: the equilibration displacement of `init.f`; the
            // driver sets the input's MaximumDisplacement.
            delta_translation: vec![0.5; components.len()],
            delta_volume: 0.0,
            window_translation: vec![[0.0; 2]; components.len()],
            window_volume: [0.0; 2],
        }
    }

    /// The largest maximum displacement over the species of this box:
    /// the skin policy of every Verlet-list probe here, so the trials of
    /// every species stay inside the skin and the list radius does not
    /// change from one probe to the next.
    pub fn max_displacement(&self) -> f64 {
        self.delta_translation.iter().copied().fold(0.0, f64::max)
    }

    /// Number of particles in this system (`Npbox`).
    pub fn npart(&self) -> usize {
        self.particles.len()
    }

    /// Number of particles of `species` in this system.
    pub fn npart_of_species(&self, species: usize) -> usize {
        self.particles
            .iter()
            .filter(|p| p.species == species)
            .count()
    }

    /// Add a particle to this system. The Verlet list no longer
    /// reflects the packed array, so it is marked dirty (see
    /// `crate::neighbors`).
    pub fn add_particle(&mut self, particle: Particle) {
        // The Verlet lists are index-based and this appends - they go
        // stale; the cell grids fold the new particle in O(1) instead.
        self.particles.push(particle);
        self.note_inserted();
    }

    /// Remove the particle with local index `index`, moving the last
    /// particle into its slot so the array stays contiguous, and return
    /// the removed particle. The reordering invalidates the Verlet
    /// list; the cell grid is relinked in O(1) (see `crate::neighbors`).
    pub fn remove_particle(&mut self, index: usize) -> Particle {
        let removed = self.particles.swap_remove(index);
        self.note_removed(index);
        removed
    }

    /// Number density: particles per cubic Angstrom.
    pub fn density(&self) -> f64 {
        self.npart() as f64 / self.box_.volume()
    }

    /// The largest cut-off radius of the species pairs; no pair's
    /// cut-off exceeds it (Lorentz-Berthelot takes the smaller one).
    pub fn max_cutoff(&self) -> f64 {
        self.pair_potentials
            .iter()
            .flatten()
            .map(PairPotential::cutoff)
            .fold(0.0, f64::max)
    }

    /// Wrap every position into the primary box, counting the crossings
    /// in the particle images (for configurations read from disk).
    pub fn wrap_positions(&mut self) {
        let bl = self.box_.length();
        for p in &mut self.particles {
            wrap_into_box(&mut p.position, &mut p.image, bl);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::lj;

    #[test]
    fn system_starts_empty_and_counts_particles() {
        let mut s = System::new(1, 8.0, &[lj()]);
        assert_eq!(s.id, 1);
        assert_eq!(s.npart(), 0);
        assert_eq!(s.etotal, 0.0);
        assert_eq!(s.max_cutoff(), 2.5);
        s.add_particle(lj().make_particle([0.0; 3], 0));
        s.add_particle(lj().make_particle([1.0; 3], 0));
        assert_eq!(s.npart(), 2);
        assert_eq!(s.density(), 2.0 / 512.0);
    }

    #[test]
    fn remove_particle_keeps_the_array_contiguous() {
        let mut s = System::new(0, 8.0, &[lj()]);
        for i in 0..3 {
            s.add_particle(lj().make_particle([f64::from(i); 3], 0));
        }
        let removed = s.remove_particle(0);
        assert_eq!(removed.position, [0.0; 3]);
        assert_eq!(s.npart(), 2);
        // The last particle moved into the removed slot.
        assert_eq!(s.particles[0].position, [2.0; 3]);
        assert_eq!(s.particles[1].position, [1.0; 3]);
    }

    #[test]
    fn wrap_positions_keeps_the_unwrapped_positions() {
        let mut s = System::new(0, 10.0, &[lj()]);
        s.add_particle(lj().make_particle([-1.0, 12.0, 5.0], 0));
        s.wrap_positions();
        let p = &s.particles[0];
        assert_eq!(p.position, [9.0, 2.0, 5.0]);
        assert_eq!(p.image, [-1, 1, 0]);
        assert_eq!(p.unwrapped(10.0), [-1.0, 12.0, 5.0]);
    }
}
