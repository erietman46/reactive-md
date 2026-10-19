//! The simulation state (FORTRAN `commons.inc`):
//!
//! - [`Ensemble`]: the boxes, the components, the temperature, the RNG and
//!   the moves between boxes (`ensemble.rs`);
//! - [`System`]: one box with its particles, running energy, forces
//!   (molecular dynamics), neighbor lists and the moves within it (this
//!   file);
//! - [`SimulationBox`]: the cuboid box and the minimum-image distance
//!   (`simulation_box.rs`);
//! - [`Particle`] and [`Component`]: one particle and its species
//!   (`particle.rs`);
//! - [`ParticleStore`]: the particles of a box and their forces, read and
//!   changed through views (`particle_store.rs`).
//!
//! Indices are 0-based. Units: lengths in Angstrom, masses in amu, energies
//! in Kelvin, velocities in Angstrom/fs, forces in Kelvin/Angstrom. The test fixtures of the crate are in `testing.rs`.

mod ensemble;
mod particle;
mod particle_store;
mod simulation_box;
#[doc(hidden)]
pub mod testing;

pub use ensemble::{Configuration, Ensemble};
pub use particle::{Component, FracParticle, Particle};
pub use particle_store::{ParticleMut, ParticleRef, ParticleStore};
pub use simulation_box::{
    Fixed, SimulationBox, dot, fixed_displacement, fixed_distance2, min_edge, norm2,
    unwrap_position,
};
#[cfg(test)]
pub use simulation_box::{displacement, distance, distance2};

use crate::coordination::CoordinationPenalty;
use crate::moves::TrialMove;
use crate::neighbors::{VerletList, WalkLevel};
use crate::potentials::{ForceField, PairRef, PairTable};

/// One box with its particles.
#[derive(Debug, Clone)]
pub struct System {
    /// The index of this box in the ensemble.
    pub id: usize,
    /// The box edges.
    pub box_: SimulationBox,
    /// The whole particles, with their forces (refreshed by
    /// [`System::compute_forces`](crate::energy::forces) once per time
    /// step of molecular dynamics and of the hybrid move; none in a
    /// Monte Carlo run without hybrid moves).
    pub particles: ParticleStore,
    /// The fractional molecules of the CFC moves in this box
    /// (`crate::moves::cfc`): kept out of `particles`, so the
    /// whole molecules alone make the counts, densities and coordinate
    /// files; the energies add their scaled interactions.
    pub fractional: Vec<FracParticle>,
    /// The pair kernel of every pair of species.
    pub pair_potentials: PairTable,
    /// The neighbor list of the pair energies (see `crate::neighbors`).
    pub verlet: VerletList,
    /// The neighbor list of the coordination counts (Kick potentials).
    pub verlet_coord: VerletList,
    /// The fastest walk the neighbor walks may use (`MaxWalkLevel`).
    pub max_walk_level: WalkLevel,
    /// The running energy in Kelvin (`Etotal`).
    pub etotal: f64,
    /// The running pair virial in Kelvin (`Vtotal`).
    pub vtotal: f64,
    /// The kinetic energy in Kelvin the SVR thermostat removed from the
    /// box since the start of the run (negative when it heated it; 0 in
    /// MonteCarlo and in NVE without `EquilibrationThermostat`): the
    /// total energy plus this is what the dynamics conserves
    /// ([`System::conserved_energy`]).
    pub thermostat_removed: f64,
    /// The coordination penalty of a Kick component (`None` otherwise).
    pub coordination: Option<CoordinationPenalty>,
    /// The coordination virial of the committed counts, refreshed once
    /// per cycle.
    pub vcoord: f64,
    /// The particles whose trial coordination the move in progress set.
    pub cn_touched: Vec<usize>,
    /// The largest per-axis drift of one time step of the hybrid move
    /// seen so far: part of the delta the neighbor-list skin is built
    /// for ([`System::list_delta`]). It only grows between hybrid
    /// time-step adjustments, so the skin policy stays put between
    /// rebuilds. A molecular dynamics run keeps its fixed skin instead
    /// ([`System::md_skin`]).
    pub hybrid_drift: f64,
    /// The neighbor-list skin in Angstrom the input sets
    /// (`NeighborList.Skin`): the lower bound of the skin of a
    /// MonteCarlo run (see [`System::verlet_policy`]); `None`: the
    /// policy's own.
    pub neighbor_skin: Option<f64>,
    /// The neighbor-list skin in Angstrom of a molecular dynamics run
    /// (`None`: MonteCarlo, the hybrid move included). It sets the list
    /// policy ([`System::verlet_policy`]) and the time steps track the
    /// net displacements since the rebuild.
    pub md_skin: Option<f64>,
    /// The external pressure of the volume changes in Kelvin /
    /// Angstrom^3 (`ExternalPressure`).
    pub external_pressure: f64,
    /// The moves within this box.
    pub translation: TrialMove,
    /// The regrow of a particle anywhere in this box (no step).
    pub regrow: TrialMove,
    /// The hybrid Monte Carlo/molecular dynamics move of this box: the
    /// weight in the selection, the time step in fs in `max_step`
    /// (adjusted towards 65% acceptance in the equilibration cycles),
    /// and its acceptance counts.
    pub hybrid_mc: TrialMove,
    /// The maximum number of time steps of the hybrid move: the move
    /// draws its length uniformly from `1..=this`.
    pub hybrid_mc_steps: usize,
    /// The volume change of this box (NPT): the weight, the maximum
    /// change in Angstrom^3 and the acceptance counts.
    pub volume_change: TrialMove,
}

/// The box of a system and the positions of its fractional molecules
/// before a volume change (the whole particles are fractions of the box
/// and need no copy).
pub struct Snapshot {
    length: [f64; 3],
    fractional: Vec<[f64; 3]>,
}

impl System {
    /// An empty box of edges `length` (x, y, z) for the species
    /// `components`, with translations of 0.5 A (`init.f`) and no other
    /// move.
    pub fn new(id: usize, length: [f64; 3], components: &[Component]) -> System {
        System {
            id,
            box_: SimulationBox::new(length),
            particles: ParticleStore::new(length),
            fractional: Vec::new(),
            pair_potentials: PairTable::new(components),
            verlet: VerletList::default(),
            verlet_coord: VerletList::default(),
            max_walk_level: WalkLevel::List,
            etotal: 0.0,
            vtotal: 0.0,
            thermostat_removed: 0.0,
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
            hybrid_drift: 0.0,
            neighbor_skin: None,
            md_skin: None,
            external_pressure: 0.0,
            translation: TrialMove::new(1.0, 0.5),
            regrow: TrialMove::new(0.0, 0.0),
            hybrid_mc: TrialMove::new(0.0, 0.0),
            hybrid_mc_steps: 0,
            volume_change: TrialMove::new(0.0, 0.0),
        }
    }

    /// The number of (whole) particles (`Npbox`).
    pub fn npart(&self) -> usize {
        self.particles.len()
    }

    /// The particles whose positions scale with the box: the whole and
    /// the fractional ones (`N + N_frac` of the volume moves).
    pub fn nscaled(&self) -> usize {
        self.particles.len() + self.fractional.len()
    }

    /// `x` per particle of the box: over the particle count, an empty
    /// box counting as half a particle (as `mc.f`, `Max(0.5d0,
    /// Dble(Npbox))`).
    pub fn per_particle(&self, x: f64) -> f64 {
        x / 0.5f64.max(self.npart() as f64)
    }

    /// The number of particles of `species`.
    pub fn npart_of_species(&self, species: usize) -> usize {
        self.particles
            .species_ids()
            .iter()
            .filter(|&&s| s as usize == species)
            .count()
    }

    /// Append a particle (the neighbor lists update themselves).
    pub fn add_particle(&mut self, particle: Particle) {
        self.particles.push(particle);
        self.note_inserted();
    }

    /// Remove particle `index`, moving the last particle into its slot.
    pub fn remove_particle(&mut self, index: usize) -> Particle {
        let removed = self.particles.swap_remove(index);
        self.note_removed(index);
        removed
    }

    /// Remove the particles `indices`, highest index first (a removal
    /// moves the last particle into the freed slot, so the lower indices
    /// stay valid); returns them in that order.
    pub fn remove_particles(&mut self, mut indices: Vec<usize>) -> Vec<Particle> {
        indices.sort_unstable_by_key(|&i| std::cmp::Reverse(i));
        indices
            .into_iter()
            .map(|i| self.remove_particle(i))
            .collect()
    }

    /// The mass density in kg/m^3.
    pub fn density(&self) -> f64 {
        let mass: f64 = self.particles.iter().map(ParticleRef::mass).sum();
        crate::units::amu_per_a3_to_kg_per_m3(mass / self.box_.volume())
    }

    /// The virial `W` in Kelvin: pair plus coordination.
    pub fn virial(&self) -> f64 {
        self.vtotal + self.vcoord
    }

    /// The pressure in Kelvin / Angstrom^3 at `beta = 1 / kT`: the ideal
    /// gas `N kT / V` plus the virial term `W / (3V)`.
    pub fn pressure(&self, beta: f64) -> f64 {
        let volume = self.box_.volume();
        self.npart() as f64 / (beta * volume) + self.virial() / (3.0 * volume)
    }

    /// The largest cut-off of the species pairs; no pair's cut-off
    /// exceeds it (Lorentz-Berthelot takes the mean).
    pub fn max_cutoff(&self) -> f64 {
        self.pair_potentials
            .iter()
            .map(PairRef::cutoff)
            .fold(0.0, f64::max)
    }

    /// Set the box edges to `length`: the box and the store, whose
    /// lattice points stay, so the whole particles scale with the box.
    pub fn set_box_length(&mut self, length: [f64; 3]) {
        self.box_.set_length(length);
        self.particles.set_box(length);
    }

    /// Scale the box to `volume` and the positions with it, keeping the
    /// shape (every edge scales by the same factor; the whole particles
    /// keep their lattice points); returns the linear scale and the state
    /// before, for [`System::restore`].
    ///
    /// # Panics
    ///
    /// When the shortest edge would fall below twice the largest cut-off
    /// (a zero or negative volume included), as `volume_npt.f` and
    /// `volume_gibbs.f` stop.
    pub fn rescale(&mut self, volume: f64) -> (f64, Snapshot) {
        let rcut = self.max_cutoff();
        let scale = (volume / self.box_.volume()).cbrt();
        let shortest = scale * self.box_.min_length();
        assert!(
            volume > 0.0 && shortest >= 2.0 * rcut * (1.0 - 1e-12),
            "Error Volume !!! Box {} would shrink to {volume} A^3 (shortest edge {shortest} A), below twice the cut-off {rcut} A: a box under 2 x cut-off is not allowed; lower the maximum volume change",
            self.id + 1
        );
        let before = Snapshot {
            length: self.box_.length(),
            fractional: self
                .fractional
                .iter()
                .map(|f| f.particle.position)
                .collect(),
        };
        self.set_box_length(self.box_.length().map(|l| l * scale));
        for f in &mut self.fractional {
            for c in &mut f.particle.position {
                *c *= scale;
            }
        }
        (scale, before)
    }

    /// Undo a [`System::rescale`].
    pub fn restore(&mut self, before: Snapshot) {
        self.set_box_length(before.length);
        for (f, position) in self.fractional.iter_mut().zip(before.fractional) {
            f.particle.position = position;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::lj;

    #[test]
    fn a_system_counts_its_particles() {
        let mut s = System::new(1, [8.0; 3], &[lj()]);
        assert_eq!((s.id, s.npart(), s.etotal), (1, 0, 0.0));
        assert_eq!(s.max_cutoff(), 2.5);
        s.add_particle(lj().make_particle([0.0; 3], 0));
        s.add_particle(lj().make_particle([1.0; 3], 0));
        assert_eq!(s.npart(), 2);
        // Two particles of 1 amu in 512 A^3.
        assert_eq!(
            s.density(),
            crate::units::amu_per_a3_to_kg_per_m3(2.0 / 512.0)
        );
        // The ideal-gas pressure of a box without virial.
        assert_eq!(s.pressure(2.0), 2.0 / (2.0 * 512.0));
    }

    #[test]
    fn remove_particle_keeps_the_array_contiguous() {
        let mut s = System::new(0, [8.0; 3], &[lj()]);
        for i in 0..3 {
            s.add_particle(lj().make_particle([f64::from(i); 3], 0));
        }
        assert_eq!(s.remove_particle(0).position, [0.0; 3]);
        assert_eq!(s.particles.get(0).position(), [2.0; 3]);
        assert_eq!(s.particles.get(1).position(), [1.0; 3]);
    }

    #[test]
    fn an_added_particle_is_wrapped_keeping_its_unwrapped_position() {
        let mut s = System::new(0, [10.0; 3], &[lj()]);
        s.add_particle(lj().make_particle([-1.0, 12.0, 5.0], 0));
        let p = s.particles.get(0);
        assert_eq!((p.position(), p.image()), ([9.0, 2.0, 5.0], [-1, 1, 0]));
        assert_eq!(p.unwrapped([10.0; 3]), [-1.0, 12.0, 5.0]);
    }

    #[test]
    fn rescale_allows_a_box_of_exactly_twice_the_cutoff() {
        // LJ cut-off 2.5 A: the smallest box is 5 A, 125 A^3.
        let mut s = System::new(0, [10.0; 3], &[lj()]);
        let (scale, _) = s.rescale(125.0);
        assert!((scale - 0.5).abs() < 1e-12);
        assert!((s.box_.length()[0] - 5.0).abs() < 1e-12);
    }

    #[test]
    fn rescale_below_twice_the_cutoff_panics() {
        for volume in [124.9, 1.0, 0.0, -1.0, -1.0e6, f64::NAN] {
            let result = std::panic::catch_unwind(|| {
                System::new(1, [10.0; 3], &[lj()]).rescale(volume);
            });
            let message = result.expect_err(&format!("volume {volume}"));
            let message = message.downcast_ref::<String>().unwrap();
            assert!(
                message.starts_with("Error Volume !!! Box 2 would shrink to")
                    && message.contains("below twice the cut-off 2.5 A"),
                "{message}"
            );
        }
    }

    #[test]
    fn rescale_and_restore() {
        let mut s = System::new(0, [10.0; 3], &[lj()]);
        s.add_particle(lj().make_particle([2.0, 4.0, 6.0], 0));
        let (scale, before) = s.rescale(8000.0);
        assert!((scale - 2.0).abs() < 1e-12);
        assert!((s.particles.get(0).position()[0] - 4.0).abs() < 1e-12);
        s.restore(before);
        assert_eq!(
            (s.box_.length(), s.particles.get(0).position()),
            ([10.0; 3], [2.0, 4.0, 6.0])
        );
    }
}
