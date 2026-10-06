//! The overarching simulation: one [`System`] per simulation box plus the
//! settings shared by all of them. The uniform draw `Ensemble::random`
//! lives in `crate::random`.

use super::{Component, System};
use crate::random::selectint;
use rand_mt::Mt;

/// The overarching simulation: one [`System`] per simulation box, plus the
/// settings shared by all systems.
pub struct Ensemble {
    /// The simulation boxes (`Nbox`: 2 for the Gibbs ensemble, 1 for the
    /// others); the number of boxes is `systems.len()`.
    pub systems: Vec<System>,
    /// The simulated species: the templates of the particles. Index `i`
    /// is the species index carried by the particles and the
    /// pair-potential table.
    pub components: Vec<Component>,
    /// 1 / temperature in 1/Kelvin (`Beta`): with energies expressed in
    /// Kelvin, `exp(-beta * U)` is dimensionless.
    pub beta: f64,
    /// The maximum displacement of the trial moves
    /// (`MaximumDisplacement` in Angstrom). It sets the Verlet-list
    /// skin policy of the probes that do not displace themselves
    /// (swap insertions and removals, the Widom insertions): the
    /// displacement moves derive their policy from their own `delta`
    /// argument. The default 0.5 is the equilibration displacement of
    /// `init.f` (whose equilibration moves also run through the
    /// list); the driver sets it from the input's
    /// `MaximumDisplacement`.
    pub max_displacement: f64,
    /// Random number generator (MT19937 via the `rand_mt` crate).
    pub rng: Mt,
}

impl Ensemble {
    /// An ensemble with one empty system per entry of `box_lengths`, at
    /// temperature `temp`, with RNG `seed`, simulating the species
    /// `components`. The species pair-potential table is precomputed
    /// here, once.
    pub fn new(
        box_lengths: &[f64],
        temp: f64,
        seed: u32,
        components: &[Component],
    ) -> Ensemble {
        Ensemble {
            systems: box_lengths
                .iter()
                .enumerate()
                .map(|(id, &length)| System::new(id, length, components))
                .collect(),
            components: components.to_vec(),
            beta: 1.0 / temp,
            max_displacement: 0.5,
            rng: Mt::new(seed),
        }
    }

    /// Number of simulation boxes (`Nbox`).
    pub fn nbox(&self) -> usize {
        self.systems.len()
    }

    /// Total number of particles over all systems (`Npart`).
    pub fn npart(&self) -> usize {
        self.systems.iter().map(super::System::npart).sum()
    }

    /// The largest cut-off radius among the particles of all systems
    /// (0.0 when the ensemble is empty).
    pub fn max_cutoff(&self) -> f64 {
        self.systems.iter().map(super::System::max_cutoff).fold(0.0, f64::max)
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
            self.systems.last().map_or(0, super::System::npart),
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::potentials::ForceField;
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};
    use crate::system::Particle;

    #[test]
    fn ensemble_holds_one_system_per_box() {
        let e = Ensemble::new(&[8.0, 9.0], 0.5, 42, &[Component::new("LJ")]);
        assert_eq!(e.nbox(), 2);
        assert_eq!(e.npart(), 0);
        assert_eq!(e.systems[0].id, 0);
        assert_eq!(e.systems[1].id, 1);
        assert_eq!(e.systems[0].box_.length(), 8.0);
        assert_eq!(e.systems[1].box_.length(), 9.0);
        assert_eq!(e.components.len(), 1);
        assert_eq!(e.components[0].name, "LJ");
        assert_eq!(e.components[0].force_field, ForceField::default());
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
    fn max_cutoff_is_the_largest_over_all_particles() {
        let mut e = test_ensemble(0, 8.0, 1.0, 1);
        assert_eq!(e.max_cutoff(), 0.0);
        let particle =
            Particle::new("LJ", [0.0; 3], ForceField::lennard_jones(1.0, 1.0, 4.0), 0);
        e.systems[0].add_particle(particle);
        assert_eq!(e.max_cutoff(), 4.0);
    }
}
