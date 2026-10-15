//! The overarching simulation: one [`System`] per box, the components,
//! the temperature, the random number generator and the moves between
//! the boxes. The uniform draw `Ensemble::random` lives in
//! `crate::random`.

use super::{Component, ParticleStore, System};
use crate::input::RandomGenerator;
use crate::moves::TrialMove;
use crate::moves::cfc::{Cfc, Fractional};
use crate::moves::reaction::Reaction;
use crate::random::{Generator, select_int};

/// The edges and the particles of every box: a copy of the
/// configuration, kept to be put back or written later.
#[derive(Debug, Clone)]
pub struct Configuration {
    /// Per box its edges and its particles.
    pub boxes: Vec<([f64; 3], ParticleStore)>,
}

impl Configuration {
    /// Take the boxes of `ens`, reusing the particle buffers.
    pub fn update(&mut self, ens: &Ensemble) {
        for ((length, particles), sys) in self.boxes.iter_mut().zip(&ens.systems) {
            *length = sys.box_.length();
            particles.clone_from(&sys.particles);
        }
    }
}

/// The whole simulation: the boxes, the species, the temperature, the
/// random number generator and the moves between the boxes.
pub struct Ensemble {
    /// The boxes: two for Gibbs, one otherwise.
    pub systems: Vec<System>,
    /// The species; index `s` is the `species` of the particles.
    pub components: Vec<Component>,
    /// 1 / temperature in 1/Kelvin.
    pub beta: f64,
    /// The random number generator.
    pub rng: Generator,
    /// Whether this run is molecular dynamics (the velocity-Verlet
    /// integrator of `crate::md`) instead of MonteCarlo (trial moves).
    pub md: bool,
    /// The volume exchange between the boxes (Gibbs).
    pub gibbs_volume_change: TrialMove,
    /// The particle swap between the boxes (Gibbs).
    pub gibbs_swap: TrialMove,
    /// The reactions of the reaction move (`crate::moves::reaction`).
    pub reactions: Vec<Reaction>,
    /// `ln(q / Lambda^3)` of every component in `ln(1 / Angstrom^3)`:
    /// the isolated-molecule partition function without its
    /// translational part over the de Broglie volume (0 without one).
    pub ln_q: Vec<f64>,
    /// The fractional groups of the CFC moves (`crate::moves::cfc`).
    pub fractionals: Vec<Fractional>,
    /// The settings of the CFC moves.
    pub cfc: Cfc,
}

impl Ensemble {
    /// One empty box per entry of `box_lengths` (the edges along x, y
    /// and z) at temperature `temp`, MT19937 `seed`, species `components`;
    /// no Gibbs moves and no reactions.
    pub fn new(
        box_lengths: &[[f64; 3]],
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
            rng: Generator::new(RandomGenerator::Mt19937, seed),
            md: false,
            gibbs_volume_change: TrialMove::new(0.0, 0.0),
            gibbs_swap: TrialMove::new(0.0, 0.0),
            reactions: Vec::new(),
            ln_q: vec![0.0; components.len()],
            fractionals: Vec::new(),
            cfc: Cfc::default(),
        }
    }

    /// The pressure of box `sys` in Kelvin / Angstrom^3: of the
    /// velocities in a molecular dynamics run ([`System::md_pressure`]),
    /// of the temperature otherwise ([`System::pressure`]).
    pub fn pressure(&self, sys: &System) -> f64 {
        if self.md {
            sys.md_pressure()
        } else {
            sys.pressure(self.beta)
        }
    }

    /// A copy of the edges and particles of every box.
    pub fn configuration(&self) -> Configuration {
        Configuration {
            boxes: self
                .systems
                .iter()
                .map(|s| (s.box_.length(), s.particles.clone()))
                .collect(),
        }
    }

    /// The name of every component.
    pub fn component_names(&self) -> Vec<String> {
        self.components.iter().map(|c| c.name.clone()).collect()
    }

    /// The component name of every particle of box `sys`.
    pub fn particle_names(&self, sys: &System) -> Vec<String> {
        sys.particles
            .iter()
            .map(|p| self.components[p.species()].name.clone())
            .collect()
    }

    /// The number of boxes (`Nbox`).
    pub fn nbox(&self) -> usize {
        self.systems.len()
    }

    /// The number of particles over all boxes (`Npart`).
    pub fn npart(&self) -> usize {
        self.systems.iter().map(System::npart).sum()
    }

    /// `(box, index)` of the particle with index `global` counted over
    /// all boxes.
    ///
    /// # Panics
    ///
    /// If `global` is not below the number of particles.
    pub fn locate(&self, global: usize) -> (usize, usize) {
        let mut remaining = global;
        for (i, sys) in self.systems.iter().enumerate() {
            if remaining < sys.npart() {
                return (i, remaining);
            }
            remaining -= sys.npart();
        }
        panic!(
            "Error Particle !!! Index {global} beyond the {} particles",
            self.npart()
        );
    }

    /// A uniformly random particle `(box, index)` of a non-empty
    /// ensemble (FORTRAN `Ipart = 1 + Int(Dble(Npart)*Randomnumber())`).
    pub fn select_particle(&mut self) -> (usize, usize) {
        let total = self.npart();
        let global = select_int(&mut self.rng, total);
        self.locate(global)
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::{ensemble, lj};

    #[test]
    fn an_ensemble_holds_one_system_per_box() {
        let e = ensemble(&[lj()], &[&[3], &[2]], 8.0, 0.5, 42);
        assert_eq!((e.nbox(), e.npart(), e.beta), (2, 5, 2.0));
        assert_eq!((e.systems[0].id, e.systems[1].id), (0, 1));
        assert_eq!(e.locate(0), (0, 0));
        assert_eq!(e.locate(2), (0, 2));
        assert_eq!(e.locate(3), (1, 0));
        assert_eq!(e.locate(4), (1, 1));
    }
}
