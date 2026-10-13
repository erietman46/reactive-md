//! The particles and their templates: [`Particle`] carries the
//! per-particle state, [`Component`] the properties shared by the
//! particles of one species.

use crate::potentials::ForceField;

/// One particle. Its name and force field are those of its component,
/// `Ensemble::components[species]`.
#[derive(Debug, Clone, PartialEq)]
pub struct Particle {
    /// Position `(x, y, z)` in Angstrom, inside the primary box `[0, L)`.
    pub position: [f64; 3],
    /// The velocity `(vx, vy, vz)` in Angstrom/fs (molecular dynamics;
    /// zero in MonteCarlo).
    pub velocity: [f64; 3],
    /// The box crossings per axis since the particle was created: the
    /// unwrapped position is [`Particle::unwrapped`].
    pub image: [i32; 3],
    /// Mass in amu.
    pub mass: f64,
    /// The index of the component (species) of this particle, into
    /// `Ensemble::components` and `System::pair_potentials`.
    pub species: usize,
    /// The committed coordination number (Kick potentials, see
    /// `crate::coordination`; 0 otherwise).
    pub cn_old: f64,
    /// The trial coordination number of the move in progress; equal to
    /// `cn_old` outside a move.
    pub cn_new: f64,
}

impl Particle {
    /// The unwrapped position in a box of edges `bl`: `position + bl *
    /// image` per axis. Positions and box scale together under the
    /// volume moves, so the current box lengths convert consistently.
    pub fn unwrapped(&self, bl: [f64; 3]) -> [f64; 3] {
        [0, 1, 2].map(|k| self.position[k] + bl[k] * f64::from(self.image[k]))
    }
}

/// A fractional molecule of the CFC moves: a particle of fractional
/// group `group` (`Ensemble::fractionals`) interacting at the scale
/// `lambda` (`lambda_LJ` of its group's fractional parameter; 1 is full
/// strength).
#[derive(Debug, Clone, PartialEq)]
pub struct FracParticle {
    /// The molecule.
    pub particle: Particle,
    /// Its fractional group.
    pub group: usize,
    /// Its interaction scale, 0 to 1.
    pub lambda: f64,
}

/// One species: the properties shared by its particles.
#[derive(Debug, Clone)]
pub struct Component {
    /// Component name (the atom name in the coordinate files).
    pub name: String,
    /// Mass in amu.
    pub mass: f64,
    /// The force field of the particles of this component.
    pub force_field: ForceField,
}

impl Component {
    /// A particle of this component (species `species`) at `position`,
    /// inside the primary box.
    pub fn make_particle(&self, position: [f64; 3], species: usize) -> Particle {
        Particle {
            position,
            velocity: [0.0; 3],
            image: [0; 3],
            mass: self.mass,
            species,
            cn_old: 0.0,
            cn_new: 0.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn components_make_particles_of_their_species() {
        let component = Component {
            name: "Xe".to_string(),
            mass: 131.29,
            force_field: ForceField::default(),
        };
        let p = component.make_particle([1.0, 2.0, 3.0], 2);
        assert_eq!(p.position, [1.0, 2.0, 3.0]);
        assert_eq!(p.velocity, [0.0; 3]);
        assert_eq!(p.image, [0; 3]);
        assert_eq!(p.mass, 131.29);
        assert_eq!(p.species, 2);
    }

    #[test]
    fn unwrapped_adds_the_box_crossings() {
        let mut p = Component {
            name: "Ar".to_string(),
            mass: 1.0,
            force_field: ForceField::default(),
        }
        .make_particle([1.0, 2.0, 3.0], 0);
        p.image = [1, -2, 0];
        assert_eq!(p.unwrapped([10.0; 3]), [11.0, -18.0, 3.0]);
    }
}
