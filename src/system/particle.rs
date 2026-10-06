//! The particles and their templates: [`Particle`] carries all
//! particle-specific properties, [`Component`] is the template of the
//! particles of one species.

use crate::potentials::ForceField;

/// One particle: all particle-specific properties.
#[derive(Debug, Clone)]
pub struct Particle {
    /// Name of the component this particle belongs to.
    pub name: String,
    /// Position `(x, y, z)` in Angstrom.
    pub position: [f64; 3],
    /// Mass in amu.
    pub mass: f64,
    /// The force field settings of this particle.
    pub force_field: ForceField,
    /// The index of the component (species) this particle belongs to,
    /// into the ensemble's `components` and the systems'
    /// `pair_potentials` table.
    pub species: usize,
    /// The committed coordination number of the current configuration
    /// (Kick potentials, see `crate::coordination`; 0 otherwise).
    pub cn_old: f64,
    /// The trial coordination number of the move in progress; equal to
    /// `cn_old` outside a move.
    pub cn_new: f64,
}

impl Particle {
    /// A particle of component `name` (species `species`) at
    /// `position`, with unit mass and force field `force_field`.
    pub fn new(
        name: &str,
        position: [f64; 3],
        force_field: ForceField,
        species: usize,
    ) -> Particle {
        Particle {
            name: name.to_string(),
            position,
            mass: 1.0,
            force_field,
            species,
            cn_old: 0.0,
            cn_new: 0.0,
        }
    }
}

/// The single molecular component: the template of its particles.
#[derive(Debug, Clone)]
pub struct Component {
    /// Component name (used as the atom name in the coordinate files).
    pub name: String,
    /// Mass in amu.
    pub mass: f64,
    /// The force field of the particles of this component.
    pub force_field: ForceField,
}

impl Component {
    /// The component `name` with unit mass and the default Lennard-Jones
    /// force field.
    pub fn new(name: &str) -> Component {
        Component {
            name: name.to_string(),
            mass: 1.0,
            force_field: ForceField::default(),
        }
    }

    /// A particle of this component (species `species`) at `position`:
    /// it carries the name, mass and force field of the component.
    pub fn make_particle(&self, position: [f64; 3], species: usize) -> Particle {
        Particle {
            name: self.name.clone(),
            position,
            mass: self.mass,
            force_field: self.force_field.clone(),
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
    fn particle_new_sets_the_properties() {
        let ff = ForceField::lennard_jones(0.5, 2.0, 3.0);
        let p = Particle::new("Xe", [1.0, 2.0, 3.0], ff.clone(), 0);
        assert_eq!(p.name, "Xe");
        assert_eq!(p.position, [1.0, 2.0, 3.0]);
        assert_eq!(p.mass, 1.0);
        assert_eq!(p.force_field, ff);
    }

    #[test]
    fn component_makes_particles_in_its_own_image() {
        let mut component = Component::new("LJ");
        component.mass = 2.0;
        component.force_field = ForceField::lennard_jones(0.5, 2.0, 3.0);
        let p = component.make_particle([0.0; 3], 0);
        assert_eq!(p.name, "LJ");
        assert_eq!(p.mass, 2.0);
        assert_eq!(p.force_field, component.force_field);
        // The default component is the pure LJ fluid.
        assert_eq!(Component::new("LJ").force_field, ForceField::default());
    }
}
