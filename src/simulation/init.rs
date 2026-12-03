//! Port of `FORTRAN_SMIT_VLUGT/Source/init.f`: the initial configuration -
//! random positions and overlap-removing translations. The initial
//! velocities of a molecular dynamics run (the Boltzmann distribution,
//! the drift removed) live here too.

use crate::moves::accept::{accept, boltzmann_factor};
use crate::random::standard_normal;
use crate::system::Ensemble;
use crate::units;

/// The maximum displacement per axis of the overlap-removal moves: their
/// draws `random() - 0.5` span +-0.5 Angstrom, as in init.f; also the
/// delta their neighbor list is built for.
const EQUIL_DELTA: f64 = 0.5;

impl Ensemble {
    /// The particles of `count` that start in box 1: all of them with one
    /// box, half (rounded up) in a Gibbs run, whatever the box volumes,
    /// or the share `box1_fraction` (`InitialBox1Fraction`, rounded).
    fn box_1_share(&self, count: usize, box1_fraction: Option<f64>) -> usize {
        match box1_fraction {
            _ if self.nbox() == 1 => count,
            Some(f) => (count as f64 * f).round() as usize,
            None => count.div_ceil(2),
        }
    }

    /// Build the initial configuration (FORTRAN `Subroutine Init`):
    /// `counts[s]` particles of species `s`, half of them in each box of
    /// a Gibbs run (box 1 takes the odd one), or the share
    /// `box1_fraction` in box 1; random positions, then translations that
    /// remove the overlaps.
    pub fn init(&mut self, counts: &[usize], box1_fraction: Option<f64>) {
        for sys in &mut self.systems {
            sys.particles.clear();
            sys.invalidate_neighbor_list();
        }

        // Generate random coordinates and place particles in a box.
        let npart: usize = counts.iter().sum();
        for (species, &count) in counts.iter().enumerate() {
            let in_box_1 = self.box_1_share(count, box1_fraction);
            for i in 0..count {
                let ib = usize::from(i >= in_box_1);

                let position = self.random_position(ib);

                let particle = self.components[species].make_particle(position, species);
                self.systems[ib].add_particle(particle);
            }
        }

        // Monte Carlo translation moves to remove initial overlaps, at
        // the run temperature: init.f accepts with exp(-0.5*(Unew-Uold)),
        // T* = 2 in its reduced units, but 2 K in the Kelvin energies here.
        for _ in 0..npart * 50 {
            let (isys, ipart) = self.select_particle();

            // FORTRAN draws x, y and z displacements in that order.
            let dx = self.random() - 0.5;
            let dy = self.random() - 0.5;
            let dz = self.random() - 0.5;

            // The trial on the lattice, wrapped without a branch; the
            // relaxation counts no crossings.
            let p = self.systems[isys].particles.get(ipart);
            let (species, old) = (p.species(), p.fixed());
            let (new, _) = self.systems[isys].particles.displaced(old, [dx, dy, dz]);

            self.systems[isys].ensure_neighbor_list(EQUIL_DELTA);
            let ((_, u_old), (_, u_new)) =
                self.systems[isys].epart_old_new(old, new, ipart, species);

            if accept(&mut self.rng, boltzmann_factor(self.beta, u_old, u_new)) {
                self.systems[isys].particles.get_mut(ipart).set_fixed(new);
                self.systems[isys].note_accepted_move(ipart);
            }
        }
    }

    /// The initial velocities of a molecular dynamics run: every
    /// particle of every box gets each velocity component drawn from the
    /// Boltzmann distribution at `1 / beta` (standard normal times
    /// `sqrt(kB T / m)`, in Angstrom/fs), then the drift is removed: the centre-of-mass
    /// velocity `sum m v / sum m` of each box is subtracted from its
    /// particles, so the total momentum is zero and the centre of mass
    /// stays at rest, mixtures of different masses included.
    pub fn init_velocities(&mut self) {
        for b in 0..self.nbox() {
            self.init_velocity_box(b);
        }
    }

    /// [`Ensemble::init_velocities`](Ensemble::init_velocities) for one
    /// box - the box a restart file left without velocities.
    pub fn init_velocity_box(&mut self, b: usize) {
        let temp = 1.0 / self.beta;
        let sys = &mut self.systems[b];
        let mut momentum = [0.0; 3];
        let mut mass = 0.0;
        for i in 0..sys.npart() {
            let mut p = sys.particles.get_mut(i);
            let pmass = p.mass();
            let sigma = units::thermal_velocity(temp, pmass);
            for (v, m) in p.velocity_mut().iter_mut().zip(momentum.iter_mut()) {
                *v = sigma * standard_normal(&mut self.rng);
                *m += pmass * *v;
            }
            mass += pmass;
        }
        if mass > 0.0 {
            let com = momentum.map(|m| m / mass);
            for i in 0..sys.npart() {
                let mut p = sys.particles.get_mut(i);
                for (v, c) in p.velocity_mut().iter_mut().zip(com) {
                    *v -= c;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::*;

    /// All particle positions of the ensemble, box by box.
    fn positions(ens: &Ensemble) -> Vec<Vec<[f64; 3]>> {
        ens.systems
            .iter()
            .map(|sys| sys.particles.iter().map(|p| p.position()).collect())
            .collect()
    }

    #[test]
    fn single_box_places_all_particles_in_box_zero() {
        let mut s = Ensemble::new(&[[8.0; 3]], 1.0, 42, &[crate::system::testing::lj()]);
        s.init(&[27], None);
        assert_eq!(s.nbox(), 1);
        assert_eq!(s.systems[0].npart(), 27);
        for p in s.systems[0].particles.iter() {
            for c in p.position() {
                assert!((0.0..=8.0).contains(&c));
            }
        }
    }

    #[test]
    fn two_boxes_split_the_particles() {
        let mut s = ensemble(&[lj()], &[&[0], &[0]], 8.0, 1.0, 7);
        s.init(&[40], None);
        // Half of the 40 particles start in each box.
        assert_eq!((s.systems[0].npart(), s.systems[1].npart()), (20, 20));
        // InitialBox1Fraction overrides the half split.
        s.init(&[40], Some(0.8));
        assert_eq!((s.systems[0].npart(), s.systems[1].npart()), (32, 8));
        for sys in &s.systems {
            for p in sys.particles.iter() {
                for c in p.position() {
                    assert!((0.0..=8.0).contains(&c));
                }
            }
        }
    }

    #[test]
    fn deterministic_for_fixed_seed() {
        let mut a = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 99);
        let mut b = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 99);
        a.init(&[8], None);
        b.init(&[8], None);
        assert_eq!(positions(&a), positions(&b));
        assert_eq!(a.npart(), b.npart());
    }

    #[test]
    fn overlaps_are_reduced_by_the_equilibration_moves() {
        let mut s = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 42);
        s.init(&[32], None);
        // After 50*Npart equilibration moves at the run temperature (1 K),
        // no two particles may sit on top of each other.
        for sys in &s.systems {
            for i in 0..sys.npart() {
                for j in i + 1..sys.npart() {
                    let d2 = (sys.particles.get(i).position()[0]
                        - sys.particles.get(j).position()[0])
                        .powi(2)
                        + (sys.particles.get(i).position()[1] - sys.particles.get(j).position()[1])
                            .powi(2)
                        + (sys.particles.get(i).position()[2] - sys.particles.get(j).position()[2])
                            .powi(2);
                    assert!(d2 > 0.25, "particles {i} and {j} overlap");
                }
            }
        }
    }

    #[test]
    fn empty_system_initializes_cleanly() {
        let mut s = Ensemble::new(&[[8.0; 3]], 1.0, 1, &[crate::system::testing::lj()]);
        s.init(&[0], None);
        assert_eq!(s.npart(), 0);
        assert_eq!(s.systems[0].npart(), 0);
    }

    /// The centre-of-mass velocity and the kinetic temperature of a box.
    fn drift_and_temperature(sys: &crate::system::System) -> ([f64; 3], f64) {
        let n = sys.npart() as f64;
        let mut momentum = [0.0; 3];
        let mut mass = 0.0;
        let mut kinetic_energy = 0.0;
        for p in sys.particles.iter() {
            for (m, v) in momentum.iter_mut().zip(p.velocity()) {
                *m += p.mass() * v;
            }
            mass += p.mass();
            kinetic_energy += crate::units::kinetic_kelvin(p.mass(), p.velocity());
        }
        // The centre-of-mass velocity: the total momentum over the mass.
        let com = momentum.map(|m| m / f64::max(mass, 1.0));
        (com, 2.0 * kinetic_energy / (3.0 * n))
    }

    #[test]
    fn velocities_are_boltzmann_distributed_without_drift() {
        use crate::system::testing::*;
        // 2000 particles of two masses: the width must follow each mass.
        let mut ens = Ensemble::new(&[[30.0; 3]], 87.3, 5, &[lj(), argon()]);
        ens.init(&[1000, 1000], None);
        ens.init_velocities();
        let sys = &ens.systems[0];
        let (mean, temp) = drift_and_temperature(sys);
        // The drift was subtracted: the centre of mass is exactly at
        // rest (up to the rounding of the subtraction), although the two
        // species differ 40-fold in mass.
        for m in &mean {
            assert!(m.abs() < 1e-15, "drift {m} A/fs");
        }
        // The kinetic temperature is the input temperature (within the
        // statistical spread of 6000 samples), whatever the mass.
        assert!((temp - 87.3).abs() < 3.0, "temperature {temp} K");
        for (species, sigma) in [
            (0, crate::units::thermal_velocity(87.3, 1.0)),
            (1, crate::units::thermal_velocity(87.3, 39.948)),
        ] {
            let v2 = sys
                .particles
                .iter()
                .filter(|p| p.species() == species)
                .map(|p| p.velocity()[0] * p.velocity()[0])
                .sum::<f64>()
                / 1000.0;
            assert!(
                (v2 - sigma * sigma).abs() < 0.1 * sigma * sigma,
                "species {species}"
            );
        }
        // The same seed repeats the velocities.
        let mut other = Ensemble::new(&[[30.0; 3]], 87.3, 5, &[lj(), argon()]);
        other.init(&[1000, 1000], None);
        other.init_velocities();
        let a: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.velocity()).collect();
        let b: Vec<[f64; 3]> = other.systems[0]
            .particles
            .iter()
            .map(|p| p.velocity())
            .collect();
        assert_eq!(a, b);
    }
}
