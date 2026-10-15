//! Port of `FORTRAN_SMIT_VLUGT/Source/init.f`: the initial configuration -
//! random positions and overlap-removing translations; for a Kick
//! potential separated monomers and dimers instead. The initial
//! velocities of a molecular dynamics run (the Boltzmann distribution,
//! the drift removed) live here too.

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::potentials::{ForceField, Kick};
use crate::random::standard_normal;
use crate::system::{Ensemble, fixed_distance2, wrap_into_box};
use crate::units;

/// The fraction of the particles bound in dimers at the ideal
/// monomer-dimer equilibrium `2 M <-> D` of number density `rho`:
/// `rho_D / rho_M^2 = K / 2` with `K = int_0^{r_h} 4 pi r^2 exp(-beta u(r)) dr`,
/// the bound region ending at the barrier top `r_h`; the 1/2 counts each
/// pair of identical particles once. With `a = K rho` the fraction `x`
/// solves `a (1 - x)^2 = x`.
pub fn dimer_fraction(kick: &Kick, beta: f64, rho: f64) -> f64 {
    const N: usize = 4000;
    let h = kick.barrier_distance / N as f64;
    // Shifted by the bond depth against overflow: ln K = shift + ln(sum).
    let shift = beta * kick.bond_depth;
    let kernel = kick.kernel();
    let sum: f64 = (0..N)
        .map(|i| {
            let r = (i as f64 + 0.5) * h;
            4.0 * std::f64::consts::PI
                * r
                * r
                * (-beta * kernel.virial_energy(r * r).1 - shift).exp()
        })
        .sum::<f64>()
        * h;
    let ln_a = rho.ln() + shift + sum.ln();
    // Beyond ln a = 600 the fraction is 1 to machine precision (1 -
    // O(a^-1/2)), and exp(ln a) overflows from ln a = 709 on.
    if ln_a > 600.0 {
        return 1.0;
    }
    let a = ln_a.exp();
    2.0 * a / (2.0 * a + 1.0 + (4.0 * a + 1.0).sqrt())
}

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
    /// remove the overlaps. A Kick potential starts from monomers and
    /// dimers (`Ensemble::init_kick`; `dimer_fraction` as in the input).
    pub fn init(
        &mut self,
        counts: &[usize],
        dimer_fraction: Option<f64>,
        box1_fraction: Option<f64>,
    ) {
        for sys in &mut self.systems {
            sys.particles.clear();
            sys.invalidate_neighbor_list();
        }

        if let ForceField::Kick(kick) = &self.components[0].force_field {
            let kick = **kick;
            return self.init_kick(&kick, counts[0], dimer_fraction, box1_fraction);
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

        // Monte Carlo translation moves to remove initial overlaps.
        // Note: like init.f, these moves are accepted with
        // exp(-0.5*(Unew-Uold)) (temperature 2).
        for _ in 0..npart * 50 {
            let (isys, ipart) = self.select_particle();

            // FORTRAN draws x, y and z displacements in that order.
            let dx = self.random() - 0.5;
            let dy = self.random() - 0.5;
            let dz = self.random() - 0.5;

            let bl = self.systems[isys].box_.length();

            let old = self.systems[isys].particles.get(ipart).position();
            let mut new = [old[0] + dx, old[1] + dy, old[2] + dz];
            wrap_into_box(&mut new, &mut [0; 3], bl);

            let species = self.systems[isys].particles.get(ipart).species();

            self.systems[isys].ensure_neighbor_list(EQUIL_DELTA);
            let (_, u_old) = self.systems[isys].epart(old, Some(ipart), species, WalkMode::Auto);
            let (_, u_new) = self.systems[isys].epart(new, Some(ipart), species, WalkMode::Auto);

            if accept(&mut self.rng, (-0.5 * (u_new - u_old)).exp()) {
                self.systems[isys]
                    .particles
                    .get_mut(ipart)
                    .set_position(new);
                self.systems[isys].note_accepted_move(ipart);
            }
        }
    }

    /// The initial velocities of a molecular dynamics run: every
    /// particle of every box gets each velocity component drawn from the
    /// Boltzmann distribution at `1 / beta` (standard normal times
    /// `sqrt(kB T / m)`, in Angstrom/fs - dimers draw their atoms
    /// independently), then the drift is removed: the centre-of-mass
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

    /// The start of a (single-component) Kick system: the `npart`
    /// particles are split over the boxes like in [`Ensemble::init`];
    /// each box gets the equilibrium
    /// number of dimers of its density and temperature
    /// ([`dimer_fraction`], or the `initial_dimer_fraction` given in the
    /// input), the rest are monomers. Dimers (bond length
    /// `r_b`, random orientation) and monomers are placed as units, each
    /// where no particle of another unit is closer than the switch
    /// cut-off (and the barrier): every dimer starts with `n = 1`, every
    /// monomer with `n = 0`, and no overlap moves change that ratio.
    fn init_kick(
        &mut self,
        kick: &Kick,
        npart: usize,
        fraction: Option<f64>,
        box1_fraction: Option<f64>,
    ) {
        let in_box_1 = self.box_1_share(npart, box1_fraction);
        let mut per_box = vec![in_box_1];
        if self.nbox() > 1 {
            per_box.push(npart - in_box_1);
        }
        let d_min = kick.coordination.switch_cutoff.max(kick.barrier_distance);
        for (b, &n) in per_box.iter().enumerate() {
            let bl = self.systems[b].box_.length();
            let x = fraction.unwrap_or_else(|| {
                dimer_fraction(kick, self.beta, n as f64 / self.systems[b].box_.volume())
            });
            let ndimer = ((x * n as f64 / 2.0).round() as usize).min(n / 2);
            for unit in 0..n - ndimer {
                let size = if unit < ndimer { 2 } else { 1 };
                // Random placement with retries; the unit with the
                // largest clearance wins if the box is too dense.
                let mut best = (f64::NEG_INFINITY, Vec::new());
                for _ in 0..10_000 {
                    let centre = self.random_position(b);
                    let z = 2.0 * self.random() - 1.0;
                    let phi = 2.0 * std::f64::consts::PI * self.random();
                    let s = (1.0 - z * z).sqrt();
                    let half = 0.5 * kick.bond_distance;
                    let axis = [half * s * phi.cos(), half * s * phi.sin(), half * z];
                    let sites: Vec<[f64; 3]> = if size == 1 {
                        vec![centre]
                    } else {
                        [1.0, -1.0]
                            .iter()
                            .map(|&sign| {
                                std::array::from_fn(|k| {
                                    (centre[k] + sign * axis[k]).rem_euclid(bl[k])
                                })
                            })
                            .collect()
                    };
                    let particles = &self.systems[b].particles;
                    let spacing = particles.spacing();
                    let clearance = sites
                        .iter()
                        .flat_map(|&a| {
                            let qa = particles.lattice_point(a);
                            particles
                                .iter()
                                .map(move |p| fixed_distance2(qa, p.fixed(), spacing).sqrt())
                        })
                        .fold(f64::INFINITY, f64::min);
                    if clearance > best.0 {
                        best = (clearance, sites);
                    }
                    if best.0 >= d_min {
                        break;
                    }
                }
                for position in best.1 {
                    let particle = self.components[0].make_particle(position, 0);
                    self.systems[b].add_particle(particle);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::distance;
    use crate::system::testing::*;

    /// All particle positions of the ensemble, box by box.
    fn positions(ens: &Ensemble) -> Vec<Vec<[f64; 3]>> {
        ens.systems
            .iter()
            .map(|sys| {
                sys.particles
                    .iter()
                    .map(crate::system::ParticleRef::position)
                    .collect()
            })
            .collect()
    }

    #[test]
    fn single_box_places_all_particles_in_box_zero() {
        let mut s = Ensemble::new(&[[8.0; 3]], 1.0, 42, &[crate::system::testing::lj()]);
        s.init(&[27], None, None);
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
        s.init(&[40], None, None);
        // Half of the 40 particles start in each box.
        assert_eq!((s.systems[0].npart(), s.systems[1].npart()), (20, 20));
        // InitialBox1Fraction overrides the half split.
        s.init(&[40], None, Some(0.8));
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
        a.init(&[8], None, None);
        b.init(&[8], None, None);
        assert_eq!(positions(&a), positions(&b));
        assert_eq!(a.npart(), b.npart());
    }

    #[test]
    fn overlaps_are_reduced_by_the_equilibration_moves() {
        let mut s = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 42);
        s.init(&[32], None, None);
        // After 50*Npart equilibration moves at effective temperature 2,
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
    fn the_dimer_fraction_solves_the_mass_action_law() {
        let kick = match crate::system::testing::kick_morse(300.0).force_field {
            crate::potentials::ForceField::Kick(k) => *k,
            _ => unreachable!(),
        };
        let x = dimer_fraction(&kick, 1.0 / 300.0, 0.01);
        assert!(x > 0.01 && x < 0.99, "x = {x}");
        // Check a (1 - x)^2 = x against a direct (unshifted) K.
        let h = kick.barrier_distance / 4000.0;
        let kernel = kick.kernel();
        let k: f64 = (0..4000)
            .map(|i| {
                let r = (f64::from(i) + 0.5) * h;
                4.0 * std::f64::consts::PI
                    * r
                    * r
                    * (-kernel.virial_energy(r * r).1 / 300.0).exp()
                    * h
            })
            .sum();
        let a = k * 0.01;
        assert!((a * (1.0 - x).powi(2) - x).abs() < 1e-12);
        // No particles, no dimers; a cold deep well binds everything.
        assert_eq!(dimer_fraction(&kick, 1.0 / 300.0, 0.0), 0.0);
        assert_eq!(dimer_fraction(&kick, 1.0, 0.01), 1.0);
    }

    #[test]
    fn kick_systems_start_from_separated_monomers_and_dimers() {
        use crate::system::testing::*;
        for boxes in [&[[30.0; 3]][..], &[[30.0; 3], [30.0; 3]][..]] {
            let mut ens = Ensemble::new(boxes, 300.0, 5, &[kick_morse(300.0)]);
            ens.init(&[200], None, None);
            assert_eq!(ens.npart(), 200);
            let ForceField::Kick(kick) = ens.components[0].force_field.clone() else {
                unreachable!()
            };
            for sys in &mut ens.systems {
                sys.coordination_reset();
                let n = sys.npart();
                let x = dimer_fraction(&kick, ens.beta, n as f64 / sys.box_.volume());
                let ndimer = (x * n as f64 / 2.0).round() as usize;
                assert!(ndimer > 0 && 2 * ndimer < n);
                // Dimers at the bond length count exactly 1, monomers 0:
                // nothing else lies within the switch.
                let bonded = sys.particles.iter().filter(|p| p.cn_old() == 1.0).count();
                let free = sys.particles.iter().filter(|p| p.cn_old() == 0.0).count();
                assert_eq!((bonded, free), (2 * ndimer, n - 2 * ndimer));
                let bl = sys.box_.length();
                for i in (0..2 * ndimer).step_by(2) {
                    let r = distance(
                        sys.particles.get(i).position(),
                        sys.particles.get(i + 1).position(),
                        bl,
                    );
                    assert!((r - kick.bond_distance).abs() < 1e-9);
                }
            }
        }
    }

    #[test]
    fn a_given_dimer_fraction_overrides_the_equilibrium() {
        use crate::system::testing::*;
        let mut ens = Ensemble::new(&[[30.0; 3]], 300.0, 5, &[kick_morse(300.0)]);
        ens.init(&[201], Some(2.0 / 3.0), None);
        let sys = &mut ens.systems[0];
        sys.coordination_reset();
        let bonded = sys.particles.iter().filter(|p| p.cn_old() == 1.0).count();
        assert_eq!(bonded, 134); // 67 dimers, 67 monomers
    }

    #[test]
    fn empty_system_initializes_cleanly() {
        let mut s = Ensemble::new(&[[8.0; 3]], 1.0, 1, &[crate::system::testing::lj()]);
        s.init(&[0], None, None);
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
        ens.init(&[1000, 1000], None, None);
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
        other.init(&[1000, 1000], None, None);
        other.init_velocities();
        let a: Vec<[f64; 3]> = sys
            .particles
            .iter()
            .map(crate::system::ParticleRef::velocity)
            .collect();
        let b: Vec<[f64; 3]> = other.systems[0]
            .particles
            .iter()
            .map(crate::system::ParticleRef::velocity)
            .collect();
        assert_eq!(a, b);
    }

    #[test]
    fn the_kick_dimers_get_velocities_like_the_monomers() {
        use crate::system::testing::*;
        // Dimers draw their two atoms independently; the drift
        // correction runs over the whole box.
        let mut ens = Ensemble::new(&[[30.0; 3]], 300.0, 5, &[kick_morse(300.0)]);
        ens.init(&[200], None, None);
        ens.init_velocities();
        let (mean, temp) = drift_and_temperature(&ens.systems[0]);
        for m in &mean {
            assert!(m.abs() < 1e-15);
        }
        assert!((temp - 300.0).abs() < 40.0, "temperature {temp} K");
    }
}
