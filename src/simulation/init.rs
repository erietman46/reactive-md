//! Port of `FORTRAN_SMIT_VLUGT/Source/init.f`: generate an initial configuration.

//! For a Kick potential the start is built from monomers and dimers
//! instead (see `Ensemble::init_kick`).

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::potentials::{ForceField, Kick};
use crate::system::Ensemble;
use crate::system::distance;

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
                * (-beta * kernel.energy_virial(r * r).1 - shift).exp()
        })
        .sum::<f64>()
        * h;
    let ln_a = rho.ln() + shift + sum.ln();
    if ln_a > 600.0 {
        return 1.0;
    }
    let a = ln_a.exp();
    2.0 * a / (2.0 * a + 1.0 + (4.0 * a + 1.0).sqrt())
}

/// The maximum displacement per axis of the overlap-removal moves (0.5,
/// as in init.f).
const EQUIL_DELTA: f64 = 0.5;

impl Ensemble {
    /// Generate an initial configuration: random particle positions
    /// followed by Monte Carlo translation moves to remove initial overlaps
    /// (FORTRAN `Subroutine Init`). The systems are emptied first and
    /// `counts[s]` particles of species `s` are distributed over the
    /// boxes; every particle gets the component of its species. A Kick
    /// potential starts from monomers and dimers (`Ensemble::init_kick`).
    pub fn init(&mut self, counts: &[usize]) {
        let v0 = self.systems[0].box_.volume();
        let v1 = self.systems.get(1).map_or(0.0, |s| s.box_.volume());

        // Fraction of the total volume of box 1.
        let fac = v0 / (v0 + v1);

        for sys in &mut self.systems {
            sys.particles.clear();
            sys.invalidate_neighbor_list();
        }

        if let ForceField::Kick(kick) = &self.components[0].force_field {
            let kick = **kick;
            return self.init_kick(&kick, counts[0], fac);
        }

        // Generate random coordinates and place particles in a box.
        let npart: usize = counts.iter().sum();
        for (species, &count) in counts.iter().enumerate() {
            for _ in 0..count {
                // One box draws no random number (as in init.f).
                let ib = usize::from(!(self.nbox() == 1 || self.random() < fac));

                let bl = self.systems[ib].box_.length();
                let position = [self.random() * bl, self.random() * bl, self.random() * bl];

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

            let old = self.systems[isys].particles[ipart].position;
            let mut new = old;

            for (c, d) in new.iter_mut().zip([dx, dy, dz]) {
                *c += d;
                if *c < 0.0 {
                    *c += bl;
                } else if *c > bl {
                    *c -= bl;
                }
            }

            // The probe is the particle itself, of its own species.
            // force field. Like the production moves the pair energy
            // is gathered over the Verlet-list neighbors of the
            // particle (the equilibration displacement is 0.5 per axis,
            // as it is in init.f).
            let species = self.systems[isys].particles[ipart].species;

            self.systems[isys].ensure_neighbor_list(EQUIL_DELTA);
            let (_, uold) = self.systems[isys].epart(old, Some(ipart), species, WalkMode::Auto);
            let (_, unew) = self.systems[isys].epart(new, Some(ipart), species, WalkMode::Auto);

            if accept(&mut self.rng, (-0.5 * (unew - uold)).exp()) {
                let dist = (dx * dx + dy * dy + dz * dz).sqrt();
                self.systems[isys].note_accepted_move(ipart, dist);
                self.systems[isys].particles[ipart].position = new;
            }
        }
    }

    /// The start of a (single-component) Kick system: the `npart`
    /// particles are spread over the boxes like in [`Ensemble::init`]
    /// (box 0 with probability `fac`); each box gets the equilibrium
    /// number of dimers of its density and temperature
    /// ([`dimer_fraction`], or the `initial_dimer_fraction` given in the
    /// input), the rest are monomers. Dimers (bond length
    /// `r_b`, random orientation) and monomers are placed as units, each
    /// where no particle of another unit is closer than the switch
    /// cut-off (and the barrier): every dimer starts with `n = 1`, every
    /// monomer with `n = 0`, and no overlap moves change that ratio.
    fn init_kick(&mut self, kick: &Kick, npart: usize, fac: f64) {
        let mut per_box = vec![0usize; self.nbox()];
        for _ in 0..npart {
            let ib = usize::from(!(self.nbox() == 1 || self.random() < fac));
            per_box[ib] += 1;
        }
        let d_min = kick.coordination.cutoff.max(kick.barrier_distance);
        for (b, &n) in per_box.iter().enumerate() {
            let bl = self.systems[b].box_.length();
            let x = self.initial_dimer_fraction.unwrap_or_else(|| {
                dimer_fraction(kick, self.beta, n as f64 / self.systems[b].box_.volume())
            });
            let ndimer = ((x * n as f64 / 2.0).round() as usize).min(n / 2);
            for unit in 0..n - ndimer {
                let size = if unit < ndimer { 2 } else { 1 };
                // ponytail: random placement with retries; the unit with
                // the largest clearance wins if the box is too dense.
                let mut best = (f64::NEG_INFINITY, Vec::new());
                for _ in 0..10_000 {
                    let centre = [self.random() * bl, self.random() * bl, self.random() * bl];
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
                                std::array::from_fn(|k| (centre[k] + sign * axis[k]).rem_euclid(bl))
                            })
                            .collect()
                    };
                    let clearance = sites
                        .iter()
                        .flat_map(|&a| {
                            self.systems[b]
                                .particles
                                .iter()
                                .map(move |p| distance(a, p.position, bl))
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
    use crate::system::Component;
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};

    /// All particle positions of the ensemble, box by box.
    fn positions(ens: &Ensemble) -> Vec<Vec<[f64; 3]>> {
        ens.systems
            .iter()
            .map(|sys| sys.particles.iter().map(|p| p.position).collect())
            .collect()
    }

    #[test]
    fn single_box_places_all_particles_in_box_zero() {
        let mut s = Ensemble::new(&[8.0], 1.0, 42, &[Component::new("LJ")]);
        s.init(&[27]);
        assert_eq!(s.nbox(), 1);
        assert_eq!(s.systems[0].npart(), 27);
        for p in &s.systems[0].particles {
            for c in p.position {
                assert!((0.0..=8.0).contains(&c));
            }
        }
    }

    #[test]
    fn two_boxes_split_the_particles() {
        let mut s = test_gibbs_ensemble(0, 0, 8.0, 1.0, 7);
        s.init(&[40]);
        assert_eq!(s.npart(), 40);
        assert!(s.systems[0].npart() > 0 && s.systems[1].npart() > 0);
        for sys in &s.systems {
            for p in &sys.particles {
                for c in p.position {
                    assert!((0.0..=8.0).contains(&c));
                }
            }
        }
        // Both boxes are roughly equally likely (equal sizes).
        assert_eq!(s.systems[0].npart() + s.systems[1].npart(), 40);
    }

    #[test]
    fn deterministic_for_fixed_seed() {
        let mut a = test_ensemble(0, 8.0, 1.0, 99);
        let mut b = test_ensemble(0, 8.0, 1.0, 99);
        a.init(&[8]);
        b.init(&[8]);
        assert_eq!(positions(&a), positions(&b));
        assert_eq!(a.npart(), b.npart());
    }

    #[test]
    fn overlaps_are_reduced_by_the_equilibration_moves() {
        let mut s = test_ensemble(0, 8.0, 1.0, 42);
        s.init(&[32]);
        // After 50*Npart equilibration moves at effective temperature 2,
        // no two particles may sit on top of each other.
        for sys in &s.systems {
            for i in 0..sys.npart() {
                for j in i + 1..sys.npart() {
                    let d2 = (sys.particles[i].position[0] - sys.particles[j].position[0]).powi(2)
                        + (sys.particles[i].position[1] - sys.particles[j].position[1]).powi(2)
                        + (sys.particles[i].position[2] - sys.particles[j].position[2]).powi(2);
                    assert!(d2 > 0.25, "particles {i} and {j} overlap");
                }
            }
        }
    }

    #[test]
    fn the_dimer_fraction_solves_the_mass_action_law() {
        let kick = match crate::system::testing::kick_component(300.0).force_field {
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
                    * (-kernel.energy_virial(r * r).1 / 300.0).exp()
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
        use crate::system::testing::kick_component;
        for boxes in [&[30.0][..], &[30.0, 30.0][..]] {
            let mut ens = Ensemble::new(boxes, 300.0, 5, &[kick_component(300.0)]);
            ens.init(&[200]);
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
                let bonded = sys.particles.iter().filter(|p| p.cn_old == 1.0).count();
                let free = sys.particles.iter().filter(|p| p.cn_old == 0.0).count();
                assert_eq!((bonded, free), (2 * ndimer, n - 2 * ndimer));
                let bl = sys.box_.length();
                for i in (0..2 * ndimer).step_by(2) {
                    let r = distance(sys.particles[i].position, sys.particles[i + 1].position, bl);
                    assert!((r - kick.bond_distance).abs() < 1e-9);
                }
            }
        }
    }

    #[test]
    fn a_given_dimer_fraction_overrides_the_equilibrium() {
        use crate::system::testing::kick_component;
        let mut ens = Ensemble::new(&[30.0], 300.0, 5, &[kick_component(300.0)]);
        ens.initial_dimer_fraction = Some(2.0 / 3.0);
        ens.init(&[201]);
        let sys = &mut ens.systems[0];
        sys.coordination_reset();
        let bonded = sys.particles.iter().filter(|p| p.cn_old == 1.0).count();
        assert_eq!(bonded, 134); // 67 dimers, 67 monomers
    }

    #[test]
    fn empty_system_initializes_cleanly() {
        let mut s = Ensemble::new(&[8.0], 1.0, 1, &[Component::new("LJ")]);
        s.init(&[0]);
        assert_eq!(s.npart(), 0);
        assert_eq!(s.systems[0].npart(), 0);
    }
}
