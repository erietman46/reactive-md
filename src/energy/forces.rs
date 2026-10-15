//! The forces of a whole box (molecular dynamics): `f_i = -(dU/dr)
//! r_ij_hat` in Kelvin/Angstrom, one pass over the shared all-pairs
//! walk of `crate::neighbors` - the same three levels (list, grid,
//! full scan) as the pair energy, on the same Verlet list. Every pair
//! kernel provides its own force
//! ([`crate::potentials::PairPotential::forces_virial_energy`],
//! alongside the energy). The pass also accumulates the potential
//! energy and the virial of the configuration, so the running
//! `etotal` and `vtotal` of the integrator stay in step with the
//! forces at no extra cost.

use crate::neighbors::{ListKind, WalkMode, walk_pairs};
use crate::system::{System, displacement};

impl System {
    /// The forces on every particle in Kelvin/Angstrom, the virial and
    /// the potential energy of the configuration: one pass over the
    /// all-pairs walk (the faster valid level of `MaxWalkLevel`; fresh
    /// neighbor lists when it is the list), stored in
    /// [`System::particles`] and the running [`System::etotal`] and
    /// [`System::vtotal`]. Positions are not touched. The fractional
    /// molecules of the CFC moves have no forces: the input allows them
    /// neither in molecular dynamics nor with the hybrid move.
    ///
    /// # Panics
    ///
    /// On a Kick potential (no force kernel).
    pub fn compute_forces(&mut self) {
        if self.coordination.is_some() {
            unimplemented!("the Kick potentials have no force kernel");
        }
        debug_assert!(
            self.fractional.is_empty(),
            "the forces leave out the fractional molecules"
        );
        let mut forces = self.particles.take_forces();
        forces.clear();
        forces.resize(self.npart(), [0.0; 3]);
        let mut upot = 0.0;
        let mut vir = 0.0;
        let bl = self.box_.length();
        // The largest cut-off squared, with a margin over the rounding of
        // `max_cutoff`: a candidate beyond it has no force, energy or
        // virial and skips the kernel and the update (about half the
        // candidates of the list, whose radius includes the skin). Each
        // kernel still tests its own cut-off.
        let rc2 = self.max_cutoff().powi(2) * (1.0 + 1e-9);
        walk_pairs!(self, WalkMode::Auto, ListKind::Pair, 1.0, |i, j, pi, pj| {
            // The kernels take r^2 (Lennard-Jones and Wang-Frenkel need
            // no square root; Morse takes one) and the force is the
            // coefficient times the displacement vector.
            let r_vec = displacement(pi.position(), pj.position(), bl);
            let r2 = r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1] + r_vec[2] * r_vec[2];
            if r2 < rc2 {
                let (c, dvir, dupot) = self
                    .pair_potentials
                    .pair(pi.species(), pj.species())
                    .forces_virial_energy(r2);
                // c = -dU/dr / r: c r is the force on i, its mirror
                // the force on j.
                for (f, &rk) in forces[i].iter_mut().zip(&r_vec) {
                    *f += c * rk;
                }
                for (f, &rk) in forces[j].iter_mut().zip(&r_vec) {
                    *f -= c * rk;
                }
                vir += dvir;
                upot += dupot;
            }
        });
        self.particles.put_forces(forces);
        let (vt, ut) = self.tail_total();
        self.etotal = upot + ut;
        self.vtotal = vir + vt;
    }
}

#[cfg(test)]
mod tests {
    use crate::neighbors::WalkLevel;
    use crate::potentials::{LennardJones, WangFrenkel};
    use crate::system::System;
    use crate::system::testing::{argon, ensemble, jitter, kick_morse, lj, wf_argon};
    use rand_mt::Mt;

    /// The forces and the potential energy of a fresh box.
    fn forces(sys: &mut System) -> (Vec<[f64; 3]>, f64) {
        sys.compute_forces();
        (sys.particles.forces().to_vec(), sys.etotal)
    }

    #[test]
    fn a_close_pair_pushes_apart() {
        // Two Lennard-Jones particles at r = 1 < sigma: the force
        // magnitude is 24 eps (2 (sigma/r)^12 - (sigma/r)^6) / r, here
        // 24 K/A, and it points away from the partner; the energy is
        // the shifted pair kernel.
        let mut s = ensemble(&[lj()], &[&[2]], 8.0, 1.0, 1);
        s.systems[0]
            .particles
            .get_mut(0)
            .set_position([1.0, 1.0, 1.0]);
        s.systems[0]
            .particles
            .get_mut(1)
            .set_position([2.0, 1.0, 1.0]);
        let (f, upot) = forces(&mut s.systems[0]);
        assert_eq!(f[0], [-24.0, 0.0, 0.0]);
        assert_eq!(f[1], [24.0, 0.0, 0.0]);
        let lj = LennardJones::default();
        assert!((upot - lj.kernel().virial_energy(1.0).1).abs() < 1e-9);
        assert_eq!(s.systems[0].etotal, upot);
    }

    #[test]
    fn the_forces_are_minus_the_gradient_of_the_energy() {
        // Finite differences of the pair energy against the force
        // components, for Lennard-Jones and Wang-Frenkel. A probe
        // beyond a box face wraps (the minimum-image energy does not
        // care which image it evaluates).
        for component in [argon(), wf_argon()] {
            let mut s = ensemble(&[component], &[&[64]], 20.0, 87.3, 42);
            let mut rng = Mt::new(9);
            jitter(&mut s, &mut rng, 2.0);
            let sys = &mut s.systems[0];
            sys.compute_forces();
            let f = sys.particles.forces().to_vec();
            let bl = sys.box_.length();
            let h = 1.0e-5;
            for i in [0, 17, 40, 63] {
                for k in 0..3 {
                    let mut probe = sys.clone();
                    let at = probe.particles.get(i).position();
                    let mut energy = |x: f64| {
                        let mut p = probe.particles.get(i).position();
                        p[k] = x;
                        probe.particles.get_mut(i).move_to(p, bl);
                        probe.etot(1.0, crate::neighbors::WalkMode::FullScan).1
                    };
                    let gradient = (energy(at[k] + h) - energy(at[k] - h)) / (2.0 * h);
                    assert!(
                        (f[i][k] + gradient).abs() < 1e-4 * (1.0 + f[i][k].abs()),
                        "particle {i} axis {k}: force {} vs -dU/dr {}",
                        f[i][k],
                        -gradient
                    );
                }
            }
        }
    }

    #[test]
    fn the_forces_sum_to_zero() {
        let mut s = ensemble(&[argon()], &[&[64]], 20.0, 87.3, 42);
        let mut rng = Mt::new(9);
        jitter(&mut s, &mut rng, 2.0);
        let (f, _) = forces(&mut s.systems[0]);
        let sum = f.iter().fold([0.0; 3], |acc, x| {
            [acc[0] + x[0], acc[1] + x[1], acc[2] + x[2]]
        });
        for &s in &sum {
            assert!(s.abs() < 1e-9, "a force component sums to {s}");
        }
    }

    #[test]
    fn every_walk_level_matches_the_full_scan() {
        // 256 argon atoms in a box where the list pays: jittered, the
        // list built; every level gives the same forces.
        let mut s = ensemble(&[argon()], &[&[256]], 40.0, 87.3, 42);
        let mut rng = Mt::new(9);
        jitter(&mut s, &mut rng, 2.0);
        s.systems[0].ensure_neighbor_list(0.5);
        assert!(s.systems[0].verlet.valid);
        let mut reference = None;
        for level in [
            WalkLevel::FullScan,
            WalkLevel::Grid,
            WalkLevel::List,
            WalkLevel::List,
        ] {
            s.systems[0].max_walk_level = level;
            let (f, upot) = forces(&mut s.systems[0]);
            let reference = reference.get_or_insert_with(|| (f.clone(), upot));
            for (a, b) in f.iter().zip(&reference.0) {
                for k in 0..3 {
                    assert!(
                        (a[k] - b[k]).abs() < 1e-9 * (1.0 + a[k].abs()),
                        "{level:?}: {a:?} vs {b:?}"
                    );
                }
            }
            assert!((upot - reference.1).abs() < 1e-9 * (1.0 + upot.abs()));
        }
        // A dirty list falls back to the full scan on its own (the
        // first Auto walk before any ensure).
        let mut dirty = ensemble(&[argon()], &[&[64]], 20.0, 87.3, 42);
        dirty.systems[0].max_walk_level = WalkLevel::List;
        let (f, upot) = forces(&mut dirty.systems[0]);
        dirty.systems[0].max_walk_level = WalkLevel::FullScan;
        let (g, u) = forces(&mut dirty.systems[0]);
        assert_eq!(f, g);
        assert!((upot - u).abs() < 1e-9 * (1.0 + u.abs()));
    }

    #[test]
    fn kick_forces_are_not_implemented() {
        let mut s = ensemble(&[kick_morse(300.0)], &[&[20]], 10.0, 300.0, 1);
        assert!(
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                s.systems[0].compute_forces();
            }))
            .is_err()
        );
        // The Wang-Frenkel dispersion keeps its forces: the force on
        // each particle is (vir / r) along the pair axis.
        let wf = wf_argon();
        let mut s = ensemble(&[wf], &[&[2]], 10.0, 300.0, 1);
        s.systems[0].particles.get_mut(0).set_position([0.0; 3]);
        s.systems[0]
            .particles
            .get_mut(1)
            .set_position([3.0, 0.0, 0.0]);
        let (f, _) = forces(&mut s.systems[0]);
        let vir = WangFrenkel::new(119.8, 3.405, 6.0)
            .kernel()
            .virial_energy(9.0)
            .0;
        // The pair at r = 3 < sigma sits in the repulsive region
        // (vir > 0): particle 0 is pushed away from particle 1.
        let expect = [-vir / 3.0, 0.0, 0.0];
        for (a, &b) in f[0].iter().zip(&expect) {
            assert!((a - b).abs() < 1e-9 * (1.0 + b.abs()), "{a} vs {b}");
        }
        assert_eq!(f[1], [-f[0][0], 0.0, 0.0]);
        assert!(vir > 0.0);
    }
}
