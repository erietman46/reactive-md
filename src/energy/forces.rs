//! The forces of a whole box (molecular dynamics): `f_i = -(dU/dr)
//! r_ij_hat` in Kelvin/Angstrom, one pass over the pairs of the
//! configuration at the same three levels (list, grid, full scan) as the
//! pair energy, on the same Verlet list. The list level has its own loop
//! (`list_forces`), compiled per kernel type; the grid and the full
//! scan run the shared walk of `crate::neighbors`. Every pair kernel
//! provides its own force
//! ([`crate::potentials::PairPotential::forces_virial_energy`],
//! alongside the energy). The pass also accumulates the potential
//! energy and the virial of the configuration, so the running
//! `etotal` and `vtotal` of the integrator stay in step with the
//! forces at no extra cost.

use crate::neighbors::{ListKind, VerletList, WalkLevel, WalkMode, walk_pairs};
use crate::potentials::{Kernels, LjKernel, MorseKernel, WfKernel};
use crate::system::{Fixed, System, displacement, fixed_displacement};

/// A pair kernel with forces, by its concrete type: [`list_forces`] is
/// compiled once per type, with the kernel inlined into its pair loop.
trait ForceKernel: Copy {
    /// The force coefficient, virial and energy `(c, vir, upot)` at the
    /// squared distance `r2` (see
    /// [`crate::potentials::PairRef::forces_virial_energy`]).
    fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64);
}

macro_rules! force_kernel {
    ($($kernel:ty),*) => {$(
        impl ForceKernel for $kernel {
            #[inline]
            fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
                <$kernel>::forces_virial_energy(self, r2)
            }
        }
    )*};
}

force_kernel!(LjKernel, WfKernel, MorseKernel);

impl System {
    /// The forces on every particle in Kelvin/Angstrom, the virial and
    /// the potential energy of the configuration: one pass over all
    /// pairs (the faster valid level of `MaxWalkLevel`; fresh neighbor
    /// lists when it is the list), stored in [`System::particles`] and
    /// the running [`System::etotal`] and [`System::vtotal`]. Positions
    /// are not touched. The fractional molecules of the CFC moves have
    /// no forces: the input allows them neither in molecular dynamics
    /// nor with the hybrid move.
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
        // The largest cut-off squared, with a margin over the rounding of
        // `max_cutoff`: a candidate beyond it has no force, energy or
        // virial and skips the kernel and the update (about half the
        // candidates of the list, whose radius includes the skin). Each
        // kernel still tests its own cut-off.
        let rc2 = self.max_cutoff().powi(2) * (1.0 + 1e-9);
        let (vir, upot) = match self.forces_on_list(rc2, &mut forces) {
            Some(sums) => sums,
            None => self.forces_on_walk(rc2, &mut forces),
        };
        self.particles.put_forces(forces);
        let (vt, ut) = self.tail_total();
        self.etotal = upot + ut;
        self.vtotal = vir + vt;
    }

    /// The list level of [`System::compute_forces`]: the forces added
    /// to `forces` and the sums `(vir, upot)` of the pairs within
    /// `rc2`; `None` when the pass does not run at the list level or the
    /// kernels have no forces (Kick). One [`list_forces`] per kernel
    /// type, species count and list kind: one species reads no species;
    /// with several, the kernel row of `i` is taken once per `i`.
    fn forces_on_list(&self, rc2: f64, forces: &mut [[f64; 3]]) -> Option<(f64, f64)> {
        if self.pair_level(ListKind::Pair, 1.0) != WalkLevel::List {
            return None;
        }
        let list = &self.verlet;
        let positions = self.particles.fixed_positions();
        let species = self.particles.species_ids();
        // Equal lengths, asserted once per pass: the bounds check of
        // `positions[j]` in `list_forces` covers `species[j]`.
        assert_eq!(species.len(), positions.len(), "one species per particle");
        let spacing = self.particles.spacing();
        let n = self.pair_potentials.nspecies();
        macro_rules! typed {
            ($kernels:expr) => {{
                let kernels = $kernels;
                if n == 1 {
                    let only = kernels[0];
                    let row_of = |_: usize| move |_: usize| only;
                    if list.half {
                        list_forces::<true, _, _>(list, positions, spacing, rc2, forces, row_of)
                    } else {
                        list_forces::<false, _, _>(list, positions, spacing, rc2, forces, row_of)
                    }
                } else {
                    let row_of = |i: usize| {
                        let row = &kernels[species[i] as usize * n..][..n];
                        move |j: usize| row[species[j] as usize]
                    };
                    if list.half {
                        list_forces::<true, _, _>(list, positions, spacing, rc2, forces, row_of)
                    } else {
                        list_forces::<false, _, _>(list, positions, spacing, rc2, forces, row_of)
                    }
                }
            }};
        }
        Some(match self.pair_potentials.kernels() {
            Kernels::LennardJones(kernels) => typed!(kernels),
            Kernels::WangFrenkel(kernels) => typed!(kernels),
            Kernels::Morse(kernels) => typed!(kernels),
            Kernels::Kick(_) => return None,
        })
    }

    /// The grid and full-scan levels of [`System::compute_forces`] (and
    /// the Kick kernels, which panic): the forces added to `forces` and
    /// the sums `(vir, upot)` of the pairs within `rc2`, over the shared
    /// pair walk.
    fn forces_on_walk(&self, rc2: f64, forces: &mut [[f64; 3]]) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;
        let bl = self.box_.length();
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
        (vir, upot)
    }
}

/// The forces of every pair of the Verlet list `list` within `rc2`,
/// added to `forces`, and the sums `(vir, upot)` of those pairs; the
/// positions are lattice points of the spacing `spacing`, and the
/// minimum image takes no branch ([`fixed_displacement`]).
/// `row_of(i)` is the kernel lookup of the neighbors of `i`: its result
/// maps `j` to the kernel of the pair `(i, j)`, a copy (with one
/// species, the same copy for the whole pass). `HALF`: the list holds
/// every pair once (`j > i`, molecular dynamics); else twice, and the
/// entries `j < i` are skipped. The force on `i` sums in registers and
/// is added to `forces[i]` once per `i`.
///
/// # Panics
///
/// When `forces` and `positions` differ in length.
fn list_forces<const HALF: bool, K: ForceKernel, R: Fn(usize) -> K>(
    list: &VerletList,
    positions: &[[Fixed; 3]],
    spacing: [f64; 3],
    rc2: f64,
    forces: &mut [[f64; 3]],
    row_of: impl Fn(usize) -> R,
) -> (f64, f64) {
    // Equal lengths, asserted once per pass: the bounds check of
    // `positions[j]` covers `forces[j]`, one check per list entry.
    assert_eq!(forces.len(), positions.len(), "one force per particle");
    let mut upot = 0.0;
    let mut vir = 0.0;
    for (i, &pi) in positions.iter().enumerate() {
        let kernel_of = row_of(i);
        let mut fi = [0.0; 3];
        for &entry in list.neighbors_of(i) {
            let j = entry as usize;
            if HALF || j > i {
                // As in `forces_on_walk`: the kernel takes r^2 and the
                // force on i is the coefficient times r_vec.
                let r_vec = fixed_displacement(pi, positions[j], spacing);
                let r2 = r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1] + r_vec[2] * r_vec[2];
                if r2 < rc2 {
                    let (c, dvir, dupot) = kernel_of(j).forces_virial_energy(r2);
                    for (f, &rk) in fi.iter_mut().zip(&r_vec) {
                        *f += c * rk;
                    }
                    for (f, &rk) in forces[j].iter_mut().zip(&r_vec) {
                        *f -= c * rk;
                    }
                    vir += dvir;
                    upot += dupot;
                }
            }
        }
        for (f, fk) in forces[i].iter_mut().zip(fi) {
            *f += fk;
        }
    }
    (vir, upot)
}

#[cfg(test)]
mod tests {
    use crate::neighbors::{ListKind, MD_SKIN, WalkLevel};
    use crate::potentials::{ForceField, LennardJones, WangFrenkel};
    use crate::system::System;
    use crate::system::testing::{
        argon, component, ensemble, jitter, kick_morse, lj, wf_argon, xenon,
    };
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
            let h = 1.0e-5;
            for i in [0, 17, 40, 63] {
                for k in 0..3 {
                    let mut probe = sys.clone();
                    let at = probe.particles.get(i).position();
                    let mut energy = |x: f64| {
                        let mut p = probe.particles.get(i).position();
                        p[k] = x;
                        probe.particles.get_mut(i).move_to(p);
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
    fn the_list_pass_matches_the_full_scan() {
        // Every kernel type, one species and the argon-xenon mixture, on
        // the half list of molecular dynamics and the full list of the
        // hybrid move: the list pass gives the forces, the energy and the
        // virial of the full scan.
        let morse = component("Mo", 39.948, ForceField::morse(119.8, 3.8, 1.5, 8.5));
        for (name, components, counts) in [
            ("LennardJones", vec![argon()], vec![256]),
            ("WangFrenkel", vec![wf_argon()], vec![256]),
            ("Morse", vec![morse], vec![256]),
            ("argon-xenon", vec![argon(), xenon()], vec![128, 128]),
        ] {
            for half in [true, false] {
                let mut s = ensemble(&components, &[counts.as_slice()], 40.0, 87.3, 42);
                jitter(&mut s, &mut Mt::new(9), 2.0);
                let sys = &mut s.systems[0];
                sys.md_skin = half.then_some(MD_SKIN);
                sys.ensure_neighbor_list(0.5);
                assert!(sys.verlet.valid && sys.verlet.half == half, "{name}");
                assert_eq!(
                    sys.pair_level(ListKind::Pair, 1.0),
                    WalkLevel::List,
                    "{name}"
                );
                let (f, upot) = forces(sys);
                let vir = sys.vtotal;
                sys.max_walk_level = WalkLevel::FullScan;
                let (g, u) = forces(sys);
                let close = |a: f64, b: f64| (a - b).abs() < 1e-9 * (1.0 + b.abs());
                assert!(f.iter().any(|x| x.iter().any(|&c| c != 0.0)), "{name}");
                for (a, b) in f.iter().zip(&g) {
                    for k in 0..3 {
                        assert!(close(a[k], b[k]), "{name} half {half}: {a:?} vs {b:?}");
                    }
                }
                assert!(close(upot, u), "{name} half {half}: {upot} vs {u}");
                assert!(close(vir, sys.vtotal), "{name} half {half}");
            }
        }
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
