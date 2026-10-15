//! The NVE velocity-Verlet time step: the half kick with the forces of
//! the last step, the drift, one force pass (which also refreshes the
//! running potential energy and virial), the second half kick. The
//! neighbor lists track the drift of every particle: in a molecular
//! dynamics run ([`System::md_skin`]) the net displacement since the
//! rebuild against the fixed skin; in the hybrid move the path length,
//! with the skin following [`System::list_delta`], which holds the
//! largest per-axis drift of a step seen so far.

use crate::system::System;
use crate::units;

impl System {
    /// One velocity-Verlet time step of `dt` fs (NVE): the half kick
    /// with the stored forces, the drift of every particle (wrapped
    /// into the primary box, the crossings counted in the images, the
    /// displacement noted on the neighbor lists), one force pass on
    /// the moved configuration and the second half kick. Updates the
    /// positions, the velocities, the forces (in [`System::particles`]), the running
    /// [`System::etotal`] and [`System::vtotal`].
    ///
    /// # Panics
    ///
    /// On a Kick potential (see [`System::compute_forces`]).
    pub fn nve_verlet_step(&mut self, dt: f64) {
        let bl = self.box_.length();
        // The half kick and the drift; `step` is the largest per-axis
        // drift of this time step.
        let mut step = 0.0_f64;
        // The particles with a force (all of them after the first force
        // pass).
        let n = self.particles.forces().len().min(self.npart());
        for i in 0..n {
            let mut p = self.particles.get_mut(i);
            let a = p.force().map(|x| units::acceleration(x, p.mass()));
            let (mut v, mut x) = (p.velocity(), p.position());
            for ((v, x), &ak) in v.iter_mut().zip(x.iter_mut()).zip(&a) {
                *v += 0.5 * dt * ak;
                *x += *v * dt;
                step = step.max((*v * dt).abs());
            }
            p.set_velocity(v);
            p.move_to(x, bl);
        }
        if self.md_skin.is_some() {
            self.note_net_drift();
        } else {
            // The hybrid move: every particle moved, so the lists update
            // its drift counter; the skin scale only grows, so the policy
            // stays put between rebuilds.
            for i in 0..self.npart() {
                self.note_accepted_move(i);
            }
            self.hybrid_drift = self.hybrid_drift.max(step);
        }
        self.ensure_neighbor_list(self.list_delta());
        self.compute_forces();
        // The second half kick with the new forces.
        for i in 0..self.npart() {
            let mut p = self.particles.get_mut(i);
            let a = p.force().map(|x| units::acceleration(x, p.mass()));
            for (v, &ak) in p.velocity_mut().iter_mut().zip(&a) {
                *v += 0.5 * dt * ak;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::neighbors::MD_SKIN;
    use crate::system::testing::{argon, ensemble, lj};

    #[test]
    fn the_total_energy_is_conserved() {
        // The Lennard-Jones fluid of the FORTRAN code on a dense
        // lattice (a box the Verlet list serves), thermal velocities
        // at T = 0.7 K: the time step of 1 fs is far below the natural
        // time ~1.1 ps of these units, so the conserved energy stays
        // put. No translations, as in a molecular dynamics run: the
        // list skin follows the drift of the time steps alone.
        let mut s = ensemble(&[lj()], &[&[64]], 8.0, 0.7, 42);
        s.systems[0].translation.weight = 0.0;
        s.init_velocities();
        s.systems[0].compute_forces();
        let e0 = s.systems[0].total_energy();
        assert!(s.systems[0].kinetic_energy() > 0.0);
        for _ in 0..500 {
            s.systems[0].nve_verlet_step(1.0);
        }
        let e1 = s.systems[0].total_energy();
        assert!(
            (e1 - e0).abs() < 1e-5 * (1.0 + e0.abs()),
            "total energy drifted from {e0} to {e1}"
        );
        // The neighbor lists carried the drift without falling behind:
        // the running pair energy still matches a full recomputation.
        let (vir, upot) = s.systems[0].energy_full_scan();
        assert!(
            (s.systems[0].etotal - upot).abs() < 1e-9 * (1.0 + upot.abs()),
            "running {} vs full {upot}",
            s.systems[0].etotal
        );
        assert!(
            (s.systems[0].vtotal - vir).abs() < 1e-9 * (1.0 + vir.abs()),
            "running {} vs full {vir}",
            s.systems[0].vtotal
        );
        assert!(s.systems[0].verlet.rebuilds > 0, "the skin was spent");
    }

    #[test]
    fn the_md_skin_list_keeps_the_energies_exact() {
        // Argon at 87.3 K in a box the list serves, with the skin of a
        // molecular dynamics run: the lists rebuild on the net
        // displacement and the running energy and virial still match a
        // full recomputation; the total energy stays put.
        let mut s = ensemble(&[argon()], &[&[256]], 26.0, 87.3, 42);
        s.systems[0].md_skin = Some(MD_SKIN);
        s.init_velocities();
        s.systems[0].compute_forces();
        let e0 = s.systems[0].total_energy();
        for _ in 0..2000 {
            s.systems[0].nve_verlet_step(5.0);
        }
        let sys = &s.systems[0];
        let (vir, upot) = sys.energy_full_scan();
        assert!(
            (sys.etotal - upot).abs() < 1e-9 * (1.0 + upot.abs()),
            "running {} vs full {upot}",
            sys.etotal
        );
        assert!(
            (sys.vtotal - vir).abs() < 1e-9 * (1.0 + vir.abs()),
            "running {} vs full {vir}",
            sys.vtotal
        );
        let e1 = s.systems[0].total_energy();
        assert!(
            (e1 - e0).abs() < 1e-3 * e0.abs(),
            "total energy drifted from {e0} to {e1}"
        );
        assert!(sys.verlet.valid && sys.verlet.rebuilds > 1);
        assert_eq!(sys.hybrid_drift, 0.0);
    }

    #[test]
    fn momentum_and_positions_stay_honest() {
        // The forces sum to zero, so the total momentum stays; the
        // positions stay wrapped with the images counting the
        // crossings.
        let mut s = ensemble(&[lj()], &[&[8]], 5.0, 0.7, 42);
        s.init_velocities();
        s.systems[0].compute_forces();
        let momentum = |s: &crate::system::Ensemble| {
            let mut p = [0.0; 3];
            for q in s.systems[0].particles.iter() {
                for (pk, v) in p.iter_mut().zip(q.velocity()) {
                    *pk += q.mass() * v;
                }
            }
            p
        };
        let p0 = momentum(&s);
        let bl = s.systems[0].box_.length();
        let start: Vec<f64> = s.systems[0]
            .particles
            .iter()
            .map(|q| q.unwrapped(bl)[0])
            .collect();
        for _ in 0..200 {
            s.systems[0].nve_verlet_step(5.0);
        }
        let p1 = momentum(&s);
        for k in 0..3 {
            assert!(
                (p0[k] - p1[k]).abs() < 1e-12 * (1.0 + p0[k].abs()),
                "momentum axis {k} moved"
            );
        }
        let sys = &s.systems[0];
        for q in sys.particles.iter() {
            for x in q.position() {
                assert!((0.0..bl[0]).contains(&x), "a position left the box");
            }
        }
        // The unwrapped positions moved smoothly: at most a couple of
        // Angstrom in 1000 fs at the thermal speed of T = 0.7 K.
        for (q, &s0) in sys.particles.iter().zip(&start) {
            let x = q.unwrapped(bl)[0];
            assert!((x - s0).abs() < 2.0, "moved {x} from {s0}");
        }
    }
}
