//! The NVE integrator: one velocity-Verlet time step per cycle - the
//! half kick with the forces of the last step, the drift, one force
//! pass (which also refreshes the running potential energy and
//! virial), the second half kick. The neighbor lists track the drift
//! of every particle; the skin they are built for is the largest
//! per-axis drift of a step seen so far (see [`System::md_drift`]).

use crate::system::{System, wrap_into_box};
use crate::units;

impl System {
    /// The kinetic energy of the box in Kelvin.
    pub fn ekin(&self) -> f64 {
        self.particles
            .iter()
            .map(|p| units::kinetic_kelvin(p.mass, p.velocity))
            .sum()
    }

    /// The instantaneous kinetic temperature in Kelvin:
    /// `2 Ekin / (3 N kB)` - with the energies in Kelvin, `2 Ekin / (3 N)`.
    pub fn temperature(&self) -> f64 {
        2.0 * self.ekin() / (3.0 * self.npart().max(1) as f64)
    }

    /// Scale every velocity by `sqrt(target / T)` so the kinetic
    /// temperature becomes `target` Kelvin (the equilibration of a NEMD
    /// run, `RescaleVelocities`). The total momentum scales with it, so a
    /// box without drift keeps none. A box at rest stays at rest.
    pub fn rescale_velocities(&mut self, target: f64) {
        let temperature = self.temperature();
        if temperature > 0.0 {
            let factor = (target / temperature).sqrt();
            for p in &mut self.particles {
                for v in &mut p.velocity {
                    *v *= factor;
                }
            }
        }
    }

    /// The pressure in Kelvin / Angstrom^3 at the instantaneous kinetic
    /// temperature (molecular dynamics): the ideal gas `N kT / V` with
    /// the temperature the velocities carry, plus the virial term.
    pub fn md_pressure(&self) -> f64 {
        self.pressure(1.0 / self.temperature())
    }

    /// One velocity-Verlet time step of `dt` fs (NVE): the half kick
    /// with the stored forces, the drift of every particle (wrapped
    /// into the primary box, the crossings counted in the images, the
    /// displacement noted on the neighbor lists), one force pass on
    /// the moved configuration and the second half kick. Updates the
    /// positions, the velocities, [`System::force`], the running
    /// [`System::etotal`] and [`System::vtotal`].
    ///
    /// # Panics
    ///
    /// On a Kick potential (see [`System::compute_forces`]).
    pub fn verlet_step(&mut self, dt: f64) {
        let bl = self.box_.length();
        // The half kick and the drift; `step` is the largest per-axis
        // drift of this time step.
        let mut step = 0.0_f64;
        for (p, &f) in self.particles.iter_mut().zip(&self.force) {
            let a = f.map(|x| units::acceleration(x, p.mass));
            for ((v, x), &ak) in p.velocity.iter_mut().zip(p.position.iter_mut()).zip(&a) {
                *v += 0.5 * dt * ak;
                *x += *v * dt;
                step = step.max((*v * dt).abs());
            }
            wrap_into_box(&mut p.position, &mut p.image, bl);
        }
        // The drift of this step (|v_half| dt) feeds the drift counters
        // of the lists; the skin scale only grows, so the policy stays
        // put between rebuilds.
        for i in 0..self.npart() {
            let v = self.particles[i].velocity;
            let dist = dt * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            self.note_accepted_move(i, dist);
        }
        self.md_drift = self.md_drift.max(step);
        self.ensure_neighbor_list(self.md_drift);
        self.compute_forces();
        // The second half kick with the new forces.
        for (p, &f) in self.particles.iter_mut().zip(&self.force) {
            let a = f.map(|x| units::acceleration(x, p.mass));
            for (v, &ak) in p.velocity.iter_mut().zip(&a) {
                *v += 0.5 * dt * ak;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::{ensemble, lj};

    /// The total energy of the first box: potential plus kinetic.
    fn total(ens: &crate::system::Ensemble) -> f64 {
        let sys = &ens.systems[0];
        sys.etotal + sys.ekin()
    }

    #[test]
    fn rescaling_sets_the_temperature_and_keeps_zero_drift() {
        let mut s = ensemble(&[lj()], &[&[64]], 8.0, 0.7, 42);
        s.init_velocities();
        let sys = &mut s.systems[0];
        sys.rescale_velocities(2.5);
        assert!((sys.temperature() - 2.5).abs() < 1e-12);
        for k in 0..3 {
            let p: f64 = sys.particles.iter().map(|q| q.mass * q.velocity[k]).sum();
            assert!(p.abs() < 1e-12, "drift {p} along {k}");
        }
        // A box at rest stays at rest.
        for q in &mut sys.particles {
            q.velocity = [0.0; 3];
        }
        sys.rescale_velocities(2.5);
        assert_eq!(sys.ekin(), 0.0);
    }

    #[test]
    fn the_total_energy_is_conserved() {
        // The Lennard-Jones fluid of the FORTRAN code on a dense
        // lattice (a box the Verlet list serves), thermal velocities
        // at T = 0.7 K: the time step of 1 fs is far below the natural
        // time ~1.1 ps of these units, so the conserved energy stays
        // put.
        let mut s = ensemble(&[lj()], &[&[64]], 8.0, 0.7, 42);
        s.init_velocities();
        s.systems[0].compute_forces();
        let e0 = total(&s);
        assert!(s.systems[0].ekin() > 0.0);
        for _ in 0..500 {
            s.systems[0].verlet_step(1.0);
        }
        let e1 = total(&s);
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
    fn momentum_and_positions_stay_honest() {
        // The forces sum to zero, so the total momentum stays; the
        // positions stay wrapped with the images counting the
        // crossings.
        let mut s = ensemble(&[lj()], &[&[8]], 5.0, 0.7, 42);
        s.init_velocities();
        s.systems[0].compute_forces();
        let momentum = |s: &crate::system::Ensemble| {
            let mut p = [0.0; 3];
            for q in &s.systems[0].particles {
                for (pk, &v) in p.iter_mut().zip(&q.velocity) {
                    *pk += q.mass * v;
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
            s.systems[0].verlet_step(5.0);
        }
        let p1 = momentum(&s);
        for k in 0..3 {
            assert!(
                (p0[k] - p1[k]).abs() < 1e-12 * (1.0 + p0[k].abs()),
                "momentum axis {k} moved"
            );
        }
        let sys = &s.systems[0];
        for q in &sys.particles {
            for &x in &q.position {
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
