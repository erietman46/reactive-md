//! The NVE velocity-Verlet time step: the half kick with the forces of
//! the last step, the drift, one force pass (which also refreshes the
//! running potential energy and virial), the second half kick. The
//! neighbor lists track the drift of every particle: in a molecular
//! dynamics run ([`System::md_skin`]) the net displacement since the
//! rebuild against the fixed skin; in the hybrid move the net
//! displacement of every accepted step, with the skin following [`System::list_delta`], which holds the
//! largest per-axis drift of a step seen so far.

use crate::system::System;

impl System {
    /// One velocity-Verlet time step of `dt` fs (NVE): the half kick
    /// with the stored forces, the drift of every particle (wrapped
    /// into the primary box, the crossings counted in the images, the
    /// displacement noted on the neighbor lists), one force pass on
    /// the moved configuration and the second half kick. Updates the
    /// positions, the velocities, the forces (in [`System::particles`]), the running
    /// [`System::etotal`] and [`System::vtotal`].
    pub fn nve_verlet_step(&mut self, dt: f64) {
        // The half kick and the drift; `step` is the largest per-axis
        // drift of this time step.
        let step = self.particles.kick_drift(dt);
        // Every particle moved: the lists take the largest net
        // displacement.
        self.note_net_drift();
        if self.md_skin.is_none() {
            // The hybrid move: the skin scale only grows, so the policy
            // stays put between rebuilds.
            self.hybrid_drift = self.hybrid_drift.max(step);
        }
        self.ensure_neighbor_list(self.list_delta());
        self.compute_forces();
        // The second half kick with the new forces.
        self.particles.kick(dt);
    }

    /// [`System::nve_verlet_step`] with `mid` acting in the middle of the
    /// drift: the half kick, half the drift, `mid`, the other half, the
    /// force pass and the second half kick. Seen from there velocity
    /// Verlet is drift-kick-drift, whose shadow Hamiltonian carries
    /// `-h^2/24 Q` instead of `+h^2/12 Q` (the staggered Müller-Plathe
    /// swap).
    pub fn nve_verlet_step_split(&mut self, dt: f64, mid: &mut dyn FnMut(&mut System)) {
        self.particles.kick(dt);
        let first = self.particles.drift(0.5 * dt);
        mid(self);
        let second = self.particles.drift(0.5 * dt);
        self.note_net_drift();
        if self.md_skin.is_none() {
            self.hybrid_drift = self.hybrid_drift.max(first + second);
        }
        self.ensure_neighbor_list(self.list_delta());
        self.compute_forces();
        self.particles.kick(dt);
    }
}

#[cfg(test)]
mod tests {
    use crate::neighbors::MD_SKIN;
    use crate::potentials::ForceField;
    use crate::system::Ensemble;
    use crate::system::testing::{argon, component, ensemble, lj, wf_argon, xenon};

    /// `counts` particles per species of `components` on a lattice in a
    /// cubic box of edge `box_len`, thermal velocities of `temp` and the
    /// forces of the start: ready for the first time step.
    fn liquid(
        components: &[crate::system::Component],
        counts: &[usize],
        box_len: f64,
        temp: f64,
    ) -> Ensemble {
        let mut s = ensemble(components, &[counts], box_len, temp, 42);
        s.systems[0].md_skin = Some(MD_SKIN);
        s.init_velocities();
        s.systems[0].compute_forces();
        s
    }

    /// The standard deviation of the total energy over `steps` time
    /// steps of `dt` fs.
    fn energy_spread(s: &mut Ensemble, steps: usize, dt: f64) -> f64 {
        let energies: Vec<f64> = (0..steps)
            .map(|_| {
                s.systems[0].nve_verlet_step(dt);
                s.systems[0].total_energy()
            })
            .collect();
        let mean = energies.iter().sum::<f64>() / steps as f64;
        (energies.iter().map(|e| (e - mean).powi(2)).sum::<f64>() / steps as f64).sqrt()
    }

    #[test]
    fn the_split_step_follows_the_fused_one() {
        // A Wang-Frenkel liquid: 400 steps of 5 fs with the drift split in
        // two halves (nothing done between them) against the fused
        // kick-drift. The lattice rounds the two half drifts on their
        // own, so the trajectories part by rounding only, and both keep
        // the energy.
        let mut fused = liquid(&[wf_argon()], &[64], 15.0, 120.0);
        let mut split = liquid(&[wf_argon()], &[64], 15.0, 120.0);
        let e0 = fused.systems[0].total_energy();
        let mut calls = 0;
        for _ in 0..400 {
            fused.systems[0].nve_verlet_step(5.0);
            split.systems[0].nve_verlet_step_split(5.0, &mut |_| calls += 1);
        }
        assert_eq!(calls, 400);
        let (a, b) = (&fused.systems[0], &split.systems[0]);
        for i in 0..64 {
            for (x, y) in a
                .particles
                .get(i)
                .position()
                .iter()
                .zip(b.particles.get(i).position())
            {
                assert!((x - y).abs() < 1e-6, "{i}: {x} {y}");
            }
        }
        for e in [a.total_energy(), b.total_energy()] {
            assert!((e - e0).abs() < 1e-3 * e0.abs(), "{e0} -> {e}");
        }
    }

    #[test]
    fn the_total_energy_is_conserved() {
        // The Lennard-Jones fluid of the FORTRAN code on a dense
        // lattice (a box the Verlet list serves), thermal velocities
        // at T = 0.7 K: the time step of 1 fs is far below the natural
        // time ~1.1 ps of these units, so the conserved energy stays
        // put. No translations and no molecular dynamics skin (the
        // path of the hybrid move): the list skin follows the drift of
        // the time steps alone.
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
    fn kick_runs_conserve_the_total_energy() {
        // Every Kick pair part, each with another coordination penalty,
        // at 300 K with bonds forming and the penalty acting: over 2000
        // steps of 1 fs the total energy moves by less than 1e-3 kT per
        // particle (about 1e-4 kT seen), and the running energy, virial
        // and counts match full recomputations.
        use crate::coordination::{PenaltyGate, SwitchVariable};
        use crate::potentials::KickBond;
        use crate::system::testing::{check_running_state, kick_with};
        for (bond, gate, variable) in [
            (
                KickBond::Morse { beta: 2.5 },
                PenaltyGate::Tanh,
                SwitchVariable::R,
            ),
            (
                KickBond::WangFrenkel { cutoff_ratio: 2.0 },
                PenaltyGate::CubicHinge,
                SwitchVariable::R2,
            ),
            (
                KickBond::Quintic,
                PenaltyGate::Smoothstep,
                SwitchVariable::R2,
            ),
        ] {
            let what = format!("{bond:?} {gate:?} {variable:?}");
            let component = kick_with(bond, 300.0, 1.2, gate, variable);
            let mut s = liquid(&[component], &[100], 14.0, 300.0);
            let e0 = s.systems[0].total_energy();
            let mut bonded = 0.0_f64;
            for _ in 0..2000 {
                s.systems[0].nve_verlet_step(1.0);
                bonded = bonded.max(s.systems[0].mean_coordination());
            }
            let e1 = s.systems[0].total_energy();
            let n = s.systems[0].npart() as f64;
            assert!(
                (e1 - e0).abs() < 1e-3 * n * 300.0,
                "{what}: total energy {e0} -> {e1}"
            );
            check_running_state(&s, 1e-9, &what);
            assert!(bonded > 0.0, "{what}: bonds must form");
        }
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
            .map(|q| q.unwrapped()[0])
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
            let x = q.unwrapped()[0];
            assert!((x - s0).abs() < 2.0, "moved {x} from {s0}");
        }
    }

    #[test]
    fn every_md_potential_and_a_mixture_conserve_the_energy() {
        // Liquid argon at 100 K (256 particles in 23.4 A): Lennard-Jones,
        // Wang-Frenkel, Morse with the Lennard-Jones well, and a dense
        // argon-xenon mixture; 1000 time steps of 2 fs. The total energy
        // fluctuates and drifts by less than 1e-4 of the kinetic energy
        // (measured: 2e-5 to 5e-5).
        let morse = component("Ar", 39.948, ForceField::morse(119.8, 3.822, 1.57, 8.5));
        for (name, components, counts, box_len) in [
            ("LennardJones", vec![argon()], vec![256], 23.4),
            ("WangFrenkel", vec![wf_argon()], vec![256], 23.4),
            ("Morse", vec![morse], vec![256], 23.4),
            ("Ar-Xe", vec![argon(), xenon()], vec![192, 64], 26.5),
        ] {
            let mut s = liquid(&components, &counts, box_len, 100.0);
            let kinetic = s.systems[0].kinetic_energy();
            let e0 = s.systems[0].total_energy();
            let spread = energy_spread(&mut s, 1000, 2.0);
            let drift = s.systems[0].total_energy() - e0;
            assert!(spread < 1e-4 * kinetic, "{name}: spread {spread} K");
            assert!(drift.abs() < 1e-4 * kinetic, "{name}: drift {drift} K");
        }
    }

    #[test]
    fn the_energy_error_is_second_order_in_the_time_step() {
        // Velocity Verlet is a second-order integrator: over the same
        // simulated time, the fluctuation of the conserved energy at
        // twice the time step is four times larger (Allen and
        // Tildesley, Sec. 3.2). Wang-Frenkel argon: the potential and
        // its force vanish smoothly at the cut-off, so no truncation
        // noise hides the scaling.
        let spread = |dt: f64| {
            let mut s = liquid(&[wf_argon()], &[256], 23.4, 100.0);
            energy_spread(&mut s, (2000.0 / dt) as usize, dt)
        };
        let ratio = spread(4.0) / spread(2.0);
        assert!((ratio - 4.0).abs() < 0.5, "spread ratio {ratio}");
    }

    #[test]
    fn reversed_velocities_retrace_the_trajectory() {
        // The velocity-Verlet map is time reversible: 300 steps, the
        // velocities reversed, 300 steps more bring every particle back
        // to its start, to the rounding of the forces amplified by the
        // chaos of the liquid.
        let mut s = liquid(&[argon()], &[256], 23.4, 100.0);
        let start: Vec<[f64; 3]> = s.systems[0]
            .particles
            .iter()
            .map(|p| p.unwrapped())
            .collect();
        for _ in 0..300 {
            s.systems[0].nve_verlet_step(5.0);
        }
        s.systems[0].particles.scale_velocities(-1.0);
        for _ in 0..300 {
            s.systems[0].nve_verlet_step(5.0);
        }
        let worst = s.systems[0]
            .particles
            .iter()
            .zip(&start)
            .flat_map(|(p, r0)| {
                let r = p.unwrapped();
                (0..3).map(move |k| (r[k] - r0[k]).abs())
            })
            .fold(0.0, f64::max);
        assert!(worst < 1e-9, "returned to within {worst} A");
    }
}
