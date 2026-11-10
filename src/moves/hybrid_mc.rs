//! The hybrid Monte Carlo/molecular dynamics move (RASPA3
//! `mc_moves/system/hybridmc.cpp`): a trial move that proposes the
//! whole box at once - molecular dynamics instead of a single-particle
//! displacement.
//!
//! The velocities of the box are drawn from the Boltzmann distribution
//! at the run temperature (the centre-of-mass drift removed), then `1..=
//! HybridMC.MaximumSteps` NVE velocity-Verlet time steps of
//! `HybridMC.TimeStep` fs propagate the box, and the move is accepted
//! on the Boltzmann factor of the total (potential plus kinetic)
//! energy change. The velocities are drawn fresh every trial, so the
//! proposal is symmetric and the rule is plain Metropolis. A
//! rejection puts the positions, the images and the running energy
//! back; the neighbor lists follow the trajectory, and after a
//! rejection the drift of the restored positions is measured anew, so
//! a list is rebuilt only once that drift spends the skin. The box does
//! not change during the
//! move, so the NPT and Gibbs acceptance factors reduce to the NVT
//! one and the move runs in every ensemble.

use crate::moves::accept::{accept, boltzmann_factor};
use crate::random::select_int;
use crate::system::Ensemble;

/// The acceptance the hybrid time step adjusts towards: near the
/// optimum 0.651 of hybrid Monte Carlo (Beskos et al., Bernoulli 19,
/// 2013), above the 50% of the single-particle moves.
pub const HYBRID_TARGET_ACCEPTANCE: f64 = 0.65;

/// The hybrid trials of one adjustment window: the move is expensive
/// and rare, so the window is far shorter than [`MIN_TRIALS`] (the
/// acceptance of 100 trials is known to about 5%).
///
/// [`MIN_TRIALS`]: crate::moves::MIN_TRIALS
pub const HYBRID_MIN_TRIALS: u64 = 100;

impl Ensemble {
    /// Adjust the hybrid time step of every box towards
    /// [`HYBRID_TARGET_ACCEPTANCE`], once its window holds more than
    /// [`HYBRID_MIN_TRIALS`] trials, capped at the step in which the
    /// lightest component at its thermal speed crosses half the shortest
    /// box edge: in a box whose trials are nearly always accepted (one
    /// particle, a near-empty vapour box) the acceptance never bounds
    /// it, and the step would double to infinity, after which every
    /// trial fails. Called in the equilibration cycles only
    /// (`AdjustMoveSizes`): a time step that changed during the
    /// production would break detailed balance. An adjustment resets the
    /// box's [`hybrid_drift`](crate::system::System::hybrid_drift),
    /// so the list skin follows the new step instead of the largest one
    /// tried.
    pub fn adjust_hybrid_mc(&mut self) {
        let lightest = self
            .components
            .iter()
            .map(|c| c.mass)
            .fold(f64::INFINITY, f64::min);
        let speed = crate::units::thermal_velocity(1.0 / self.beta, lightest);
        for sys in &mut self.systems {
            let adjustments = sys.hybrid_mc.adjustments;
            sys.hybrid_mc.adjust_towards(
                HYBRID_TARGET_ACCEPTANCE,
                HYBRID_MIN_TRIALS,
                0.5 * sys.box_.min_length() / speed,
            );
            if sys.hybrid_mc.adjustments != adjustments {
                sys.hybrid_drift = 0.0;
            }
        }
    }

    /// One hybrid Monte Carlo/molecular dynamics trial move on box
    /// `isys`: Boltzmann velocities for the whole box, `1..=nmax` NVE
    /// time steps of `hybrid_mc.max_step` fs (the length drawn
    /// uniformly), accepted on the total energy. An empty box has
    /// nothing to propagate and is skipped without a trial. A rejection
    /// puts back the positions, the running energy and virial and, for a
    /// Kick potential, the coordination counts and the coordination
    /// virial of the starting force pass (exact; the Monte Carlo moves
    /// before may have left it stale). Either way the velocities end at
    /// zero: a Monte Carlo state has none.
    pub fn hybrid_mc(&mut self, isys: usize) {
        let nmax = self.systems[isys].hybrid_mc_steps;
        if nmax == 0 || self.systems[isys].npart() == 0 {
            return;
        }
        let dt = self.systems[isys].hybrid_mc.max_step;

        // The state before the move: a rejection puts it back.
        let before = self.systems[isys].particles.save_positions_images();
        let (etotal, vtotal) = (self.systems[isys].etotal, self.systems[isys].vtotal);
        let counts: Option<Vec<f64>> = self.systems[isys].coordination.map(|_| {
            self.systems[isys]
                .particles
                .iter()
                .map(|p| p.cn_old())
                .collect()
        });

        // The velocities: Boltzmann at the run temperature, the drift
        // removed; then the forces of the starting configuration and
        // the total energy the acceptance compares against.
        self.init_velocity_box(isys);
        self.ensure_list(isys);
        let sys = &mut self.systems[isys];
        sys.compute_forces();
        let vcoord = sys.vcoord;
        let h_old = sys.total_energy();

        let steps = 1 + select_int(&mut self.rng, nmax);
        for _ in 0..steps {
            sys.nve_verlet_step(dt);
        }
        let h_new = sys.total_energy();

        let accepted = accept(&mut self.rng, boltzmann_factor(self.beta, h_old, h_new));
        let sys = &mut self.systems[isys];
        sys.hybrid_mc.record(accepted);
        sys.particles.zero_velocities();
        if !accepted {
            sys.particles.restore_positions_images(&before);
            sys.etotal = etotal;
            sys.vtotal = vtotal;
            if let Some(counts) = &counts {
                sys.particles.set_coordination(counts);
            }
            sys.vcoord = vcoord;
            // The lists followed the rejected trajectory: the drift of the
            // restored positions is measured anew (a rebuild only when
            // they leave the skin budget spent).
            sys.note_net_drift();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{HYBRID_MIN_TRIALS, HYBRID_TARGET_ACCEPTANCE};
    use crate::system::Component;
    use crate::system::testing::{assert_pair_distribution, check_running_state, ensemble, lj};

    /// The Lennard-Jones and Wang-Frenkel fluids and every Kick pair part
    /// (each with a different coordination penalty).
    fn supported_potentials() -> Vec<(&'static str, Component, f64)> {
        use crate::system::testing::{kick_morse, kick_quintic, kick_wf};
        vec![
            ("LennardJones", crate::system::testing::lj(), 1.0),
            ("WangFrenkel", crate::system::testing::wf_argon(), 150.0),
            ("KickMorse", kick_morse(300.0), 300.0),
            ("KickWF", kick_wf(300.0), 300.0),
            ("KickQuintic", kick_quintic(300.0), 300.0),
        ]
    }

    #[test]
    fn hybrid_trials_and_translations_share_one_list() {
        // 256 particles in a box the Verlet list serves: once the
        // hybrid steps set the drift, further hybrid trials and the
        // translations between them ask for the same list radius and
        // only rebuild when a particle drifted through the skin.
        let mut s = ensemble(&[lj()], &[&[256]], 12.0, 1.0, 3);
        s.systems[0].hybrid_mc = crate::moves::TrialMove::new(1.0, 1.0);
        s.systems[0].hybrid_mc_steps = 1;
        s.hybrid_mc(0);
        let radius = s.systems[0].verlet.radius;
        for _ in 0..20 {
            s.translation();
            assert_eq!(s.systems[0].verlet.radius, radius);
        }
        assert_eq!(
            s.systems[0].list_delta(),
            s.systems[0]
                .translation
                .max_step
                .max(s.systems[0].hybrid_drift)
        );
        // A changed hybrid time step resets the drift.
        let m = &mut s.systems[0].hybrid_mc;
        for _ in 0..=HYBRID_MIN_TRIALS {
            m.record(true);
        }
        s.adjust_hybrid_mc();
        assert_eq!(s.systems[0].hybrid_drift, 0.0);
    }

    #[test]
    fn the_time_step_adjusts_towards_65_percent_acceptance() {
        let mut s = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 1);
        let set = |s: &mut crate::system::Ensemble, accepted: u64, trials: u64| {
            let m = &mut s.systems[0].hybrid_mc;
            *m = crate::moves::TrialMove::new(1.0, 2.0);
            for i in 0..trials {
                m.record(i < accepted);
            }
        };
        // Exactly on target: the step stays, the window restarts.
        set(&mut s, 65, 100 + 1);
        s.systems[0].hybrid_mc.set_window(65 * 101, 100 * 101);
        s.adjust_hybrid_mc();
        assert_eq!(s.systems[0].hybrid_mc.max_step, 2.0);
        assert_eq!(s.systems[0].hybrid_mc.adjustments, 1);
        // Every trial accepted: up by 1 / 0.65.
        set(&mut s, 101, 101);
        s.adjust_hybrid_mc();
        let up = s.systems[0].hybrid_mc.max_step;
        assert!((up - 2.0 / HYBRID_TARGET_ACCEPTANCE).abs() < 1e-12, "{up}");
        // Every trial rejected: halved (the clamp).
        set(&mut s, 0, 101);
        s.adjust_hybrid_mc();
        assert_eq!(s.systems[0].hybrid_mc.max_step, 1.0);
        // Not before the window is full.
        set(&mut s, 0, HYBRID_MIN_TRIALS);
        s.adjust_hybrid_mc();
        assert_eq!(s.systems[0].hybrid_mc.max_step, 2.0);
        // Through adjust_steps, as the run calls it.
        set(&mut s, 101, 101);
        s.adjust_steps();
        assert!(s.systems[0].hybrid_mc.max_step > 2.0);
    }

    #[test]
    fn a_step_that_is_always_accepted_stops_at_the_cap() {
        // One particle: no interaction, every trial accepted, so every
        // window raises the step; the cap holds it at half the box edge
        // per step at the thermal speed instead of letting it overflow.
        let mut s = ensemble(&[lj()], &[&[1]], 8.0, 1.0, 1);
        s.systems[0].hybrid_mc = crate::moves::TrialMove::new(1.0, 2.0);
        for _ in 0..2000 {
            for _ in 0..=HYBRID_MIN_TRIALS {
                s.systems[0].hybrid_mc.record(true);
            }
            s.adjust_hybrid_mc();
        }
        let cap = 0.5 * 8.0 / crate::units::thermal_velocity(1.0, 1.0);
        let step = s.systems[0].hybrid_mc.max_step;
        assert!((step - cap).abs() < 1e-9 * cap, "{step} vs {cap}");
    }

    #[test]
    fn the_adjustment_reaches_the_target_acceptance() {
        // The Lennard-Jones fluid from a far too large and a far too
        // small time step: after the adjustment the acceptance of a
        // fixed time step is near 65%. The last window of 100 trials
        // sets the step, so the acceptance spreads over about 0.5 to
        // 0.85 between seeds; from either start it is far from 0 and 1.
        for start in [1000.0, 1.0] {
            let mut s = ensemble(&[lj()], &[&[60]], 14.0, 1.0, 3);
            s.systems[0].hybrid_mc.max_step = start;
            s.systems[0].hybrid_mc_steps = 3;
            // Up by at most 1 / 0.65 per window, so 80 windows.
            for _ in 0..80 {
                for _ in 0..=HYBRID_MIN_TRIALS {
                    s.hybrid_mc(0);
                }
                s.adjust_hybrid_mc();
            }
            let before = s.systems[0].hybrid_mc;
            for _ in 0..2000 {
                s.hybrid_mc(0);
            }
            let after = s.systems[0].hybrid_mc;
            let acceptance = (after.accepted - before.accepted) as f64
                / (after.attempted - before.attempted) as f64;
            assert!(
                (0.45..0.9).contains(&acceptance),
                "start {start} fs: acceptance {acceptance} at {} fs",
                after.max_step
            );
        }
    }

    #[test]
    fn a_rejection_restores_the_state_and_an_empty_box_is_skipped() {
        // No particle: nothing counted.
        let mut s = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 1);
        s.hybrid_mc(0);
        assert_eq!(s.systems[0].hybrid_mc.attempted, 0);
        // Two particles close together at a huge time step: the total
        // energy shoots up, the move is rejected, and the state comes
        // back exactly - positions, images, velocities, running energy.
        let mut s = ensemble(&[lj()], &[&[2]], 8.0, 0.7, 1);
        s.systems[0]
            .particles
            .get_mut(0)
            .set_position([1.0, 1.0, 1.0]);
        s.systems[0]
            .particles
            .get_mut(1)
            .set_position([1.9, 1.0, 1.0]);
        s.systems[0].reset_energy();
        s.systems[0].hybrid_mc.max_step = 100.0;
        s.systems[0].hybrid_mc_steps = 1;
        // The particles without their forces: the trial computed forces.
        let before = s.systems[0].particles.to_vec();
        let (etotal, vtotal) = (s.systems[0].etotal, s.systems[0].vtotal);
        s.hybrid_mc(0);
        assert_eq!(
            (
                s.systems[0].hybrid_mc.attempted,
                s.systems[0].hybrid_mc.accepted
            ),
            (1, 0)
        );
        assert_eq!(s.systems[0].particles.to_vec(), before);
        assert_eq!((s.systems[0].etotal, s.systems[0].vtotal), (etotal, vtotal));
        check_running_state(&s, 1e-9, "a rejected hybrid move");
    }

    #[test]
    fn the_coordination_virial_is_exact_and_no_velocity_is_left_after_a_trial() {
        // A Kick box whose coordination virial is stale before every
        // hybrid trial (the Monte Carlo moves leave it to the observed
        // cycles), half the trials rejected at a large time step: after
        // every trial the coordination virial is that of the committed
        // counts and the velocities are zero.
        use crate::system::testing::kick_morse;
        let mut s = ensemble(&[kick_morse(300.0)], &[&[60]], 14.0, 300.0, 3);
        s.systems[0].hybrid_mc.max_step = 60.0;
        s.systems[0].hybrid_mc_steps = 3;
        for _ in 0..200 {
            s.systems[0].vcoord = 1.0e9;
            s.hybrid_mc(0);
            let sys = &s.systems[0];
            let w = sys.coordination_virial();
            assert!(
                (sys.vcoord - w).abs() < 1e-9 * (1.0 + w.abs()),
                "{} vs {w}",
                sys.vcoord
            );
            assert!(sys.particles.iter().all(|p| p.velocity() == [0.0; 3]));
        }
        let m = s.systems[0].hybrid_mc;
        assert!(m.accepted > 0 && m.accepted < m.attempted, "{m:?}");
    }

    #[test]
    fn the_running_state_stays_exact_for_every_supported_potential() {
        for (name, component, temp) in supported_potentials() {
            let mut s = ensemble(&[component], &[&[60]], 14.0, temp, 3);
            s.systems[0].hybrid_mc.max_step = 0.5;
            s.systems[0].hybrid_mc_steps = 3;
            for _ in 0..500 {
                s.hybrid_mc(0);
            }
            assert!(
                s.systems[0].hybrid_mc.acceptance() > 0.1,
                "{name}: acceptance {}",
                s.systems[0].hybrid_mc.acceptance()
            );
            check_running_state(&s, 1e-7, name);
        }
    }

    #[test]
    fn hybrid_moves_sample_the_boltzmann_pair_distribution() {
        // The hybrid move alone: the drawn velocities and the NVE
        // trajectory are the proposal, the total energy the rule.
        assert_pair_distribution(
            &lj(),
            6.0,
            1.0,
            (1.5, 3.0),
            390_000,
            |s| {
                s.systems[0].hybrid_mc.max_step = 100.0;
                s.systems[0].hybrid_mc_steps = 2;
            },
            |s| s.hybrid_mc(0),
        );
    }
}
