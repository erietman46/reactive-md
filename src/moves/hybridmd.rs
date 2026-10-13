//! The hybrid Monte Carlo/molecular dynamics move (RASPA3
//! `mc_moves/system/hybridmc.cpp`): a trial move that proposes the
//! whole box at once - molecular dynamics instead of a single-particle
//! displacement.
//!
//! The velocities of the box are drawn from the Boltzmann distribution
//! at the run temperature (the centre-of-mass drift removed), then `1..=
//! HybridMCMaximumSteps` NVE velocity-Verlet time steps of
//! `HybridMCTimeStep` fs propagate the box, and the move is accepted
//! on the Boltzmann factor of the total (potential plus kinetic)
//! energy change. The velocities are drawn fresh every trial, so the
//! proposal is symmetric and the rule is plain Metropolis. A
//! rejection puts the positions, the images and the running energy
//! back; the neighbor lists follow the trajectory, and a rejection
//! undoes them with a rebuild. The box does not change during the
//! move, so the NPT and Gibbs acceptance factors reduce to the NVT
//! one and the move runs in every ensemble.

use crate::moves::accept::accept;
use crate::random::selectint;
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

/// Acceptance rule of the hybrid move: `exp(-beta (H_new - H_old))`,
/// with `H` the total energy (potential plus kinetic) - the quantity
/// the NVE trajectory conserves.
#[inline]
pub fn hybrid_md_factor(beta: f64, hnew: f64, hold: f64) -> f64 {
    (-beta * (hnew - hold)).exp()
}

impl Ensemble {
    /// Adjust the hybrid time step of every box towards
    /// [`HYBRID_TARGET_ACCEPTANCE`], once its window holds more than
    /// [`HYBRID_MIN_TRIALS`] trials; the acceptance bounds it, so no
    /// cap. Called in the equilibration cycles only
    /// (`AdjustMoveSizes`): a time step that changed during the
    /// production would break detailed balance. A changed time step
    /// resets the box's [`md_drift`](crate::system::System::md_drift),
    /// so the list skin follows the new step instead of the largest one
    /// tried.
    pub fn adjust_hybrid_md(&mut self) {
        for sys in &mut self.systems {
            let adjustments = sys.hybrid_mc.adjustments;
            sys.hybrid_mc.adjust_towards(
                HYBRID_TARGET_ACCEPTANCE,
                HYBRID_MIN_TRIALS,
                f64::INFINITY,
            );
            if sys.hybrid_mc.adjustments != adjustments {
                sys.md_drift = 0.0;
            }
        }
    }

    /// One hybrid Monte Carlo/molecular dynamics trial move on box
    /// `isys`: Boltzmann velocities for the whole box, `1..=nmax` NVE
    /// time steps of `hybrid_mc.max_step` fs (the length drawn
    /// uniformly), accepted on the total energy. An empty box has
    /// nothing to propagate and is skipped without a trial.
    ///
    /// # Panics
    ///
    /// On a Kick potential (no force kernel).
    pub fn hybrid_md(&mut self, isys: usize) {
        let nmax = self.systems[isys].hybrid_mc_steps;
        if nmax == 0 || self.systems[isys].npart() == 0 {
            return;
        }
        let dt = self.systems[isys].hybrid_mc.max_step;

        // The state before the move: a rejection puts it back.
        let before: Vec<([f64; 3], [i32; 3])> = self.systems[isys]
            .particles
            .iter()
            .map(|p| (p.position, p.image))
            .collect();
        let (etotal, vtotal) = (self.systems[isys].etotal, self.systems[isys].vtotal);

        // The velocities: Boltzmann at the run temperature, the drift
        // removed; then the forces of the starting configuration and
        // the total energy the acceptance compares against.
        self.init_velocity_box(isys);
        self.ensure_list(isys);
        let sys = &mut self.systems[isys];
        sys.compute_forces();
        let hold = sys.etotal + sys.ekin();

        let steps = 1 + selectint(&mut self.rng, nmax);
        for _ in 0..steps {
            sys.nve_verlet_step(dt);
        }
        let hnew = sys.etotal + sys.ekin();

        let accepted = accept(&mut self.rng, hybrid_md_factor(self.beta, hnew, hold));
        let sys = &mut self.systems[isys];
        sys.hybrid_mc.record(accepted);
        if !accepted {
            for (p, &(position, image)) in sys.particles.iter_mut().zip(&before) {
                p.position = position;
                p.image = image;
                p.velocity = [0.0; 3];
            }
            sys.etotal = etotal;
            sys.vtotal = vtotal;
            // The lists followed the rejected trajectory; undo them.
            sys.invalidate_neighbor_list();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{HYBRID_MIN_TRIALS, HYBRID_TARGET_ACCEPTANCE, hybrid_md_factor};
    use crate::potentials::ForceField;
    use crate::system::Component;
    use crate::system::distance;
    use crate::system::testing::{check_running_state, ensemble, lj, midpoint_integral};

    /// The Lennard-Jones and Wang-Frenkel fluids (the Kick potentials
    /// have no force kernel).
    fn supported_potentials() -> Vec<(&'static str, Component, f64)> {
        vec![
            ("LennardJones", crate::system::testing::lj(), 1.0),
            (
                "WangFrenkel",
                Component {
                    name: "WF".to_string(),
                    mass: 39.948,
                    force_field: ForceField::wang_frenkel(119.8, 3.405, 6.0),
                },
                150.0,
            ),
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
        s.hybrid_md(0);
        let radius = s.systems[0].verlet.radius;
        for _ in 0..20 {
            s.translation();
            assert_eq!(s.systems[0].verlet.radius, radius);
        }
        assert_eq!(
            s.systems[0].list_delta(),
            s.systems[0].translation.max_step.max(s.systems[0].md_drift)
        );
        // A changed hybrid time step resets the drift.
        let m = &mut s.systems[0].hybrid_mc;
        for _ in 0..=HYBRID_MIN_TRIALS {
            m.record(true);
        }
        s.adjust_hybrid_md();
        assert_eq!(s.systems[0].md_drift, 0.0);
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
        s.systems[0].hybrid_mc.window = [65 * 101, 100 * 101];
        s.adjust_hybrid_md();
        assert_eq!(s.systems[0].hybrid_mc.max_step, 2.0);
        assert_eq!(s.systems[0].hybrid_mc.adjustments, 1);
        // Every trial accepted: up by 1 / 0.65.
        set(&mut s, 101, 101);
        s.adjust_hybrid_md();
        let up = s.systems[0].hybrid_mc.max_step;
        assert!((up - 2.0 / HYBRID_TARGET_ACCEPTANCE).abs() < 1e-12, "{up}");
        // Every trial rejected: halved (the clamp).
        set(&mut s, 0, 101);
        s.adjust_hybrid_md();
        assert_eq!(s.systems[0].hybrid_mc.max_step, 1.0);
        // Not before the window is full.
        set(&mut s, 0, HYBRID_MIN_TRIALS);
        s.adjust_hybrid_md();
        assert_eq!(s.systems[0].hybrid_mc.max_step, 2.0);
        // Through adjust_steps, as the run calls it.
        set(&mut s, 101, 101);
        s.adjust_steps();
        assert!(s.systems[0].hybrid_mc.max_step > 2.0);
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
                    s.hybrid_md(0);
                }
                s.adjust_hybrid_md();
            }
            let before = s.systems[0].hybrid_mc;
            for _ in 0..2000 {
                s.hybrid_md(0);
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
    fn the_rule_is_the_boltzmann_factor_of_the_total_energy_change() {
        assert_eq!(hybrid_md_factor(0.5, 3.0, 1.0), (-1.0f64).exp());
        assert_eq!(hybrid_md_factor(0.5, 1.0, 3.0), 1.0f64.exp());
        assert_eq!(hybrid_md_factor(2.0, -4.0, -4.0), 1.0);
    }

    #[test]
    fn a_rejection_restores_the_state_and_an_empty_box_is_skipped() {
        // No particle: nothing counted.
        let mut s = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 1);
        s.hybrid_md(0);
        assert_eq!(s.systems[0].hybrid_mc.attempted, 0);
        // Two particles close together at a huge time step: the total
        // energy shoots up, the move is rejected, and the state comes
        // back exactly - positions, images, velocities, running energy.
        let mut s = ensemble(&[lj()], &[&[2]], 8.0, 0.7, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[0].particles[1].position = [1.9, 1.0, 1.0];
        s.systems[0].reset_energy();
        s.systems[0].hybrid_mc.max_step = 100.0;
        s.systems[0].hybrid_mc_steps = 1;
        let before = s.systems[0].particles.clone();
        let (etotal, vtotal) = (s.systems[0].etotal, s.systems[0].vtotal);
        s.hybrid_md(0);
        assert_eq!(
            (
                s.systems[0].hybrid_mc.attempted,
                s.systems[0].hybrid_mc.accepted
            ),
            (1, 0)
        );
        assert_eq!(s.systems[0].particles, before);
        assert_eq!((s.systems[0].etotal, s.systems[0].vtotal), (etotal, vtotal));
        check_running_state(&s, 1e-9, "a rejected hybrid move");
    }

    #[test]
    fn the_running_state_stays_exact_for_every_supported_potential() {
        for (name, component, temp) in supported_potentials() {
            let mut s = ensemble(&[component], &[&[60]], 14.0, temp, 3);
            s.systems[0].hybrid_mc.max_step = 0.5;
            s.systems[0].hybrid_mc_steps = 3;
            for _ in 0..500 {
                s.hybrid_md(0);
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
        // Two particles in a periodic box: the minimum-image distance r
        // has P(r) ~ r^2 exp(-beta (u(r) + E_c(r))). The hybrid move
        // alone must reproduce it: the drawn velocities and the NVE
        // trajectory are the proposal, the total energy the rule.
        let box_len = 6.0;
        let mut pair = ensemble(&[lj()], &[&[2]], box_len, 1.0, 1);
        let mut weight = |r: f64| {
            let sys = &mut pair.systems[0];
            sys.particles[0].position = [0.5, 0.5, 0.5];
            sys.particles[1].position = [0.5 + r, 0.5, 0.5];
            sys.invalidate_neighbor_list();
            r * r * (-pair.beta * sys.energy_full_scan().1).exp()
        };
        let (near, far) = (1.5, 3.0);
        let exact =
            midpoint_integral(&mut weight, 0.0, near) / midpoint_integral(&mut weight, 0.0, far);
        assert!(exact > 0.05 && exact < 0.95, "{exact}");

        let mut s = ensemble(&[lj()], &[&[2]], box_len, 1.0, 7);
        s.systems[0].hybrid_mc.max_step = 100.0;
        s.systems[0].hybrid_mc_steps = 2;
        let (mut inside, mut total) = (0.0, 0.0);
        for step in 0..400_000 {
            s.hybrid_md(0);
            if step >= 10_000 {
                let p = &s.systems[0].particles;
                let r = distance(p[0].position, p[1].position, [box_len; 3]);
                if r < far {
                    total += 1.0;
                    if r < near {
                        inside += 1.0;
                    }
                }
            }
        }
        assert!(
            (inside / total - exact).abs() < 0.02,
            "sampled {} exact {exact}",
            inside / total
        );
    }
}
