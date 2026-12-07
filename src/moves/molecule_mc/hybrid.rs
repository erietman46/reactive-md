//! The hybrid Monte Carlo/molecular dynamics move of the rigid molecules
//! (see **Hybrid** in the documentation of the parent module): fresh
//! Boltzmann velocities, RATTLE time steps of the whole box, accepted on
//! the total energy.

use super::MoleculeMc;
use crate::md::{AnchorForces, MoleculeStore};
use crate::moves::accept::{accept, boltzmann_factor};
use crate::moves::hybrid_mc::{HYBRID_MIN_TRIALS, HYBRID_TARGET_ACCEPTANCE};
use crate::neighbors::MD_SKIN;
use crate::potentials::KickAnchored;
use crate::units;
use rand::RngExt;

/// The turn in radians of a molecule rotating at the thermal angular
/// speed in one time step of the largest hybrid step the adjustment
/// allows: in a box where nearly every trial is accepted (a dilute gas)
/// the acceptance does not bound the step, and far beyond this turn the
/// position constraint fails.
pub const MAX_THERMAL_TURN: f64 = 0.25;

/// The working state of the hybrid move: its force pass, with the
/// neighbor list of the cores, and the store saved for a rejection (kept
/// between the trials, so a trial allocates nothing once the first has
/// run).
#[derive(Debug, Clone)]
pub(super) struct HybridState {
    forces: AnchorForces,
    saved: Option<MoleculeStore>,
}

impl HybridState {
    pub(super) fn new(kernel: &KickAnchored) -> HybridState {
        HybridState {
            forces: AnchorForces::new(*kernel, MD_SKIN),
            saved: None,
        }
    }
}

/// The largest hybrid time step in fs the adjustment allows for the
/// molecules of `store` at `temperature` Kelvin: the step in which the
/// fastest thermal rotor (the angular speed `sqrt(2 T / m_red) / 2l`, the
/// relative bead velocity of its two perpendicular degrees of freedom
/// over the rod length) turns by [`MAX_THERMAL_TURN`]; infinite for an
/// empty store.
pub(super) fn step_cap(store: &MoleculeStore, temperature: f64) -> f64 {
    (0..store.len())
        .map(|i| {
            let model = store.model(i);
            let omega = std::f64::consts::SQRT_2
                * units::thermal_velocity(temperature, model.reduced_mass())
                / model.rod_length;
            MAX_THERMAL_TURN / omega
        })
        .fold(f64::INFINITY, f64::min)
}

impl MoleculeMc {
    /// One hybrid trial on `store`: the velocities drawn by
    /// [`MoleculeStore::draw_velocities`] at the temperature of the moves,
    /// the number of RATTLE steps of `hybrid.max_step` fs that
    /// `hybrid_length` gives, accepted with `min(1, exp(-beta Delta H))`,
    /// `H` the potential (of the force pass) plus the kinetic energy. A
    /// step whose position constraint has no root rejects the trial. An
    /// acceptance recomputes the running energy and the cells from the
    /// new positions; a rejection puts the saved store back. Either way
    /// the velocities end at zero. An empty store has nothing to move and
    /// is skipped without a trial.
    pub(super) fn hybrid<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        if store.is_empty() || self.hybrid_length.maximum() == 0 {
            return;
        }
        let dt = self.hybrid.max_step;
        let HybridState { forces, saved } = &mut self.hybrid_state;
        match saved {
            Some(saved) => saved.clone_from(store),
            None => *saved = Some(store.clone()),
        }
        store.draw_velocities(1.0 / self.beta, rng);
        // The other moves do not report the drift of the cores the list
        // needs: a fresh list for every trial.
        forces.invalidate();
        let mut field = forces.force_field();
        let u_old = store.compute_site_forces(&mut field);
        let h_old = u_old + store.kinetic_energy();
        // The potential energy at the end of the trajectory; `None` once a
        // step failed.
        let mut u_new = Some(u_old);
        for _ in 0..self.hybrid_length.draw(rng) {
            u_new = store
                .try_rattle_step(dt, &mut field)
                .ok()
                .map(|step| step.potential_energy);
            if u_new.is_none() {
                break;
            }
        }
        drop(field);
        let h_new = u_new.map(|u| u + store.kinetic_energy());
        let accepted =
            h_new.is_some_and(|h_new| accept(rng, boltzmann_factor(self.beta, h_old, h_new)));
        self.hybrid.record(accepted);
        if accepted {
            self.refresh(store);
        } else if let Some(saved) = &self.hybrid_state.saved {
            store.clone_from(saved);
        }
        store.scale_velocities(0.0);
    }

    /// Adjust the hybrid time step towards [`HYBRID_TARGET_ACCEPTANCE`]
    /// once its window holds more than [`HYBRID_MIN_TRIALS`] trials,
    /// capped at [`step_cap`] (equilibration only, as the other steps).
    pub(super) fn adjust_hybrid_step(&mut self) {
        self.hybrid
            .adjust_towards(HYBRID_TARGET_ACCEPTANCE, HYBRID_MIN_TRIALS, self.hybrid_cap);
    }
}
