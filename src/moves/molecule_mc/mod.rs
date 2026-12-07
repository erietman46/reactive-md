//! Monte Carlo of the rigid two-site molecules of [`MoleculeStore`]
//! with the anchor pair kernel [`KickAnchored`] (NVT, one box, one kernel for
//! every pair): the translation, the rotation and the reorientation of
//! one molecule, and the aggregation-volume-bias moves (AVBMC) that
//! make and break a dimer bond in one step. The NO2 bond is about `27
//! epsilon` (23 `k_B T` at 298 K) deep, so the local moves practically
//! never make or break one; the equilibrium composition needs AVBMC.
//!
//! **State and target.** A configuration is the cores `r_i` in the
//! periodic box and the bond vectors `d_i = a n_i`, `n_i` a unit
//! vector: the orientation is the bond vector, there are no rotational
//! equations. The target density is `exp(-beta U)` with respect to the
//! uniform measure `prod d^3 r_i d^2 n_i`, `beta = 1 / T` (energies in
//! Kelvin). Every move changes one molecule `i`, so `Delta U` is the
//! energy of `i` with all the others after the move minus before
//! (`energy.rs`), and the move is accepted with probability `min(1,
//! factor)` ([`accept`]). Detailed balance for a proposal density
//! `alpha` asks
//!
//! ```text
//! factor(o -> n) = alpha(n -> o) / alpha(o -> n) exp(-beta Delta U).
//! ```
//!
//! **Translation** (`local.rs`). The core moves by `delta` uniform in
//! `[-D, D]^3` and the patch with it (the bond vector is kept). The
//! reverse move is `-delta`, as likely, and the lattice rounding of the
//! cores is ties-to-even, so it lands exactly on the old point: the
//! factor is `exp(-beta Delta U)`.
//!
//! **The rotations** (`local.rs`) follow Cassandra (MaginnGroup/Cassandra,
//! `Src/move_rotate.f90` at e217e33: `Rotate_Molecule_Axis` and
//! `Rotate_Molecule_Eulerian`), re-implemented here. Both turn the
//! molecule about its centre of mass (COM): the bond vector goes from
//! `d` to `d' = Q d` and the core moves by `(m_p / m) (d - d')`, so the
//! COM `r + (m_p / m) d` stays and both sites move. Whatever `Q`, the
//! map `(r, n) -> (r + (m_p / m) a (n - Q n), Q n)` keeps the uniform
//! measure `d^3 r d^2 n` (a rotation of `n`, then a shift of `r` by a
//! function of `n` alone: unit Jacobian), so a proposal that draws `Q`
//! and `Q^-1` with the same probability is symmetric and the factor is
//! `exp(-beta Delta U)`. The turned bond is rescaled to the length `a`,
//! so rounding cannot make it drift; that rounding (`1e-16` Angstrom)
//! leaves a reverse turn that far from the old place, far below every
//! length of the potential.
//!
//! - *Axis rotation* (`Rotate_Molecule_Axis`, the scheme of RASPA3
//!   `rotation.cpp`): one of the lab axes x, y, z with probability 1/3
//!   and an angle uniform in `[-Phi, Phi]`. The reverse is the same axis
//!   with the opposite angle, as likely. Cassandra's matrix turns about z
//!   for its first and third axis choice and about x for the second
//!   (still ergodic); here each choice is the true rotation about x, y
//!   or z, whose products reach every rotation. `Phi` adjusts during the
//!   equilibration as in Cassandra: times 0.95 below the target
//!   acceptance, times 1.05 above it, kept in `[0.01, pi]`.
//! - *Reorientation* (`Rotate_Molecule_Eulerian`): Cassandra applies a
//!   uniformly random rotation `A` (the Goldstein matrix of the Euler
//!   angles with `cos theta = 1 - 2 u` and `phi`, `psi` uniform), about
//!   the COM. For a linear molecule only `A n` matters, and for a
//!   rotation uniform on SO(3) (Haar measure) `A n` is uniform on the
//!   sphere whatever `n`: the Haar measure is invariant under the
//!   rotation taking `n` to any other unit vector. So drawing the new
//!   orientation `n'` uniformly on the sphere, independent of `n`, is
//!   the same move; its proposal density `1 / (4 pi)` is symmetric. The
//!   direction is drawn with `cos theta` and `phi` uniform (Archimedes;
//!   exact like the Marsaglia draw).
//!
//! **AVBMC** (`avbmc.rs`; B. Chen and J. I. Siepmann, J. Phys. Chem. B
//! 104, 8725 (2000) and 105, 11275 (2001)). The bonded region of a
//! target `j` is the sphere `R < R_in` about its core (core-core
//! distance, minimum image), of volume `V_in = 4 pi R_in^3 / 3`; the
//! rest of the box, `V_out = V - V_in`, is its outside. In a state with
//! `N_in` molecules inside the region of `j` (`j` not counted) and
//! `N_out = N - 1 - N_in` outside, the two moves are
//!
//! - *in* (weight `w_in`): pick the target `j` uniformly (`1 / N`) and
//!   the molecule `i` uniformly among the `N_out` outside it; put the
//!   core of `i` in the region of `j` with the density `b_r / V_in` and
//!   give it the orientation of density `b_n / (4 pi)`;
//! - *out* (weight `w_out`): pick `j` uniformly and `i` uniformly among
//!   the `N_in` inside; put the core of `i` uniformly outside
//!   (`1 / V_out`) with a uniform orientation (`1 / (4 pi)`).
//!
//! The moved molecule is drawn from the inside and outside lists of the
//! target, so the acceptance carries the counts: the list selection of
//! AVBMC-2 (Chen and Siepmann 2001). (Drawing `i` from all `N - 1`
//! molecules and rejecting a draw on the wrong side, as AVBMC-1 does,
//! would drop the counts.) The move weights set the bias probability,
//! `p_bias = w_in / (w_in + w_out)`.
//! The out-move undoing an in-move `o -> n` sees `N_in(n) = N_in(o) +
//! 1`, so
//!
//! ```text
//! factor_in  = w_out V_in N_out / (w_in V_out (N_in + 1)) / (b_r b_n) exp(-beta Delta U),
//! factor_out = w_in V_out N_in / (w_out V_in (N_out + 1)) * (b_r b_n) exp(-beta Delta U),
//! ```
//!
//! the counts those of the state before the move, the bias factors
//! `b_r b_n` those of the configuration inside the region (the new one
//! of an in-move, the old one of an out-move). A move from a state
//! without a candidate (`N_out = 0` for in, `N_in = 0` for out) is
//! rejected, which keeps the balance. Without the bias, `b_r = b_n = 1`:
//! the core uniform in the sphere, the orientation uniform.
//!
//! **The orientation bias.** A bonded pair has its patches facing: the
//! patch of `j` points at `i` and that of `i` at `j`. With the
//! concentration `kappa > 0` the in-move draws the direction `u` of the
//! core of `i` from `j` with the von Mises-Fisher density `kappa
//! exp(kappa u . n_j) / (4 pi sinh kappa)` about `n_j`, the distance
//! `R_in U^(1/3)` (uniform in volume), and the orientation `n_i` with
//! the same density about `-u`. The proposal density relative to the
//! uniform one is then exactly
//!
//! ```text
//! b_r = B(u . n_j),   b_n = B(-u . n_i),   B(c) = 2 kappa exp(kappa (c - 1)) / (1 - exp(-2 kappa)),
//! ```
//!
//! (`4 pi` times the von Mises-Fisher density; `B = 1` for `kappa = 0`),
//! so no Rosenbluth weight is needed: the correction is the density
//! ratio in the factors above, which the out-move evaluates at the
//! present place of `i`. Only the region is biased; the target state is
//! the same for every `kappa`.
//!
//! **Hybrid** (`hybrid.rs`; the rigid-molecule counterpart of
//! `crate::moves::hybrid_mc`). One trial moves the whole box: site
//! velocities drawn Maxwell-Boltzmann, the bond component of each
//! relative velocity removed by the mass-weighted projection and then
//! the total momentum ([`MoleculeStore::draw_velocities`], not
//! rescaled), the number of RATTLE time steps the trajectory length
//! gives (`FixedSteps`, or uniform in `1..=MaximumSteps`), and the
//! acceptance `min(1, exp(-beta Delta H))` on `H = U + K`. Why this
//! samples the target above:
//!
//! - The two projections are orthogonal in the mass metric and commute
//!   (the removed bond directions carry no momentum; a common shift of
//!   every site keeps the bonds), so the momenta are exactly Gaussian
//!   on the cotangent space of the constraints with zero total momentum.
//!   The total momentum stays zero under pair forces, so the trajectory
//!   lives on that subspace, and the energy does not depend on the
//!   position of the box as a whole.
//! - RATTLE is symplectic on the constraint manifold, so it keeps the
//!   Liouville measure, whose position marginal is `exp(-beta U)` times
//!   the surface measure of the mass metric. With one fixed bond per
//!   molecule that measure is a constant times `d^3 R d^2 n` (`R` the
//!   COM): the uniform measure of the other moves, so the hybrid move
//!   may be mixed with them in any weights.
//! - Reversibility: the position constraint takes the smaller root `s`,
//!   and the new bond then has `d . d' = sqrt(disc) > 0`; from `d'` with
//!   the velocities reversed the free bond is `d` again and the smaller
//!   root is 0, so the step retraces itself exactly whenever the forward
//!   step had a root. A step without a root (a molecule turning by
//!   about 90 degrees) rejects the trial; as the map is an involution on
//!   the states where it is defined, the rejection keeps the balance.
//!
//! The time step adjusts towards 65% acceptance during the
//! equilibration, capped where a thermal rotor would turn
//! [`MAX_THERMAL_TURN`] rad per step. A rejection puts the saved store
//! back; an acceptance recomputes the running energy and the cells. The
//! trajectories are a proposal, not physical time.
//!
//! **Steps.** The maximum displacement (Angstrom per axis) and the
//! maximum angle (radians) adjust towards a set acceptance by
//! [`MoleculeMc::adjust_steps`]: the displacement by the rule of
//! [`TrialMove::adjust_towards`], the angle by that of Cassandra
//! ([`TrialMove::adjust_by_steps`]). A step that changes with the
//! history breaks detailed balance, so the caller adjusts during the
//! equilibration only and freezes the steps for the production.
//!
//! **Cost.** The partners of a molecule, for its energy (`energy.rs`)
//! and for the bonded region of AVBMC, come from a cell list of the
//! cores (`cells.rs`, cells of at least the cut-off and the bonded
//! radius, updated at every accepted move): O(1) per move at a fixed
//! density. A box where the 27 cells around a point would cover more
//! than half of it (256 NO2 at `rho sigma^3 = 0.4`: 3 cells per axis)
//! loops over all molecules instead, O(N) per move, which the cells
//! reproduce up to the order of the energy sums (2048 NO2 there: 6
//! cells per axis, a local move about 3 times faster than the loop). An
//! AVBMC move collects the bonded partners of its target, in index
//! order, in a buffer kept between the moves; the local moves allocate
//! nothing.

mod avbmc;
mod cells;
mod energy;
mod hybrid;
mod local;
#[cfg(test)]
mod tests;

use crate::md::MoleculeStore;
use crate::moves::accept::{accept, boltzmann_factor};
use crate::moves::hybrid_mc::{DEFAULT_FIXED_STEPS, TrajectoryLength};
use crate::moves::{MIN_TRIALS, TrialMove};
use crate::potentials::{KickAnchored, NO2_SIGMA};
use crate::random::uniform;
use crate::system::{Fixed, fixed_distance2, min_edge};
use avbmc::DirectionBias;
use cells::CoreCells;
use hybrid::HybridState;
pub use hybrid::MAX_THERMAL_TURN;
use rand::RngExt;

/// The default radius of the bonded region in units of the potential's
/// `sigma`: the NO2 bond criterion of the KickAnchored model, `R < 0.73
/// sigma` (the top of the barrier of the radial free energy).
pub const BONDED_RADIUS_SIGMA: f64 = 0.73;

/// The default concentration `kappa` of the orientation bias of the
/// AVBMC in-move (see [`MoleculeMcSettings::no2`]).
pub const CONCENTRATION: f64 = 100.0;

/// The default acceptance the maximum displacement and angle adjust
/// towards.
pub const TARGET_ACCEPTANCE: f64 = 0.5;

/// The settings of [`MoleculeMc`] that are not moves.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MoleculeMcSettings {
    /// The temperature `T` in Kelvin.
    pub temperature: f64,
    /// The radius `R_in` in Angstrom of the bonded region of AVBMC: a
    /// core-core distance.
    pub bonded_radius: f64,
    /// The concentration `kappa` of the orientation bias of the AVBMC
    /// in-move (0: uniform).
    pub concentration: f64,
    /// The acceptance the maximum displacement and angle adjust towards.
    pub target_acceptance: f64,
}

impl MoleculeMcSettings {
    /// NO2 at `temperature`: the bond criterion `R < 0.73 sigma`
    /// (2.7207 Angstrom), the orientation bias `kappa = 100` (a cone of
    /// about `1 / sqrt(kappa) = 0.1` rad; a bonded KickAnchored pair is
    /// aligned within some 0.05 rad, the misalignment penalty growing
    /// like `|u_LJ'(R)| d theta^2`) and 50% acceptance.
    pub fn no2(temperature: f64) -> MoleculeMcSettings {
        MoleculeMcSettings {
            temperature,
            bonded_radius: BONDED_RADIUS_SIGMA * NO2_SIGMA,
            concentration: CONCENTRATION,
            target_acceptance: TARGET_ACCEPTANCE,
        }
    }
}

/// A trial move of [`MoleculeMc`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MoleculeMove {
    /// A molecule translated.
    Translation,
    /// A molecule rotated about a lab axis through its centre of mass.
    Rotation,
    /// A molecule given a uniformly random orientation about its centre
    /// of mass.
    Reorientation,
    /// A molecule moved into the bonded region of a target.
    AvbmcIn,
    /// A molecule moved out of the bonded region of a target.
    AvbmcOut,
    /// The whole box moved by a hybrid Monte Carlo/molecular dynamics
    /// trajectory.
    Hybrid,
}

/// The Monte Carlo moves of the molecules of one box: the kernel, the
/// settings, the moves with their weights, steps and counts, and the
/// running potential energy of the store the moves act on.
#[derive(Debug, Clone)]
pub struct MoleculeMc {
    kernel: KickAnchored,
    /// `d / 2l`: the anchor displacement is `s = R + (d / 2l) (D_j -
    /// D_i)` with the rod vectors `D`.
    anchor_scale: f64,
    beta: f64,
    /// `R_in` and `R_in^2` in Angstrom and Angstrom^2.
    bonded_radius: f64,
    bonded_radius2: f64,
    /// `V_in / V_out`, the volume factor of AVBMC (the box is fixed).
    in_volume_ratio: f64,
    bias: DirectionBias,
    target_acceptance: f64,
    /// The running potential energy in Kelvin.
    energy: f64,
    /// The cell list of the cores; `None`: a box too small for it, where
    /// every molecule is a candidate partner.
    cells: Option<CoreCells>,
    /// The molecules in the bonded region of the target of the AVBMC move
    /// in progress, in index order.
    partners: Vec<usize>,
    /// The translation: its step is the maximum displacement per axis
    /// in Angstrom.
    pub translation: TrialMove,
    /// The axis rotation: its step is the maximum angle in radians.
    pub rotation: TrialMove,
    /// The reorientation (no step).
    pub reorientation: TrialMove,
    /// The AVBMC in-move (no step).
    pub avbmc_in: TrialMove,
    /// The AVBMC out-move (no step).
    pub avbmc_out: TrialMove,
    /// The hybrid move: its step is the time step in fs.
    pub hybrid: TrialMove,
    /// The number of time steps of a hybrid trial.
    pub hybrid_length: TrajectoryLength,
    /// The largest hybrid time step the adjustment allows in fs
    /// (`hybrid::step_cap`).
    hybrid_cap: f64,
    hybrid_state: HybridState,
}

/// A trial place of one molecule: the core lattice point, the box
/// crossings of the move and the bond vector.
#[derive(Debug, Clone, Copy)]
struct Trial {
    core: [Fixed; 3],
    crossings: [isize; 3],
    bond: [f64; 3],
}

impl MoleculeMc {
    /// The moves of the molecules of `store` with the pair `kernel` and
    /// `settings`; the running energy is that of `store`. The moves
    /// start with the weights 1 (translation, rotation), 1/4
    /// (reorientation and each AVBMC move) and 0 (hybrid), the steps 0.5
    /// Angstrom, 0.5 rad and 1 fs, and hybrid trials of
    /// [`DEFAULT_FIXED_STEPS`] time steps.
    ///
    /// # Errors
    ///
    /// `Error MoleculeMc !!! ...`: a temperature, bonded radius or
    /// concentration that is not a positive (concentration: non-negative)
    /// number; a target acceptance outside (0, 1); a molecule whose bond
    /// length is not the `a` of the kernel; a box edge not beyond twice
    /// the cut-off (the minimum image must hold every interacting pair)
    /// or the bonded region not inside half the box.
    pub fn new(
        kernel: KickAnchored,
        settings: MoleculeMcSettings,
        store: &MoleculeStore,
    ) -> Result<MoleculeMc, String> {
        validate(&kernel, &settings, store).map_err(|e| format!("Error MoleculeMc !!! {e}"))?;
        let v_in = 4.0 / 3.0 * std::f64::consts::PI * settings.bonded_radius.powi(3);
        let volume: f64 = store.length().iter().product();
        let anchor_scale = if store.is_empty() {
            0.0
        } else {
            kernel.anchor_offset() / store.model(0).rod_length
        };
        let mut mc = MoleculeMc {
            kernel,
            anchor_scale,
            beta: 1.0 / settings.temperature,
            bonded_radius: settings.bonded_radius,
            bonded_radius2: settings.bonded_radius * settings.bonded_radius,
            in_volume_ratio: v_in / (volume - v_in),
            bias: DirectionBias::new(settings.concentration),
            target_acceptance: settings.target_acceptance,
            energy: 0.0,
            cells: None,
            partners: Vec::new(),
            translation: TrialMove::new(1.0, 0.5),
            rotation: TrialMove::new(1.0, 0.5),
            reorientation: TrialMove::new(0.25, 0.0),
            avbmc_in: TrialMove::new(0.25, 0.0),
            avbmc_out: TrialMove::new(0.25, 0.0),
            hybrid: TrialMove::new(0.0, 1.0),
            hybrid_length: TrajectoryLength::Fixed(DEFAULT_FIXED_STEPS),
            hybrid_cap: hybrid::step_cap(store, settings.temperature),
            hybrid_state: HybridState::new(&kernel),
        };
        mc.refresh(store);
        Ok(mc)
    }

    /// The pair kernel.
    pub fn kernel(&self) -> &KickAnchored {
        &self.kernel
    }

    /// The radius `R_in` of the bonded region in Angstrom.
    pub fn bonded_radius(&self) -> f64 {
        self.bonded_radius
    }

    /// The running potential energy in Kelvin.
    pub fn energy(&self) -> f64 {
        self.energy
    }

    /// Set the running energy to the full recomputation for `store` and
    /// rebuild the cell list of its cores: the start, and after the store
    /// changed outside these moves (a state put back).
    pub fn refresh(&mut self, store: &MoleculeStore) {
        self.energy = self.total_energy(store);
        let reach = self.kernel.cutoff().max(self.bonded_radius);
        self.cells = CoreCells::new(store.length(), reach, store.cores());
    }

    /// Call `f` with every molecule of `store` whose core may lie within
    /// the cut-off or the bonded radius of the lattice point `q`: those of
    /// the cells around it, without cells all of them.
    fn for_each_candidate(&self, store: &MoleculeStore, q: [Fixed; 3], f: impl FnMut(usize)) {
        match &self.cells {
            Some(cells) => {
                debug_assert_eq!(cells.len(), store.len(), "the cells of another store");
                cells.for_each_near(q, f);
            }
            None => (0..store.len()).for_each(f),
        }
    }

    /// Every move with its weight.
    fn moves(&self) -> [(MoleculeMove, f64); 6] {
        [
            (MoleculeMove::Translation, self.translation.weight),
            (MoleculeMove::Rotation, self.rotation.weight),
            (MoleculeMove::Reorientation, self.reorientation.weight),
            (MoleculeMove::AvbmcIn, self.avbmc_in.weight),
            (MoleculeMove::AvbmcOut, self.avbmc_out.weight),
            (MoleculeMove::Hybrid, self.hybrid.weight),
        ]
    }

    /// A move drawn with the normalized weights; `None` when no move
    /// has a weight. The AVBMC acceptance assumes this selection: an
    /// in-move with the probability `w_in / sum w`, an out-move with
    /// `w_out / sum w`.
    pub fn select_move<R: RngExt + ?Sized>(&self, rng: &mut R) -> Option<MoleculeMove> {
        let total: f64 = self.moves().iter().map(|&(_, w)| w).sum();
        if total <= 0.0 {
            return None;
        }
        let mut x = total * uniform(rng);
        let mut chosen = None;
        for (mv, w) in self.moves() {
            if w > 0.0 {
                chosen = Some(mv);
                if x < w {
                    break;
                }
                x -= w;
            }
        }
        chosen
    }

    /// Attempt the move `mv` on `store`.
    pub fn attempt<R: RngExt + ?Sized>(
        &mut self,
        mv: MoleculeMove,
        store: &mut MoleculeStore,
        rng: &mut R,
    ) {
        match mv {
            MoleculeMove::Translation => self.translate(store, rng),
            MoleculeMove::Rotation => self.rotate(store, rng),
            MoleculeMove::Reorientation => self.reorient(store, rng),
            MoleculeMove::AvbmcIn => self.move_in(store, rng),
            MoleculeMove::AvbmcOut => self.move_out(store, rng),
            MoleculeMove::Hybrid => self.hybrid(store, rng),
        }
    }

    /// One trial: a move selected by weight ([`MoleculeMc::select_move`])
    /// and attempted.
    pub fn step<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        if let Some(mv) = self.select_move(rng) {
            self.attempt(mv, store, rng);
        }
    }

    /// Adjust the maximum displacement and angle towards the target
    /// acceptance (equilibration only; frozen for the production), once
    /// their windows hold more than [`MIN_TRIALS`] trials: the
    /// displacement capped at the cut-off, the angle by the steps of
    /// Cassandra within `[0.01, pi]`; and the hybrid time step towards
    /// 65% acceptance (see **Hybrid** above).
    pub fn adjust_steps(&mut self) {
        let target = self.target_acceptance;
        let cutoff = self.kernel.cutoff();
        self.translation.adjust_towards(target, MIN_TRIALS, cutoff);
        self.rotation
            .adjust_by_steps(target, MIN_TRIALS, (0.01, std::f64::consts::PI));
        self.adjust_hybrid_step();
    }

    /// Clear the counts of every move, keeping the weights and steps
    /// (the start of the production).
    pub fn reset_move_counts(&mut self) {
        for m in [
            &mut self.translation,
            &mut self.rotation,
            &mut self.reorientation,
            &mut self.avbmc_in,
            &mut self.avbmc_out,
            &mut self.hybrid,
        ] {
            m.reset_counts();
        }
    }

    /// Whether the core of `k` lies in the bonded region of `j`.
    fn is_bonded(&self, store: &MoleculeStore, j: usize, k: usize) -> bool {
        let cores = store.cores();
        fixed_distance2(cores[k], cores[j], store.spacing()) < self.bonded_radius2
    }

    /// The number of molecules in the bonded region of `j`.
    pub fn bonded_count(&self, store: &MoleculeStore, j: usize) -> usize {
        let mut count = 0;
        self.for_each_candidate(store, store.cores()[j], |k| {
            if k != j && self.is_bonded(store, j, k) {
                count += 1;
            }
        });
        count
    }

    /// The fraction of the molecules with at least one other in their
    /// bonded region (0 for an empty store): the dimer fraction.
    pub fn bonded_fraction(&self, store: &MoleculeStore) -> f64 {
        let bonded = (0..store.len())
            .filter(|&j| self.bonded_count(store, j) > 0)
            .count();
        bonded as f64 / store.len().max(1) as f64
    }

    /// Accept or reject moving molecule `i` of `store` to `trial`, the
    /// proposal ratio `alpha(n -> o) / alpha(o -> n)` being `ratio`;
    /// on acceptance the store and the running energy follow. Returns
    /// whether the move was accepted.
    fn try_move<R: RngExt + ?Sized>(
        &mut self,
        store: &mut MoleculeStore,
        rng: &mut R,
        i: usize,
        trial: Trial,
        ratio: f64,
    ) -> bool {
        let old = self.molecule_energy(store, i);
        let new = self.energy_at(store, i, trial.core, trial.bond);
        let accepted = accept(rng, ratio * boltzmann_factor(self.beta, old, new));
        if accepted {
            store.move_molecule(i, trial.core, trial.crossings, trial.bond);
            if let Some(cells) = &mut self.cells {
                cells.moved(i, trial.core);
            }
            self.energy += new - old;
        }
        accepted
    }
}

/// The checks of [`MoleculeMc::new`]; the message without its prefix.
fn validate(
    kernel: &KickAnchored,
    settings: &MoleculeMcSettings,
    store: &MoleculeStore,
) -> Result<(), String> {
    let positive = [
        ("temperature", settings.temperature),
        ("bonded radius", settings.bonded_radius),
    ];
    for (name, value) in positive {
        // Written so NaN fails too.
        if !(value > 0.0 && value.is_finite()) {
            return Err(format!("The {name} must be a positive number, not {value}"));
        }
    }
    let kappa = settings.concentration;
    if !(kappa >= 0.0 && kappa.is_finite()) {
        return Err(format!(
            "The concentration must be a non-negative number, not {kappa}"
        ));
    }
    let target = settings.target_acceptance;
    if !(target > 0.0 && target < 1.0) {
        return Err(format!(
            "The target acceptance must lie in (0, 1), not {target}"
        ));
    }
    if let Some(i) = (1..store.len()).find(|&i| store.model(i) != store.model(0)) {
        return Err(format!(
            "Molecule {i} is a rod of another species: one species only (rod length {} vs {})",
            store.model(i).rod_length,
            store.model(0).rod_length
        ));
    }
    let edge = min_edge(store.length());
    if edge <= 2.0 * kernel.cutoff() {
        return Err(format!(
            "The box edge {edge} must exceed twice the cutoff {}",
            kernel.cutoff()
        ));
    }
    if settings.bonded_radius >= 0.5 * edge {
        return Err(format!(
            "The bonded radius {} must lie inside half the box edge {edge}",
            settings.bonded_radius
        ));
    }
    Ok(())
}
