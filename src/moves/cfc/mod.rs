//! Port of the CFC moves of Brick-CFCMC (`FORTRAN_VLUGT_HENS/SOURCE`:
//! `lambdamove.f`, `NVPT_hybrid.f`, `GE_hybrid.f`, `RXMC_hybrid.f`,
//! `wang_landau.f`, `interactionlambda.f`): the continuous fractional
//! component method. A fractional group - one molecule (`Nvt`, `Gibbs`)
//! or the reactants or products of a reaction (`Reaction`) - interacts
//! at the scale `lambda_LJ` of its fractional parameter `lambda`
//! (`crate::energy::fractional`); its molecules live in
//! `System::fractional`, out of the whole molecules.
//!
//! | Move | `lambda` | Trial | Brick |
//! |------|----------|-------|-------|
//! | lambda | any | `lambda += U(-1, 1) MaximumLambdaChange`, rejected outside (0, 1) | `lambdamove.f` |
//! | hybrid, `Nvt` | `< SwapSwitch` | reinsertion at a random position | `NVPT_hybrid.f` |
//! | hybrid, `Nvt` | `> ChangeSwitch` | identity change with a whole molecule of the box | `NVPT_hybrid.f` |
//! | hybrid, `Gibbs` | `< SwapSwitch` | to a random position in the other box | `GE_hybrid.f` |
//! | hybrid, `Gibbs` | `> ChangeSwitch` | identity change with a whole molecule of the other box | `GE_hybrid.f` |
//! | hybrid, `Reaction` | `< SwapSwitch` | reactants replaced by products (or back) at random positions | `RXMC_hybrid.f` |
//! | hybrid, `Reaction` | `> ChangeSwitch` | identity change: the group becomes whole, whole molecules of the other side fractional | `RXMC_hybrid.f` |
//!
//! `lambda_LJ` is 0 in the first of the `N` `LambdaBins` bins, then
//! `(lambda - 1/N) / (1 - 1/N)` up to 1 at `lambda = 1`
//! (`interactionlambda.f` with `LambdaSwitch = 1`: Lennard-Jones only). A weight function `W(bin, box, step)`
//! biases the moves towards a flat `p(lambda)`; the Wang-Landau scheme
//! builds it in the equilibration (`W -= Fmod` at the state after every
//! CFC move; once the histogram is flat, `Fmod /= Fred`), and the
//! production keeps the last weights of a flat histogram.
//! The unbiased `p(lambda)` is the visit count times `exp(-W)`.
//!
//! This module holds the fractional groups, the energies of trial sites
//! and the fractional translation; `lambda.rs` the lambda move,
//! `hybrid.rs` the hybrid moves, `wang_landau.rs` the weight scheme.

use crate::moves::TrialMove;
use crate::moves::accept::{accept, boltzmann_factor};
use crate::neighbors::WalkMode;
use crate::random::select_int;
use crate::system::{Ensemble, FracParticle, System, fixed_distance2};

mod hybrid;
mod lambda;
mod wang_landau;

/// The type of a fractional group.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FractionalKind {
    /// One molecule of a species in a fixed box (NVT/NPT).
    Nvt(usize),
    /// One molecule of a species moving between the Gibbs boxes.
    Gibbs(usize),
    /// Reaction `r` of `Ensemble::reactions` in a fixed box: its
    /// reactants (step 0) or its products (step 1).
    Reaction(usize),
}

/// The settings of the Wang-Landau scheme (Brick `Fred`, `Flatc`); the
/// modification itself (Brick `Fmod`) is the `modification` of every fractional
/// group, which starts at `WangLandau.Modification` and shrinks on its
/// own.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WangLandau {
    /// The factor the modification of a group is divided by once its
    /// histogram is flat.
    pub reduction: f64,
    /// The flatness criterion: a histogram is flat once the spread of
    /// its visits (max - min) is below this fraction of their mean.
    pub flatness: f64,
}

/// Where the Wang-Landau scheme of the weight functions stands.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum WangLandauState {
    /// No scheme: the weights stay 0.
    #[default]
    Off,
    /// The equilibration: the scheme updates the weights.
    Learning(WangLandau),
    /// The production: every group keeps the weights of its last flat
    /// histogram.
    Done,
}

/// The settings of the CFC moves.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Cfc {
    /// The weight of the lambda move in the selection.
    pub lambda_probability: f64,
    /// The weight of the hybrid move in the selection.
    pub hybrid_probability: f64,
    /// The hybrid move swaps below this lambda.
    pub swap_switch: f64,
    /// The hybrid move changes identity above this lambda.
    pub change_switch: f64,
    /// The Wang-Landau scheme.
    pub wang_landau: WangLandauState,
}

/// The (box, step) blocks of a weight function: box 0 or 1 (at most two
/// boxes) times step 0 or 1 (reactants, products), see
/// [`Fractional::index`].
const WEIGHT_BLOCKS: usize = 4;

/// One fractional group, its weight function and its move counts.
#[derive(Debug, Clone)]
pub struct Fractional {
    /// The type of the group.
    pub kind: FractionalKind,
    /// The box it is in.
    pub box_: usize,
    /// The fractional parameter, in (0, 1).
    pub lambda: f64,
    /// The reaction step (0 reactants, 1 products; 0 otherwise).
    pub step: usize,
    /// The number of lambda bins of the weight function.
    pub bins: usize,
    /// `W` per (box, step, bin), see [`Fractional::index`].
    pub weight: Vec<f64>,
    /// The weights of the last flat histogram.
    weight_prev: Vec<f64>,
    /// The Wang-Landau visit histogram.
    histogram: Vec<f64>,
    /// The Wang-Landau modification of the weights (Brick `Fmod`).
    modification: f64,
    /// The trials and the step of the lambda move.
    pub lambda_move: TrialMove,
    /// The trials of the hybrid swaps (reinsertion, box swap, reaction
    /// swap).
    pub swap: TrialMove,
    /// The trials of the hybrid identity changes.
    pub change: TrialMove,
}

impl Fractional {
    /// A group of `kind` in box `box_` with `bins` lambda bins, lambda
    /// steps up to `max_lambda_change` and the Wang-Landau modification
    /// `modification`; lambda in its first bin (`lambda_LJ = 0`).
    pub fn new(
        kind: FractionalKind,
        box_: usize,
        bins: usize,
        max_lambda_change: f64,
        modification: f64,
    ) -> Fractional {
        Fractional {
            kind,
            box_,
            lambda: 0.5 / bins as f64,
            step: 0,
            bins,
            weight: vec![0.0; WEIGHT_BLOCKS * bins],
            weight_prev: vec![0.0; WEIGHT_BLOCKS * bins],
            histogram: vec![0.0; WEIGHT_BLOCKS * bins],
            modification,
            // These count the trials and hold the lambda step; their
            // `weight` is not read: the CFC settings
            // (`Cfc::lambda_probability`, `Cfc::hybrid_probability`)
            // weigh the moves.
            lambda_move: TrialMove::new(1.0, max_lambda_change),
            swap: TrialMove::new(1.0, 0.0),
            change: TrialMove::new(1.0, 0.0),
        }
    }

    /// The bin of `lambda`.
    pub fn bin(&self, lambda: f64) -> usize {
        ((lambda * self.bins as f64) as usize).min(self.bins - 1)
    }

    /// The position of (box, step, bin) in the weights and histograms.
    pub fn index(&self, b: usize, step: usize, bin: usize) -> usize {
        (2 * b + step) * self.bins + bin
    }

    /// The weight at `lambda` in box `b`, step `step`.
    pub fn w(&self, b: usize, step: usize, lambda: f64) -> f64 {
        self.weight[self.index(b, step, self.bin(lambda))]
    }

    /// The interaction scale `lambda_LJ` of `lambda`: 0 in the first
    /// bin, then linear up to 1 at `lambda = 1` (`interactionlambda.f`,
    /// `LambdaSwitch = 1`).
    pub fn lambda_lj(&self, lambda: f64) -> f64 {
        let n = self.bins as f64;
        ((lambda - 1.0 / n) / (1.0 - 1.0 / n)).clamp(0.0, 1.0)
    }

    /// The (box, step) blocks of the weight function it visits among
    /// `nbox` boxes.
    pub fn blocks(&self, nbox: usize) -> Vec<(usize, usize)> {
        match self.kind {
            FractionalKind::Nvt(_) => vec![(self.box_, 0)],
            FractionalKind::Gibbs(_) => (0..nbox).map(|b| (b, 0)).collect(),
            FractionalKind::Reaction(_) => vec![(self.box_, 0), (self.box_, 1)],
        }
    }
}

/// One molecule of a trial: its species, position and interaction
/// scale, and where it is now - a whole particle (`whole`), a
/// fractional one (`frac`) or neither (inserted by the trial).
#[derive(Debug, Clone, Copy)]
struct Site {
    species: usize,
    position: [f64; 3],
    lambda: f64,
    whole: Option<usize>,
    frac: Option<usize>,
}

impl Site {
    /// The whole particle `w` of box `sys` at full strength.
    fn whole(sys: &System, w: usize) -> Site {
        let p = sys.particles.get(w);
        Site {
            species: p.species(),
            position: p.position(),
            lambda: 1.0,
            whole: Some(w),
            frac: None,
        }
    }

    /// The fractional molecule `k` of box `sys` at scale `lambda`.
    fn fractional(sys: &System, k: usize, lambda: f64) -> Site {
        let p = &sys.fractional[k].particle;
        Site {
            species: p.species,
            position: p.position,
            lambda,
            whole: None,
            frac: Some(k),
        }
    }
}

/// The virial and energy of `sites` with the rest of box `sys` and
/// among themselves, at their scales: each site's probe without the
/// fractional sites, minus its pairs with the whole sites the probe
/// saw at full strength, plus every pair of sites once.
fn sites_energy(sys: &System, sites: &[Site]) -> (f64, f64) {
    let skip: Vec<usize> = sites.iter().filter_map(|s| s.frac).collect();
    let spacing = sys.particles.spacing();
    let pair = |s: &Site, position: [f64; 3], species: usize, lambda: f64| {
        let r2 = fixed_distance2(
            sys.particles.lattice_point(s.position),
            sys.particles.lattice_point(position),
            spacing,
        );
        sys.pair_potentials
            .pair(s.species, species)
            .virial_energy_lambda(r2, lambda)
    };
    let (mut vir, mut upot) = (0.0, 0.0);
    for (k, s) in sites.iter().enumerate() {
        let (v, u) = sys.probe_lambda(
            s.position,
            s.species,
            s.lambda,
            s.whole,
            &skip,
            WalkMode::Auto,
        );
        vir += v;
        upot += u;
        for w in sites.iter().filter_map(|t| t.whole) {
            if Some(w) != s.whole {
                let p = sys.particles.get(w);
                let (v, u) = pair(s, p.position(), p.species(), s.lambda);
                vir -= v;
                upot -= u;
            }
        }
        for t in &sites[..k] {
            let (v, u) = pair(s, t.position, t.species, s.lambda * t.lambda);
            vir += v;
            upot += u;
        }
    }
    (vir, upot)
}

/// The change `(dvir, dupot)` of the tail corrections of box `sys` when
/// the sites `old` become `new`: the counts change by the scales of the
/// new sites minus those of the old ones.
fn sites_tail(sys: &System, old: &[Site], new: &[Site]) -> (f64, f64) {
    if !sys.has_tail() {
        return (0.0, 0.0);
    }
    let mut dn = vec![0.0; sys.pair_potentials.nspecies()];
    for s in new {
        dn[s.species] += s.lambda;
    }
    for s in old {
        dn[s.species] -= s.lambda;
    }
    sys.tail_change(&dn)
}

impl Ensemble {
    /// The species of the molecules of fractional group `g` at reaction
    /// step `step`, one entry per molecule.
    fn group_species(&self, g: usize, step: usize) -> Vec<usize> {
        match self.fractionals[g].kind {
            FractionalKind::Nvt(s) | FractionalKind::Gibbs(s) => vec![s],
            FractionalKind::Reaction(r) => self.reactions[r]
                .stoichiometry
                .iter()
                .enumerate()
                .filter(|&(_, &n)| if step == 0 { n < 0 } else { n > 0 })
                .flat_map(|(s, &n)| std::iter::repeat_n(s, n.unsigned_abs() as usize))
                .collect(),
        }
    }

    /// The indices of the molecules of group `g` in its box's
    /// `fractional`.
    fn members(&self, g: usize) -> Vec<usize> {
        let b = self.fractionals[g].box_;
        (0..self.systems[b].fractional.len())
            .filter(|&k| self.systems[b].fractional[k].group == g)
            .collect()
    }

    /// The sites of the molecules of group `g` at scale `lambda`.
    fn member_sites(&self, g: usize, lambda: f64) -> Vec<Site> {
        let sys = &self.systems[self.fractionals[g].box_];
        self.members(g)
            .into_iter()
            .map(|k| Site::fractional(sys, k, lambda))
            .collect()
    }

    /// `n` distinct random whole particles of `species` in box `b` per
    /// entry of `species`, or `None` when the box has too few.
    fn pick_wholes(&mut self, b: usize, species: &[usize]) -> Option<Vec<usize>> {
        let mut picked = Vec::with_capacity(species.len());
        for &s in species {
            let candidates: Vec<usize> = (0..self.systems[b].npart())
                .filter(|&i| {
                    self.systems[b].particles.get(i).species() == s && !picked.contains(&i)
                })
                .collect();
            if candidates.is_empty() {
                return None;
            }
            picked.push(candidates[select_int(&mut self.rng, candidates.len())]);
        }
        Some(picked)
    }

    /// Set the fractional parameter of group `g` (and the scale of its
    /// molecules).
    fn set_lambda(&mut self, g: usize, lambda: f64) {
        self.fractionals[g].lambda = lambda;
        let scale = self.fractionals[g].lambda_lj(lambda);
        let b = self.fractionals[g].box_;
        for f in &mut self.systems[b].fractional {
            if f.group == g {
                f.lambda = scale;
            }
        }
    }

    /// Place the fractional groups: a reaction group draws its step,
    /// every molecule a random position in the group's box, lambda in
    /// its first bin (no interaction). Brick `initialize.f`.
    pub fn init_fractionals(&mut self) {
        for sys in &mut self.systems {
            sys.fractional.clear();
        }
        for g in 0..self.fractionals.len() {
            if matches!(self.fractionals[g].kind, FractionalKind::Reaction(_)) {
                self.fractionals[g].step = select_int(&mut self.rng, 2);
            }
            let f = &self.fractionals[g];
            let (b, step, lambda) = (f.box_, f.step, f.lambda);
            for s in self.group_species(g, step) {
                let position = self.random_position(b);
                let particle = self.components[s].make_particle(position, s);
                self.systems[b].fractional.push(FracParticle {
                    particle,
                    group: g,
                    lambda: 0.0,
                });
            }
            self.set_lambda(g, lambda);
        }
    }

    /// Translate a uniformly random fractional molecule by up to its
    /// box's `MaximumDisplacement` per axis (Brick translates every
    /// molecule, the fractional ones too): `exp(-beta dU)`, counted with
    /// the box's translations.
    pub(crate) fn cfc_translation(&mut self) {
        let total: usize = self.systems.iter().map(|s| s.fractional.len()).sum();
        let global = select_int(&mut self.rng, total);
        let (b, k) = self.locate_fractional(global);
        let delta = self.systems[b].translation.max_step;
        let particles = &self.systems[b].particles;
        let current = particles.lattice_point(self.systems[b].fractional[k].particle.position);
        let (moved, crossings) = self.random_displacement(b, current, delta);
        let position = self.systems[b].particles.position_of(moved);
        let old = Site::fractional(&self.systems[b], k, self.systems[b].fractional[k].lambda);
        self.ensure_list(b);
        let sys = &self.systems[b];
        let (vo, uo) = sites_energy(sys, &[old]);
        let (vn, un) = sites_energy(sys, &[Site { position, ..old }]);
        let accepted = accept(&mut self.rng, boltzmann_factor(self.beta, uo, un));
        let sys = &mut self.systems[b];
        sys.translation.record(accepted);
        if accepted {
            let p = &mut sys.fractional[k].particle;
            p.position = position;
            for (image, c) in p.image.iter_mut().zip(crossings) {
                *image += c;
            }
            sys.etotal += un - uo;
            sys.vtotal += vn - vo;
        }
    }

    /// `(box, index)` of the fractional molecule `global` counted over
    /// all boxes.
    fn locate_fractional(&self, global: usize) -> (usize, usize) {
        let mut k = global;
        for (b, sys) in self.systems.iter().enumerate() {
            if k < sys.fractional.len() {
                return (b, k);
            }
            k -= sys.fractional.len();
        }
        unreachable!("fractional molecule {global} exists")
    }

    /// A uniformly random fractional group.
    pub(crate) fn select_fractional(&mut self) -> usize {
        let n = self.fractionals.len();
        select_int(&mut self.rng, n)
    }
}

#[cfg(test)]
mod tests;
