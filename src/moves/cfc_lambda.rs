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

use crate::moves::TrialMove;
use crate::moves::accept::accept;
use crate::moves::reaction::ln_count_factor;
use crate::neighbors::WalkMode;
use crate::random::selectint;
use crate::system::{Ensemble, FracParticle, System, distance2};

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
/// modification itself (Brick `Fmod`) is the `fmod` of every fractional
/// group, which starts at `WangLandauModification` and shrinks on its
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

/// The settings of the CFC moves.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Cfc {
    /// The weights of the lambda and the hybrid moves in the selection.
    pub lambda_probability: f64,
    pub hybrid_probability: f64,
    /// The hybrid move swaps below `swap_switch` and changes identity
    /// above `change_switch`.
    pub swap_switch: f64,
    pub change_switch: f64,
    /// The Wang-Landau scheme (`None`: the weights stay 0).
    pub wang_landau: Option<WangLandau>,
    /// Whether the Wang-Landau scheme updates the weights (the
    /// equilibration).
    pub learning: bool,
}

/// The (box, step) blocks of a weight function: box 0 or 1 (at most two
/// boxes) times step 0 or 1 (reactants, products), see
/// [`Fractional::index`].
const WEIGHT_BLOCKS: usize = 4;

/// One fractional group, its weight function and its move counts.
#[derive(Debug, Clone)]
pub struct Fractional {
    pub kind: FractionalKind,
    /// The box it is in.
    pub box_: usize,
    /// The fractional parameter, in (0, 1).
    pub lambda: f64,
    /// The reaction step (0 reactants, 1 products; 0 otherwise).
    pub step: usize,
    pub bins: usize,
    /// `W` per (box, step, bin), see [`Fractional::index`].
    pub weight: Vec<f64>,
    /// The weights of the last flat histogram.
    weight_prev: Vec<f64>,
    /// The Wang-Landau visit histogram.
    histogram: Vec<f64>,
    fmod: f64,
    pub lambda_move: TrialMove,
    pub swap: TrialMove,
    pub change: TrialMove,
}

impl Fractional {
    /// A group of `kind` in box `box_` with `bins` lambda bins, lambda
    /// steps up to `max_lambda_change` and the Wang-Landau modification
    /// `fmod`; lambda in its first bin (`lambda_LJ = 0`).
    pub fn new(
        kind: FractionalKind,
        box_: usize,
        bins: usize,
        max_lambda_change: f64,
        fmod: f64,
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
            fmod,
            // These count the trials and hold the lambda step; their
            // `probability` is not read: the CFC settings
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

/// The virial and energy of `sites` with the rest of box `sys` and
/// among themselves, at their scales: each site's probe without the
/// fractional sites, minus its pairs with the whole sites the probe
/// saw at full strength, plus every pair of sites once.
fn sites_energy(sys: &System, sites: &[Site]) -> (f64, f64) {
    let skip: Vec<usize> = sites.iter().filter_map(|s| s.frac).collect();
    let bx = sys.box_.length();
    let pair = |s: &Site, position: [f64; 3], species: usize, lambda: f64| {
        sys.pair_potentials[s.species][species]
            .virial_energy_lambda(distance2(s.position, position, bx), lambda)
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
                let p = &sys.particles[w];
                let (v, u) = pair(s, p.position, p.species, s.lambda);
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
    let mut dn = vec![0.0; sys.pair_potentials.len()];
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
            .map(|k| Site {
                species: sys.fractional[k].particle.species,
                position: sys.fractional[k].particle.position,
                lambda,
                whole: None,
                frac: Some(k),
            })
            .collect()
    }

    /// A uniformly random position in box `b`.
    fn random_position(&mut self, b: usize) -> [f64; 3] {
        let bl = self.systems[b].box_.length();
        [0, 1, 2].map(|k| self.random() * bl[k])
    }

    /// `n` distinct random whole particles of `species` in box `b` per
    /// entry of `species`, or `None` when the box has too few.
    fn pick_wholes(&mut self, b: usize, species: &[usize]) -> Option<Vec<usize>> {
        let mut picked = Vec::with_capacity(species.len());
        for &s in species {
            let candidates: Vec<usize> = (0..self.systems[b].npart())
                .filter(|&i| self.systems[b].particles[i].species == s && !picked.contains(&i))
                .collect();
            if candidates.is_empty() {
                return None;
            }
            picked.push(candidates[selectint(&mut self.rng, candidates.len())]);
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
                self.fractionals[g].step = selectint(&mut self.rng, 2);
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
        let global = selectint(&mut self.rng, total);
        let (b, k) = self.locate_fractional(global);
        let delta = self.systems[b].translation.max_step;
        let d = [0; 3].map(|_| (2.0 * self.random() - 1.0) * delta);
        let sys = &self.systems[b];
        let fp = &sys.fractional[k];
        let mut position = [0, 1, 2].map(|i| fp.particle.position[i] + d[i]);
        let mut crossings = [0; 3];
        crate::system::wrap_into_box(&mut position, &mut crossings, sys.box_.length());
        let old = Site {
            species: fp.particle.species,
            position: fp.particle.position,
            lambda: fp.lambda,
            whole: None,
            frac: Some(k),
        };
        self.ensure_list(b);
        let sys = &self.systems[b];
        let (vo, uo) = sites_energy(sys, &[old]);
        let (vn, un) = sites_energy(sys, &[Site { position, ..old }]);
        let accepted = accept(&mut self.rng, (-self.beta * (un - uo)).exp());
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
        selectint(&mut self.rng, n)
    }

    /// Change the fractional parameter of group `g` (`lambdamove.f`):
    /// `exp(-beta dU + W(new) - W(old))`.
    pub fn cfc_lambda_move(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, step, old, delta) = (f.box_, f.step, f.lambda, f.lambda_move.max_step);
        let new = old + (2.0 * self.random() - 1.0) * delta;
        if new <= 0.0 || new >= 1.0 {
            self.fractionals[g].lambda_move.record(false);
            return;
        }
        self.ensure_list(b);
        let f = &self.fractionals[g];
        let (lo, ln) = (f.lambda_lj(old), f.lambda_lj(new));
        let dw = f.w(b, step, new) - f.w(b, step, old);
        let sites = self.member_sites(g, lo);
        let (vo, uo) = sites_energy(&self.systems[b], &sites);
        let sites: Vec<Site> = sites
            .into_iter()
            .map(|s| Site { lambda: ln, ..s })
            .collect();
        let (vn, un) = sites_energy(&self.systems[b], &sites);
        let (vt, ut) = sites_tail(&self.systems[b], &self.member_sites(g, lo), &sites);
        let (vn, un) = (vn + vt, un + ut);
        let accepted = accept(&mut self.rng, (-self.beta * (un - uo) + dw).exp());
        self.fractionals[g].lambda_move.record(accepted);
        if accepted {
            self.set_lambda(g, new);
            self.systems[b].etotal += un - uo;
            self.systems[b].vtotal += vn - vo;
        }
    }

    /// The hybrid move of group `g`: below `SwapSwitch` the swap of its
    /// type, above `ChangeSwitch` the identity change, else nothing.
    pub fn cfc_hybrid(&mut self, g: usize) {
        let lambda = self.fractionals[g].lambda;
        let swap = lambda < self.cfc.swap_switch;
        if !swap && lambda <= self.cfc.change_switch {
            return;
        }
        match (self.fractionals[g].kind, swap) {
            (FractionalKind::Nvt(_), true) => self.cfc_reinsertion(g),
            (FractionalKind::Nvt(_), false) => self.cfc_nvt_change(g),
            (FractionalKind::Gibbs(_), true) => self.cfc_gibbs_swap(g),
            (FractionalKind::Gibbs(_), false) => self.cfc_gibbs_change(g),
            (FractionalKind::Reaction(_), true) => self.cfc_reaction_swap(g),
            (FractionalKind::Reaction(_), false) => self.cfc_reaction_change(g),
        }
    }

    /// The fractional molecule to a random position of its box
    /// (`NVPT_hybrid.f`): `exp(-beta dU)`.
    fn cfc_reinsertion(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, lambda) = (f.box_, f.lambda_lj(f.lambda));
        let position = self.random_position(b);
        self.ensure_list(b);
        let old = self.member_sites(g, lambda);
        let new = [Site { position, ..old[0] }];
        let (vo, uo) = sites_energy(&self.systems[b], &old);
        let (vn, un) = sites_energy(&self.systems[b], &new);
        let accepted = accept(&mut self.rng, (-self.beta * (un - uo)).exp());
        self.fractionals[g].swap.record(accepted);
        if accepted {
            let sys = &mut self.systems[b];
            let p = &mut sys.fractional[old[0].frac.expect("a member")].particle;
            p.position = position;
            p.image = [0; 3];
            sys.etotal += un - uo;
            sys.vtotal += vn - vo;
        }
    }

    /// The fractional molecule and a random whole one of its species and
    /// box trade places (`NVPT_hybrid.f`): `exp(-beta dU)`.
    fn cfc_nvt_change(&mut self, g: usize) {
        let FractionalKind::Nvt(s) = self.fractionals[g].kind else {
            unreachable!("an NVT group")
        };
        let f = &self.fractionals[g];
        let (b, lambda) = (f.box_, f.lambda_lj(f.lambda));
        // No whole molecules to change with: no trial, as Brick's
        // `NVPT_hybrid.f` returns before it counts one.
        let Some(picked) = self.pick_wholes(b, &[s]) else {
            return;
        };
        let w = picked[0];
        self.ensure_list(b);
        let sys = &self.systems[b];
        let m = self.member_sites(g, lambda)[0];
        let whole = Site {
            species: s,
            position: sys.particles[w].position,
            lambda: 1.0,
            whole: Some(w),
            frac: None,
        };
        let (vo, uo) = sites_energy(sys, &[m, whole]);
        let (vn, un) = sites_energy(sys, &[Site { lambda: 1.0, ..m }, Site { lambda, ..whole }]);
        let accepted = accept(&mut self.rng, (-self.beta * (un - uo)).exp());
        self.fractionals[g].change.record(accepted);
        if accepted {
            // Same species: the identities trade by trading places.
            let sys = &mut self.systems[b];
            let k = m.frac.expect("a member");
            let fp = &mut sys.fractional[k].particle;
            let wp = &mut sys.particles[w];
            std::mem::swap(&mut fp.position, &mut wp.position);
            std::mem::swap(&mut fp.image, &mut wp.image);
            sys.note_relocated(w);
            sys.etotal += un - uo;
            sys.vtotal += vn - vo;
        }
    }

    /// The fractional group to random positions in the other box
    /// (`GE_hybrid.f`): `exp(-beta dU + W(new box) - W(old box) + n
    /// ln(V_new / V_old))`.
    fn cfc_gibbs_swap(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (a, lambda_f, lambda) = (f.box_, f.lambda, f.lambda_lj(f.lambda));
        let b = 1 - a;
        let old = self.member_sites(g, lambda);
        let new: Vec<Site> = old
            .iter()
            .map(|s| Site {
                position: self.random_position(b),
                frac: None,
                ..*s
            })
            .collect();
        self.ensure_list(a);
        self.ensure_list(b);
        // The energies of the group in its box (including the tail it
        // takes away) and in the other (including the tail it brings).
        let (vo, uo) = sites_energy(&self.systems[a], &old);
        let (vta, uta) = sites_tail(&self.systems[a], &old, &[]);
        let (vo, uo) = (vo - vta, uo - uta);
        let (vn, un) = sites_energy(&self.systems[b], &new);
        let (vtb, utb) = sites_tail(&self.systems[b], &[], &new);
        let (vn, un) = (vn + vtb, un + utb);
        let f = &self.fractionals[g];
        let dw = f.w(b, 0, lambda_f) - f.w(a, 0, lambda_f);
        let ln_v = (self.systems[b].box_.volume() / self.systems[a].box_.volume()).ln();
        let factor = (-self.beta * (un - uo) + dw + old.len() as f64 * ln_v).exp();
        let accepted = accept(&mut self.rng, factor);
        self.fractionals[g].swap.record(accepted);
        if accepted {
            let mut moved = Vec::new();
            for k in self.members(g).into_iter().rev() {
                moved.push(self.systems[a].fractional.remove(k));
            }
            for (mut fp, site) in moved.into_iter().rev().zip(&new) {
                fp.particle.position = site.position;
                fp.particle.image = [0; 3];
                self.systems[b].fractional.push(fp);
            }
            self.fractionals[g].box_ = b;
            self.systems[a].etotal -= uo;
            self.systems[a].vtotal -= vo;
            self.systems[b].etotal += un;
            self.systems[b].vtotal += vn;
        }
    }

    /// The fractional group becomes whole and as many random whole
    /// molecules of the other box become fractional (`GE_hybrid.f`):
    /// `prod N_a! / (N_a + n)! N_b! / (N_b - n)! exp(-beta dU + W(new
    /// box) - W(old box))`, `N` the whole counts.
    fn cfc_gibbs_change(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (a, lambda_f, lambda) = (f.box_, f.lambda, f.lambda_lj(f.lambda));
        let b = 1 - a;
        let species = self.group_species(g, 0);
        // No whole molecules to change with: no trial, as Brick's
        // `GE_hybrid.f` returns before it counts one.
        let Some(picked) = self.pick_wholes(b, &species) else {
            return;
        };
        self.ensure_list(a);
        self.ensure_list(b);
        let old_a = self.member_sites(g, lambda);
        let new_a: Vec<Site> = old_a.iter().map(|s| Site { lambda: 1.0, ..*s }).collect();
        let old_b: Vec<Site> = picked
            .iter()
            .map(|&w| Site {
                species: self.systems[b].particles[w].species,
                position: self.systems[b].particles[w].position,
                lambda: 1.0,
                whole: Some(w),
                frac: None,
            })
            .collect();
        let new_b: Vec<Site> = old_b.iter().map(|s| Site { lambda, ..*s }).collect();
        // The (virial, energy) changes of the group's box and the other.
        let change = |sys: &System, old: &[Site], new: &[Site]| {
            let (v_old, u_old) = sites_energy(sys, old);
            let (v_new, u_new) = sites_energy(sys, new);
            let (vt, ut) = sites_tail(sys, old, new);
            (v_new - v_old + vt, u_new - u_old + ut)
        };
        let delta = [
            change(&self.systems[a], &old_a, &new_a),
            change(&self.systems[b], &old_b, &new_b),
        ];
        let du = delta[0].1 + delta[1].1;
        let f = &self.fractionals[g];
        let dw = f.w(b, 0, lambda_f) - f.w(a, 0, lambda_f);
        let mut ln_factor = -self.beta * du + dw;
        for s in 0..self.components.len() {
            let n = species.iter().filter(|&&t| t == s).count() as i32;
            if n > 0 {
                ln_factor += ln_count_factor(self.systems[a].npart_of_species(s), n)
                    + ln_count_factor(self.systems[b].npart_of_species(s), -n);
            }
        }
        let accepted = accept(&mut self.rng, ln_factor.exp());
        self.fractionals[g].change.record(accepted);
        if accepted {
            self.make_whole(g);
            self.make_fractional(g, b, picked, lambda);
            self.fractionals[g].box_ = b;
            for (sys, (dv, du)) in [a, b].into_iter().zip(delta) {
                self.systems[sys].vtotal += dv;
                self.systems[sys].etotal += du;
            }
        }
    }

    /// The fractional reactants replaced by fractional products at
    /// random positions, or back (`RXMC_hybrid.f`): `exp(-beta dU +
    /// W(new step) - W(old step) + sum_new (ln V + LnQ) - sum_old (ln V +
    /// LnQ))`.
    fn cfc_reaction_swap(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, step, lambda_f, lambda) = (f.box_, f.step, f.lambda, f.lambda_lj(f.lambda));
        let new_step = 1 - step;
        let old = self.member_sites(g, lambda);
        let new: Vec<Site> = self
            .group_species(g, new_step)
            .into_iter()
            .map(|species| Site {
                species,
                position: self.random_position(b),
                lambda,
                whole: None,
                frac: None,
            })
            .collect();
        self.ensure_list(b);
        let sys = &self.systems[b];
        let (vo, uo) = sites_energy(sys, &old);
        // The new molecules do not see the old ones they replace: those
        // stay sites (skipped by the probes) at scale 0.
        let mut sites: Vec<Site> = old.iter().map(|s| Site { lambda: 0.0, ..*s }).collect();
        sites.extend(&new);
        let (vn, un) = sites_energy(sys, &sites);
        let (vt, ut) = sites_tail(sys, &old, &sites);
        let (vn, un) = (vn + vt, un + ut);
        let f = &self.fractionals[g];
        let dw = f.w(b, new_step, lambda_f) - f.w(b, step, lambda_f);
        let ln_v = sys.box_.volume().ln();
        let ideal: f64 = new.iter().map(|s| ln_v + self.ln_q[s.species]).sum::<f64>()
            - old.iter().map(|s| ln_v + self.ln_q[s.species]).sum::<f64>();
        let factor = (-self.beta * (un - uo) + dw + ideal).exp();
        let accepted = accept(&mut self.rng, factor);
        self.fractionals[g].swap.record(accepted);
        if accepted {
            for k in self.members(g).into_iter().rev() {
                self.systems[b].fractional.remove(k);
            }
            for site in &new {
                let particle =
                    self.components[site.species].make_particle(site.position, site.species);
                self.systems[b].fractional.push(FracParticle {
                    particle,
                    group: g,
                    lambda,
                });
            }
            self.fractionals[g].step = new_step;
            self.systems[b].etotal += un - uo;
            self.systems[b].vtotal += vn - vo;
        }
    }

    /// The fractional group becomes whole and random whole molecules of
    /// the other side of the reaction fractional (`RXMC_hybrid.f`):
    /// `prod_s N_s! / (N_s + n_old,s - n_new,s)! exp(-beta dU + W(new
    /// step) - W(old step))`, `N` the whole counts.
    fn cfc_reaction_change(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, step, lambda_f, lambda) = (f.box_, f.step, f.lambda, f.lambda_lj(f.lambda));
        let new_step = 1 - step;
        let species_new = self.group_species(g, new_step);
        // No whole molecules to change with: no trial, as Brick's
        // `RXMC_hybrid.f` returns before it counts one.
        let Some(picked) = self.pick_wholes(b, &species_new) else {
            return;
        };
        self.ensure_list(b);
        let sys = &self.systems[b];
        let members = self.member_sites(g, lambda);
        let wholes: Vec<Site> = picked
            .iter()
            .map(|&w| Site {
                species: sys.particles[w].species,
                position: sys.particles[w].position,
                lambda: 1.0,
                whole: Some(w),
                frac: None,
            })
            .collect();
        let old: Vec<Site> = members.iter().chain(&wholes).copied().collect();
        let new: Vec<Site> = members
            .iter()
            .map(|s| Site { lambda: 1.0, ..*s })
            .chain(wholes.iter().map(|s| Site { lambda, ..*s }))
            .collect();
        let (vo, uo) = sites_energy(sys, &old);
        let (vn, un) = sites_energy(sys, &new);
        let (vt, ut) = sites_tail(sys, &old, &new);
        let (vn, un) = (vn + vt, un + ut);
        let f = &self.fractionals[g];
        let dw = f.w(b, new_step, lambda_f) - f.w(b, step, lambda_f);
        let mut ln_factor = -self.beta * (un - uo) + dw;
        let species_old = self.group_species(g, step);
        for s in 0..self.components.len() {
            let count = |list: &[usize]| list.iter().filter(|&&t| t == s).count() as i32;
            let dn = count(&species_old) - count(&species_new);
            if dn != 0 {
                ln_factor += ln_count_factor(sys.npart_of_species(s), dn);
            }
        }
        let accepted = accept(&mut self.rng, ln_factor.exp());
        self.fractionals[g].change.record(accepted);
        if accepted {
            self.make_whole(g);
            self.make_fractional(g, b, picked, lambda);
            self.fractionals[g].step = new_step;
            self.systems[b].etotal += un - uo;
            self.systems[b].vtotal += vn - vo;
        }
    }

    /// The molecules of group `g` become whole particles of its box.
    fn make_whole(&mut self, g: usize) {
        let b = self.fractionals[g].box_;
        for k in self.members(g).into_iter().rev() {
            let fp = self.systems[b].fractional.remove(k);
            self.systems[b].add_particle(fp.particle);
        }
    }

    /// The whole particles `picked` of box `b` become the molecules of
    /// group `g` at scale `lambda`.
    fn make_fractional(&mut self, g: usize, b: usize, mut picked: Vec<usize>, lambda: f64) {
        // Highest index first: a removal moves the last particle into
        // the freed slot.
        picked.sort_unstable_by(|x, y| y.cmp(x));
        for w in picked {
            let particle = self.systems[b].remove_particle(w);
            self.systems[b].fractional.push(FracParticle {
                particle,
                group: g,
                lambda,
            });
        }
    }

    /// The weight of a sample of the averages: `exp(-sum W)` over the
    /// groups' states, which undoes the bias of the weight function
    /// (Brick `update_averages.f`, `Myweight`); 1 without fractional
    /// groups and while the Wang-Landau scheme still changes the weights.
    pub fn sample_weight(&self) -> f64 {
        if self.fractionals.is_empty() || self.cfc.learning {
            return 1.0;
        }
        let w: f64 = self
            .fractionals
            .iter()
            .map(|f| f.w(f.box_, f.step, f.lambda))
            .sum();
        (-w).exp()
    }

    /// The Wang-Landau update after a CFC move of group `g` (`Wang_Landau_Update`).
    pub(crate) fn wang_landau_update(&mut self, g: usize) {
        if !self.cfc.learning || self.cfc.wang_landau.is_none() {
            return;
        }
        let f = &mut self.fractionals[g];
        if f.fmod < 1e-6 {
            return;
        }
        let i = f.index(f.box_, f.step, f.bin(f.lambda));
        f.weight[i] -= f.fmod;
        f.histogram[i] += 1.0;
    }

    /// The Wang-Landau flatness check, once per equilibration cycle
    /// (`Wang_Landau_Check_For_Flatness`): a histogram whose spread is
    /// below `Flatness` times its mean over the visited blocks shifts
    /// its weights to a zero minimum, keeps them as the last flat
    /// weights, divides `Fmod` by `Fred` and starts again.
    pub fn wang_landau_check(&mut self) {
        let Some(wl) = self.cfc.wang_landau.filter(|_| self.cfc.learning) else {
            return;
        };
        let nbox = self.nbox();
        for f in &mut self.fractionals {
            let indices: Vec<usize> = f
                .blocks(nbox)
                .into_iter()
                .flat_map(|(b, step)| (0..f.bins).map(move |bin| (b, step, bin)))
                .map(|(b, step, bin)| f.index(b, step, bin))
                .collect();
            let h: Vec<f64> = indices.iter().map(|&i| f.histogram[i]).collect();
            let (min, max) = h
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
                    (lo.min(x), hi.max(x))
                });
            let mean = h.iter().sum::<f64>() / h.len() as f64;
            if mean > 0.0 && max - min < wl.flatness * mean {
                let wmin = indices
                    .iter()
                    .map(|&i| f.weight[i])
                    .fold(f64::INFINITY, f64::min);
                for &i in &indices {
                    f.weight[i] -= wmin;
                    f.weight_prev[i] = f.weight[i];
                    f.histogram[i] = 0.0;
                }
                f.fmod /= wl.reduction;
            }
        }
    }

    /// The end of the Wang-Landau scheme (the end of the equilibration):
    /// every group keeps the weights of its last flat histogram
    /// (`Wang_Landau_Finalize_Weightfunction`; zero when none was flat).
    pub fn wang_landau_finish(&mut self) {
        if !self.cfc.learning {
            return;
        }
        self.cfc.learning = false;
        if self.cfc.wang_landau.is_some() {
            for f in &mut self.fractionals {
                f.weight.clone_from(&f.weight_prev);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::moves::reaction::Reaction;
    use crate::system::testing::{argon, check_running_state, ensemble, with_tail, xenon};

    /// Argon (and xenon) at `temp` in `boxes` boxes of edge 20 A with
    /// the fractional groups `kinds` (box 0) and the reaction 2 Ar <->
    /// Xe.
    fn cfc_ensemble(counts: &[&[usize]], temp: f64, kinds: &[FractionalKind]) -> Ensemble {
        cfc_ensemble_of(&[argon(), xenon()], counts, temp, kinds)
    }

    fn cfc_ensemble_of(
        components: &[crate::system::Component],
        counts: &[&[usize]],
        temp: f64,
        kinds: &[FractionalKind],
    ) -> Ensemble {
        let mut ens = ensemble(components, counts, 20.0, temp, 7);
        ens.reactions = vec![Reaction {
            stoichiometry: vec![-2, 1],
            trial: TrialMove::new(0.0, 0.0),
        }];
        ens.ln_q = vec![0.0, 2.0];
        ens.cfc = Cfc {
            lambda_probability: 1.0,
            hybrid_probability: 1.0,
            swap_switch: 0.3,
            change_switch: 0.7,
            wang_landau: Some(WangLandau {
                reduction: 4.0,
                flatness: 0.2,
            }),
            learning: true,
        };
        ens.fractionals = kinds
            .iter()
            .map(|&k| Fractional::new(k, 0, 10, 0.3, 0.1))
            .collect();
        ens.init_fractionals();
        for sys in &mut ens.systems {
            sys.translation.max_step = 0.8;
            sys.reset_energy();
        }
        ens
    }

    #[test]
    fn lambda_lj_is_zero_in_the_first_bin_and_one_at_lambda_one() {
        let f = Fractional::new(FractionalKind::Nvt(0), 0, 10, 0.1, 0.0);
        assert_eq!((f.lambda_lj(0.05), f.lambda_lj(1.0)), (0.0, 1.0));
        assert!((f.lambda_lj(0.55) - 0.5).abs() < 1e-12);
        assert!((f.lambda_lj(0.95) - 17.0 / 18.0).abs() < 1e-12);
        assert_eq!((f.bin(0.0), f.bin(0.999), f.bin(1.0)), (0, 9, 9));
        assert_eq!(f.lambda_lj(f.lambda), 0.0, "starts without interaction");
    }

    #[test]
    fn the_sites_energy_of_a_full_strength_fractional_is_a_whole_ones() {
        // A fractional argon at lambda_LJ = 1 sees the box as a whole
        // argon at its place would.
        let mut ens = cfc_ensemble(&[&[30, 0]], 120.0, &[FractionalKind::Nvt(0)]);
        ens.set_lambda(0, 0.99);
        let sys = &ens.systems[0];
        let site = ens.member_sites(0, 1.0)[0];
        let (v, u) = sites_energy(sys, &[site]);
        let (v_ref, u_ref) = sys.epart_wholes(site.position, None, 0, WalkMode::FullScan);
        assert!((u - u_ref).abs() < 1e-9 * (1.0 + u_ref.abs()));
        assert!((v - v_ref).abs() < 1e-9 * (1.0 + v_ref.abs()));
    }

    #[test]
    fn every_cfc_move_keeps_the_running_state_and_the_atoms() {
        for tail in [false, true] {
            every_move_keeps_the_running_state(tail);
        }
    }

    /// The CFC moves, together with the plain swaps, reactions and
    /// volume moves, with and without the tail corrections: the running
    /// state (tails included) stays the full scan's.
    fn every_move_keeps_the_running_state(tail: bool) {
        let kinds = [
            FractionalKind::Nvt(0),
            FractionalKind::Gibbs(0),
            FractionalKind::Reaction(0),
        ];
        let components = if tail {
            [with_tail(argon()), with_tail(xenon())]
        } else {
            [argon(), xenon()]
        };
        let mut ens = cfc_ensemble_of(&components, &[&[40, 10], &[20, 5]], 150.0, &kinds);
        assert_eq!(ens.systems[0].has_tail(), tail);
        ens.gibbs_volume_change.max_step = 30.0;
        ens.systems[0].volume_change.max_step = 30.0;
        ens.systems[0].pressure = 1.0e-3;
        let atoms = |ens: &Ensemble| -> usize {
            ens.systems
                .iter()
                .map(|s| s.npart_of_species(0) + 2 * s.npart_of_species(1))
                .sum::<usize>()
        };
        // Atoms (Ar 1, Xe 2) over the whole and the fractional molecules:
        // every CFC move keeps them.
        let frac_atoms = |ens: &Ensemble| -> usize {
            ens.systems
                .iter()
                .flat_map(|s| &s.fractional)
                .map(|f| 1 + f.particle.species)
                .sum::<usize>()
        };
        let total = atoms(&ens) + frac_atoms(&ens);
        for step in 0..6000 {
            let g = ens.select_fractional();
            match step % 12 {
                0 | 3 | 6 => ens.cfc_lambda_move(g),
                1 | 4 | 7 => ens.cfc_hybrid(g),
                9 => ens.gibbs_swap(),
                10 => ens.reaction(0),
                // The volume moves recompute the energies from full
                // scans: none in the second half, so the running state
                // there is the other moves' alone.
                11 if step >= 3000 => ens.translation(),
                11 if step % 24 == 11 => ens.gibbs_volume_change(),
                11 => ens.volume_change(0),
                _ => ens.translation(),
            }
            ens.wang_landau_update(g);
        }
        for f in &ens.fractionals {
            assert!(f.lambda_move.accepted > 0, "{:?}", f.kind);
            assert!(
                f.swap.accepted > 0 && f.change.accepted > 0,
                "{:?}: {:?} {:?}",
                f.kind,
                f.swap,
                f.change
            );
        }
        assert_eq!(atoms(&ens) + frac_atoms(&ens), total);
        check_running_state(&ens, 1e-7, if tail { "cfc, tail" } else { "cfc" });
    }

    #[test]
    fn gibbs_identity_changes_sample_the_ideal_gas_split() {
        // Hot and dilute, the whole molecules moved only by the CFC
        // identity changes: each in box 1 with probability V1 / (V1 +
        // V2) = 8/35 (edges 20 and 30 A).
        let mut ens = cfc_ensemble(&[&[20, 0], &[0, 0]], 1.0e7, &[FractionalKind::Gibbs(0)]);
        ens.systems[1].box_ = crate::system::SimulationBox::new([30.0; 3]);
        ens.cfc.wang_landau = None;
        let (mut sum, mut n) = (0.0, 0.0);
        for step in 0..400_000 {
            let g = 0;
            if step % 2 == 0 {
                ens.cfc_lambda_move(g);
            } else {
                ens.cfc_hybrid(g);
            }
            if step >= 20_000 {
                sum += ens.systems[0].npart() as f64;
                n += 1.0;
            }
        }
        let expected = 20.0 * 8.0 / 35.0;
        assert!(
            (sum / n - expected).abs() < 0.3,
            "<N_1> = {} vs {expected}",
            sum / n
        );
    }

    #[test]
    fn an_ideal_gas_nvt_fractional_has_a_flat_unbiased_lambda() {
        // Without interactions every lambda is as likely, and so is
        // every bin of the Wang-Landau histogram: the weights stay flat.
        let mut ens = cfc_ensemble(&[&[5, 0]], 1.0e7, &[FractionalKind::Nvt(0)]);
        for cycle in 0..400 {
            for _ in 0..100 {
                ens.cfc_lambda_move(0);
                ens.wang_landau_update(0);
            }
            if cycle % 10 == 0 {
                ens.wang_landau_check();
            }
        }
        let f = &ens.fractionals[0];
        assert!(f.fmod < 0.1, "a flat histogram was reached");
        let w = &f.weight[..f.bins];
        let spread = w.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b))
            - w.iter().fold(f64::INFINITY, |a, &b| a.min(b));
        assert!(spread < 0.5, "{w:?}");
    }
}
