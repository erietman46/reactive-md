//! The shared pair walks: one candidate-set engine for every quantity
//! that is computed over "the neighbors of one particle" or over "all
//! pairs" - the energy probes of `crate::energy`, the total energies of
//! the volume moves, the radial histograms of `crate::sampling` and the
//! coordination counts of `crate::coordination`. Each of those is one
//! local function that states its kernel and hands the *candidate set*
//! to this module; the loops over the full scan, the cell grid and the
//! Verlet list - and the choice between them - live here, once.
//!
//! A walk visits *candidates*: every pair that can contribute under the
//! caller's own distance test, plus some farther ones that the test
//! drops. That is what makes the three levels interchangeable:
//!
//! - [`WalkLevel::FullScan`]: all particles (one probe) / all pairs
//!   (a whole-box quantity). The exact reference, and the fallback
//!   of the other levels; O(N) per probe and O(N^2) per box.
//! - [`WalkLevel::Grid`]: the live cell grid of the list, built and
//!   maintained by this module (`cell_head`/`cell_next` chains). It
//!   serves arbitrary probe positions - an insertion, or every
//!   particle of a whole-box walk - through the
//!   `(2*reach+1)^3`-cell stencil around the position.
//! - [`WalkLevel::List`]: the CSR Verlet list, the fastest level: the
//!   neighbors of an existing particle, gathered without any chain
//!   hops. Only serves probes of particles that are in the list.
//!
//! # The dynamic check
//!
//! [`WalkMode::Auto`] picks the level (see [`System::probe_level`] and
//! [`System::pair_level`]): the list when it is valid (an insertion or
//! removal dirties it), else the grid when it is built and worth its
//! stencil, else the full scan. The whole-box walks add the rescale
//! bound of the volume moves first (the `covers` check of
//! [`System::pair_level`]): a list or grid may only serve a
//! configuration rescaled by `scale` while its skin budget still
//! covers what the caller's distance test accepts.
//!
//! The other [`WalkMode`] variants skip the selection and run one
//! named level - the exactness knob of the official functions and the
//! test handle: `epart(.., WalkMode::FullScan)` is the audit path that
//! never touches the list, `WalkMode::Grid`/`WalkMode::List` exercise
//! one level directly. A forced level asserts its preconditions (a
//! valid list, a correct grid, the rescale bound), so it can never
//! *silently* compute wrong numbers; the freshness of a list or grid
//! (the displacement budget, guaranteed by
//! [`System::ensure_neighbor_list`]) stays a debug assertion like it
//! always was.
//!
//! # The levels and their order
//!
//! Every level walks its candidates in the same order as the
//! pre-engine implementations did, so the refactor is bit-exact: the
//! full scan in particle order, the list in CSR (cell-sorted) order,
//! the grid along its chains. A probe is never its own candidate.

use crate::system::System;

/// Which list a walk runs on: the pair list of the energies (cut-off:
/// the largest pair cut-off) or the coordination list of the Kick
/// potentials (cut-off: the switch). Two [`VerletList`]s with the same
/// maintenance but their own radius, rebuilds and self-off switches.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ListKind {
    /// `System::verlet`: the pair energies and the radial histogram.
    Pair,
    /// `System::verlet_coord`: the coordination counts and virial.
    Coordination,
}

/// How a quantity walks its candidates: the dynamic level selection
/// or one named level (see the module docs). The official functions
/// take this as their "has to be full scan" flag.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WalkMode {
    /// The dynamic check picks the level: list, grid or full scan,
    /// whichever is valid and worth its overhead.
    Auto,
    /// Skip the selection: always the plain full scan - the audit
    /// path, independent of the list and the grid.
    FullScan,
    /// Always the cell grid. Asserts that the grid is correct (built,
    /// live, non-wrapping stencil) - the caller can still force the
    /// level where the stencil fraction would make [`WalkMode::Auto`]
    /// prefer the full scan.
    Grid,
    /// Always the Verlet list. Asserts a valid list (and, for the
    /// whole-box walks, the rescale bound).
    List,
}

/// The candidate-set level a walk actually runs at: the resolution of
/// a [`WalkMode`] (see [`System::probe_level`] and
/// [`System::pair_level`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WalkLevel {
    /// All particles / all pairs.
    FullScan,
    /// The cell-grid stencil.
    Grid,
    /// The CSR Verlet list gather.
    List,
}

impl System {
    /// The list a walk of `kind` runs on.
    fn list_of(&self, kind: ListKind) -> &super::VerletList {
        match kind {
            ListKind::Pair => &self.verlet,
            ListKind::Coordination => &self.verlet_coord,
        }
    }

    /// The largest distance the caller's own test accepts: the rescale
    /// bound of a whole-box walk must cover it or the level cannot
    /// serve. The pair energies and the radial histogram accept the
    /// largest pair cut-off, the coordination counts the switch reach
    /// (infinite - always the full scan - for a system without the
    /// penalty, which never builds the list).
    fn walk_cutoff(&self, kind: ListKind) -> f64 {
        match kind {
            ListKind::Pair => self.max_pair_cutoff(),
            ListKind::Coordination => self.coordination.map_or(f64::INFINITY, |pen| pen.reach()),
        }
    }

    /// The freshness bound of the list and grid levels (the module
    /// docs of [`crate::neighbors`]): the positions have drifted at
    /// most `displacement_max` since the rebuild, so the list sphere
    /// has shrunk by that twice. [`System::ensure_neighbor_list`]
    /// guarantees it; the probe walk asserts it in debug builds (the
    /// whole-box walk does not: its own precondition is the rescale
    /// bound of [`System::pair_level`], which is what its distance
    /// test needs - a list can be past its rebuild trigger and still
    /// cover every pair within the cut-off).
    fn assert_fresh(list: &super::VerletList) {
        debug_assert!(
            list.volume_scale_since_rebuild * list.radius - 2.0 * list.displacement_max
                >= list.radius - 2.0 * list.threshold,
            "walk on a stale neighbor list"
        );
    }

    /// The dynamic check for the walk of *one* probe at `position`
    /// (see the module docs): the list gather when the list is valid
    /// and the probe is an existing particle (an insertion is in no
    /// list), else the grid stencil when the grid is worth its
    /// overhead, else the full scan.
    pub fn probe_level(&self, exclude: Option<usize>, kind: ListKind) -> WalkLevel {
        let v = self.list_of(kind);
        if exclude.is_some() && v.valid {
            WalkLevel::List
        } else if v.grid_usable() {
            WalkLevel::Grid
        } else {
            WalkLevel::FullScan
        }
    }

    /// The dynamic check for the walk over *all* pairs of the
    /// configuration rescaled by `scale` (`1.0` = the current one; the
    /// volume moves rescale the positions in place and pass their
    /// `df`, see the module docs of [`crate::neighbors`]): the rescale
    /// bound first - `scale * (volume_scale_since_rebuild * radius -
    /// 2 * displacement_max) >= cutoff` says the skin budget still
    /// sees every pair the caller's test accepts - then the list when
    /// it is valid, the grid while it is worth its overhead, else the
    /// full scan.
    pub fn pair_level(&self, kind: ListKind, scale: f64) -> WalkLevel {
        let v = self.list_of(kind);
        let covers = v.radius > 0.0
            && scale * (v.volume_scale_since_rebuild * v.radius - 2.0 * v.displacement_max)
                >= self.walk_cutoff(kind);
        if covers && v.valid {
            WalkLevel::List
        } else if covers && v.grid_usable() {
            WalkLevel::Grid
        } else {
            WalkLevel::FullScan
        }
    }

    /// Resolve `mode` into the level a probe walk runs at: `Auto`
    /// through [`System::probe_level`], a forced level against its
    /// preconditions.
    fn resolve_probe_mode(
        &self,
        mode: WalkMode,
        exclude: Option<usize>,
        kind: ListKind,
    ) -> WalkLevel {
        match mode {
            WalkMode::Auto => self.probe_level(exclude, kind),
            WalkMode::FullScan => WalkLevel::FullScan,
            WalkMode::List => {
                let v = self.list_of(kind);
                assert!(
                    exclude.is_some(),
                    "a forced list walk probes an existing particle"
                );
                assert!(v.valid, "a forced list walk needs a valid list");
                WalkLevel::List
            }
            WalkMode::Grid => {
                assert!(
                    self.list_of(kind).grid_correct(),
                    "a forced grid walk needs a correct (built, live, non-wrapping) grid"
                );
                WalkLevel::Grid
            }
        }
    }

    /// Resolve `mode` into the level a whole-box walk runs at: `Auto`
    /// through [`System::pair_level`], a forced level against its
    /// preconditions (including the rescale bound - a forced gather
    /// beyond the skin budget would compute wrong numbers).
    fn resolve_pair_mode(&self, mode: WalkMode, kind: ListKind, scale: f64) -> WalkLevel {
        let v = self.list_of(kind);
        let covers = v.radius > 0.0
            && scale * (v.volume_scale_since_rebuild * v.radius - 2.0 * v.displacement_max)
                >= self.walk_cutoff(kind);
        match mode {
            WalkMode::Auto => self.pair_level(kind, scale),
            WalkMode::FullScan => WalkLevel::FullScan,
            WalkMode::List => {
                assert!(
                    covers,
                    "a forced list walk needs a list whose skin covers the rescale"
                );
                assert!(v.valid, "a forced list walk needs a valid list");
                WalkLevel::List
            }
            WalkMode::Grid => {
                assert!(
                    covers,
                    "a forced grid walk needs a grid whose skin covers the rescale"
                );
                assert!(
                    v.grid_correct(),
                    "a forced grid walk needs a correct (built, live, non-wrapping) grid"
                );
                WalkLevel::Grid
            }
        }
    }

    /// Call `f(j)` for every candidate neighbor of a probe at
    /// `position`: the probe of the particle with local index `exclude`
    /// (its own or a trial position of itself - it is never its own
    /// candidate), or a test insertion at an arbitrary position
    /// (`exclude = None`). The candidates of the level `mode` selects
    /// ([`WalkMode::Auto`] runs the dynamic check of
    /// [`System::probe_level`]); the caller's own distance test drops
    /// the candidates that do not contribute.
    ///
    /// # Panics
    ///
    /// A forced [`WalkMode::List`] without a valid list or without a
    /// particle to gather, or a forced [`WalkMode::Grid`] without a
    /// correct grid - see the module docs.
    pub fn for_each_candidate(
        &self,
        mode: WalkMode,
        exclude: Option<usize>,
        position: [f64; 3],
        kind: ListKind,
        mut f: impl FnMut(usize),
    ) {
        let level = self.resolve_probe_mode(mode, exclude, kind);
        let v = self.list_of(kind);
        match level {
            WalkLevel::List => {
                Self::assert_fresh(v);
                let i = exclude.expect("the list level probes an existing particle");
                for &j in v.neighbors_of(i) {
                    f(j as usize);
                }
            }
            WalkLevel::Grid => {
                Self::assert_fresh(v);
                self.for_each_in_stencil(v, position, |j| {
                    if Some(j) != exclude {
                        f(j);
                    }
                });
            }
            WalkLevel::FullScan => {
                for j in 0..self.npart() {
                    if Some(j) != exclude {
                        f(j);
                    }
                }
            }
        }
    }

    /// Call `f(i, j)` once for every candidate pair `i < j` of the
    /// configuration rescaled by `scale` relative to the current
    /// geometry (`1.0` = the current one; the volume moves rescale
    /// the positions in place and pass their `df`). The candidates of
    /// the level `mode` selects ([`WalkMode::Auto`] runs the dynamic
    /// check of [`System::pair_level`]); the caller's own distance
    /// test drops the candidates that do not contribute.
    ///
    /// # Panics
    ///
    /// A forced [`WalkMode::List`] or [`WalkMode::Grid`] without a
    /// valid list / correct grid, or whose skin does not cover the
    /// rescale - see the module docs.
    pub fn for_each_candidate_pair(
        &self,
        mode: WalkMode,
        kind: ListKind,
        scale: f64,
        mut f: impl FnMut(usize, usize),
    ) {
        let level = self.resolve_pair_mode(mode, kind, scale);
        let v = self.list_of(kind);
        let n = self.npart();
        match level {
            WalkLevel::List => {
                for i in 0..n {
                    for &j in v.neighbors_of(i) {
                        if j as usize > i {
                            f(i, j as usize);
                        }
                    }
                }
            }
            WalkLevel::Grid => {
                for i in 0..n {
                    self.for_each_in_stencil(v, self.particles[i].position, |j| {
                        if j > i {
                            f(i, j);
                        }
                    });
                }
            }
            WalkLevel::FullScan => {
                for i in 0..n {
                    for j in i + 1..n {
                        f(i, j);
                    }
                }
            }
        }
    }

    /// Call `f(j)` for every particle of the `(2*reach+1)^3`-cell
    /// stencil of the grid of `v` around `position` (periodic wrap;
    /// every particle of a cell once - `f` drops what it does not
    /// want, like the probe itself or the far side of an unordered
    /// pair).
    fn for_each_in_stencil(
        &self,
        v: &super::VerletList,
        position: [f64; 3],
        mut f: impl FnMut(usize),
    ) {
        let nci = v.cell_nc as isize;
        let rch = v.cell_reach as isize;
        let inv_nc = v.cell_nc as f64 / self.box_.length();
        let cell = |x: f64| ((x * inv_nc).floor() as isize).clamp(0, nci - 1);
        let (cx, cy, cz) = (cell(position[0]), cell(position[1]), cell(position[2]));
        for dz in -rch..=rch {
            let z = (cz + dz).rem_euclid(nci);
            for dy in -rch..=rch {
                let y = (cy + dy).rem_euclid(nci);
                for dx in -rch..=rch {
                    let x = (cx + dx).rem_euclid(nci);
                    let mut k = v.cell_head[((x * nci + y) * nci + z) as usize];
                    while k >= 0 {
                        f(k as usize);
                        k = v.cell_next[k as usize];
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{ListKind, WalkLevel, WalkMode};
    use crate::system::testing::{argon, jitter};
    use rand_mt::Mt;

    /// A 1024-particle argon box with a fresh list: the list level
    /// for the probes of existing particles, the grid for insertions.
    fn listed() -> crate::system::Ensemble {
        let mut ens = argon(1024, 60.0);
        jitter(&mut ens, &mut Mt::new(17), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        ens
    }

    #[test]
    fn auto_picks_the_level_of_the_state() {
        let mut ens = listed();
        let sys = &mut ens.systems[0];
        // Fresh list: a probe of an existing particle gathers the list,
        // an insertion goes through the grid.
        assert_eq!(sys.probe_level(Some(0), ListKind::Pair), WalkLevel::List);
        assert_eq!(sys.probe_level(None, ListKind::Pair), WalkLevel::Grid);
        assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::List);
        // A dirty list (an insertion) but a live grid: both probes go
        // through the grid, the whole-box walk too.
        sys.verlet.valid = false;
        assert_eq!(sys.probe_level(Some(0), ListKind::Pair), WalkLevel::Grid);
        assert_eq!(sys.probe_level(None, ListKind::Pair), WalkLevel::Grid);
        assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::Grid);
        // A rescale beyond the skin budget (a strong contraction the
        // list radius cannot cover): the full scan for the whole-box
        // walk.
        assert_eq!(sys.pair_level(ListKind::Pair, 0.5), WalkLevel::FullScan);
        // Nothing built: the full scan.
        sys.verlet.grid_valid = false;
        assert_eq!(
            sys.probe_level(Some(0), ListKind::Pair),
            WalkLevel::FullScan
        );
        assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::FullScan);
    }

    #[test]
    fn every_level_walks_the_same_candidates_for_a_probe() {
        // The candidates of a probe of an existing particle agree
        // between the levels *after the caller's distance test*: the
        // list and the grid hold extra far pairs that the test drops.
        // (Full scan vs the other levels for the raw candidate sets:
        // the full scan holds the most, so compare the *accepted*
        // neighbors of each level - the quantity functions' tests do
        // exactly that.)
        let mut ens = listed();
        let sys = &mut ens.systems[0];
        let position = sys.particles[0].position;
        let bx = sys.box_.length();
        let rcut = sys.max_pair_cutoff();
        let accepted = |mode: WalkMode| {
            let mut found = Vec::new();
            sys.for_each_candidate(mode, Some(0), position, ListKind::Pair, |j| {
                let r2 = crate::system::distance2(sys.particles[j].position, position, bx);
                if r2 < rcut * rcut {
                    found.push(j);
                }
            });
            found.sort_unstable();
            found
        };
        let reference = accepted(WalkMode::FullScan);
        assert!(!reference.is_empty());
        assert_eq!(accepted(WalkMode::List), reference, "the list level");
        assert_eq!(accepted(WalkMode::Grid), reference, "the grid level");
        assert_eq!(accepted(WalkMode::Auto), reference, "the auto level");
    }

    #[test]
    fn every_level_walks_the_same_pairs_for_a_box() {
        let mut ens = listed();
        let sys = &mut ens.systems[0];
        let bx = sys.box_.length();
        let rcut = sys.max_pair_cutoff();
        let accepted = |mode: WalkMode| {
            let mut found = Vec::new();
            sys.for_each_candidate_pair(mode, ListKind::Pair, 1.0, |i, j| {
                let r2 = crate::system::distance2(
                    sys.particles[i].position,
                    sys.particles[j].position,
                    bx,
                );
                if r2 < rcut * rcut {
                    found.push((i, j));
                }
            });
            found.sort_unstable();
            found
        };
        let reference = accepted(WalkMode::FullScan);
        assert!(!reference.is_empty());
        for mode in [WalkMode::Auto, WalkMode::List, WalkMode::Grid] {
            assert_eq!(accepted(mode), reference, "the {mode:?} level");
        }
    }

    #[test]
    fn forced_levels_assert_their_preconditions() {
        let mut ens = listed();
        let sys = &mut ens.systems[0];

        // A forced list walk of an insertion (no particle to gather):
        // rejected.
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            sys.for_each_candidate(WalkMode::List, None, [0.0; 3], ListKind::Pair, |_| {});
        }));
        assert!(r.is_err(), "a forced list walk of an insertion must panic");

        // A forced list walk on a dirty list: rejected.
        sys.verlet.valid = false;
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            sys.for_each_candidate(WalkMode::List, Some(0), [0.0; 3], ListKind::Pair, |_| {});
        }));
        assert!(r.is_err(), "a forced list walk on a dirty list must panic");

        // A forced grid walk on a dirty grid: rejected.
        sys.verlet.grid_valid = false;
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            sys.for_each_candidate(WalkMode::Grid, Some(0), [0.0; 3], ListKind::Pair, |_| {});
        }));
        assert!(r.is_err(), "a forced grid walk on a dirty grid must panic");

        // A forced list walk beyond the rescale bound: rejected.
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            sys.verlet.valid = true;
            sys.for_each_candidate_pair(WalkMode::List, ListKind::Pair, 0.5, |_, _| {});
        }));
        assert!(
            r.is_err(),
            "a forced list walk beyond the rescale bound must panic"
        );
    }
}
