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
//! The selection is capped at [`System::max_walk_level`] (the input's
//! `MaxWalkLevel`, overridable on the command line): a run may forbid
//! the list (`Grid`) or every structure (`FullScan` - the plain scans
//! everywhere, the pre-acceleration behavior, under which
//! [`System::ensure_neighbor_list`] builds nothing). The cap applies
//! to the *dynamic* selection; the forced [`WalkMode`] variants are
//! explicit and uncapped (they assert their own preconditions).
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
//! # Macros, functions and performance
//!
//! The hot quantities (the energy probes, the whole-box energies, the
//! radial histograms) expand the [`walk_probe!`] / [`walk_pairs!`]
//! macros: their kernel block is *spliced into* the candidate loop of
//! the selected level, so the kernel's accumulators stay in registers
//! and the walk costs nothing over a hand-written loop (measured: a
//! closure-based engine loses ~25-30% on the probe paths - LLVM keeps
//! the kernel as an out-of-line call and the accumulators in memory;
//! the macro compiles to the pre-engine code, benchmarked equal). The
//! closure-based [`System::for_each_candidate`] and
//! [`System::for_each_candidate_pair`] are thin wrappers over the
//! macros for the callers that prefer a closure - the coordination
//! walks of the Kick potentials, a niche path where the closure cost
//! does not matter.

//! # The levels and their order
//!
//! Every level walks its candidates in the same order as the
//! pre-engine implementations did, so the refactor is bit-exact: the
//! full scan in particle order, the list in CSR (cell-sorted) order,
//! the grid along its chains. A probe is never its own candidate.

use crate::system::System;

/// The freshness debug-assert of the list and grid levels (see
/// [`VerletList`]'s module docs): the positions have drifted at most
/// `displacement_max` since the rebuild, so the list sphere has
/// shrunk by that twice. [`System::ensure_neighbor_list`] guarantees
/// it; the probe walk asserts it in debug builds (the whole-box walk
/// does not: its own precondition is the rescale bound of
/// [`System::pair_level`], which is what its distance test needs - a
/// list can be past its rebuild trigger and still cover every pair
/// within the cut-off).
pub(crate) fn assert_fresh(list: &super::VerletList) {
    debug_assert!(
        list.volume_scale_since_rebuild * list.radius - 2.0 * list.displacement_max
            >= list.radius - 2.0 * list.threshold,
        "walk on a stale neighbor list"
    );
}

/// Which list a walk runs on: the pair list of the energies (cut-off:
/// the largest pair cut-off) or the coordination list of the Kick
/// potentials (cut-off: the switch). Two [`VerletList`](crate::neighbors::VerletList)s with the same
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
/// [`System::pair_level`]). The same type caps the acceleration of a
/// run ([`System::max_walk_level`], the input's `MaxWalkLevel`): the
/// levels ordered fast to slow, `List` the un-capped default.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WalkLevel {
    /// All particles / all pairs.
    FullScan,
    /// The cell-grid stencil.
    Grid,
    /// The CSR Verlet list gather.
    List,
}

impl WalkLevel {
    /// The input value / message spelling of the level.
    pub fn name(self) -> &'static str {
        match self {
            WalkLevel::FullScan => "FullScan",
            WalkLevel::Grid => "Grid",
            WalkLevel::List => "List",
        }
    }
}

impl System {
    /// The list a walk of `kind` runs on.
    pub(crate) fn list_of(&self, kind: ListKind) -> &super::VerletList {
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

    /// The dynamic check for the walk of *one* probe at `position`
    /// (see the module docs): the list gather when the list is valid
    /// and the probe is an existing particle (an insertion is in no
    /// list), else the grid stencil when the grid is worth its
    /// overhead, else the full scan. Capped at
    /// [`System::max_walk_level`]: a run may forbid the list (the
    /// `Grid` cap) or every structure (`FullScan` - the plain scan,
    /// whatever the lists could do).
    pub fn probe_level(&self, exclude: Option<usize>, kind: ListKind) -> WalkLevel {
        let v = self.list_of(kind);
        match self.max_walk_level {
            WalkLevel::FullScan => WalkLevel::FullScan,
            WalkLevel::Grid => {
                if v.grid_usable() {
                    WalkLevel::Grid
                } else {
                    WalkLevel::FullScan
                }
            }
            WalkLevel::List => {
                if exclude.is_some() && v.valid {
                    WalkLevel::List
                } else if v.grid_usable() {
                    WalkLevel::Grid
                } else {
                    WalkLevel::FullScan
                }
            }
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
    /// full scan. Capped at [`System::max_walk_level`] like
    /// [`System::probe_level`].
    pub fn pair_level(&self, kind: ListKind, scale: f64) -> WalkLevel {
        let v = self.list_of(kind);
        let covers = v.radius > 0.0
            && scale * (v.volume_scale_since_rebuild * v.radius - 2.0 * v.displacement_max)
                >= self.walk_cutoff(kind);
        match self.max_walk_level {
            WalkLevel::FullScan => WalkLevel::FullScan,
            WalkLevel::Grid => {
                if covers && v.grid_usable() {
                    WalkLevel::Grid
                } else {
                    WalkLevel::FullScan
                }
            }
            WalkLevel::List => {
                if covers && v.valid {
                    WalkLevel::List
                } else if covers && v.grid_usable() {
                    WalkLevel::Grid
                } else {
                    WalkLevel::FullScan
                }
            }
        }
    }

    /// Resolve `mode` into the level a probe walk runs at: `Auto`
    /// through [`System::probe_level`], a forced level against its
    /// preconditions.
    #[inline]
    pub(crate) fn resolve_probe_mode(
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
    #[inline]
    pub(crate) fn resolve_pair_mode(
        &self,
        mode: WalkMode,
        kind: ListKind,
        scale: f64,
    ) -> WalkLevel {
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
    #[inline]
    pub fn for_each_candidate(
        &self,
        mode: WalkMode,
        exclude: Option<usize>,
        position: [f64; 3],
        kind: ListKind,
        mut f: impl FnMut(usize),
    ) {
        walk_probe!(self, mode, exclude, position, kind, |j, _p| { f(j) });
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
    #[inline]
    pub fn for_each_candidate_pair(
        &self,
        mode: WalkMode,
        kind: ListKind,
        scale: f64,
        mut f: impl FnMut(usize, usize),
    ) {
        walk_pairs!(self, mode, kind, scale, |i, j, _pi, _pj| { f(i, j) });
    }
}

/// The shared single-particle walk (see the module docs of
/// `crate::neighbors::walk`), *expanded into the caller*: the kernel
/// block is spliced into the candidate loop of the selected level, so
/// the walk costs nothing over a hand-written loop. The official
/// functions use this instead of the closure-based
/// [`System::for_each_candidate`] on their hot paths.
///
/// `walk_probe!(sys, mode, exclude, position, kind, |j, p| { kernel })`
/// calls the kernel block once for every candidate neighbor of the
/// probe at `position` - `$j` the particle's index, `$p` the
/// `&Particle` - never the probe itself (`$exclude`, the index of the
/// probed particle, or `None` for a test insertion). `$mode`, `$kind`
/// select the level (see [`WalkMode`], [`ListKind`]); `position` is
/// only read by the grid level, `$exclude` is compared per candidate
/// (pass a plain variable).
///
/// # Panics
///
/// A forced [`WalkMode::List`] without a valid list or without a
/// particle to gather, or a forced [`WalkMode::Grid`] without a
/// correct grid - see the module docs.
macro_rules! walk_probe {
    ($sys:expr, $mode:expr, $exclude:expr, $position:expr, $kind:expr,
     |$j:ident, $p:ident| $kernel:block) => {{
        let sys: &$crate::system::System = $sys;
        let exclude: Option<usize> = $exclude;
        let level = sys.resolve_probe_mode($mode, exclude, $kind);
        let list = sys.list_of($kind);
        match level {
            $crate::neighbors::WalkLevel::List => {
                $crate::neighbors::assert_fresh(list);
                let i = exclude.expect("the list level probes an existing particle");
                for &k in list.neighbors_of(i) {
                    let $j = k as usize;
                    let $p = &sys.particles[$j];
                    $kernel
                }
            }
            $crate::neighbors::WalkLevel::Grid => {
                $crate::neighbors::assert_fresh(list);
                let nci = list.cell_nc as isize;
                let rch = list.cell_reach as isize;
                let inv_nc = list.cell_nc as f64 / sys.box_.length();
                let cell = |x: f64| ((x * inv_nc).floor() as isize).clamp(0, nci - 1);
                let position: [f64; 3] = $position;
                let (cx, cy, cz) = (cell(position[0]), cell(position[1]), cell(position[2]));
                for dz in -rch..=rch {
                    let z = (cz + dz).rem_euclid(nci);
                    for dy in -rch..=rch {
                        let y = (cy + dy).rem_euclid(nci);
                        for dx in -rch..=rch {
                            let x = (cx + dx).rem_euclid(nci);
                            let mut k = list.cell_head[((x * nci + y) * nci + z) as usize];
                            while k >= 0 {
                                let $j = k as usize;
                                k = list.cell_next[$j];
                                if Some($j) != exclude {
                                    let $p = &sys.particles[$j];
                                    $kernel
                                }
                            }
                        }
                    }
                }
            }
            $crate::neighbors::WalkLevel::FullScan => {
                // `enumerate`: the plain scan of the pre-engine code -
                // a sequential read without per-particle bounds checks.
                for ($j, $p) in sys.particles.iter().enumerate() {
                    if Some($j) != exclude {
                        $kernel
                    }
                }
            }
        }
    }};
}

/// The shared all-pairs walk (see the module docs of
/// `crate::neighbors::walk`), *expanded into the caller*: the kernel
/// block is spliced into the candidate loop of the selected level.
///
/// `walk_pairs!(sys, mode, kind, scale, |i, j, pi, pj| { kernel })`
/// calls the kernel block once for every candidate pair `$i < $j` of
/// the configuration rescaled by `scale` (`1.0` = the current one; the
/// volume moves rescale the positions in place and pass their `df`) -
/// `$pi`/`$pj` the `&Particle`s of the two indices. `$mode`, `$kind`
/// select the level (see [`WalkMode`], [`ListKind`]).
///
/// # Panics
///
/// A forced [`WalkMode::List`] or [`WalkMode::Grid`] without a valid
/// list / correct grid, or whose skin does not cover the rescale -
/// see the module docs.
macro_rules! walk_pairs {
    ($sys:expr, $mode:expr, $kind:expr, $scale:expr,
     |$i:ident, $j:ident, $pi:ident, $pj:ident| $kernel:block) => {{
        let sys: &$crate::system::System = $sys;
        let level = sys.resolve_pair_mode($mode, $kind, $scale);
        let list = sys.list_of($kind);
        let n = sys.npart();
        match level {
            $crate::neighbors::WalkLevel::List => {
                for $i in 0..n {
                    let $pi = &sys.particles[$i];
                    for &k in list.neighbors_of($i) {
                        let $j = k as usize;
                        if $j > $i {
                            let $pj = &sys.particles[$j];
                            $kernel
                        }
                    }
                }
            }
            $crate::neighbors::WalkLevel::Grid => {
                let nci = list.cell_nc as isize;
                let rch = list.cell_reach as isize;
                let inv_nc = list.cell_nc as f64 / sys.box_.length();
                let cell = |x: f64| ((x * inv_nc).floor() as isize).clamp(0, nci - 1);
                for $i in 0..n {
                    let $pi = &sys.particles[$i];
                    let position = $pi.position;
                    let (cx, cy, cz) = (cell(position[0]), cell(position[1]), cell(position[2]));
                    for dz in -rch..=rch {
                        let z = (cz + dz).rem_euclid(nci);
                        for dy in -rch..=rch {
                            let y = (cy + dy).rem_euclid(nci);
                            for dx in -rch..=rch {
                                let x = (cx + dx).rem_euclid(nci);
                                let mut k = list.cell_head[((x * nci + y) * nci + z) as usize];
                                while k >= 0 {
                                    let $j = k as usize;
                                    k = list.cell_next[$j];
                                    if $j > $i {
                                        let $pj = &sys.particles[$j];
                                        $kernel
                                    }
                                }
                            }
                        }
                    }
                }
            }
            $crate::neighbors::WalkLevel::FullScan => {
                for $i in 0..n {
                    let $pi = &sys.particles[$i];
                    for $j in $i + 1..n {
                        let $pj = &sys.particles[$j];
                        $kernel
                    }
                }
            }
        }
    }};
}

pub(crate) use walk_pairs;
pub(crate) use walk_probe;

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
    fn the_cap_limits_the_auto_selection() {
        // MaxWalkLevel: the input's accelerator cap on the dynamic
        // selection. A fresh list at 1024 particles - the un-capped
        // Auto picks the list for probes of existing particles and
        // the grid for insertions.
        let mut ens = listed();
        let sys = &mut ens.systems[0];
        assert_eq!(sys.probe_level(Some(0), ListKind::Pair), WalkLevel::List);

        // The Grid cap: no list gather - probes of existing particles
        // go through the grid stencil like insertions.
        sys.max_walk_level = WalkLevel::Grid;
        assert_eq!(sys.probe_level(Some(0), ListKind::Pair), WalkLevel::Grid);
        assert_eq!(sys.probe_level(None, ListKind::Pair), WalkLevel::Grid);
        assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::Grid);

        // The FullScan cap: the plain scan everywhere, whatever the
        // structures could do - and the list building stops entirely.
        let rebuilds = sys.verlet.rebuilds;
        sys.max_walk_level = WalkLevel::FullScan;
        assert_eq!(
            sys.probe_level(Some(0), ListKind::Pair),
            WalkLevel::FullScan
        );
        assert_eq!(sys.probe_level(None, ListKind::Pair), WalkLevel::FullScan);
        assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::FullScan);
        sys.verlet.valid = false; // as a dirty list would be
        sys.ensure_neighbor_list(0.5);
        assert!(!sys.verlet.valid, "no list is built under the cap");
        assert_eq!(sys.verlet.rebuilds, rebuilds, "no rebuild under the cap");

        // The forced modes are explicit and not capped (they assert
        // their own preconditions - here a valid list, which the cap
        // just chose not to build).
        sys.max_walk_level = WalkLevel::FullScan;
        sys.verlet.valid = true;
        assert_eq!(
            sys.resolve_probe_mode(WalkMode::List, Some(0), ListKind::Pair),
            WalkLevel::List
        );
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
        assert!(
            !reference.is_empty(),
            "the test needs pairs inside the cut-off"
        );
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
        assert!(
            !reference.is_empty(),
            "the test needs pairs inside the cut-off"
        );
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
