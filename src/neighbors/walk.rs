//! The walks over particle pairs: every quantity computed over "the
//! neighbors of one position" or "all pairs" runs through here.
//!
//! A walk visits *candidates*: every pair the caller's own distance test
//! can accept, plus farther ones the test drops - so the three levels
//! give identical results:
//!
//! - [`WalkLevel::List`]: the Verlet list (probes of existing particles,
//!   whole-box walks; a half list of molecular dynamics serves only the
//!   whole-box walks);
//! - [`WalkLevel::Grid`]: the cell-grid stencil around a position;
//! - [`WalkLevel::FullScan`]: all particles / all pairs.
//!
//! [`WalkMode::Auto`] picks the fastest valid level, capped at
//! `System::max_walk_level`; [`WalkMode::FullScan`] forces the full scan
//! (the reference of the audits and the tests). The hot walks are macros
//! so the kernel is spliced into the candidate loop (its accumulators
//! stay in registers); [`System::for_each_candidate`] and
//! [`System::for_each_candidate_pair`] wrap them for closure callers.
//! Every level visits its candidates in a fixed order: the full scan in
//! particle order, the list in CSR order, the grid along its chains.

use super::VerletList;
use crate::system::System;

/// Which list a walk runs on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ListKind {
    /// `System::verlet`, the largest pair cut-off: the energies and the
    /// radial histogram.
    Pair,
    /// `System::verlet_coord`, the coordination switch: the coordination
    /// counts and virial.
    Coordination,
}

/// How a walk picks its level.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WalkMode {
    /// The fastest valid level.
    Auto,
    /// Always the full scan.
    FullScan,
    /// A probe of an existing particle away from its own position (a
    /// regrow trial): the fastest valid level except the list, which
    /// holds the neighbors of the particle's current position. Walks
    /// over all pairs treat it as `Auto`.
    Relocated,
}

crate::input::input_enum! {
    /// The level a walk runs at, ordered slow to fast. Also the cap of
    /// the automatic selection (the input's `MaxWalkLevel`).
    #[derive(PartialOrd, Ord, Default)]
    pub enum WalkLevel {
        /// All particles / all pairs; no list or grid is built under this
        /// cap.
        FullScan = "FullScan",
        /// The cell-grid stencil.
        Grid = "Grid",
        /// The Verlet list.
        #[default]
        List = "List",
    }
}

impl System {
    /// The list a walk of `kind` runs on.
    pub(crate) fn list_of(&self, kind: ListKind) -> &VerletList {
        match kind {
            ListKind::Pair => &self.verlet,
            ListKind::Coordination => &self.verlet_coord,
        }
    }

    /// The largest distance the kernels of `kind` accept.
    fn walk_cutoff(&self, kind: ListKind) -> f64 {
        match kind {
            ListKind::Pair => self.max_cutoff(),
            ListKind::Coordination => self
                .coordination
                .map_or(f64::INFINITY, |pen| pen.switch_cutoff),
        }
    }

    /// The level of the walk of one probe; `exclude` is the probed
    /// particle (`None`: an insertion, which is in no list). A half list
    /// misses the neighbors `j < i`, so a probe walks the grid instead.
    pub fn probe_level(&self, exclude: Option<usize>, kind: ListKind) -> WalkLevel {
        let in_list = exclude.is_some() && !self.list_of(kind).half;
        self.level(kind, in_list, true)
    }

    /// The level of the walk over all pairs of the configuration
    /// rescaled by `scale` (`1.0`: the current one; the volume moves pass
    /// their scale).
    pub fn pair_level(&self, kind: ListKind, scale: f64) -> WalkLevel {
        let covers = self.list_of(kind).covers(scale, self.walk_cutoff(kind));
        self.level(kind, true, covers)
    }

    /// The list when it holds the probe and covers the walk, else the
    /// grid when it covers the walk and pays, else the full scan - capped
    /// at `max_walk_level`.
    fn level(&self, kind: ListKind, in_list: bool, covers: bool) -> WalkLevel {
        let v = self.list_of(kind);
        if covers && in_list && v.valid && self.max_walk_level >= WalkLevel::List {
            WalkLevel::List
        } else if covers && v.grid_usable() && self.max_walk_level >= WalkLevel::Grid {
            WalkLevel::Grid
        } else {
            WalkLevel::FullScan
        }
    }

    /// Call `f(j)` for every candidate neighbor of a probe at `position`
    /// (`exclude`: the probed particle, never its own candidate).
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
    /// configuration rescaled by `scale` (see [`System::pair_level`]).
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

/// `for_each_stencil_cell!(list, position, bl, |c| { body })`: the body
/// once for every flat cell index `c` of the stencil around `position`
/// (periodic).
macro_rules! for_each_stencil_cell {
    ($list:expr, $position:expr, $bl:expr, |$c:ident| $body:block) => {{
        let list: &$crate::neighbors::VerletList = $list;
        let [nx, ny, nz] = list.cell_nc.map(|n| n as isize);
        let [rx, ry, rz] = list.cell_reach.map(|r| r as isize);
        let [cx, cy, cz] = list.cell_coords($position, $bl);
        for dz in -rz..=rz {
            let z = (cz + dz).rem_euclid(nz);
            for dy in -ry..=ry {
                let y = (cy + dy).rem_euclid(ny);
                for dx in -rx..=rx {
                    let x = (cx + dx).rem_euclid(nx);
                    let $c = list.flat_cell([x, y, z]);
                    $body
                }
            }
        }
    }};
}

/// `for_each_stencil_particle!(list, position, bl, |j| { body })`: the
/// body once for every particle `j` on the cell chains of the stencil
/// around `position` (see [`for_each_stencil_cell`]).
macro_rules! for_each_stencil_particle {
    ($list:expr, $position:expr, $bl:expr, |$j:ident| $body:block) => {{
        let list: &$crate::neighbors::VerletList = $list;
        $crate::neighbors::for_each_stencil_cell!(list, $position, $bl, |c| {
            let mut k = list.cell_head[c];
            while k >= 0 {
                let $j = k as usize;
                k = list.cell_next[$j];
                $body
            }
        });
    }};
}

/// `walk_probe!(sys, mode, exclude, position, kind, |j, p| { kernel })`:
/// the kernel once for every candidate neighbor `j` (`p` its
/// `ParticleRef`) of a probe at `position`, never the probed particle
/// `exclude`.
macro_rules! walk_probe {
    ($sys:expr, $mode:expr, $exclude:expr, $position:expr, $kind:expr,
     |$j:ident, $p:ident| $kernel:block) => {{
        let sys: &$crate::system::System = $sys;
        let exclude: Option<usize> = $exclude;
        let level = match $mode {
            $crate::neighbors::WalkMode::Auto => sys.probe_level(exclude, $kind),
            $crate::neighbors::WalkMode::Relocated => sys.probe_level(None, $kind),
            $crate::neighbors::WalkMode::FullScan => $crate::neighbors::WalkLevel::FullScan,
        };
        let list = sys.list_of($kind);
        match level {
            $crate::neighbors::WalkLevel::List => {
                debug_assert!(list.is_fresh(), "walk on a stale neighbor list");
                let i = exclude.expect("the list level probes an existing particle");
                for &k in list.neighbors_of(i) {
                    let $j = k as usize;
                    let $p = sys.particles.get($j);
                    $kernel
                }
            }
            $crate::neighbors::WalkLevel::Grid => {
                debug_assert!(list.is_fresh(), "walk on a stale cell grid");
                let position: [f64; 3] = $position;
                $crate::neighbors::for_each_stencil_particle!(
                    list,
                    position,
                    sys.box_.length(),
                    |$j| {
                        if Some($j) != exclude {
                            let $p = sys.particles.get($j);
                            $kernel
                        }
                    }
                );
            }
            $crate::neighbors::WalkLevel::FullScan => {
                for ($j, $p) in sys.particles.iter().enumerate() {
                    if Some($j) != exclude {
                        $kernel
                    }
                }
            }
        }
    }};
}

/// `walk_pairs!(sys, mode, kind, scale, |i, j, pi, pj| { kernel })`: the
/// kernel once for every candidate pair `i < j` (`pi`, `pj` their
/// `ParticleRef`s) of the configuration rescaled by `scale` (see
/// `System::pair_level`).
macro_rules! walk_pairs {
    ($sys:expr, $mode:expr, $kind:expr, $scale:expr,
     |$i:ident, $j:ident, $pi:ident, $pj:ident| $kernel:block) => {{
        let sys: &$crate::system::System = $sys;
        let level = match $mode {
            $crate::neighbors::WalkMode::Auto | $crate::neighbors::WalkMode::Relocated => {
                sys.pair_level($kind, $scale)
            }
            $crate::neighbors::WalkMode::FullScan => $crate::neighbors::WalkLevel::FullScan,
        };
        let list = sys.list_of($kind);
        let n = sys.npart();
        match level {
            $crate::neighbors::WalkLevel::List => {
                for $i in 0..n {
                    let $pi = sys.particles.get($i);
                    for &k in list.neighbors_of($i) {
                        let $j = k as usize;
                        if $j > $i {
                            let $pj = sys.particles.get($j);
                            $kernel
                        }
                    }
                }
            }
            $crate::neighbors::WalkLevel::Grid => {
                let bl = sys.box_.length();
                for $i in 0..n {
                    let $pi = sys.particles.get($i);
                    $crate::neighbors::for_each_stencil_particle!(list, $pi.position(), bl, |$j| {
                        if $j > $i {
                            let $pj = sys.particles.get($j);
                            $kernel
                        }
                    });
                }
            }
            $crate::neighbors::WalkLevel::FullScan => {
                for $i in 0..n {
                    let $pi = sys.particles.get($i);
                    for $j in $i + 1..n {
                        let $pj = sys.particles.get($j);
                        $kernel
                    }
                }
            }
        }
    }};
}

pub(crate) use for_each_stencil_cell;
pub(crate) use for_each_stencil_particle;
pub(crate) use walk_pairs;
pub(crate) use walk_probe;
