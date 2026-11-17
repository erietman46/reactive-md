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
use crate::system::{Fixed, System};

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
    /// holds each pair in only one of its two particles' lists (the half
    /// stencil), so a probe walks the grid instead.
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

    /// Call `f(j)` for every candidate neighbor of a probe at the
    /// lattice point `q` (`exclude`: the probed particle, never its own
    /// candidate).
    #[inline]
    pub fn for_each_candidate(
        &self,
        mode: WalkMode,
        exclude: Option<usize>,
        q: [Fixed; 3],
        kind: ListKind,
        mut f: impl FnMut(usize),
    ) {
        walk_probe!(self, mode, exclude, q, kind, |j, _p| { f(j) });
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

/// Wrap a stencil cell coordinate `c` around a periodic axis of `n`
/// cells when the stencil reach is below `n`.
#[inline]
pub(crate) fn wrap_cell(c: isize, n: isize) -> isize {
    if c < 0 {
        c + n
    } else if c >= n {
        c - n
    } else {
        c
    }
}

/// `for_each_stencil_particle!(list, q, |j| { body })`: the body once
/// for every particle `j` on the cell chains of the stencil around the
/// lattice point `q` (periodic). Only walked when the stencil pays
/// (`VerletList::stencil_pays`): the reach is below the cell count, so
/// a neighbor cell lies at most one box away and wraps by one add.
macro_rules! for_each_stencil_particle {
    ($list:expr, $q:expr, |$j:ident| $body:block) => {{
        let list: &$crate::neighbors::VerletList = $list;
        let [nx, ny, nz] = list.cell_nc.map(|n| n as isize);
        let [rx, ry, rz] = list.cell_reach.map(|r| r as isize);
        let [cx, cy, cz] = list.cell_coords($q);
        for dz in -rz..=rz {
            let z = $crate::neighbors::wrap_cell(cz + dz, nz);
            for dy in -ry..=ry {
                let y = $crate::neighbors::wrap_cell(cy + dy, ny);
                for dx in -rx..=rx {
                    let c = list.flat_cell([$crate::neighbors::wrap_cell(cx + dx, nx), y, z]);
                    let mut k = list.cell_head[c];
                    while k >= 0 {
                        let $j = k as usize;
                        k = list.cell_next[$j];
                        $body
                    }
                }
            }
        }
    }};
}

/// `for_each_half_stencil_particle!(list, q, i, |j| { body })`: the body
/// for every particle `j` the half list of particle `i` (at the lattice
/// point `q`) takes from the stencil: those of its own cell above `i`,
/// and all of the forward half of the other cells (the offset positive
/// in z, else in y, else in x). Of two particles within the reach, one
/// walks to the other and not back, as LAMMPS `half/bin/newton`: the
/// stencil holds every cell once (`VerletList::stencil_pays`), and of
/// the offsets `d` and `-d` between two cells one is forward. The half
/// of the walk of [`for_each_stencil_particle`].
macro_rules! for_each_half_stencil_particle {
    ($list:expr, $q:expr, $i:expr, |$j:ident| $body:block) => {{
        let list: &$crate::neighbors::VerletList = $list;
        let i: usize = $i;
        let [nx, ny, nz] = list.cell_nc.map(|n| n as isize);
        let [rx, ry, rz] = list.cell_reach.map(|r| r as isize);
        let [cx, cy, cz] = list.cell_coords($q);
        for dz in 0..=rz {
            let z = $crate::neighbors::wrap_cell(cz + dz, nz);
            for dy in (if dz == 0 { 0 } else { -ry })..=ry {
                let y = $crate::neighbors::wrap_cell(cy + dy, ny);
                for dx in (if dz == 0 && dy == 0 { 0 } else { -rx })..=rx {
                    let own = dz == 0 && dy == 0 && dx == 0;
                    let c = list.flat_cell([$crate::neighbors::wrap_cell(cx + dx, nx), y, z]);
                    let mut k = list.cell_head[c];
                    while k >= 0 {
                        let $j = k as usize;
                        k = list.cell_next[$j];
                        if !own || $j > i {
                            $body
                        }
                    }
                }
            }
        }
    }};
}

/// `walk_probe!(sys, mode, exclude, q, kind, |j, p| { kernel })`: the
/// kernel once for every candidate neighbor `j` (`p` its `ParticleRef`)
/// of a probe at the lattice point `q`, never the probed particle
/// `exclude`.
macro_rules! walk_probe {
    ($sys:expr, $mode:expr, $exclude:expr, $q:expr, $kind:expr,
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
                let q: [$crate::system::Fixed; 3] = $q;
                $crate::neighbors::for_each_stencil_particle!(list, q, |$j| {
                    if Some($j) != exclude {
                        let $p = sys.particles.get($j);
                        $kernel
                    }
                });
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
                // A full list holds every pair twice, a half list once and
                // either way round (see `VerletList::rebuild`).
                for a in 0..n {
                    for &k in list.neighbors_of(a) {
                        let b = k as usize;
                        if list.half || b > a {
                            let ($i, $j) = (a.min(b), a.max(b));
                            let ($pi, $pj) = (sys.particles.get($i), sys.particles.get($j));
                            $kernel
                        }
                    }
                }
            }
            $crate::neighbors::WalkLevel::Grid => {
                for $i in 0..n {
                    let $pi = sys.particles.get($i);
                    $crate::neighbors::for_each_stencil_particle!(list, $pi.fixed(), |$j| {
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

pub(crate) use for_each_half_stencil_particle;
pub(crate) use for_each_stencil_particle;
pub(crate) use walk_pairs;
pub(crate) use walk_probe;
