//! The cell-accelerated Verlet neighbor list (performance TODO item 3).
//!
//! `epart` scans all N particles of a system while only the ones within
//! the cut-off contribute (~51 of 256 at liquid density). This module
//! hosts, per [`System`], a Verlet list of all pairs closer than the
//! list radius `rcut + skin`, so the pair energy of one particle reduces
//! to a gather over its neighbors.
//!
//! The list lives on the [`System`] as `system.verlet` ([`VerletList`]):
//!
//! - two flat arrays in a CSR layout, not per-particle `Vec`s:
//!   `neighbors` (neighbor indices, in cell-sorted order so the gather
//!   stays cache-friendly) and `offsets` (start of each particle's
//!   neighbors - the per-particle counter);
//! - a per-particle `displacement_since_rebuild` accumulator of |delta r|
//!   of accepted moves (one add per acceptance) and its running maximum,
//!   which triggers a rebuild when it exceeds the skin threshold;
//! - a flat cell grid (the rebuild engine): the list is rebuilt by a
//!   counting sort of the particles into cells of half the list
//!   radius, so a `(2*reach+1)^3` stencil (reach = ceil(radius/cell))
//!   covers the whole list sphere while scanning ~2.5x less candidates
//!   than the classic cells-of-the-radius layout (its 27-cell cube
//!   wraps six sphere volumes around every particle). A pure cell list
//!   would lose at this scale (the cells hold more candidates than
//!   there are particles); the cells are only the rebuild engine, the
//!   list is what the hot loop gathers over.
//!
//! The positions stay the ground truth: the list is *derived*, rebuildable
//! state (never a second source of truth).
//!
//! # Skin correctness
//!
//! A list built with radius `rlist` is valid while every particle has
//! moved at most `threshold` (its accumulated displacement since the
//! rebuild) - so the pair-distance error of a probe of an existing
//! particle is at most `d_i + d_j <= 2 x threshold`. A *displacement
//! trial* probes particle `i` at `position + t`, where `|t|` can reach
//! `tmax = sqrt(3) * MaximumDisplacement` (the trial draws one
//! `[-delta, delta]` offset per axis), which adds one more term:
//!
//! `rlist = rcut + 2 * threshold + tmax`
//!
//! so trial moves at `r_old +- delta` stay valid against the list
//! without rebuilds. (The bare `rcut + 2 * MaximumDisplacement` skin of
//! the original proposal under-counts the trial norm by `sqrt(3) - 1`;
//! the formula above is the exact bound.)
//!
//! # The skin-rebuild trade-off
//!
//! The threshold is the amortization knob: a small threshold means a
//! short neighbor list but frequent rebuilds, a large one the opposite.
//! Two constraints shape it:
//!
//! - the trigger is a *global* maximum, and the counters accumulate
//!   one accepted move at a time on random particles - so rebuilds
//!   happen after roughly `N * threshold / <|delta r|>` acceptances,
//!   and a threshold below one full-size move (`sqrt(3) * delta`, the
//!   largest a single acceptance can add) would rebuild after almost
//!   every other acceptance;
//! - a list radius beyond half the box is pointless (it would hold
//!   every pair already), so the threshold is capped at
//!   `(box/2 - rcut - tmax) / 2`.
//!
//! The default is [`VerletList::DEFAULT_SKIN_MOVES`] full-size moves,
//! measured on the displacement sweeps of the benchmark workload (see
//! the tuning note in the repository README).
//!
//! # When the list is not worth it
//!
//! The skin pushes the list radius to a fixed fraction of the box: a
//! trial displacement of `delta` per axis needs a skin of at least
//! `3 * sqrt(3) * delta` no matter what. When the sphere of the list
//! radius holds more than [`MAX_LIST_FRACTION`] of the box volume -
//! a quarter to a half of all particles, as happens for large
//! displacements relative to the cut-off (the reduced-unit comparison
//! cases: `delta = 0.5 sigma` against `rcut = 2.5 sigma`) or for small
//! boxes - the gather saves less than the rebuild costs, and the
//! measured sweep is *slower* than the plain full scan. There the
//! list disables itself: [`System::ensure_neighbor_list`] leaves it
//! invalid and [`System::epart_list`]/[`System::epart_cells`] fall
//! back to the full scan of [`System::epart`], so the code runs at
//! exactly its pre-list speed instead of a regression.
//!
//! An insertion probe (Widom, muVT/Gibbs swap) tests an arbitrary
//! position with no displacement history of its own, so its error is
//! just `d_j <= threshold` - well inside the same list sphere. It is
//! served by the same cell grid ([`System::epart_cells`]): every
//! particle that can interact with the probe was within
//! `rcut + threshold <= radius <= reach * cell size` of it at build
//! time, so the stencil around the probe finds it. Where the grid is
//! too coarse to help (fewer than `2*reach+1` cells per dimension) the
//! probe degenerates to the full scan of `epart`, which is what those
//! sizes want anyway.
//!
//! # Invalidation
//!
//! Insertion and removal (muVT, Gibbs swaps) reorder the packed
//! particle array, so they invalidate the index-based CSR list - but
//! *not* the cell grid: [`System::note_inserted`] pushes the appended
//! particle onto its cell chain and [`System::note_removed`] relinks
//! the doubly linked chains in O(1) (the moved particle keeps its
//! position and therefore its cell). A swap-heavy ensemble would
//! otherwise rebuild per accepted swap - measured slower than the
//! full scan - while with the live grid its probes run from the grid
//! (a few times the list length, but far below the full scan) until
//! the drift counters trigger the next rebuild anyway. Rebuilds are
//! thus *geometry*-driven: a dirty grid (first build, disabled) or a
//! spent drift budget.
//!
//! # Volume moves
//!
//! An accepted volume move no longer invalidates anything: a uniform
//! rescale preserves the *membership* of the list and the grid. It
//! scales every pair distance by `df` (the minimum image of a
//! uniformly rescaled periodic box is the rescaled minimum image), it
//! leaves the cell assignment untouched (`floor(p * nc / L)` is
//! invariant when position and box length scale together), and the
//! cell sizes scale with the box, so the stencil still covers the
//! (rescaled) list sphere. What the rescale does spend is the *skin
//! budget*: with `s` the net linear scale since the last rebuild
//! ([`VerletList::volume_scale_since_rebuild`]) and the displacement
//! counters an upper bound of the per-particle drift, a pair that is
//! *not* in the list sits at least
//!
//! `s * radius - 2 * displacement_max`
//!
//! apart at the current geometry. Every probe is therefore valid as
//! long as that bound stays above what the probe must see:
//!
//! - a trial displacement (its own offset adds `sqrt(3) * delta`):
//!   `s * radius - 2 * displacement_max >= radius - 2 * threshold`
//!   (with `s = 1` the plain displacement-maximum check);
//! - a total energy of a uniformly rescaled configuration with scale
//!   `scale` ([`System::etot_list`], the volume moves): every
//!   contributing pair is in the list as long as
//!   `scale * (s * radius - 2 * displacement_max) >= rcut`.
//!
//! [`System::ensure_neighbor_list`] rebuilds when the first bound is
//! spent; [`System::note_volume_accepted`] multiplies `s` and every
//! displacement counter by `df` of the accepted move (a counter stays
//! a valid upper bound of the true drift: the offsets it accumulated
//! are scaled with the positions), so the volume drift eats the same
//! budget as the displacement drift and the rebuild stays
//! geometry-driven. A rejected volume move restores the exact old
//! positions and changes nothing. Where the bound cannot cover the
//! proposed rescale, [`System::etot_list`] falls back to the exact
//! full scan of [`System::etot`] - the driver's start and end audits
//! always use that plain scan.
//!
//! # The coordination list
//!
//! A Kick system keeps a second [`VerletList`], `System::verlet_coord`,
//! with the coordination switch cut-off in place of the pair cut-off.
//! Both lists go through the same maintenance ([`VerletList::ensure`]
//! and the `note_*` bookkeeping, called for both by the `System`
//! methods): the same skin policy and drift counters, but each list
//! rebuilds, and switches itself off by [`MAX_LIST_FRACTION`], on its
//! own. Its radius is never larger than the pair list's, which gives
//! three regimes: both lists on, only the coordination list on (a long
//! dispersion cut-off - the pair probes then scan all particles, the
//! coordination walks stay local), or both off. Other potentials never
//! build it.
//!
//! # Files
//!
//! - this file: [`VerletList`] (the list and cell-grid storage) and the
//!   policy constants;
//! - `maintenance.rs`: keeping the list up to date - the skin policy,
//!   `ensure_neighbor_list`, the rebuild and the `note_*` bookkeeping of
//!   accepted moves, insertions and removals;
//! - `walk.rs`: the shared pair walks - `for_each_candidate` /
//!   `for_each_candidate_pair` with the [`WalkMode`] selection (the
//!   dynamic check of the levels, or one level forced) over the full
//!   scan, the cell grid and the list, for every quantity that is
//!   computed over "the neighbors of one particle" or "all pairs";
//! - `tests.rs`: the tests of the list maintenance and the (ignored)
//!   tuning experiments.
//!
//! This module builds and maintains the list and the grid, and hosts
//! the walks over them. The quantities computed with them live with
//! their own concern - each as one function with a [`WalkMode`] flag:
//! the energy probes and totals in `crate::energy` (`epart`, `etot`)
//! and the radial histograms in `crate::sampling`, the coordination
//! counts in `crate::coordination` - all sharing the one loop
//! implementation of `walk.rs`.

#[cfg(doc)]
use crate::system::System;

mod maintenance;
#[cfg(test)]
mod tests;
mod walk;

pub use walk::{ListKind, WalkLevel, WalkMode};

/// `sqrt(3)`: the norm of a trial displacement with per-axis maximum
/// `delta` (all three axes at the extreme).
const SQRT_3: f64 = 1.732_050_807_568_877_2;

/// The largest fraction of the box volume the list sphere may cover
/// before the list disables itself (see the module docs): with a
/// quarter of the box inside the sphere the gather still saves more
/// than a rebuild costs, with half of it (the small-box cap) the
/// measured sweeps lose ~30% against the full scan. The default of
/// every list ([`VerletList::max_list_fraction`]); the ignored
/// `list_fraction_tuning_experiment` re-measures the break-even.
pub const MAX_LIST_FRACTION: f64 = 0.4;

/// The stencil cube must cover less than this fraction of the box
/// before the chain walk of the cell grid beats the contiguous full
/// scan (a chain hop per candidate against a sequential read): with a
/// large skin relative to the box - the physical-unit argon
/// workloads, radius ~ 40% of the box - the 5x5x5 stencil holds
/// nearly every particle, and the contiguous loops win. The default of
/// every list ([`VerletList::max_stencil_fraction`]); the ignored
/// `stencil_fraction_tuning_experiment` re-measures the break-even.
pub const MAX_STENCIL_FRACTION: f64 = 0.6;

/// The Verlet neighbor list of one system (see the module docs). Built
/// and owned by [`System`]; the particle positions remain the single
/// source of truth, the list is derived state.
#[derive(Debug, Clone)]
pub struct VerletList {
    /// The neighbor indices of all particles in a CSR layout: the
    /// neighbors of particle `i` are `neighbors[offsets[i]..offsets[i+1]]`.
    /// Stored in cell-sorted order (the order of the build-time cell
    /// grid), so the `epart` gather stays cache-friendly.
    pub neighbors: Vec<u32>,
    /// The CSR offsets: `offsets[i]` is the start of the neighbors of
    /// particle `i` in `neighbors` (`offsets.len() == npart + 1`).
    pub offsets: Vec<u32>,
    /// The accumulated |delta r| of accepted moves per particle since
    /// the last rebuild (one `f64` add per acceptance).
    pub displacement_since_rebuild: Vec<f64>,
    /// The running maximum of `displacement_since_rebuild`: the
    /// rebuild trigger, kept as a plain field so the check is O(1).
    pub displacement_max: f64,
    /// The net linear scale applied to the geometry since the last
    /// rebuild (`1.0` = unchanged): multiplied by the scale of every
    /// accepted volume move ([`System::note_volume_accepted`]), reset
    /// by the rebuild. Together with the (rescaled) displacement
    /// counters it bounds how far the build-time geometry has drifted -
    /// the validity bound of every list probe (see the module docs).
    pub volume_scale_since_rebuild: f64,
    /// Whether the list reflects the current particles (`false` after
    /// an insertion or a removal - the probes then fall back to the
    /// cell grid or the full scan).
    pub valid: bool,
    /// Whether the cell grid reflects the current particles and
    /// geometry: `false` until the first rebuild and while the
    /// volume-fraction cutoff disables the list. Insertions and
    /// removals do *not* dirty it - they update it in O(1)
    /// ([`System::note_inserted`], [`System::note_removed`]) - and an
    /// accepted volume move does not either (the cell assignment is
    /// invariant under a uniform rescale), so a swap-heavy ensemble
    /// keeps serving probes from the grid instead of rebuilding the
    /// list per acceptance.
    pub grid_valid: bool,
    /// The list radius the current list was built with.
    pub radius: f64,
    /// The displacement threshold the current list is fresh for.
    pub threshold: f64,
    /// The skin width in full-size trial displacements
    /// (`sqrt(3) * MaximumDisplacement`): the amortization knob of the
    /// rebuild trigger (see the module docs). The default is
    /// [`VerletList::DEFAULT_SKIN_MOVES`].
    pub skin_moves: f64,
    /// The largest fraction of the box volume the list sphere may
    /// cover before the list disables itself (see
    /// [`MAX_LIST_FRACTION`]): a field so the tuning experiment can
    /// sweep it; the compiled constant is the default and the
    /// recommended value.
    pub max_list_fraction: f64,
    /// The stencil cube must cover less than this fraction of the box
    /// before the chain walk of the cell grid beats the contiguous
    /// scan (see [`MAX_STENCIL_FRACTION`]): a field so the tuning
    /// experiment can sweep it; the compiled constant is the default
    /// and the recommended value.
    pub max_stencil_fraction: f64,
    /// The number of rebuilds (statistics and testing).
    pub rebuilds: usize,
    /// Cells per dimension of the build-time cell grid
    /// (`0` = no grid yet).
    pub cell_nc: usize,
    /// Stencil reach of the build-time cell grid in cells
    /// (`ceil(radius/cell size)`): the grid stencil and the
    /// [`System::epart_cells`] probe both scan the
    /// `(2*reach+1)^3` cells around a position (`0` = no grid yet).
    pub cell_reach: usize,
    /// The head of the per-cell particle chain of the cell grid
    /// (build-time positions; `-1` = empty cell). Length `nc^3`.
    pub cell_head: Vec<i32>,
    /// The next particle of the cell-grid chain of each particle
    /// (`-1` = chain end).
    pub cell_next: Vec<i32>,
    /// The previous particle of the cell-grid chain of each particle
    /// (`-1` = chain head): with `cell_next` a doubly linked list, so a
    /// removal can relink its chain in O(1).
    pub cell_prev: Vec<i32>,
    /// The build-time cell of each particle: the grid places particles
    /// by their position *at build time* (a drifted particle sits in
    /// its build-time cell until the next rebuild - the stencil reach
    /// covers the drift). Maintained in O(1) on insertion and removal.
    pub particle_cell: Vec<u32>,
    /// The positions in SoA layout `(x0, y0, z0, x1, ...)` of the
    /// rebuild (build-time positions): the pair checks of the rebuild
    /// then read sequentially instead of striding through the packed
    /// particles. A reused buffer.
    pub scratch_positions: Vec<f64>,
}

impl Default for VerletList {
    fn default() -> VerletList {
        VerletList {
            neighbors: Vec::new(),
            offsets: Vec::new(),
            displacement_since_rebuild: Vec::new(),
            displacement_max: 0.0,
            volume_scale_since_rebuild: 1.0,
            valid: false,
            grid_valid: false,
            radius: 0.0,
            threshold: 0.0,
            skin_moves: VerletList::DEFAULT_SKIN_MOVES,
            max_list_fraction: MAX_LIST_FRACTION,
            max_stencil_fraction: MAX_STENCIL_FRACTION,
            rebuilds: 0,
            cell_nc: 0,
            cell_reach: 0,
            cell_head: Vec::new(),
            cell_next: Vec::new(),
            cell_prev: Vec::new(),
            particle_cell: Vec::new(),
            scratch_positions: Vec::new(),
        }
    }
}

impl VerletList {
    /// The default skin width in full-size trial displacements
    /// (`sqrt(3) * MaximumDisplacement`): measured on the criterion
    /// displacement sweeps of the benchmark workload (argon at liquid
    /// density, `cargo bench --bench mc`) as the best all-round
    /// trade-off between list length and rebuild frequency - 1.6x the
    /// full scan at 1024 particles and 1.75x at 2048. At 256 particles
    /// the box caps the skin and the list covers half the box, so it
    /// disables itself (see [`MAX_LIST_FRACTION`]). The ignored test
    /// `skin_tuning_experiment` re-measures the trade-off.
    pub const DEFAULT_SKIN_MOVES: f64 = 3.0;

    /// Whether the cell grid serves probes *correctly*: built and live,
    /// and fine enough that its stencil does not wrap the box (a
    /// wrapping stencil would visit cells - and their particles -
    /// twice, double-counting their pairs).
    pub fn grid_correct(&self) -> bool {
        self.grid_valid && self.cell_reach > 0 && self.cell_nc > 2 * self.cell_reach
    }

    /// Whether the cell grid serves probes and is also *worth it*: a
    /// stencil cube that covers nearly the whole box makes the chain
    /// hops lose against the contiguous full scan (see
    /// [`MAX_STENCIL_FRACTION`]), so [`WalkMode::Auto`] falls back to
    /// the full scan there. A forced [`WalkMode::Grid`] only needs
    /// [`VerletList::grid_correct`].
    pub fn grid_usable(&self) -> bool {
        let stencil = (2 * self.cell_reach + 1) as f64;
        self.grid_correct() && (stencil / self.cell_nc as f64).powi(3) < self.max_stencil_fraction
    }

    /// The number of neighbors of particle `index`.
    pub fn count(&self, index: usize) -> usize {
        (self.offsets[index + 1] - self.offsets[index]) as usize
    }

    /// The neighbors of particle `index`.
    pub fn neighbors_of(&self, index: usize) -> &[u32] {
        &self.neighbors[self.offsets[index] as usize..self.offsets[index + 1] as usize]
    }
}
