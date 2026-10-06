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

use crate::system::System;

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

/// Push `j` into the neighbor array of the rebuild if `i` and `j` are
/// closer than the list radius (minimum image). A free function so the
/// rebuild can read the grid and push neighbors with disjoint borrows;
/// the positions come from the SoA scratch of the rebuild.
fn push_neighbor(
    neighbors: &mut Vec<u32>,
    soa: &[f64],
    i: usize,
    j: usize,
    r2list: f64,
    bl: f64,
) {
    let pi = [soa[3 * i], soa[3 * i + 1], soa[3 * i + 2]];
    if image_distance2_soa(soa, j, pi, bl) < r2list {
        neighbors.push(j as u32);
    }
}

/// The minimum-image distance squared between a position in the SoA
/// scratch layout `(x0, y0, z0, x1, ...)` and a packed position, in a
/// cubic box of edge `bl`.
fn image_distance2_soa(pos: &[f64], j: usize, b: [f64; 3], bl: f64) -> f64 {
    let half = 0.5 * bl;
    let mut dx = pos[3 * j] - b[0];
    let mut dy = pos[3 * j + 1] - b[1];
    let mut dz = pos[3 * j + 2] - b[2];
    if dx > half {
        dx -= bl;
    } else if dx < -half {
        dx += bl;
    }
    if dy > half {
        dy -= bl;
    } else if dy < -half {
        dy += bl;
    }
    if dz > half {
        dz -= bl;
    } else if dz < -half {
        dz += bl;
    }
    dx * dx + dy * dy + dz * dz
}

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
    pub rebuilds: u64,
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

    /// The number of neighbors of particle `index`.
    pub fn count(&self, index: usize) -> usize {
        (self.offsets[index + 1] - self.offsets[index]) as usize
    }

    /// The neighbors of particle `index`.
    pub fn neighbors_of(&self, index: usize) -> &[u32] {
        &self.neighbors[self.offsets[index] as usize..self.offsets[index + 1] as usize]
    }
}

impl System {
    /// The largest cut-off radius among the species pairs of this
    /// system (the pair table is small, so this is cheap). The list
    /// radius is derived from it; no pair's cut-off exceeds it, since
    /// Lorentz-Berthelot mixing takes the smaller of the two.
    pub fn max_pair_cutoff(&self) -> f64 {
        self.pair_potentials
            .iter()
            .flatten()
            .map(|p| p.cutoff())
            .fold(0.0, f64::max)
    }

    /// The Verlet list policy for trial displacements of at most
    /// `delta` per axis: the threshold is `skin_moves` full-size moves
    /// (`sqrt(3) * delta` each), capped so the list radius stays within
    /// half the box (a fatter list would hold every pair already);
    /// the radius follows from the exact skin bound
    /// `rcut + 2 * threshold + sqrt(3) * delta` (see the module docs).
    /// Returns `(radius, threshold)`.
    pub fn verlet_policy(&self, delta: f64) -> (f64, f64) {
        let rcut = self.max_pair_cutoff();
        let tmax = SQRT_3 * delta;
        let half = 0.5 * self.box_.length();
        let cap = ((half - rcut - tmax) / 2.0).max(0.0);
        let threshold = (self.verlet.skin_moves * tmax).min(cap);
        (rcut + 2.0 * threshold + tmax, threshold)
    }

    /// The Verlet list radius of the current policy (see
    /// [`System::verlet_policy`]).
    pub fn verlet_radius(&self, delta: f64) -> f64 {
        self.verlet_policy(delta).0
    }

    /// Ensure that a valid, fresh neighbor list exists for trial
    /// displacements of at most `delta` per axis (the policy of
    /// [`System::verlet_policy`]): rebuild if the list is dirty, if any
    /// particle has drifted more than the threshold since the last
    /// rebuild, or if the list was built for another radius.
    pub fn ensure_neighbor_list(&mut self, delta: f64) {
        let (radius, threshold) = self.verlet_policy(delta);

        // Not worth it: the list sphere holds more than
        // `max_list_fraction` of the box, the gather cannot pay for
        // the rebuild. Leave list and grid invalid - the probes fall
        // back to the full scan, the pre-list speed.
        let bl = self.box_.length();
        let fraction = (4.0 * std::f64::consts::PI / 3.0) * radius.powi(3) / bl.powi(3);
        if fraction > self.verlet.max_list_fraction {
            self.verlet.valid = false;
            self.verlet.grid_valid = false;
            return;
        }

        // The rebuild triggers are the *geometry* ones: a dirty grid
        // (first build, disabled) or a spent drift budget. The budget
        // is the generalized skin bound of the module docs - the
        // displacement counters and the net volume scale since the
        // rebuild both eat it, and with no volume change (`s = 1`) it
        // reduces to the plain displacement-maximum check. A dirty
        // list alone does not trigger: insertions and removals dirty
        // it per acceptance (a swap-heavy ensemble rebuilds per
        // accepted swap otherwise - measured slower than the full
        // scan), so the list-serving probes fall back to the
        // still-live cell grid until the drift budget runs out anyway.
        let verlet = &self.verlet;
        let stale = verlet.volume_scale_since_rebuild * verlet.radius
            - 2.0 * verlet.displacement_max
            < verlet.radius - 2.0 * verlet.threshold;
        let other_radius = (verlet.radius - radius).abs() > 1e-12;
        if !verlet.grid_valid || stale || other_radius {
            self.rebuild_neighbor_list(radius, threshold);
        }
    }

    /// Mark list and grid as needing a rebuild (the next
    /// [`System::ensure_neighbor_list`] rebuilds both). Called at the
    /// start of [`Ensemble::init`](crate::system::Ensemble::init) -
    /// the one event outside the moves that changes the geometry
    /// itself. Insertions and removals do *not* call this: they update
    /// the live grid in O(1) instead
    /// ([`System::note_inserted`], [`System::note_removed`]) and only
    /// dirty the list. Accepted volume moves do not call it either:
    /// they fold their rescale into the drift budget
    /// ([`System::note_volume_accepted`]).
    pub fn invalidate_neighbor_list(&mut self) {
        self.verlet.valid = false;
        self.verlet.grid_valid = false;
    }

    /// Record the |delta r| of an accepted displacement of particle
    /// `index`: one add per acceptance, and the running maximum is the
    /// rebuild trigger.
    pub fn note_accepted_move(&mut self, index: usize, distance: f64) {
        let verlet = &mut self.verlet;
        if let Some(d) = verlet.displacement_since_rebuild.get_mut(index) {
            *d += distance;
            verlet.displacement_max = verlet.displacement_max.max(*d);
        }
    }

    /// Record an accepted volume move of linear scale `df` (the new box
    /// length over the old): the rescale is folded into the drift
    /// budget instead of invalidating the list - the net volume scale
    /// since the rebuild and every displacement counter are multiplied
    /// by `df` (a counter stays a valid upper bound of the true drift:
    /// the offsets it accumulated are scaled with the positions), and
    /// the new running maximum is recomputed. The list and the cell
    /// grid stay valid: the pair distances scale with the box, and the
    /// cell assignment is invariant under a uniform rescale (see the
    /// module docs). Costs O(N), once per accepted volume move.
    pub fn note_volume_accepted(&mut self, df: f64) {
        let verlet = &mut self.verlet;
        verlet.volume_scale_since_rebuild *= df;
        let mut max = 0.0;
        for d in &mut verlet.displacement_since_rebuild {
            *d *= df;
            if *d > max {
                max = *d;
            }
        }
        verlet.displacement_max = max;
    }

    /// Rebuild the list (and the cell grid it is built from) with the
    /// policy `(radius, threshold)`. All buffers are reused: after the
    /// first rebuilds this allocates nothing (see `tests/memory.rs`).
    fn rebuild_neighbor_list(&mut self, radius: f64, threshold: f64) {
        let bl = self.box_.length();
        let System {
            verlet, particles, ..
        } = self;
        let n = particles.len();

        verlet.valid = true;
        verlet.grid_valid = true;
        verlet.radius = radius;
        verlet.threshold = threshold;
        verlet.displacement_max = 0.0;
        verlet.volume_scale_since_rebuild = 1.0;
        verlet.displacement_since_rebuild.clear();
        verlet.displacement_since_rebuild.resize(n, 0.0);
        verlet.offsets.clear();
        verlet.offsets.resize(n + 1, 0);
        verlet.neighbors.clear();
        verlet.rebuilds += 1;

        if n == 0 {
            verlet.cell_nc = 0;
            verlet.cell_reach = 0;
            verlet.cell_head.clear();
            verlet.cell_next.clear();
            verlet.cell_prev.clear();
            verlet.particle_cell.clear();
            return;
        }

        // The cell grid: half the list radius per cell, so a
        // `(2*reach+1)^3` stencil (reach = ceil(radius/cell)) covers the
        // list sphere while scanning ~2.5x fewer candidates than cells
        // of the full radius (their 27-cell cube wraps six sphere
        // volumes around every particle - the rebuild is O(N) in the
        // candidates, so the wrapping is the cost). At most one cell
        // per particle per dimension (more cells than particles is pure
        // overhead), at least one.
        let nc = if radius > 0.0 {
            ((bl / (0.5 * radius)).floor() as usize).min(n).max(1)
        } else {
            1
        };
        let cell_size = bl / nc as f64;
        // The stencil reach: the sphere of the list radius around any
        // position in a cell reaches at most `reach` cells in every
        // direction.
        let reach = if radius > 0.0 {
            (radius / cell_size).ceil() as usize
        } else {
            1
        };
        verlet.cell_reach = reach;
        // The build-time positions in SoA layout: every distance check
        // of the rebuild reads them sequentially.
        verlet.scratch_positions.clear();
        verlet.scratch_positions.reserve(3 * n);
        for p in particles.iter() {
            verlet.scratch_positions.extend_from_slice(&p.position);
        }

        verlet.cell_nc = nc;
        let nc3 = nc * nc * nc;
        verlet.cell_head.clear();
        verlet.cell_head.resize(nc3, -1);
        verlet.cell_next.clear();
        verlet.cell_next.resize(n, -1);
        verlet.cell_prev.clear();
        verlet.cell_prev.resize(n, -1);
        verlet.particle_cell.clear();
        verlet.particle_cell.resize(n, 0);

        // Doubly linked cell chains (build-time positions; every
        // coordinate is kept inside the box, the clamp only guards
        // rounding at the upper edge). The chains make the grid
        // maintainable: an insertion pushes onto its cell's chain, a
        // removal relinks in O(1) (see note_inserted/note_removed).
        let inv_nc = nc as f64 / bl;
        let nci = nc as i64;
        let cell_index = |p: &[f64; 3]| -> usize {
            let ix = ((p[0] * inv_nc).floor() as i64).clamp(0, nci - 1);
            let iy = ((p[1] * inv_nc).floor() as i64).clamp(0, nci - 1);
            let iz = ((p[2] * inv_nc).floor() as i64).clamp(0, nci - 1);
            ((ix * nci + iy) * nci + iz) as usize
        };
        for (i, p) in particles.iter().enumerate() {
            let c = cell_index(&p.position) as u32;
            let head = verlet.cell_head[c as usize];
            verlet.particle_cell[i] = c;
            verlet.cell_next[i] = head;
            if head >= 0 {
                verlet.cell_prev[head as usize] = i as i32;
            }
            verlet.cell_head[c as usize] = i as i32;
        }

        // Collect the neighbors of every particle from the cell stencil
        // (periodic wrap). Two conditions send the fill back to one
        // contiguous pass over all pairs: fewer than `2*reach+1` cells
        // per dimension (the wrapped stencil would visit cells
        // twice), and a stencil cube covering most of the box (the
        // chain hops lose against the sequential SoA read) - both
        // happen exactly where the list sphere covers most of the box
        // anyway.
        let r2list = radius * radius;
        let soa = verlet.scratch_positions.as_slice();
        let stencil = (2 * reach + 1) as i64;
        // The chain stencil pays only where it covers a minority of
        // the box; otherwise the contiguous pass below is faster (the
        // chains still exist - the probes and the O(1) updates use
        // them - only the list fill goes over all pairs).
        let stencil_covers = (stencil as f64 / nc as f64).powi(3);
        let use_stencil = stencil <= nc as i64 && stencil_covers < verlet.max_stencil_fraction;
        let rch = reach as i64;

        for i in 0..n {
            verlet.offsets[i] = verlet.neighbors.len() as u32;
            if !use_stencil {
                for j in 0..n {
                    if j != i {
                        push_neighbor(&mut verlet.neighbors, soa, i, j, r2list, bl);
                    }
                }
            } else {
                let p = particles[i].position;
                let cx = ((p[0] * inv_nc).floor() as i64).clamp(0, nc as i64 - 1);
                let cy = ((p[1] * inv_nc).floor() as i64).clamp(0, nc as i64 - 1);
                let cz = ((p[2] * inv_nc).floor() as i64).clamp(0, nc as i64 - 1);
                for dz in -rch..=rch {
                    let z = (cz + dz).rem_euclid(nc as i64);
                    for dy in -rch..=rch {
                        let y = (cy + dy).rem_euclid(nc as i64);
                        for dx in -rch..=rch {
                            let x = (cx + dx).rem_euclid(nc as i64);
                            let c = ((x * nci + y) * nci + z) as usize;
                            let mut k = verlet.cell_head[c];
                            while k >= 0 {
                                let k_usize = k as usize;
                                if k_usize != i {
                                    push_neighbor(
                                        &mut verlet.neighbors,
                                        soa,
                                        i,
                                        k_usize,
                                        r2list,
                                        bl,
                                    );
                                }
                                k = verlet.cell_next[k_usize];
                            }
                        }
                    }
                }
            }
        }
        verlet.offsets[n] = verlet.neighbors.len() as u32;
    }

    /// Fold a just-appended particle into the cell grid (O(1)): push it
    /// onto the chain of the cell of its position, with a zero
    /// displacement counter. Called by [`System::add_particle`]; only
    /// does anything while the grid is live (between rebuilds the
    /// wholesale rebuild picks every particle up anyway).
    pub fn note_inserted(&mut self) {
        let bl = self.box_.length();
        let n = self.particles.len();
        let System {
            verlet, particles, ..
        } = self;

        // The counter always travels with the particle array, so the
        // drift bookkeeping survives insertion and removal (the list
        // itself is invalidated by the caller).
        if n == verlet.displacement_since_rebuild.len() + 1 {
            verlet.displacement_since_rebuild.push(0.0);
        }

        if !verlet.grid_valid || verlet.cell_nc == 0 {
            return;
        }
        let nc = verlet.cell_nc;
        let inv_nc = nc as f64 / bl;
        let nci = nc as i64;
        let p = particles[n - 1].position;
        let ix = ((p[0] * inv_nc).floor() as i64).clamp(0, nci - 1);
        let iy = ((p[1] * inv_nc).floor() as i64).clamp(0, nci - 1);
        let iz = ((p[2] * inv_nc).floor() as i64).clamp(0, nci - 1);
        let c = ((ix * nci + iy) * nci + iz) as usize;

        let head = verlet.cell_head[c];
        verlet.particle_cell.push(c as u32);
        verlet.cell_next.push(head);
        verlet.cell_prev.push(-1);
        if head >= 0 {
            verlet.cell_prev[head as usize] = (n - 1) as i32;
        }
        verlet.cell_head[c] = (n - 1) as i32;
    }

    /// Fold a just-removed particle out of the cell grid (O(1)):
    /// [`System::remove_particle`] moved the last particle into slot
    /// `index`, so the removed node is unlinked from its chain and the
    /// moved node - which keeps its position and therefore its cell -
    /// is relabelled from `n-1` to `index` in its chain. Called by
    /// [`System::remove_particle`].
    pub fn note_removed(&mut self, index: usize) {
        let System { verlet, .. } = self;
        let n = verlet.cell_next.len();

        // The counter travels with the particle through the swap.
        if index < verlet.displacement_since_rebuild.len() {
            let last = verlet.displacement_since_rebuild.len() - 1;
            verlet.displacement_since_rebuild.swap(index, last);
            verlet.displacement_since_rebuild.pop();
        }

        if !verlet.grid_valid || n == 0 || verlet.cell_nc == 0 {
            return;
        }
        let last = n - 1;

        // Unlink the removed node from its chain.
        let prev = verlet.cell_prev[index];
        let next = verlet.cell_next[index];
        if prev >= 0 {
            verlet.cell_next[prev as usize] = next;
        } else {
            verlet.cell_head[verlet.particle_cell[index] as usize] = next;
        }
        if next >= 0 {
            verlet.cell_prev[next as usize] = prev;
        }

        // Relabel the moved node (the old last particle, which keeps
        // its position and cell) from `last` to `index`.
        if index != last {
            let mprev = verlet.cell_prev[last];
            let mnext = verlet.cell_next[last];
            if mprev >= 0 {
                verlet.cell_next[mprev as usize] = index as i32;
            } else {
                verlet.cell_head[verlet.particle_cell[last] as usize] = index as i32;
            }
            if mnext >= 0 {
                verlet.cell_prev[mnext as usize] = index as i32;
            }
            verlet.particle_cell[index] = verlet.particle_cell[last];
            verlet.cell_next[index] = mnext;
            verlet.cell_prev[index] = mprev;
        }

        verlet.particle_cell.truncate(last);
        verlet.cell_next.truncate(last);
        verlet.cell_prev.truncate(last);
    }

    /// The pair energy and virial of the particle with local index
    /// `index` probed at `position` (its own position, or a trial
    /// position of itself), gathered over its Verlet-list neighbors
    /// instead of all particles. Returns `(vir, upot)`.
    ///
    /// The probe particle is excluded implicitly (it is not its own
    /// neighbor). The caller must have ensured a fresh list for the
    /// displacement policy of the probe ([`System::ensure_neighbor_list`]).
    pub fn epart_list(&self, index: usize, position: [f64; 3], probe_species: usize) -> (f64, f64) {
        // An invalid list (never built, invalidated by an insertion or
        // removal, or disabled by the volume-fraction cutoff): the
        // live cell grid - which insertions and removals keep current -
        // and failing that the full scan, both excluding the probe.
        if !self.verlet.valid {
            return self.epart_grid(position, probe_species, Some(index));
        }
        // The generalized freshness bound of the module docs (with no
        // volume change since the rebuild this is the plain
        // displacement-maximum check).
        debug_assert!(
            self.verlet.volume_scale_since_rebuild * self.verlet.radius
                - 2.0 * self.verlet.displacement_max
                >= self.verlet.radius - 2.0 * self.verlet.threshold,
            "epart_list on a stale neighbor list"
        );

        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;

        let table = &self.pair_potentials[probe_species];
        let start = self.verlet.offsets[index] as usize;
        let end = self.verlet.offsets[index + 1] as usize;

        for &k in &self.verlet.neighbors[start..end] {
            let p = &self.particles[k as usize];
            let pair = &table[p.species];

            let mut dx = p.position[0] - position[0];
            let mut dy = p.position[1] - position[1];
            let mut dz = p.position[2] - position[2];

            // Minimum image convention.
            if dx > hbx {
                dx -= bx;
            } else if dx < -hbx {
                dx += bx;
            }
            if dy > hbx {
                dy -= bx;
            } else if dy < -hbx {
                dy += bx;
            }
            if dz > hbx {
                dz -= bx;
            } else if dz < -hbx {
                dz += bx;
            }

            let r2 = dx * dx + dy * dy + dz * dz;

            let (dvir, dupot) = pair.energy_virial(r2);
            upot += dupot;
            vir += dvir;
        }

        (vir, upot)
    }

    /// The pair energy and virial at an arbitrary `position` for a
    /// particle of species `probe_species` (a test insertion: Widom
    /// probes, muVT and Gibbs swap insertions) - served by the cell
    /// grid of the Verlet list ([`System::epart_grid`] without an
    /// exclusion). Returns `(vir, upot)`.
    pub fn epart_cells(&self, position: [f64; 3], probe_species: usize) -> (f64, f64) {
        self.epart_grid(position, probe_species, None)
    }

    /// The pair energy and virial at an arbitrary `position` for a
    /// particle of species `probe_species`, served by the cell grid:
    /// every particle that can contribute was within
    /// `rcut + threshold <= radius <= reach * cell size` of the probe
    /// at build time, so the `(2*reach+1)^3`-cell stencil around the
    /// probe finds it. `exclude` skips one particle index - the probe
    /// of an existing particle (a displacement trial, a swap removal),
    /// which is not its own neighbor. Returns `(vir, upot)`.
    ///
    /// With a dirty grid (nothing built yet, an accepted volume move,
    /// or the volume-fraction cutoff) or fewer than `2*reach+1` cells
    /// per dimension (the stencil would visit cells twice) the probe
    /// falls back to the full scan of [`System::epart`] - exactly what
    /// those system sizes want. The caller must have ensured a fresh
    /// list first: the grid is fresh as long as the displacement
    /// counters are inside the threshold.
    pub fn epart_grid(
        &self,
        position: [f64; 3],
        probe_species: usize,
        exclude: Option<usize>,
    ) -> (f64, f64) {
        let nc = self.verlet.cell_nc;
        let reach = self.verlet.cell_reach;
        let stencil = (2 * reach + 1) as f64;
        if !self.verlet.grid_valid
            || reach == 0
            || nc < 2 * reach + 1
            || (stencil / nc as f64).powi(3) >= self.verlet.max_stencil_fraction
        {
            // Too coarse to help (or nothing built yet), or a stencil
            // that covers most of the box (the chain hops lose to the
            // sequential full scan): the full scan.
            return self.epart(position, exclude, probe_species);
        }
        debug_assert!(
            self.verlet.volume_scale_since_rebuild * self.verlet.radius
                - 2.0 * self.verlet.displacement_max
                >= self.verlet.radius - 2.0 * self.verlet.threshold,
            "epart_grid on a stale cell grid"
        );

        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;
        let inv_nc = nc as f64 / bx;
        let nci = nc as i64;
        let rch = reach as i64;

        let table = &self.pair_potentials[probe_species];

        let cx = ((position[0] * inv_nc).floor() as i64).clamp(0, nci - 1);
        let cy = ((position[1] * inv_nc).floor() as i64).clamp(0, nci - 1);
        let cz = ((position[2] * inv_nc).floor() as i64).clamp(0, nci - 1);

        for dz in -rch..=rch {
            let z = (cz + dz).rem_euclid(nci);
            for dy in -rch..=rch {
                let y = (cy + dy).rem_euclid(nci);
                for dx in -rch..=rch {
                    let x = (cx + dx).rem_euclid(nci);
                    let c = ((x * nci + y) * nci + z) as usize;
                    let mut k = self.verlet.cell_head[c];
                    while k >= 0 {
                        let k_usize = k as usize;
                        k = self.verlet.cell_next[k_usize];
                        if Some(k_usize) == exclude {
                            continue;
                        }
                        let p = &self.particles[k_usize];
                        let pair = &table[p.species];

                        let mut ddx = p.position[0] - position[0];
                        let mut ddy = p.position[1] - position[1];
                        let mut ddz = p.position[2] - position[2];

                        // Minimum image convention.
                        if ddx > hbx {
                            ddx -= bx;
                        } else if ddx < -hbx {
                            ddx += bx;
                        }
                        if ddy > hbx {
                            ddy -= bx;
                        } else if ddy < -hbx {
                            ddy += bx;
                        }
                        if ddz > hbx {
                            ddz -= bx;
                        } else if ddz < -hbx {
                            ddz += bx;
                        }

                        let r2 = ddx * ddx + ddy * ddy + ddz * ddz;

                        let (dvir, dupot) = pair.energy_virial(r2);
                        upot += dupot;
                        vir += dvir;
                    }
                }
            }
        }

        (vir, upot)
    }

    /// The total energy and virial of this system gathered over the
    /// Verlet neighbor list instead of scanning all pairs: every
    /// unordered in-list pair is evaluated once (the list is symmetric,
    /// so the `j < i` half is skipped) through the precomputed species
    /// kernel - the list-accelerated sibling of [`System::etot`].
    ///
    /// `scale` is the linear scale factor of the configuration probed
    /// relative to the current one. The volume moves rescale the
    /// positions (and the box) in place *before* computing the new
    /// energy, so they pass their `df`; for the current configuration
    /// pass `1.0`.
    ///
    /// Validity (the module docs): a pair *not* in the list is at least
    /// `volume_scale_since_rebuild * radius - 2 * displacement_max`
    /// apart at the current geometry, so every pair that can contribute
    /// after the extra uniform rescale is covered as long as
    /// `scale * (that bound) >= rcut`. Three tiers, fastest first:
    ///
    /// 1. a *valid* list (swap-heavy ensembles dirty the index-based
    ///    list per accepted swap) serves the gather directly;
    /// 2. a *live* cell grid serves the same gather through its
    ///    stencil - the grid covers arbitrary probe positions (the
    ///    insertion probes rely on exactly that) under the same bound,
    ///    and it stays current through insertions and removals;
    /// 3. otherwise the exact full scan of [`System::etot`] - the same
    ///    fallback discipline as the other probes, so the caller never
    ///    has to worry.
    pub fn etot_list(&self, scale: f64) -> (f64, f64) {
        let verlet = &self.verlet;
        let rcut = self.max_pair_cutoff();
        let covers = scale
            * (verlet.volume_scale_since_rebuild * verlet.radius
                - 2.0 * verlet.displacement_max)
            >= rcut;
        if !covers || verlet.radius <= 0.0 {
            // The rescale is more than the skin budget can see (or no
            // list was ever built): the exact full scan.
            return self.etot();
        }
        if verlet.valid {
            return self.etot_gather_list();
        }
        self.etot_gather_grid()
    }

    /// The total energy gathered over the CSR neighbor list (the list
    /// is valid and its bound covers the probed rescale). Each
    /// unordered pair once.
    fn etot_gather_list(&self) -> (f64, f64) {
        let verlet = &self.verlet;
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;
        let n = self.particles.len();

        for i in 0..n {
            let table = &self.pair_potentials[self.particles[i].species];
            let start = verlet.offsets[i] as usize;
            let end = verlet.offsets[i + 1] as usize;
            for &k in &verlet.neighbors[start..end] {
                let j = k as usize;
                // The list stores both orders: each pair once.
                if j < i {
                    continue;
                }
                let p = &self.particles[j];
                let pair = &table[p.species];

                let mut dx = p.position[0] - self.particles[i].position[0];
                let mut dy = p.position[1] - self.particles[i].position[1];
                let mut dz = p.position[2] - self.particles[i].position[2];

                // Minimum image convention.
                if dx > hbx {
                    dx -= bx;
                } else if dx < -hbx {
                    dx += bx;
                }
                if dy > hbx {
                    dy -= bx;
                } else if dy < -hbx {
                    dy += bx;
                }
                if dz > hbx {
                    dz -= bx;
                } else if dz < -hbx {
                    dz += bx;
                }

                let r2 = dx * dx + dy * dy + dz * dz;

                let (dvir, dupot) = pair.energy_virial(r2);
                upot += dupot;
                vir += dvir;
            }
        }

        (vir, upot)
    }

    /// The total energy gathered over the cell-grid stencil (the grid
    /// is live and the bound covers the probed rescale): the
    /// insertion-probe engine of [`System::epart_grid`], walked for
    /// every particle with each unordered pair counted once. Falls
    /// back to the exact full scan where the grid is too coarse to
    /// help (the same conditions as `epart_grid`).
    fn etot_gather_grid(&self) -> (f64, f64) {
        let verlet = &self.verlet;
        let nc = verlet.cell_nc;
        let reach = verlet.cell_reach;
        let stencil = (2 * reach + 1) as f64;
        if !verlet.grid_valid
            || reach == 0
            || nc < 2 * reach + 1
            || (stencil / nc as f64).powi(3) >= verlet.max_stencil_fraction
        {
            // Too coarse to help (or nothing built): the exact scan.
            return self.etot();
        }

        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;
        let inv_nc = nc as f64 / bx;
        let nci = nc as i64;
        let rch = reach as i64;
        let n = self.particles.len();

        for i in 0..n {
            let table = &self.pair_potentials[self.particles[i].species];
            let p = &self.particles[i];
            let cx = ((p.position[0] * inv_nc).floor() as i64).clamp(0, nci - 1);
            let cy = ((p.position[1] * inv_nc).floor() as i64).clamp(0, nci - 1);
            let cz = ((p.position[2] * inv_nc).floor() as i64).clamp(0, nci - 1);

            for dz in -rch..=rch {
                let z = (cz + dz).rem_euclid(nci);
                for dy in -rch..=rch {
                    let y = (cy + dy).rem_euclid(nci);
                    for dx in -rch..=rch {
                        let x = (cx + dx).rem_euclid(nci);
                        let c = ((x * nci + y) * nci + z) as usize;
                        let mut k = verlet.cell_head[c];
                        while k >= 0 {
                            let j = k as usize;
                            k = verlet.cell_next[j];
                            // The stencil holds both orders of every
                            // pair: each pair once, and never the
                            // particle itself.
                            if j <= i {
                                continue;
                            }
                            let q = &self.particles[j];
                            let pair = &table[q.species];

                            let mut ddx = q.position[0] - p.position[0];
                            let mut ddy = q.position[1] - p.position[1];
                            let mut ddz = q.position[2] - p.position[2];

                            // Minimum image convention.
                            if ddx > hbx {
                                ddx -= bx;
                            } else if ddx < -hbx {
                                ddx += bx;
                            }
                            if ddy > hbx {
                                ddy -= bx;
                            } else if ddy < -hbx {
                                ddy += bx;
                            }
                            if ddz > hbx {
                                ddz -= bx;
                            } else if ddz < -hbx {
                                ddz += bx;
                            }

                            let r2 = ddx * ddx + ddy * ddy + ddz * ddz;

                            let (dvir, dupot) = pair.energy_virial(r2);
                            upot += dupot;
                            vir += dvir;
                        }
                    }
                }
            }
        }

        (vir, upot)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The minimum-image distance squared between two positions in a
    /// cubic box of edge `bl` - the brute-force reference of the tests
    /// below (the production code uses the SoA variant).
    fn image_distance2(a: [f64; 3], b: [f64; 3], bl: f64) -> f64 {
        let half = 0.5 * bl;
        let mut dx = b[0] - a[0];
        let mut dy = b[1] - a[1];
        let mut dz = b[2] - a[2];
        if dx > half {
            dx -= bl;
        } else if dx < -half {
            dx += bl;
        }
        if dy > half {
            dy -= bl;
        } else if dy < -half {
            dy += bl;
        }
        if dz > half {
            dz -= bl;
        } else if dz < -half {
            dz += bl;
        }
        dx * dx + dy * dy + dz * dz
    }

    use crate::system::testing::{test_ensemble, test_mixture_ensemble};
    use crate::forcefields::ForceField;
    use crate::system::{Component, Ensemble, Particle};
    use rand::RngExt;
    use rand_mt::Mt;

    /// The liquid-argon box edge of `npart` particles at the density of
    /// `examples/nvt.json` (256 particles in 23.4 A).
    fn liquid_box(npart: usize) -> f64 {
        23.4 * (npart as f64 / 256.0).cbrt()
    }

    /// An argon-like ensemble (as in `examples/*.json`) with `npart`
    /// particles on a lattice in a cubic box of edge `box_len`.
    fn argon(npart: usize, box_len: f64) -> Ensemble {
        let component = Component {
            name: "Ar".to_string(),
            mass: 39.948,
            force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
        };
        let mut ens = Ensemble::new(&[box_len], 87.3, 42, &[component.clone()]);
        let n = (npart as f64).cbrt().ceil() as usize;
        let step = box_len / n as f64;
        let mut i = 0;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    if i < npart {
                        let position = [
                            (ix as f64 + 0.5) * step,
                            (iy as f64 + 0.5) * step,
                            (iz as f64 + 0.5) * step,
                        ];
                        ens.systems[0]
                            .add_particle(Particle::new("Ar", position, component.force_field, 0));
                        i += 1;
                    }
                }
            }
        }
        ens
    }

    /// Jitter every position with the given seeded RNG (positions stay
    /// inside the box).
    fn jitter(ens: &mut Ensemble, rng: &mut Mt, amp: f64) {
        let bl = ens.systems[0].box_.length();
        for p in &mut ens.systems[0].particles {
            for c in &mut p.position {
                *c = (*c + (rng.random::<f64>() - 0.5) * amp).rem_euclid(bl);
            }
        }
    }

    /// The brute-force neighbor set of particle `i` within `radius`
    /// (minimum image), as a sorted vector.
    fn brute_neighbors(sys: &System, i: usize, radius: f64) -> Vec<u32> {
        let mut out = Vec::new();
        for j in 0..sys.npart() {
            if j != i
                && image_distance2(sys.particles[i].position, sys.particles[j].position, sys.box_.length())
                    < radius * radius
            {
                out.push(j as u32);
            }
        }
        out.sort_unstable();
        out
    }

    fn list_neighbors(sys: &System, i: usize) -> Vec<u32> {
        let mut v = sys.verlet.neighbors_of(i).to_vec();
        v.sort_unstable();
        v
    }

    #[test]
    fn radius_covers_cutoff_and_skin() {
        let ens = argon(2, 60.0); // large box: the threshold is uncapped
        let sys = &ens.systems[0];
        assert_eq!(sys.max_pair_cutoff(), 8.5);
        // The exact skin bound: radius = rcut + 2*threshold + tmax.
        let (radius, threshold) = sys.verlet_policy(0.5);
        assert_eq!(threshold, VerletList::DEFAULT_SKIN_MOVES * SQRT_3 * 0.5);
        assert!((radius - (8.5 + 2.0 * threshold + SQRT_3 * 0.5)).abs() < 1e-12);
        // A small box caps the threshold at half the box (the list
        // radius never grows beyond it).
        let small = argon(2, 23.4);
        let (radius, threshold) = small.systems[0].verlet_policy(0.5);
        assert!((radius - 0.5 * 23.4).abs() < 1e-12, "radius {radius}");
        assert!((threshold - (0.5 * 23.4 - 8.5 - SQRT_3 * 0.5) / 2.0).abs() < 1e-12);
        // The mix takes the smaller cut-off, so no pair exceeds the max.
        let mixed = test_mixture_ensemble(&[(1, 1)], 20.0, 200.0, 1);
        assert_eq!(mixed.systems[0].max_pair_cutoff(), 8.5);
    }

    #[test]
    fn rebuild_matches_the_bruteforce_neighbors() {
        // Both the degenerate grid (nc < 3, one pass over all pairs)
        // and the real 27-cell stencil (a 60 A box gives 4 cells per
        // dimension). Both boxes keep the list sphere under
        // MAX_LIST_FRACTION, so the list is active.
        for &(npart, box_len) in &[(256, 40.0), (1024, 60.0)] {
            let mut ens = argon(npart, box_len);
            jitter(&mut ens, &mut Mt::new(7), 2.0);
            let radius = ens.systems[0].verlet_radius(0.5);
            ens.systems[0].ensure_neighbor_list(0.5);
            let sys = &ens.systems[0];
            let v = &sys.verlet;
            assert!(v.valid);
            assert_eq!(v.offsets.len(), npart + 1);
            // The CSR layout is consistent and self-excluding.
            assert_eq!(v.offsets[0], 0);
            for i in 0..npart {
                assert!(v.offsets[i] <= v.offsets[i + 1]);
                assert!(!v.neighbors_of(i).contains(&(i as u32)));
                for &k in v.neighbors_of(i) {
                    assert!((k as usize) < npart);
                }
            }
            assert_eq!(v.offsets[npart] as usize, v.neighbors.len());
            // Every particle's list equals the brute-force set ...
            for i in 0..npart {
                assert_eq!(list_neighbors(sys, i), brute_neighbors(sys, i, radius), "{i}");
            }
            // ... and the list is symmetric.
            for i in 0..npart {
                for &k in v.neighbors_of(i) {
                    assert!(v.neighbors_of(k as usize).contains(&(i as u32)));
                }
            }
        }
    }

    #[test]
    fn periodic_pairs_across_the_boundary_are_found() {
        // The pure LJ component (rcut 2.5) in a 12 A box: the list
        // sphere stays under the cutoff, so the list is active.
        let mut ens = test_ensemble(2, 12.0, 1.0, 1);
        ens.systems[0].particles[0].position = [0.1, 0.0, 0.0];
        ens.systems[0].particles[1].position = [11.9, 0.0, 0.0]; // image distance 0.2
        ens.systems[0].ensure_neighbor_list(0.0);
        assert!(ens.systems[0].verlet.valid);
        let sys = &ens.systems[0];
        assert_eq!(list_neighbors(sys, 0), vec![1]);
        assert_eq!(list_neighbors(sys, 1), vec![0]);
    }

    #[test]
    fn epart_list_matches_the_full_scan() {
        for &(npart, box_len) in &[(256, 40.0), (1024, liquid_box(1024))] {
            let mut ens = argon(npart, box_len);
            jitter(&mut ens, &mut Mt::new(11), 2.0);
            assert!(ens.systems[0].verlet_policy(0.5).0.powi(3) * 4.19 / box_len.powi(3) < 0.35);
            ens.systems[0].ensure_neighbor_list(0.5);
            let sys = &ens.systems[0];
            for i in 0..sys.npart() {
                let species = sys.particles[i].species;
                let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
                let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
                assert!(
                    (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                    "{npart} particles, {i}: list {u_l} vs full {u_f}"
                );
                assert!(
                    (v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
                    "{npart} particles, {i}: list {v_l} vs full {v_f}"
                );
            }
        }
    }

    #[test]
    fn epart_list_of_a_mixture_uses_the_species_table() {
        let mut ens = test_mixture_ensemble(&[(4, 4)], 20.0, 200.0, 3);
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &ens.systems[0];
        for i in 0..sys.npart() {
            let species = sys.particles[i].species;
            let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
            let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
            assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "particle {i}");
            assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()), "particle {i}");
        }
    }

    #[test]
    fn trial_moves_stay_valid_within_the_skin() {
        // The core property: while no particle has drifted more than the
        // threshold, a probe of any particle at any trial offset up to
        // sqrt(3)*delta must see exactly the pairs of the full scan -
        // with rebuilds only through the displacement counters.
        const DELTA: f64 = 0.5;
        // A 60 A box keeps the list sphere well under the cutoff and
        // gives a real 4x4x4 cell grid.
        let mut ens = argon(256, 60.0);
        jitter(&mut ens, &mut Mt::new(13), 2.0);
        let mut rng = Mt::new(99);
        let bl = ens.systems[0].box_.length();
        let threshold = ens.systems[0].verlet_policy(DELTA).1;

        for step in 0..4000 {
            let i = (rng.random::<f64>() * 256.0) as usize % 256;
            // Trial position: up to delta per axis (the displacement
            // itself, before the wrap back into the box, is what the
            // counters must track).
            let old = ens.systems[0].particles[i].position;
            let mut offsets = [0.0f64; 3];
            let mut trial = old;
            for (c, o) in trial.iter_mut().zip(&mut offsets) {
                *o = (2.0 * rng.random::<f64>() - 1.0) * DELTA;
                *c = (*c + *o).rem_euclid(bl);
            }
            let dist = (offsets[0] * offsets[0]
                + offsets[1] * offsets[1]
                + offsets[2] * offsets[2])
                .sqrt();

            ens.systems[0].ensure_neighbor_list(DELTA);
            assert!(ens.systems[0].verlet.displacement_max <= threshold);
            let sys = &ens.systems[0];
            let species = sys.particles[i].species;
            let (v_l, u_l) = sys.epart_list(i, trial, species);
            let (v_f, u_f) = sys.epart(trial, Some(i), species);
            assert!(
                (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                "step {step}, particle {i}: list {u_l} vs full {u_f}"
            );
            assert!(
                (v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
                "step {step}, particle {i}: list {v_l} vs full {v_f}"
            );
            // "Accept" some moves; the counters must trigger rebuilds.
            if rng.random::<f64>() < 0.5 {
                ens.systems[0].particles[i].position = trial;
                ens.systems[0].note_accepted_move(i, dist);
                assert!(ens.systems[0].verlet.displacement_max >= dist - 1e-12);
            }
        }
        // The counters did their job: rebuilds happened, but not
        // every other move.
        assert!(
            ens.systems[0].verlet.rebuilds >= 1,
            "no rebuild in 4000 moves"
        );
        assert!(
            ens.systems[0].verlet.rebuilds < 100,
            "{} rebuilds in 4000 moves",
            ens.systems[0].verlet.rebuilds
        );
    }

    #[test]
    fn epart_cells_matches_the_full_scan() {
        // Insertion probes at arbitrary positions: via the real cell
        // stencil (1024 particles in a 60 A box, 8 cells per
        // dimension), and via the full-scan fallback in small boxes
        // (both the too-small grid and the disabled-by-cutoff list).
        for &(npart, box_len) in &[(1024, 60.0), (256, 23.4), (2, 12.0)] {
            let mut ens = argon(npart, box_len);
            jitter(&mut ens, &mut Mt::new(17), 2.0);
            ens.systems[0].ensure_neighbor_list(0.5);
            let mut rng = Mt::new(21);
            for _ in 0..200 {
                let bl = ens.systems[0].box_.length();
                let position = [
                    rng.random::<f64>() * bl,
                    rng.random::<f64>() * bl,
                    rng.random::<f64>() * bl,
                ];
                let sys = &ens.systems[0];
                let (v_c, u_c) = sys.epart_cells(position, 0);
                let (v_f, u_f) = sys.epart(position, None, 0);
                assert!(
                    (u_c - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                    "{npart} particles: cells {u_c} vs full {u_f}"
                );
                assert!(
                    (v_c - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
                    "{npart} particles: cells {v_c} vs full {v_f}"
                );
            }
        }
    }

    #[test]
    fn the_list_disables_itself_when_the_skin_covers_half_the_box() {
        // 256 argon particles in the 23.4 A liquid box: the skin (the
        // box caps it) pushes the list sphere to half the box volume,
        // past MAX_LIST_FRACTION - the list must disable itself and the
        // probes must run at full-scan correctness.
        let mut ens = argon(256, 23.4);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(!ens.systems[0].verlet.valid, "the list must be off");
        assert_eq!(ens.systems[0].verlet.rebuilds, 0);
        let sys = &ens.systems[0];
        for i in 0..sys.npart() {
            let species = sys.particles[i].species;
            let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
            let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
            assert_eq!((u_l, v_l), (u_f, v_f), "the fallback must be exact");
        }
        let (v_c, u_c) = sys.epart_cells([3.0, 3.0, 3.0], 0);
        let (v_f, u_f) = sys.epart([3.0, 3.0, 3.0], None, 0);
        assert_eq!((u_c, v_c), (u_f, v_f));
    }

    #[test]
    fn counters_accumulate_and_rebuild_resets() {
        let mut ens = argon(8, 40.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert_eq!(ens.systems[0].verlet.rebuilds, 1);
        assert_eq!(ens.systems[0].verlet.displacement_max, 0.0);

        // One accepted move accumulates; a fresh list is not rebuilt.
        let threshold = ens.systems[0].verlet_policy(0.5).1;
        ens.systems[0].note_accepted_move(3, 0.3);
        assert_eq!(ens.systems[0].verlet.displacement_since_rebuild[3], 0.3);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert_eq!(ens.systems[0].verlet.rebuilds, 1);
        // Reaching the threshold exactly is still fresh ...
        ens.systems[0].note_accepted_move(5, threshold - 0.3);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert_eq!(ens.systems[0].verlet.rebuilds, 1);
        // ... beyond it the next ensure rebuilds and resets.
        ens.systems[0].note_accepted_move(5, 0.4);
        assert!(ens.systems[0].verlet.displacement_max > threshold);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert_eq!(ens.systems[0].verlet.rebuilds, 2);
        assert_eq!(ens.systems[0].verlet.displacement_max, 0.0);
        assert!(ens.systems[0]
            .verlet
            .displacement_since_rebuild
            .iter()
            .all(|&d| d == 0.0));
    }

    #[test]
    fn insertion_removal_and_volume_change_invalidate() {
        let mut ens = argon(16, 40.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid);
        assert!(ens.systems[0].verlet.grid_valid);

        // An insertion dirties the index-based list, but the grid folds
        // the new particle in O(1) - and every probe stays correct.
        ens.systems[0].add_particle(Particle::new(
            "Ar",
            [1.0, 1.0, 1.0],
            ForceField::lennard_jones(119.8, 3.405, 8.5),
            0,
        ));
        assert!(!ens.systems[0].verlet.valid);
        assert!(ens.systems[0].verlet.grid_valid);
        {
            let sys = &ens.systems[0];
            let n = sys.npart();
            assert_eq!(sys.verlet.cell_next.len(), n);
            for i in 0..n {
                let species = sys.particles[i].species;
                let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
                let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
                assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "after insert {i}");
                assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
            }
        }

        // The drift budget triggers the next rebuild, and it picks the
        // inserted particle up.
        let threshold = ens.systems[0].verlet_policy(0.5).1;
        ens.systems[0].note_accepted_move(0, threshold + 0.1);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid);
        assert!(ens.systems[0].verlet.grid_valid);
        assert_eq!(ens.systems[0].verlet.offsets.len(), 18);

        // A removal reorders the packed array: the list goes dirty, the
        // grid relinks in O(1), the probes stay correct.
        ens.systems[0].remove_particle(2);
        assert!(!ens.systems[0].verlet.valid);
        assert!(ens.systems[0].verlet.grid_valid);
        {
            let sys = &ens.systems[0];
            let n = sys.npart();
            assert_eq!(sys.verlet.cell_next.len(), n);
            // Every chain node is reachable and every index appears
            // exactly once (the relabel of the moved particle is the
            // tricky part).
            let mut seen = vec![false; n];
            for c in 0..sys.verlet.cell_head.len() {
                let mut k = sys.verlet.cell_head[c];
                while k >= 0 {
                    let k_usize = k as usize;
                    assert!(!seen[k_usize], "particle {k_usize} in two cells");
                    seen[k_usize] = true;
                    k = sys.verlet.cell_next[k_usize];
                }
            }
            assert!(seen.iter().all(|&s| s), "some particle left the grid");
            for i in 0..n {
                let species = sys.particles[i].species;
                let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
                let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
                assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "after remove {i}");
                assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
            }
        }
        ens.systems[0].ensure_neighbor_list(0.5);
        // A dirty list alone does not trigger a rebuild (the policy of
        // the swap-heavy ensembles) ...
        assert!(!ens.systems[0].verlet.valid);

        // A uniform rescale, as an accepted volume move applies it: it
        // folds into the drift budget instead of invalidating - the
        // list stays (here: still dirty from the removal, servable
        // through the grid), the grid stays live, and the bookkeeping
        // tracks the geometry.
        let sys = &mut ens.systems[0];
        for p in &mut sys.particles {
            for c in &mut p.position {
                *c *= 0.95;
            }
        }
        sys.box_.set_length(sys.box_.length() * 0.95);
        {
            // The total energy of the rescaled configuration, probed
            // at the move's scale (before the fold, as the volume move
            // does): through the grid tier (the list is dirty) it must
            // match the exact scan.
            let sys = &ens.systems[0];
            let (v_g, u_g) = sys.etot_list(0.95);
            let (v_f, u_f) = sys.etot();
            assert!((u_g - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
            assert!((v_g - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
        }
        // Accept the rescale: fold it into the drift budget.
        ens.systems[0].note_volume_accepted(0.95);
        assert!(!ens.systems[0].verlet.valid, "still dirty from the removal");
        assert!(ens.systems[0].verlet.grid_valid, "the rescale keeps the grid live");
        assert!((ens.systems[0].verlet.volume_scale_since_rebuild - 0.95).abs() < 1e-12);
        {
            // Probes stay exact through the rescaled grid.
            let sys = &ens.systems[0];
            for i in 0..sys.npart() {
                let species = sys.particles[i].species;
                let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
                let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
                assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "after rescale {i}");
                assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
            }
        }
        // A drift-triggered rebuild picks the rescaled geometry up and
        // resets the volume bookkeeping.
        let threshold = ens.systems[0].verlet_policy(0.5).1;
        ens.systems[0].note_accepted_move(0, threshold + 0.1);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid);
        assert!(ens.systems[0].verlet.grid_valid);
        assert_eq!(ens.systems[0].verlet.volume_scale_since_rebuild, 1.0);
    }

    #[test]
    fn a_muvt_style_insertion_removal_cycle_stays_correct_on_the_grid() {
        // The workload the live grid exists for: a long alternation of
        // accepted insertions and removals (as in muVT/Gibbs), with the
        // list staying dirty and every probe served from the grid. The
        // energies must match the full scan throughout.
        let mut ens = argon(32, 40.0);
        ens.systems[0].ensure_neighbor_list(0.5);

        let mut rng = Mt::new(5);
        let bl = ens.systems[0].box_.length();
        for step in 0..600 {
            ens.systems[0].ensure_neighbor_list(0.5);
            let sys = &mut ens.systems[0];
            if step % 2 == 0 {
                let position = [
                    rng.random::<f64>() * bl,
                    rng.random::<f64>() * bl,
                    rng.random::<f64>() * bl,
                ];
                sys.add_particle(Particle::new(
                    "Ar",
                    position,
                    ForceField::lennard_jones(119.8, 3.405, 8.5),
                    0,
                ));
                // The insertion probe must see the whole system
                // (grid + list dirty is fine).
                let (v_c, u_c) = sys.epart_cells(position, 0);
                let (v_f, u_f) = sys.epart(position, None, 0);
                // An overlap (the probe on top of a particle) is inf on
                // both paths - only finite values compare.
                if u_f.is_finite() {
                    assert!(
                        (u_c - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                        "insert {step}: grid {u_c} vs full {u_f}"
                    );
                    assert!((v_c - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
                } else {
                    assert_eq!(u_c, u_f, "insert {step}: the overlap must agree");
                }
            } else {
                let n = sys.npart();
                if n > 1 {
                    let i = (rng.random::<f64>() * n as f64) as usize;
                    let position = sys.particles[i].position;
                    let species = sys.particles[i].species;
                    // The removal probe (through the dirty list -> the
                    // grid) must match the full scan.
                    let (v_l, u_l) = sys.epart_list(i, position, species);
                    let (v_f, u_f) = sys.epart(position, Some(i), species);
                    assert!(
                        (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                        "remove {step}: grid {u_l} vs full {u_f}"
                    );
                    assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
                    sys.remove_particle(i);
                }
            }
            // Some displacement moves in between, so the drift budget
            // also triggers rebuilds across the cycle.
            let sys = &mut ens.systems[0];
            let n = sys.npart();
            if n > 1 {
                let i = (rng.random::<f64>() * n as f64) as usize;
                let old = sys.particles[i].position;
                let trial = [
                    (old[0] + 0.1).rem_euclid(bl),
                    old[1],
                    (old[2] + 0.1).rem_euclid(bl),
                ];
                sys.ensure_neighbor_list(0.5);
                let species = sys.particles[i].species;
                let (_, u_l) = sys.epart_list(i, trial, species);
                let (_, u_f) = sys.epart(trial, Some(i), species);
                assert!(
                    (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                    "move {step}: {u_l} vs {u_f}"
                );
                sys.particles[i].position = trial;
                sys.note_accepted_move(i, 0.1 * std::f64::consts::SQRT_2);
            }
        }
        // The insert/remove churn never forced a rebuild per acceptance:
        // rebuilds only from the drift budget.
        assert!(
            ens.systems[0].verlet.rebuilds < 60,
            "{} rebuilds in 600 steps",
            ens.systems[0].verlet.rebuilds
        );
    }

    #[test]
    fn empty_and_single_particle_systems_build_cleanly() {
        // The pure LJ component (rcut 2.5) in a 40 A box: the list is
        // active even for zero and one particles.
        let mut ens = test_ensemble(0, 40.0, 1.0, 1);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid);
        assert_eq!(ens.systems[0].epart_cells([4.0, 4.0, 4.0], 0), (0.0, 0.0));

        let mut ens = test_ensemble(1, 40.0, 1.0, 1);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid);
        assert_eq!(ens.systems[0].verlet.offsets, vec![0, 0]);
        let (v, u) = ens.systems[0].epart_list(0, ens.systems[0].particles[0].position, 0);
        assert_eq!((v, u), (0.0, 0.0));
    }

    #[test]
    #[ignore] // tuning experiment: cargo test --release --lib -- --ignored --nocapture
    fn skin_tuning_experiment() {
        use crate::accept::accept;
        let mut report = String::new();
        for &npart in &[256usize, 1024, 2048] {
            let box_len = liquid_box(npart);
            // The full-scan reference: the same displacement sweep with
            // every epart over all particles (the pre-list code), on
            // the equilibrated configuration.
            let mut ens = argon(npart, box_len);
            let mut av = [0.0; 2];
            for _ in 0..(20 * npart) {
                ens.move_particle(&mut av, 0.5);
            }
            let full = {
                let mut rng = Mt::new(7);
                let t = std::time::Instant::now();
                for _ in 0..(10 * npart) {
                    let i = crate::selectint::selectint(&mut rng, npart);
                    let bl = box_len;
                    let mut trial = ens.systems[0].particles[i].position;
                    for c in &mut trial {
                        *c = (*c + (2.0 * rng.random::<f64>() - 1.0) * 0.5).rem_euclid(bl);
                    }
                    let old = ens.systems[0].particles[i].position;
                    let (_, uo) = ens.systems[0].epart(old, Some(i), 0);
                    let (_, un) = ens.systems[0].epart(trial, Some(i), 0);
                    if accept(&mut rng, (-(un - uo) * 87.3).exp()) {
                        ens.systems[0].particles[i].position = trial;
                    }
                }
                t.elapsed().as_secs_f64() / (10 * npart) as f64
            };
            for &k in &[2.0f64, 3.0, 4.0, 6.0, 9.0] {
                let mut ens = argon(npart, box_len);
                ens.systems[0].verlet.skin_moves = k;
                let mut av = [0.0; 2];
                for _ in 0..(20 * npart) {
                    ens.move_particle(&mut av, 0.5);
                }
                let r0 = ens.systems[0].verlet.rebuilds;
                let t = std::time::Instant::now();
                for _ in 0..(10 * npart) {
                    ens.move_particle(&mut av, 0.5);
                }
                let per = t.elapsed().as_secs_f64() / (10 * npart) as f64;
                let rebuilds = ens.systems[0].verlet.rebuilds - r0;
                let moves = 10 * npart;
                report.push_str(&format!(
                    "{npart:>5} particles  skin {k:>3.0}: {per:>7.2} us/move  {rebuilds:>4} rebuilds/{moves}  ({:.2}x full scan)\n",
                    full / per
                ));
            }
            report.push_str(&format!("{npart:>5} particles  FULL SCAN: {full:.2} us/move\n"));
        }
        println!("\n=== skin tuning, equilibrated (release) ===\n{report}");
    }

    #[test]
    #[ignore] // tuning experiment: cargo test --release --lib -- --ignored --nocapture
    fn list_fraction_tuning_experiment() {
        // The break-even of `MAX_LIST_FRACTION` (feature TODO 5): the
        // fraction of the box inside the list sphere is set by the skin
        // and the box size; the skin sweep below spans it from ~5% up to
        // the small-box cap (half the box, the largest sphere the
        // policy allows). For every geometry the displacement sweep
        // runs once with the list forced on (`max_list_fraction = 1`)
        // and once with it forced off (`0` - the probes fall back to
        // the full scan). The fraction where the two per-move times
        // cross is the optimal constant: below it the gather pays for
        // the rebuilds, above it the full scan wins. The report goes to
        // the maintainer, who updates `MAX_LIST_FRACTION`.
        let mut report = String::new();
        report.push_str(&format!(
            "{:>5} {:>4} {:>8} {:>9} {:>9} {:>7} {:>10}\n",
            "N", "skin", "sphere%", "list on", "list off", "on/off", "rebuilds"
        ));
        for &npart in &[256usize, 1024, 2048] {
            let box_len = liquid_box(npart);
            // One equilibrated configuration per size, restored per
            // candidate: every candidate starts from the same
            // configuration and draws the same random stream.
            let mut base = argon(npart, box_len);
            let mut av = [0.0; 2];
            for _ in 0..(20 * npart) {
                base.move_particle(&mut av, 0.5);
            }
            let positions: Vec<[f64; 3]> =
                base.systems[0].particles.iter().map(|p| p.position).collect();
            for &k in &[0.5f64, 1.0, 2.0, 3.0, 4.0, 6.0, 9.0] {
                // The fraction of the box the list sphere covers under
                // this skin (the quantity the constant compares
                // against).
                let mut scratch = argon(npart, box_len);
                scratch.systems[0].verlet.skin_moves = k;
                let (radius, _) = scratch.systems[0].verlet_policy(0.5);
                let fraction =
                    (4.0 * std::f64::consts::PI / 3.0) * radius.powi(3) / box_len.powi(3);

                let sweep = |list_fraction: f64| -> (f64, u64) {
                    let mut ens = argon(npart, box_len);
                    for (p, &pos) in ens.systems[0].particles.iter_mut().zip(&positions) {
                        p.position = pos;
                    }
                    ens.systems[0].verlet.skin_moves = k;
                    ens.systems[0].verlet.max_list_fraction = list_fraction;
                    let moves = 10 * npart;
                    let mut av = [0.0; 2];
                    let r0 = ens.systems[0].verlet.rebuilds;
                    let t = std::time::Instant::now();
                    for _ in 0..moves {
                        ens.move_particle(&mut av, 0.5);
                    }
                    let per = t.elapsed().as_secs_f64() / moves as f64 * 1e6;
                    (per, ens.systems[0].verlet.rebuilds - r0)
                };
                let (on, rebuilds) = sweep(1.0);
                let (off, _) = sweep(0.0);
                report.push_str(&format!(
                    "{npart:>5} {k:>4.1} {:>6.1}% {on:>8.2} {off:>8.2} {:>6.2}x {rebuilds:>10}\n",
                    fraction * 100.0,
                    on / off
                ));
            }
        }
        println!(
            "\n=== MAX_LIST_FRACTION tuning: displacement sweep, list forced on vs off (release) ===\n{report}"
        );
        println!(
            "The optimal MAX_LIST_FRACTION is the break-even sphere%: the largest\n\
             fraction whose row still has on/off < 1 (the list paying for itself)."
        );
    }

    #[test]
    #[ignore] // tuning experiment: cargo test --release --lib -- --ignored --nocapture
    fn stencil_fraction_tuning_experiment() {
        // The break-even of `MAX_STENCIL_FRACTION` (feature TODO 5): the
        // fraction of the box covered by the `(2*reach+1)^3` cell
        // stencil is set by the skin and the box size; the skin sweep
        // below spans it. For every geometry, with the list on, both
        // stencil-driven paths are timed with the stencil forced on
        // (`max_stencil_fraction = 1`) and forced off (`0` - the
        // rebuild fill goes over all pairs contiguously, the probes
        // fall back to the full scan):
        // - the rebuild (invalidate + ensure, the list fill), and
        // - a batch of insertion probes (`epart_cells`, the Widom and
        //   swap path) at pre-drawn positions.
        // The coverage where the chain stencil stops paying is the
        // optimal constant. The report goes to the maintainer, who
        // updates `MAX_STENCIL_FRACTION`.
        let mut report = String::new();
        report.push_str(&format!(
            "{:>5} {:>4} {:>8} {:>15} {:>15} {:>7} {:>15} {:>15} {:>7}\n",
            "N",
            "skin",
            "cover%",
            "rebuild sten",
            "rebuild contig",
            "st/con",
            "probe sten",
            "probe full",
            "st/full"
        ));
        for &npart in &[1024usize, 2048] {
            let box_len = liquid_box(npart);
            // One equilibrated configuration per size, restored per
            // candidate (as in the list-fraction experiment).
            let mut base = argon(npart, box_len);
            let mut av = [0.0; 2];
            for _ in 0..(20 * npart) {
                base.move_particle(&mut av, 0.5);
            }
            let positions: Vec<[f64; 3]> =
                base.systems[0].particles.iter().map(|p| p.position).collect();
            // The insertion-probe positions: one per particle,
            // pre-drawn (the probes draw no random numbers).
            let mut rng = Mt::new(11);
            let probes: Vec<[f64; 3]> = (0..npart)
                .map(|_| {
                    [
                        rng.random::<f64>() * box_len,
                        rng.random::<f64>() * box_len,
                        rng.random::<f64>() * box_len,
                    ]
                })
                .collect();
            for &k in &[0.5f64, 1.0, 2.0, 3.0, 4.0, 6.0] {
                let mut coverage = 0.0;
                let mut times = [[0.0f64; 2]; 2]; // [rebuild, probe][stencil, contig]
                for (setting, &stencil_on) in [1.0f64, 0.0].iter().enumerate() {
                    let mut ens = argon(npart, box_len);
                    for (p, &pos) in ens.systems[0].particles.iter_mut().zip(&positions) {
                        p.position = pos;
                    }
                    ens.systems[0].verlet.skin_moves = k;
                    // The list stays on in both settings: only the
                    // stencil decisions (the rebuild fill and the
                    // grid probes) change.
                    ens.systems[0].verlet.max_list_fraction = 1.0;
                    ens.systems[0].verlet.max_stencil_fraction = stencil_on;

                    // The rebuild: invalidate + ensure, timed. One
                    // warm-up first (the first build allocates the
                    // reusable buffers).
                    ens.systems[0].invalidate_neighbor_list();
                    ens.systems[0].ensure_neighbor_list(0.5);
                    let t = std::time::Instant::now();
                    for _ in 0..5 {
                        ens.systems[0].invalidate_neighbor_list();
                        ens.systems[0].ensure_neighbor_list(0.5);
                    }
                    times[0][setting] = t.elapsed().as_secs_f64() / 5.0 * 1e3; // ms

                    // The insertion probes over the live grid.
                    let t = std::time::Instant::now();
                    for &p in &probes {
                        ens.systems[0].epart_cells(p, 0);
                    }
                    times[1][setting] = t.elapsed().as_secs_f64() / probes.len() as f64 * 1e6; // us

                    if setting == 0 {
                        // The stencil coverage of this geometry, from
                        // the built grid.
                        let nc = ens.systems[0].verlet.cell_nc;
                        let reach = ens.systems[0].verlet.cell_reach;
                        coverage = ((2 * reach + 1) as f64 / nc as f64).powi(3);
                    }
                }
                report.push_str(&format!(
                    "{npart:>5} {k:>4.1} {:>6.1}% {:>13.2} {:>13.2} {:>6.2}x {:>13.2} {:>13.2} {:>6.2}x\n",
                    coverage * 100.0,
                    times[0][0],
                    times[0][1],
                    times[0][0] / times[0][1],
                    times[1][0],
                    times[1][1],
                    times[1][0] / times[1][1],
                ));
            }
        }
        println!(
            "\n=== MAX_STENCIL_FRACTION tuning: rebuild fill and insertion probes,\n\
             cell stencil forced on vs off (release) ===\n{report}"
        );
        println!(
            "The optimal MAX_STENCIL_FRACTION is the break-even cover%: the largest\n\
             coverage whose row still has st/con < 1 (and st/full < 1 for the probes)."
        );
    }

    #[test]
    fn etot_list_matches_the_full_scan() {
        // The list-accelerated total energy against the exact one, on
        // every tier: a fresh list, a drifted-but-fresh list, the
        // dirty-list/grid tier (an insertion), and the disabled list
        // (the fallback must be the exact scan, bit for bit).
        let mut ens = argon(64, 60.0);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &ens.systems[0];
        let (v_l, u_l) = sys.etot_list(1.0);
        let (v_f, u_f) = sys.etot();
        assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));

        // A drifted-but-fresh list (accepted displacement moves eat the
        // skin budget).
        let mut ens = argon(64, 60.0);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        let mut av = [0.0; 2];
        for _ in 0..1000 {
            ens.move_particle(&mut av, 0.5);
        }
        let sys = &ens.systems[0];
        let (v_l, u_l) = sys.etot_list(1.0);
        let (v_f, u_f) = sys.etot();
        assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));

        // The grid tier: an insertion dirties the list, the live grid
        // serves the total energy.
        let mut ens = argon(64, 60.0);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        ens.systems[0].add_particle(Particle::new(
            "Ar",
            [3.0, 3.0, 3.0],
            ForceField::lennard_jones(119.8, 3.405, 8.5),
            0,
        ));
        assert!(!ens.systems[0].verlet.valid);
        assert!(ens.systems[0].verlet.grid_valid);
        let sys = &ens.systems[0];
        let (v_g, u_g) = sys.etot_list(1.0);
        let (v_f, u_f) = sys.etot();
        assert!((u_g - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_g - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));

        // The disabled list: the exact fallback, bit for bit.
        let mut small = argon(256, 23.4);
        small.systems[0].ensure_neighbor_list(0.5);
        assert!(!small.systems[0].verlet.valid);
        assert_eq!(small.systems[0].etot_list(1.0), small.systems[0].etot());
    }

    #[test]
    fn volume_rescale_walk_stays_exact() {
        // The stress walk of the volume-move bound: step-by-step
        // contractions (as accepted volume moves produce them), each
        // probed through the list at its own scale. Whenever the skin
        // budget covers the rescale the gather must reproduce the
        // exact full scan; whenever it does not, etot_list falls back
        // to it. Either way the energies agree - and the plain probes
        // stay exact throughout (the generalization of the displacement
        // freshness).
        let mut ens = argon(16, 100.0);
        jitter(&mut ens, &mut Mt::new(4), 5.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid);
        let rebuilds0 = ens.systems[0].verlet.rebuilds;
        let df = 0.97;
        for _ in 0..40 {
            let sys = &mut ens.systems[0];
            for p in &mut sys.particles {
                for c in &mut p.position {
                    *c *= df;
                }
            }
            sys.box_.set_length(sys.box_.length() * df);
            // The total energy of the rescaled configuration, list vs
            // exact: the serviceability bound decides which tier
            // runs, the answer must not care.
            let (v_l, u_l) = sys.etot_list(df);
            let (v_e, u_e) = sys.etot();
            assert!((u_l - u_e).abs() < 1e-9 * (1.0 + u_e.abs()));
            assert!((v_l - v_e).abs() < 1e-9 * (1.0 + v_e.abs()));
            // Accept the rescale, then keep the plain probes honest.
            sys.note_volume_accepted(df);
            sys.ensure_neighbor_list(0.5);
            let sys = &ens.systems[0];
            for i in 0..sys.npart() {
                let species = sys.particles[i].species;
                let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
                let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
                assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "probe {i}");
                assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()), "probe {i}");
            }
        }
        // The cumulative contraction spent the skin budget repeatedly:
        // the drift-driven rebuilds fired (the walk contracts from
        // 100 A to ~30 A, staying inside the active-list regime most
        // of the way).
        assert!(
            ens.systems[0].verlet.rebuilds > rebuilds0,
            "{} rebuilds in 40 accepted contractions",
            ens.systems[0].verlet.rebuilds - rebuilds0
        );
    }

    #[test]
    fn a_sweep_through_move_particle_stays_consistent_with_etot() {
        // The wired-in path: displacement sweeps update the incremental
        // energies through the list; a full etot recomputation must
        // agree (this is the e2e `Diff` check, at unit-test speed).
        let mut ens = argon(128, 40.0);
        let (v, e) = ens.systems[0].etot();
        ens.systems[0].vtotal = v;
        ens.systems[0].etotal = e;
        let mut av = [0.0; 2];
        for _ in 0..5000 {
            ens.move_particle(&mut av, 0.5);
        }
        assert!(av[0] > 0.0);
        assert!(ens.systems[0].verlet.valid);
        assert!(ens.systems[0].verlet.rebuilds >= 1);
        let (v, e) = ens.systems[0].etot();
        assert!(
            (e - ens.systems[0].etotal).abs() < 1e-6 * (1.0 + e.abs()),
            "etotal {} vs recomputed {e}",
            ens.systems[0].etotal
        );
        assert!(
            (v - ens.systems[0].vtotal).abs() < 1e-6 * (1.0 + v.abs()),
            "vtotal {} vs recomputed {v}",
            ens.systems[0].vtotal
        );
    }

    // The trajectory test of the whole invalidation workflow against a
    // reference rebuild after every trial move
    // (`a_checked_rebuild_after_every_move_matches_the_maintained_lists`
    // and its helpers).

    /// The maximum displacement per axis of the trajectory legs below
    /// (the policy both the moves and the per-move check derive the
    /// list radius from).
    const CHECK_DELTA: f64 = 0.5;
    /// The maximum volume change of the trajectory volume moves (A^3):
    /// tiny against the 40 A box, so accepted rescales fold into the
    /// skin budget instead of invalidating - exactly the workflow
    /// under test.
    const CHECK_DELTA_V: f64 = 600.0;
    /// The box edge of the trajectory legs. The 8.5 A cut-off with the
    /// default skin puts ~20% of this box in the list sphere, far
    /// under `MAX_LIST_FRACTION`: the list stays active through the
    /// volume moves.
    const CHECK_BOX: f64 = 40.0;

    /// A wall-clock seed (the `System_Clock` seeding of the driver):
    /// the trajectory test mixes fixed, reproducible seeds with fresh
    /// ones per run, so repeated runs keep exploring new trajectories.
    /// Every assertion names its seed, so a find that only a clock-seed
    /// run hits can be replayed deterministically by pinning that
    /// seed.
    fn clock_seed() -> u32 {
        let d = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default();
        (d.as_secs() as u32) ^ d.subsec_nanos()
    }

    /// An argon ensemble like [`argon`], but with per-run seeds and any
    /// number of boxes: `counts[b]` particles on a jittered simple
    /// cubic lattice in box `b`. The trajectory RNG is seeded `seed`,
    /// the jitter draws from its own stream derived from it, so the
    /// whole run - the start box and the trajectory - depends on the
    /// seed alone.
    fn argon_boxes(counts: &[usize], box_len: f64, seed: u32) -> Ensemble {
        let component = Component {
            name: "Ar".to_string(),
            mass: 39.948,
            force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
        };
        let lengths: Vec<f64> = counts.iter().map(|_| box_len).collect();
        let mut ens = Ensemble::new(&lengths, 87.3, seed, &[component.clone()]);
        let mut jitter = Mt::new(seed.rotate_left(13) | 1);
        for (b, &npart) in counts.iter().enumerate() {
            let n = (npart as f64).cbrt().ceil() as usize;
            let step = box_len / n as f64;
            let mut i = 0;
            for ix in 0..n {
                for iy in 0..n {
                    for iz in 0..n {
                        if i < npart {
                            let mut position = [
                                (ix as f64 + 0.5) * step,
                                (iy as f64 + 0.5) * step,
                                (iz as f64 + 0.5) * step,
                            ];
                            for c in &mut position {
                                *c = (*c + (jitter.random::<f64>() - 0.5) * 2.0)
                                    .rem_euclid(box_len);
                            }
                            ens.systems[b].add_particle(Particle::new(
                                "Ar",
                                position,
                                component.force_field,
                                0,
                            ));
                            i += 1;
                        }
                    }
                }
            }
        }
        ens
    }

    /// The pre-move state of one system: what the event classification
    /// of the move that follows compares against.
    struct Before {
        npart: usize,
        bl: f64,
        valid: bool,
        scale: f64,
        rebuilds: u64,
    }

    fn before_of(sys: &System) -> Before {
        Before {
            npart: sys.npart(),
            bl: sys.box_.length(),
            valid: sys.verlet.valid,
            scale: sys.verlet.volume_scale_since_rebuild,
            rebuilds: sys.verlet.rebuilds,
        }
    }

    /// What one trajectory leg exercised: the per-move check counts its
    /// tiers, so the test can assert the coverage it promised - a leg
    /// that silently degrades to no rebuilds or no dirty windows fails
    /// instead of testing nothing.
    #[derive(Default)]
    struct Trajectory {
        servable_checks: usize,
        dirty_checks: usize,
        rebuilds: u64,
        folds: usize,
    }

    /// The implemented invalidation workflow, asserted from the state
    /// change one move produced in one system:
    /// - an accepted swap dirties the index-based list (the packed
    ///   particle array reordered under it) and leaves the grid live;
    /// - a drift-triggered rebuild leaves a valid list with zeroed
    ///   drift counters and a reset volume budget;
    /// - an accepted volume move never invalidates: the rescale folds
    ///   into the drift budget (the net scale times the counters).
    fn check_workflow_event(
        sys: &System,
        was: &Before,
        stats: &mut Trajectory,
        seed: u32,
        step: usize,
    ) {
        let v = &sys.verlet;
        assert!(
            v.grid_valid,
            "seed {seed}, step {step}: only init invalidates the grid wholesale"
        );
        let swapped = sys.npart() != was.npart;
        let rescaled = (sys.box_.length() - was.bl).abs() > 1e-12;
        let rebuilt = v.rebuilds != was.rebuilds;
        if swapped {
            // (A swap whose ensure rebuilt first and then accepted
            // counts here too: the acceptance re-dirtied the fresh
            // list.)
            assert!(
                !v.valid,
                "seed {seed}, step {step}: an accepted swap must dirty the list"
            );
        } else if rebuilt {
            assert!(
                v.valid,
                "seed {seed}, step {step}: a rebuild must leave a valid list"
            );
            // The rebuild ran at the move's own ensure, before the
            // probe: at most one accepted displacement's drift
            // (sqrt(3)*delta) can have accumulated since.
            assert!(
                v.displacement_max <= SQRT_3 * CHECK_DELTA + 1e-12,
                "seed {seed}, step {step}: {} since the in-move rebuild",
                v.displacement_max
            );
            assert_eq!(
                v.volume_scale_since_rebuild, 1.0,
                "seed {seed}, step {step}"
            );
            stats.rebuilds += 1;
        }
        if rescaled {
            assert_eq!(
                v.valid, was.valid,
                "seed {seed}, step {step}: a rescale folds into the budget, it never invalidates"
            );
            let df = sys.box_.length() / was.bl;
            assert!(
                (v.volume_scale_since_rebuild - was.scale * df).abs() < 1e-12,
                "seed {seed}, step {step}: the fold must scale the budget by {df}"
            );
            stats.folds += 1;
        }
    }

    /// The per-move "checking rebuild": a reference neighbor list
    /// rebuilt from scratch after every trial move - the brute-force
    /// pairs, the same reference the
    /// `rebuild_matches_the_bruteforce_neighbors` test validates the
    /// production rebuild against, and so the stronger, independent
    /// checker - compared against what the system actually maintains.
    ///
    /// While the list is servable (the freshness bound `epart_list`
    /// debug-asserts), the two must agree on every pair a full-size
    /// trial probe can reach: the maintained entries within
    /// `radius - 2*threshold` are exactly the checked pairs within it.
    /// (The raw arrays deliberately differ beyond that - the skin is
    /// the amortization: extra entries the probe filters by its
    /// cut-offs, a rebuild only when the budget is spent.) While the
    /// list is dirty - an accepted swap reordered the particle array -
    /// the live cell grid serves instead: its chains must hold every
    /// particle exactly once, and its probes must match the full
    /// scan. A valid-but-spent list (the acceptance just ate the last
    /// of the budget; the next move's ensure rebuilds before any
    /// probe) is the production contract, left alone here.
    fn check_against_a_fresh_rebuild(
        sys: &System,
        stats: &mut Trajectory,
        rng: &mut Mt,
        seed: u32,
        step: usize,
    ) {
        let v = &sys.verlet;
        // This geometry keeps the list sphere far under
        // MAX_LIST_FRACTION: the disabled tier must never engage.
        assert!(
            v.grid_valid,
            "seed {seed}, step {step}: the list must stay active in this geometry"
        );
        let servable = v.valid
            && v.volume_scale_since_rebuild * v.radius - 2.0 * v.displacement_max
                >= v.radius - 2.0 * v.threshold;
        if servable {
            // Every pair a trial probe at a full displacement can
            // reach, against the maintained list.
            let reach = v.radius - 2.0 * v.threshold;
            let bl = sys.box_.length();
            for i in 0..sys.npart() {
                let pi = sys.particles[i].position;
                let mut served: Vec<u32> = v
                    .neighbors_of(i)
                    .iter()
                    .filter(|&&k| {
                        image_distance2(pi, sys.particles[k as usize].position, bl)
                            < reach * reach
                    })
                    .copied()
                    .collect();
                served.sort_unstable();
                assert_eq!(
                    served,
                    brute_neighbors(sys, i, reach),
                    "seed {seed}, step {step}, particle {i}: the list must serve \
                     exactly the pairs of the checked rebuild"
                );
            }
            stats.servable_checks += 1;
        } else if !v.valid {
            // The dirty tier: the grid serves. Every particle sits in
            // exactly one cell ...
            let n = sys.npart();
            assert_eq!(v.cell_next.len(), n, "seed {seed}, step {step}");
            let mut seen = vec![false; n];
            for c in 0..v.cell_head.len() {
                let mut k = v.cell_head[c];
                while k >= 0 {
                    let ku = k as usize;
                    assert!(
                        !seen[ku],
                        "seed {seed}, step {step}: particle {ku} in two cells"
                    );
                    seen[ku] = true;
                    k = v.cell_next[ku];
                }
            }
            assert!(
                seen.iter().all(|&s| s),
                "seed {seed}, step {step}: a particle left the grid"
            );
            // ... and its probes match the full scan (a sample per
            // move; the whole-box pair check runs in the servable
            // windows, which the swap acceptances keep short).
            for _ in 0..8 {
                if n == 0 {
                    break;
                }
                let i = (rng.random::<f64>() * n as f64) as usize % n;
                let species = sys.particles[i].species;
                let position = sys.particles[i].position;
                let (vr, ur) = sys.epart_list(i, position, species); // dirty: the grid path
                let (vf, uf) = sys.epart(position, Some(i), species);
                assert!(
                    (ur - uf).abs() < 1e-9 * (1.0 + uf.abs()),
                    "seed {seed}, step {step}, probe {i}: grid {ur} vs full {uf}"
                );
                assert!(
                    (vr - vf).abs() < 1e-9 * (1.0 + vf.abs()),
                    "seed {seed}, step {step}, probe {i}: grid {vr} vs full {vf}"
                );
            }
            stats.dirty_checks += 1;
        }
    }

    /// The single-box leg: displacement and NpT volume moves - no
    /// insertions or removals, so the list stays valid and the
    /// per-move pair check runs on almost every step. 1200 steps
    /// (600 displacements, 600 volume moves), 32 particles.
    fn npt_trajectory(seed: u32) -> Trajectory {
        let mut ens = argon_boxes(&[32], CHECK_BOX, seed);
        ens.max_displacement = CHECK_DELTA;
        // The list building against the existing (jittered) box.
        for sys in &mut ens.systems {
            sys.ensure_neighbor_list(CHECK_DELTA);
            assert!(sys.verlet.valid, "seed {seed}: the list must be active");
        }
        let press = crate::units::pressure_pa_to_kelvin_per_a3(1.0e5);
        let mut av_move = [0.0; 2];
        let mut av_vol = [0.0; 2];
        let mut stats = Trajectory::default();
        let mut probe_rng = Mt::new(seed.rotate_left(7) | 1);
        let npart = ens.npart();
        for step in 0..1200 {
            let was: Vec<Before> = ens.systems.iter().map(before_of).collect();
            if step % 2 == 0 {
                ens.move_particle(&mut av_move, CHECK_DELTA);
            } else {
                ens.volume_npt(&mut av_vol, CHECK_DELTA_V, press);
            }
            assert_eq!(ens.npart(), npart, "seed {seed}, step {step}");
            for (b, sys) in ens.systems.iter().enumerate() {
                check_workflow_event(sys, &was[b], &mut stats, seed, step);
                check_against_a_fresh_rebuild(sys, &mut stats, &mut probe_rng, seed, step);
            }
        }
        // Every move option of the leg engaged.
        assert_eq!(av_move[1], 600.0, "seed {seed}");
        assert!(av_move[0] > 0.0, "seed {seed}: no displacement accepted");
        assert_eq!(av_vol[1], 600.0, "seed {seed}");
        assert!(av_vol[0] > 0.0, "seed {seed}: no volume move accepted");
        stats
    }

    /// The Gibbs leg: displacement, particle-swap and volume moves -
    /// all the active move options - on a two-box ensemble, so the
    /// swap acceptances dirty the list and the grid tier serves until
    /// the drift budget triggers the next rebuild. 1500 steps (900
    /// displacements, 300 swaps, 300 volume moves), 24 + 24 particles.
    fn gibbs_trajectory(seed: u32) -> Trajectory {
        let mut ens = argon_boxes(&[24, 24], CHECK_BOX, seed);
        ens.max_displacement = CHECK_DELTA;
        // The list building against the existing (jittered) boxes.
        for sys in &mut ens.systems {
            sys.ensure_neighbor_list(CHECK_DELTA);
            assert!(sys.verlet.valid, "seed {seed}: the list must be active");
        }
        let mut av_move = [0.0; 2];
        let mut av_swap = [0.0; 2];
        let mut av_vol = [0.0; 2];
        let mut stats = Trajectory::default();
        let mut probe_rng = Mt::new(seed.rotate_left(11) | 1);
        let npart = ens.npart();
        for step in 0..1500 {
            let was: Vec<Before> = ens.systems.iter().map(before_of).collect();
            match step % 5 {
                0..=2 => ens.move_particle(&mut av_move, CHECK_DELTA),
                3 => ens.swap_gibbs(&mut av_swap),
                _ => ens.volume_gibbs(&mut av_vol, CHECK_DELTA_V),
            }
            assert_eq!(
                ens.npart(), npart,
                "seed {seed}, step {step}: swaps conserve particles"
            );
            for (b, sys) in ens.systems.iter().enumerate() {
                check_workflow_event(sys, &was[b], &mut stats, seed, step);
                check_against_a_fresh_rebuild(sys, &mut stats, &mut probe_rng, seed, step);
            }
        }
        // Every move option of the leg engaged. (An empty donor box
        // returns before the Metropolis test, so the swap attempts are
        // a floor, not an exact count.)
        assert_eq!(av_move[1], 900.0, "seed {seed}");
        assert!(av_move[0] > 0.0, "seed {seed}: no displacement accepted");
        assert!(av_swap[1] >= 250.0, "seed {seed}: the swaps barely ran");
        assert!(
            av_swap[0] > 0.0,
            "seed {seed}: no swap accepted - the dirty tier never engaged"
        );
        assert_eq!(av_vol[1], 300.0, "seed {seed}");
        assert!(
            av_vol[0] > 0.0,
            "seed {seed}: no volume move accepted - the fold never engaged"
        );
        stats
    }

    #[test]
    fn a_checked_rebuild_after_every_move_matches_the_maintained_lists() {
        // Deterministic seeds first (a failure names its seed and can
        // be replayed exactly), then fresh wall-clock seeds: every run
        // explores new trajectories on top of the fixed coverage.
        let clock = clock_seed();
        let seeds = [3u32, 17, 987654321, clock, clock.rotate_left(16)];
        for &seed in &seeds {
            // The single-box leg: the list stays valid, so the
            // per-move pair check is dense.
            let npt = npt_trajectory(seed);
            assert!(
                npt.servable_checks > 900,
                "seed {seed}: the pair check ran on {} of 1200 steps",
                npt.servable_checks
            );
            assert!(
                npt.rebuilds >= 1,
                "seed {seed}: no drift-triggered rebuild in 600 displacement moves"
            );
            assert!(npt.folds > 0, "seed {seed}: no accepted volume move");
            assert_eq!(
                npt.dirty_checks, 0,
                "seed {seed}: no swaps here, the list must never go dirty"
            );

            // The Gibbs leg: all move options, the dirty tier and the
            // drift-triggered rebuilds alternating.
            let gibbs = gibbs_trajectory(seed);
            assert!(
                gibbs.servable_checks > 0,
                "seed {seed}: the pair check never ran on a servable list"
            );
            assert!(
                gibbs.dirty_checks > 0,
                "seed {seed}: no dirty window - the swap workflow never engaged"
            );
            assert!(gibbs.rebuilds >= 1, "seed {seed}: no rebuild");
            assert!(gibbs.folds > 0, "seed {seed}: no fold");

            println!(
                "seed {seed:>10}: npt {} servable / {} rebuilds / {} folds; \
                 gibbs {} servable / {} dirty / {} rebuilds / {} folds",
                npt.servable_checks,
                npt.rebuilds,
                npt.folds,
                gibbs.servable_checks,
                gibbs.dirty_checks,
                gibbs.rebuilds,
                gibbs.folds
            );
        }
    }
}
