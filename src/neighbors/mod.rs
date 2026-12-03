//! The neighbor structures and every walk over particle pairs.
//!
//! Each [`System`] keeps a [`VerletList`] of all pairs within the list
//! radius `rcut + 2 * threshold + sqrt(3) * delta` (`delta` the maximum
//! displacement per axis), stored in CSR layout, plus the cell grid it
//! is built from: doubly linked per-cell chains, cells of about half the
//! list radius per axis, a stencil of `2 * reach + 1` cells per axis
//! around a position. Kick systems
//! keep a second list with the coordination switch as cut-off
//! (`System::verlet_coord`). Both are derived state; the positions stay
//! the single source of truth.
//!
//! - **Freshness.** A list is fresh while its skin budget
//!   `s * radius - 2 * displacement_max` (`s` the net linear scale of
//!   the accepted volume moves since the rebuild) is at least
//!   `radius - 2 * threshold`. [`System::ensure_neighbor_list`] rebuilds
//!   when the budget is spent or the grid is dirty.
//! - **Events.** An accepted translation raises the largest drift to the
//!   particle's net displacement from its reference position: its
//!   position at the rebuild, or at its insertion or relocation since.
//!   A time step (molecular dynamics or the hybrid move) and a rejected
//!   hybrid move set the largest drift at once, to the largest net
//!   displacement of all particles from their references. An
//!   accepted volume move scales the budget by its linear scale and keeps
//!   list and grid; an insertion, removal or relocation (a regrow)
//!   dirties the index-based list and updates the grid in O(1).
//! - **Layout.** Monte Carlo keeps full lists: each particle lists all
//!   its neighbors, every pair twice. Molecular dynamics keeps half
//!   lists, every pair once, with the radius `rcut + skin` and a rebuild
//!   once a particle is half the skin away (`VerletList::md_policy`). A half
//!   list is built from a half stencil, as LAMMPS `half/bin/newton`: the
//!   own cell above `i` and the forward half of the other cells, so the
//!   rebuild visits every pair once and their cells decide which of the
//!   two lists holds it. A probe never walks a half list.
//! - **Self-off.** A list whose sphere covers more than
//!   [`MAX_LIST_FRACTION`] of the box, or whose radius passes half the
//!   shortest edge, is not built (the walks fall back to the full
//!   scan); a grid stencil covering more than
//!   [`MAX_STENCIL_FRACTION`] of the box is not walked.
//!
//! `walk.rs` holds the walks: one probe (`walk_probe!`, the neighbors of
//! one position) and all pairs (`walk_pairs!`), each at one of three
//! [`WalkLevel`]s - the list, the grid stencil or the full scan - picked
//! by [`WalkMode::Auto`] or forced to the full scan by
//! [`WalkMode::FullScan`]. The energies, the coordination counts and the
//! radial histograms are kernels handed to these walks.
//! `maintenance.rs` builds and updates the structures.

use crate::system::Fixed;
#[cfg(doc)]
use crate::system::System;

mod maintenance;
#[cfg(test)]
mod tests;
mod walk;

pub(crate) use maintenance::Lattice;
pub use walk::{ListKind, WalkLevel, WalkMode};
pub(crate) use walk::{
    for_each_half_stencil_particle, for_each_stencil_particle, walk_pairs, walk_probe, wrap_cell,
};

/// `sqrt(3)`: the norm of a trial displacement with per-axis maximum
/// `delta` (all three axes at the extreme).
pub(crate) const SQRT_3: f64 = 1.732_050_807_568_877_2;

/// The largest fraction of the box volume the list sphere may cover;
/// beyond it the list is not built. The sphere covers at most `pi / 6`
/// (radius half the shortest edge); a cubic box near that cap squeezes
/// the rebuild threshold of the translations, and the full scan wins.
pub const MAX_LIST_FRACTION: f64 = 0.51;

/// The largest fraction of the box volume the grid stencil may cover;
/// beyond it the contiguous full scan is faster than the chain walk.
/// The stencil spans 5 cells per axis, so a cubic box covers `(5 /
/// nc)^3`: 36.4% at 7 cells per axis, 57.9% at 6.
pub const MAX_STENCIL_FRACTION: f64 = 0.5;

/// The list skin in Angstrom of a molecular dynamics run: the list
/// radius is the cut-off plus the skin (see [`VerletList::md_policy`]).
pub const MD_SKIN: f64 = 2.0;

/// The rebuild threshold in full-size trial displacements
/// (`sqrt(3) * delta` each).
pub const SKIN_MOVES: f64 = 3.0;

/// The Verlet neighbor list and cell grid of one system (see the module
/// docs).
#[derive(Debug, Clone)]
pub struct VerletList {
    /// The neighbors of particle `i` are
    /// `neighbors[offsets[i]..offsets[i + 1]]`, in cell-sorted order.
    pub(crate) neighbors: Vec<u32>,
    pub(crate) offsets: Vec<u32>,
    /// The largest drift since the rebuild: the largest net displacement
    /// of a particle from its reference position (see
    /// `rebuild_positions`) at an accepted move, never lowered between
    /// rebuilds; a time step and a rejected hybrid move set it to the
    /// largest net displacement of the current positions.
    pub(crate) displacement_max: f64,
    /// The net linear scale of the accepted volume moves since the
    /// rebuild.
    pub(crate) volume_scale_since_rebuild: f64,
    /// Whether the list is filled and matches the particle array (an
    /// insertion, removal or relocation clears it, as does a grid-only
    /// rebuild under the `Grid` cap).
    pub valid: bool,
    /// Whether the cell grid matches the particle array.
    pub grid_valid: bool,
    /// Whether the list holds every pair once, in the list of one of the
    /// two (the half stencil picks it by their cells, see
    /// `VerletList::rebuild`; a molecular dynamics run: all its walks are
    /// pair walks). A probe never walks a half list.
    pub(crate) half: bool,
    /// The radius and threshold the list was built with.
    pub(crate) radius: f64,
    pub(crate) threshold: f64,
    /// The number of rebuilds.
    pub rebuilds: usize,
    /// Cells per axis and the stencil reach in cells per axis (0: no
    /// grid).
    pub(crate) cell_nc: [usize; 3],
    pub(crate) cell_reach: [usize; 3],
    /// The first particle of each cell chain, the next and previous
    /// particle of each chain node (`-1`: none), the cell of each
    /// particle.
    pub(crate) cell_head: Vec<i32>,
    pub(crate) cell_next: Vec<i32>,
    pub(crate) cell_prev: Vec<i32>,
    pub(crate) particle_cell: Vec<u32>,
    /// The reference position of every particle as a lattice point: its
    /// position at the rebuild, or at its insertion or relocation since.
    /// A volume move keeps the lattice points, so the drifts measure
    /// from it at the current spacing.
    rebuild_positions: Vec<[Fixed; 3]>,
}

impl Default for VerletList {
    fn default() -> VerletList {
        VerletList {
            neighbors: Vec::new(),
            offsets: Vec::new(),
            displacement_max: 0.0,
            volume_scale_since_rebuild: 1.0,
            valid: false,
            grid_valid: false,
            half: false,
            radius: 0.0,
            threshold: 0.0,
            rebuilds: 0,
            cell_nc: [0; 3],
            cell_reach: [0; 3],
            cell_head: Vec::new(),
            cell_next: Vec::new(),
            cell_prev: Vec::new(),
            particle_cell: Vec::new(),
            rebuild_positions: Vec::new(),
        }
    }
}

impl VerletList {
    /// The distance beyond which no pair missing from the list can be,
    /// at the current geometry.
    pub(crate) fn skin_budget(&self) -> f64 {
        self.volume_scale_since_rebuild * self.radius - 2.0 * self.displacement_max
    }

    /// Whether every trial probe of up to the built-for displacement
    /// still finds all its pairs.
    pub(crate) fn is_fresh(&self) -> bool {
        self.skin_budget() >= self.radius - 2.0 * self.threshold
    }

    /// Whether the last rebuild filled the list: a filled list has an
    /// offset per particle plus one, a grid-only rebuild (the `Grid`
    /// cap) none.
    pub(crate) fn filled(&self) -> bool {
        !self.offsets.is_empty()
    }

    /// Whether every pair within `cutoff` of the configuration rescaled
    /// by `scale` is a candidate.
    pub(crate) fn covers(&self, scale: f64, cutoff: f64) -> bool {
        self.radius > 0.0 && scale * self.skin_budget() >= cutoff
    }

    /// Whether the stencil is fine enough not to wrap the box and small
    /// enough to beat the full scan.
    fn stencil_pays(&self) -> bool {
        let mut fraction = 1.0;
        for (&nc, &reach) in self.cell_nc.iter().zip(&self.cell_reach) {
            let stencil = 2 * reach + 1;
            if reach == 0 || nc < stencil {
                return false;
            }
            fraction *= stencil as f64 / nc as f64;
        }
        fraction < MAX_STENCIL_FRACTION
    }

    /// Whether the grid serves probes: live and worth its stencil.
    pub fn grid_usable(&self) -> bool {
        self.grid_valid && self.stencil_pays()
    }

    /// The cell coordinates of the lattice point `q`: the high bits of
    /// `q nc` (exact, always in `[0, nc)`, no branch).
    #[inline]
    pub(crate) fn cell_coords(&self, q: [Fixed; 3]) -> [isize; 3] {
        std::array::from_fn(|k| ((q[k] as u128 * self.cell_nc[k] as u128) >> Fixed::BITS) as isize)
    }

    /// The flat index of the cell `[x, y, z]`.
    #[inline]
    pub(crate) fn flat_cell(&self, [x, y, z]: [isize; 3]) -> usize {
        let [_, ny, nz] = self.cell_nc.map(|n| n as isize);
        ((x * ny + y) * nz + z) as usize
    }

    /// The flat cell index of the lattice point `q`.
    #[inline]
    pub(crate) fn cell_index(&self, q: [Fixed; 3]) -> usize {
        self.flat_cell(self.cell_coords(q))
    }

    /// The neighbors of particle `index`.
    pub fn neighbors_of(&self, index: usize) -> &[u32] {
        &self.neighbors[self.offsets[index] as usize..self.offsets[index + 1] as usize]
    }
}
