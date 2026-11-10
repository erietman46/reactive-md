//! Building and updating the neighbor lists: the skin policy, the lazy
//! rebuild of list and grid, and the bookkeeping of accepted moves,
//! insertions and removals (see the module docs of `crate::neighbors`).

use super::{
    MAX_LIST_FRACTION, SKIN_MOVES, SQRT_3, VerletList, WalkLevel, for_each_half_stencil_particle,
    for_each_stencil_particle,
};
use crate::system::{Fixed, ParticleStore, System, fixed_distance2, min_edge};

/// The positions of a box as the lists see them: the lattice points of
/// the store, their spacing and the box edges.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Lattice<'a> {
    pub(crate) points: &'a [[Fixed; 3]],
    pub(crate) spacing: [f64; 3],
    pub(crate) bl: [f64; 3],
}

impl<'a> Lattice<'a> {
    /// The lattice of the particles `particles` in a box of edges `bl`.
    fn of(particles: &'a ParticleStore, bl: [f64; 3]) -> Lattice<'a> {
        Lattice {
            points: particles.fixed_positions(),
            spacing: particles.spacing(),
            bl,
        }
    }
}

impl System {
    /// The pair-list policy `(radius, threshold)`: the skin policy of a
    /// molecular dynamics run ([`System::md_skin`]), else the one for
    /// trial displacements of at most `delta` per axis with the skin of
    /// the input as a lower bound ([`System::neighbor_skin`]).
    pub fn verlet_policy(&self, delta: f64) -> (f64, f64) {
        self.list_policy(self.max_cutoff(), delta)
    }

    /// The policy of a list with cut-off `rcut` (see
    /// [`System::verlet_policy`]).
    fn list_policy(&self, rcut: f64, delta: f64) -> (f64, f64) {
        let bl = self.box_.length();
        match self.md_skin {
            Some(skin) => VerletList::md_policy(rcut, bl, skin),
            None => VerletList::policy(rcut, bl, delta, self.neighbor_skin),
        }
    }

    /// The per-axis displacement the lists of this box are built for:
    /// the larger of the translation step (when translations run) and
    /// the largest hybrid time step drift seen ([`System::hybrid_drift`]).
    /// The translations and the hybrid moves of a box share this one
    /// list radius, so switching between them does not force a rebuild;
    /// a molecular dynamics run uses its skin instead.
    pub fn list_delta(&self) -> f64 {
        let translation = if self.translation.weight > 0.0 {
            self.translation.max_step
        } else {
            0.0
        };
        translation.max(self.hybrid_drift)
    }

    /// Ensure fresh lists for trial displacements of at most `delta` per
    /// axis (a molecular dynamics run: for its skin): the pair list and,
    /// for a Kick potential, the coordination list. A no-op under the
    /// `FullScan` cap; under the `Grid` cap only the grids are built, and
    /// so for a Monte Carlo list whose threshold the half-box cap pressed
    /// below one full-size move (`sqrt(3) delta`, a box barely twice
    /// the cut-off across): almost every accepted move would rebuild it,
    /// about a hundred times the cost of the grid walk.
    pub fn ensure_neighbor_list(&mut self, delta: f64) {
        if self.max_walk_level == WalkLevel::FullScan {
            return;
        }
        // Molecular dynamics walks only pairs: half lists.
        let half = self.md_skin.is_some();
        let fill = |(_, threshold): (f64, f64)| {
            self.max_walk_level == WalkLevel::List && (half || threshold >= SQRT_3 * delta)
        };
        let policy = self.verlet_policy(delta);
        let fill_pairs = fill(policy);
        let coordination = self
            .coordination
            .map(|pen| self.list_policy(pen.switch_cutoff, delta))
            .map(|policy| (policy, fill(policy)));
        let lattice = Lattice::of(&self.particles, self.box_.length());
        self.verlet.ensure(lattice, policy, half, fill_pairs);
        if let Some((policy, fill)) = coordination {
            self.verlet_coord.ensure(lattice, policy, half, fill);
        }
    }

    /// Apply `f` to every list this system keeps.
    fn for_each_list(&mut self, mut f: impl FnMut(&mut VerletList, Lattice<'_>)) {
        let lattice = Lattice::of(&self.particles, self.box_.length());
        f(&mut self.verlet, lattice);
        if self.coordination.is_some() {
            f(&mut self.verlet_coord, lattice);
        }
    }

    /// Mark the lists and grids for a rebuild (a new configuration).
    pub fn invalidate_neighbor_list(&mut self) {
        self.for_each_list(|v, _| v.invalidate());
    }

    /// Set the largest drift to the largest net displacement since the
    /// rebuild (a time step, or the positions a rejected hybrid move put
    /// back; see `VerletList::note_net_drift`).
    pub fn note_net_drift(&mut self) {
        self.for_each_list(VerletList::note_net_drift);
    }

    /// Record the accepted move of particle `index`, after its position
    /// changed: its net displacement raises the largest drift (see
    /// `VerletList::note_accepted_move`).
    pub fn note_accepted_move(&mut self, index: usize) {
        self.for_each_list(|v, lattice| v.note_accepted_move(index, lattice));
    }

    /// Fold the accepted relocation of particle `index` (a regrow: its
    /// new position already set) into the lists.
    pub fn note_relocated(&mut self, index: usize) {
        self.for_each_list(|v, lattice| v.note_relocated(index, lattice));
    }

    /// Record an accepted volume move of linear scale `scale`.
    pub fn note_volume_accepted(&mut self, scale: f64) {
        self.for_each_list(|v, _| v.note_volume_accepted(scale));
    }

    /// Fold the just-appended last particle into the lists.
    pub(crate) fn note_inserted(&mut self) {
        self.for_each_list(VerletList::note_inserted);
    }

    /// Fold the removal of particle `index` (the last particle moved
    /// into its slot) into the lists.
    pub(crate) fn note_removed(&mut self, index: usize) {
        self.for_each_list(|v, _| v.note_removed(index));
    }
}

impl VerletList {
    /// The policy `(radius, threshold)` for a cut-off `rcut` in a box of
    /// edges `bl` and trial displacements of at most `delta` per axis:
    /// the threshold is [`SKIN_MOVES`] full-size moves, or more when the
    /// skin `skin` (the radius minus the cut-off) asks for a larger
    /// radius, capped so the radius `rcut + 2 * threshold + sqrt(3) *
    /// delta` stays within half the shortest edge. When `rcut + sqrt(3)
    /// * delta` alone passes it (threshold 0), the radius passes too and
    /// [`VerletList::ensure`] leaves the list off.
    pub fn policy(rcut: f64, bl: [f64; 3], delta: f64, skin: Option<f64>) -> (f64, f64) {
        let tmax = SQRT_3 * delta;
        let shortest = min_edge(bl);
        let cap = ((0.5 * shortest - rcut - tmax) / 2.0).max(0.0);
        let moves = SKIN_MOVES * tmax;
        let wanted = skin.map_or(moves, |s| moves.max(0.5 * (s - tmax)));
        let threshold = wanted.min(cap);
        (rcut + 2.0 * threshold + tmax, threshold)
    }

    /// The policy `(radius, threshold)` for a cut-off `rcut` in a box of
    /// edges `bl` in a molecular dynamics run with the list skin `skin`:
    /// the radius `rcut + skin`, a rebuild once a particle is `skin / 2`
    /// away from its position at the rebuild (its net displacement, see
    /// `VerletList::note_net_drift`). The skin is capped so the radius
    /// stays within half the shortest edge.
    pub fn md_policy(rcut: f64, bl: [f64; 3], skin: f64) -> (f64, f64) {
        let shortest = min_edge(bl);
        let skin = skin.min(0.5 * shortest - rcut).max(0.0);
        (rcut + skin, 0.5 * skin)
    }

    /// Rebuild for the policy `(radius, threshold)` and the layout
    /// (`half`: every pair once; `fill`: the list too, else only the
    /// grid) when the grid is dirty, the skin budget spent, the radius
    /// or layout changed or the list is wanted but was not filled; leave
    /// list and grid off when the list sphere covers more than
    /// [`MAX_LIST_FRACTION`] of the box, or its radius passes half the
    /// shortest edge (a slab box: no threshold fits, a list would
    /// rebuild after every accepted move, and the stencil does not pay).
    /// A dirty list alone does not rebuild: the grid serves until the
    /// budget is spent.
    pub(crate) fn ensure(
        &mut self,
        lattice: Lattice<'_>,
        policy: (f64, f64),
        half: bool,
        fill: bool,
    ) {
        let (radius, threshold) = policy;
        let volume: f64 = lattice.bl.iter().product();
        let fraction = (4.0 * std::f64::consts::PI / 3.0) * radius.powi(3) / volume;
        // The tolerance keeps a radius capped at exactly half the edge.
        let past_half = radius > 0.5 * min_edge(lattice.bl) * (1.0 + 1e-12);
        if fraction > MAX_LIST_FRACTION || past_half {
            self.invalidate();
            return;
        }
        let other_layout =
            (self.radius - radius).abs() > 1e-12 || self.half != half || (fill && !self.filled());
        // The radius can stay while the threshold moves (an input skin
        // or the half-box cap absorbs the trial step): the freshness
        // test takes the threshold of the current step.
        self.threshold = threshold;
        if !self.grid_valid || !self.is_fresh() || other_layout {
            self.half = half;
            self.rebuild(lattice, radius, threshold, fill);
        }
    }

    /// Mark list and grid for a rebuild.
    pub fn invalidate(&mut self) {
        self.valid = false;
        self.grid_valid = false;
    }

    /// Raise the largest drift to the minimum-image net displacement of
    /// particle `index` from its reference position (at the current
    /// spacing: a volume move keeps the lattice points).
    pub(crate) fn note_accepted_move(&mut self, index: usize, lattice: Lattice<'_>) {
        if let Some(&reference) = self.rebuild_positions.get(index) {
            let d = fixed_distance2(lattice.points[index], reference, lattice.spacing).sqrt();
            self.displacement_max = self.displacement_max.max(d);
        }
    }

    /// Set the largest drift to the largest minimum-image net
    /// displacement of any particle from its reference position (its
    /// position at the rebuild, or at its insertion or relocation since;
    /// at the current spacing, as a volume move keeps the lattice
    /// points). Every particle is measured, also once the list is stale:
    /// a rejected hybrid move does not rebuild, and the pair walks after
    /// it (`VerletList::covers`) trust the largest drift.
    pub(crate) fn note_net_drift(&mut self, lattice: Lattice<'_>) {
        if !self.grid_valid {
            return;
        }
        debug_assert_eq!(self.rebuild_positions.len(), lattice.points.len());
        // Squared distances; one square root of the maximum (monotone).
        let max2 = lattice
            .points
            .iter()
            .zip(&self.rebuild_positions)
            .map(|(&q, &r)| fixed_distance2(q, r, lattice.spacing))
            .fold(0.0_f64, f64::max);
        self.displacement_max = max2.sqrt();
    }

    /// Scale the skin budget by `scale`: the net scale and the largest
    /// drift (the net displacements scale with the positions). List and grid stay valid: pair distances scale
    /// with the box and the cell assignment is unchanged.
    pub fn note_volume_accepted(&mut self, scale: f64) {
        self.volume_scale_since_rebuild *= scale;
        self.displacement_max *= scale;
    }

    /// Rebuild the grid and, with `fill`, the list for `(radius,
    /// threshold)`. The buffers are reused: after the first rebuilds this
    /// allocates nothing.
    fn rebuild(&mut self, lattice: Lattice<'_>, radius: f64, threshold: f64, fill: bool) {
        let (n, bl) = (lattice.points.len(), lattice.bl);
        self.valid = fill;
        self.grid_valid = true;
        self.radius = radius;
        self.threshold = threshold;
        self.displacement_max = 0.0;
        self.volume_scale_since_rebuild = 1.0;
        self.rebuilds += 1;

        // Cells of half the radius (at most one per particle per axis);
        // the stencil reach covers the list sphere.
        let nc = bl.map(|l| {
            if n == 0 || radius <= 0.0 {
                1
            } else {
                ((l / (0.5 * radius)).floor() as usize).clamp(1, n)
            }
        });
        self.cell_nc = nc;
        self.cell_reach = std::array::from_fn(|k| {
            if radius > 0.0 {
                (radius / (bl[k] / nc[k] as f64)).ceil() as usize
            } else {
                1
            }
        });
        self.cell_head.clear();
        self.cell_head.resize(nc.iter().product(), -1);
        self.cell_next.clear();
        self.cell_prev.clear();
        self.particle_cell.clear();
        self.rebuild_positions.clear();
        for i in 0..n {
            self.push_cell_slot();
            self.link(i, self.cell_index(lattice.points[i]));
        }
        self.rebuild_positions.extend_from_slice(lattice.points);
        if !fill {
            self.neighbors.clear();
            self.offsets.clear();
            return;
        }

        // The list: every pair within the radius, from the stencil where
        // it pays, else from one contiguous pass over all pairs. A half
        // list holds every pair once and visits it once: the half stencil
        // (which of the two lists takes the pair follows their cells, as
        // LAMMPS `half/bin/newton`), or the pairs `j > i` of the pass.
        let mut neighbors = std::mem::take(&mut self.neighbors);
        let mut offsets = std::mem::take(&mut self.offsets);
        neighbors.clear();
        offsets.clear();
        let points = lattice.points;
        let s = lattice.spacing;
        let radius2 = radius * radius;
        let half = self.half;
        let push = |neighbors: &mut Vec<u32>, i: usize, j: usize| {
            if fixed_distance2(points[j], points[i], s) < radius2 {
                neighbors.push(j as u32);
            }
        };
        let use_stencil = self.stencil_pays();
        for (i, &qi) in points.iter().enumerate() {
            offsets.push(neighbors.len() as u32);
            if use_stencil && half {
                for_each_half_stencil_particle!(self, qi, i, |j| {
                    push(&mut neighbors, i, j);
                });
            } else if use_stencil {
                for_each_stencil_particle!(self, qi, |j| {
                    if j != i {
                        push(&mut neighbors, i, j);
                    }
                });
            } else {
                for j in (if half { i + 1 } else { 0 })..n {
                    if j != i {
                        push(&mut neighbors, i, j);
                    }
                }
            }
        }
        offsets.push(neighbors.len() as u32);
        self.neighbors = neighbors;
        self.offsets = offsets;
    }

    /// Push the just-appended last particle onto its cell chain (O(1))
    /// and dirty the list; its position is its reference.
    pub(crate) fn note_inserted(&mut self, lattice: Lattice<'_>) {
        let n = lattice.points.len();
        self.valid = false;
        if self.rebuild_positions.len() == n - 1 {
            self.rebuild_positions.push(lattice.points[n - 1]);
        }
        if !self.grid_valid {
            return;
        }
        self.push_cell_slot();
        self.link(n - 1, self.cell_index(lattice.points[n - 1]));
    }

    /// Move particle `index`, at its new position, from its chain to the
    /// chain of its new cell (O(1)) and dirty the list: its list entries
    /// hold the neighbors of the old position. Its new position is its
    /// reference.
    pub(crate) fn note_relocated(&mut self, index: usize, lattice: Lattice<'_>) {
        self.valid = false;
        if !self.grid_valid {
            return;
        }
        self.unlink(index);
        self.link(index, self.cell_index(lattice.points[index]));
        if let Some(r) = self.rebuild_positions.get_mut(index) {
            *r = lattice.points[index];
        }
    }

    /// Unlink particle `index` from its chain and relabel the moved last
    /// particle (same position, cell and reference) from `n - 1` to
    /// `index` (O(1)); dirty the list.
    pub fn note_removed(&mut self, index: usize) {
        self.valid = false;
        if index < self.rebuild_positions.len() {
            self.rebuild_positions.swap_remove(index);
        }
        let n = self.cell_next.len();
        if !self.grid_valid || n == 0 {
            return;
        }
        let last = n - 1;
        self.unlink(index);
        if index != last {
            let (mprev, mnext) = (self.cell_prev[last], self.cell_next[last]);
            if mprev >= 0 {
                self.cell_next[mprev as usize] = index as i32;
            } else {
                self.cell_head[self.particle_cell[last] as usize] = index as i32;
            }
            if mnext >= 0 {
                self.cell_prev[mnext as usize] = index as i32;
            }
            self.particle_cell[index] = self.particle_cell[last];
            self.cell_next[index] = mnext;
            self.cell_prev[index] = mprev;
        }
        self.particle_cell.truncate(last);
        self.cell_next.truncate(last);
        self.cell_prev.truncate(last);
    }

    /// Append an unlinked chain slot for one more particle.
    fn push_cell_slot(&mut self) {
        self.particle_cell.push(0);
        self.cell_next.push(-1);
        self.cell_prev.push(-1);
    }

    /// Put particle `index` (unlinked) at the front of the chain of cell
    /// `c`.
    fn link(&mut self, index: usize, c: usize) {
        let head = self.cell_head[c];
        self.particle_cell[index] = c as u32;
        self.cell_next[index] = head;
        self.cell_prev[index] = -1;
        if head >= 0 {
            self.cell_prev[head as usize] = index as i32;
        }
        self.cell_head[c] = index as i32;
    }

    /// Take particle `index` out of its cell chain.
    fn unlink(&mut self, index: usize) {
        let (prev, next) = (self.cell_prev[index], self.cell_next[index]);
        if prev >= 0 {
            self.cell_next[prev as usize] = next;
        } else {
            self.cell_head[self.particle_cell[index] as usize] = next;
        }
        if next >= 0 {
            self.cell_prev[next as usize] = prev;
        }
    }
}
