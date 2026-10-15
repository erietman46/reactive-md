//! Building and updating the neighbor lists: the skin policy, the lazy
//! rebuild of list and grid, and the bookkeeping of accepted moves,
//! insertions and removals (see the module docs of `crate::neighbors`).

use super::{
    MAX_LIST_FRACTION, SKIN_MOVES, SQRT_3, VerletList, WalkLevel, for_each_stencil_particle,
};
use crate::system::System;
use crate::system::distance2;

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
    /// `FullScan` cap.
    pub fn ensure_neighbor_list(&mut self, delta: f64) {
        if self.max_walk_level == WalkLevel::FullScan {
            return;
        }
        let bl = self.box_.length();
        // Molecular dynamics walks only pairs: half lists.
        let half = self.md_skin.is_some();
        let policy = self.list_policy(self.max_cutoff(), delta);
        self.verlet
            .ensure(self.particles.positions(), bl, policy, half);
        if let Some(pen) = self.coordination {
            let policy = self.list_policy(pen.switch_cutoff, delta);
            self.verlet_coord
                .ensure(self.particles.positions(), bl, policy, half);
        }
    }

    /// Apply `f` to every list this system keeps.
    fn for_each_list(&mut self, mut f: impl FnMut(&mut VerletList, &[[f64; 3]], [f64; 3])) {
        let bl = self.box_.length();
        f(&mut self.verlet, self.particles.positions(), bl);
        if self.coordination.is_some() {
            f(&mut self.verlet_coord, self.particles.positions(), bl);
        }
    }

    /// Mark the lists and grids for a rebuild (a new configuration).
    pub fn invalidate_neighbor_list(&mut self) {
        self.for_each_list(|v, _, _| v.invalidate());
    }

    /// Set the largest drift counter to the largest net displacement
    /// since the rebuild (a time step of a molecular dynamics run, see
    /// [`VerletList::note_net_drift`]).
    pub fn note_net_drift(&mut self) {
        self.for_each_list(VerletList::note_net_drift);
    }

    /// Record the accepted move of particle `index`, after its position
    /// changed: its drift counter becomes its net displacement (see
    /// [`VerletList::note_accepted_move`]).
    pub fn note_accepted_move(&mut self, index: usize) {
        self.for_each_list(|v, positions, bl| {
            v.note_accepted_move(index, positions[index], bl);
        });
    }

    /// Fold the accepted relocation of particle `index` (a regrow: its
    /// new position already set) into the lists.
    pub fn note_relocated(&mut self, index: usize) {
        self.for_each_list(|v, positions, bl| {
            v.note_relocated(index, positions[index], bl);
        });
    }

    /// Record an accepted volume move of linear scale `scale`.
    pub fn note_volume_accepted(&mut self, scale: f64) {
        self.for_each_list(|v, _, _| v.note_volume_accepted(scale));
    }

    /// Fold the just-appended last particle into the lists.
    pub(crate) fn note_inserted(&mut self) {
        self.for_each_list(VerletList::note_inserted);
    }

    /// Fold the removal of particle `index` (the last particle moved
    /// into its slot) into the lists.
    pub(crate) fn note_removed(&mut self, index: usize) {
        self.for_each_list(|v, _, _| v.note_removed(index));
    }
}

impl VerletList {
    /// The policy `(radius, threshold)` for a cut-off `rcut` in a box of
    /// edges `bl` and trial displacements of at most `delta` per axis:
    /// the threshold is [`SKIN_MOVES`] full-size moves, or more when the
    /// skin `skin` (the radius minus the cut-off) asks for a larger
    /// radius, capped so the radius `rcut + 2 * threshold + sqrt(3) *
    /// delta` stays within half the shortest edge.
    pub fn policy(rcut: f64, bl: [f64; 3], delta: f64, skin: Option<f64>) -> (f64, f64) {
        let tmax = SQRT_3 * delta;
        let shortest = bl.into_iter().fold(f64::INFINITY, f64::min);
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
    /// [`VerletList::note_net_drift`]). The skin is capped so the radius
    /// stays within half the shortest edge.
    pub fn md_policy(rcut: f64, bl: [f64; 3], skin: f64) -> (f64, f64) {
        let shortest = bl.into_iter().fold(f64::INFINITY, f64::min);
        let skin = skin.min(0.5 * shortest - rcut).max(0.0);
        (rcut + skin, 0.5 * skin)
    }

    /// Rebuild for the policy `(radius, threshold)` and the layout
    /// (`half`: every pair once) when the grid is dirty, the skin budget
    /// spent or the policy or layout changed; leave list and grid off
    /// when the list sphere covers more than [`MAX_LIST_FRACTION`] of
    /// the box. A dirty list alone does not rebuild: the grid serves
    /// until the budget is spent.
    pub fn ensure(&mut self, positions: &[[f64; 3]], bl: [f64; 3], policy: (f64, f64), half: bool) {
        let (radius, threshold) = policy;
        let volume: f64 = bl.iter().product();
        let fraction = (4.0 * std::f64::consts::PI / 3.0) * radius.powi(3) / volume;
        if fraction > MAX_LIST_FRACTION {
            self.invalidate();
            return;
        }
        let other_layout = (self.radius - radius).abs() > 1e-12 || self.half != half;
        if !self.grid_valid || !self.is_fresh() || other_layout {
            self.half = half;
            self.rebuild(positions, bl, radius, threshold);
        }
    }

    /// Mark list and grid for a rebuild.
    pub fn invalidate(&mut self) {
        self.valid = false;
        self.grid_valid = false;
    }

    /// Set the drift counter of particle `index`, now at `position`, to
    /// its minimum-image net displacement from its reference position
    /// (rescaled by the accepted volume moves since the rebuild), and
    /// raise the largest counter to it. The largest counter never falls
    /// between rebuilds: a rejected hybrid move puts the positions back
    /// without telling the lists, so a counter can be lower than its
    /// particle's displacement until that particle moves again, while the
    /// largest counter still bounds every displacement.
    pub fn note_accepted_move(&mut self, index: usize, position: [f64; 3], bl: [f64; 3]) {
        let Some(r) = self.rebuild_positions.get(3 * index..3 * index + 3) else {
            return;
        };
        let s = self.volume_scale_since_rebuild;
        let reference = [s * r[0], s * r[1], s * r[2]];
        if let Some(d) = self.displacement_since_rebuild.get_mut(index) {
            *d = distance2(position, reference, bl).sqrt();
            self.displacement_max = self.displacement_max.max(*d);
        }
    }

    /// Set the largest drift counter to the largest minimum-image net
    /// displacement of any particle from its position at the rebuild;
    /// or, at the first particle whose displacement alone leaves the
    /// list stale, to that displacement, where the pass stops (the
    /// rebuild that follows resets every counter). Only a molecular
    /// dynamics run calls it: nothing inserts, removes, relocates or
    /// rescales particles there, so the rebuild positions stay the
    /// reference, and only the largest counter is read, so the
    /// per-particle counters keep their values. The pass compares
    /// squared distances: square roots are taken of the maximum and of a
    /// displacement past the threshold.
    pub fn note_net_drift(&mut self, positions: &[[f64; 3]], bl: [f64; 3]) {
        if !self.grid_valid {
            return;
        }
        debug_assert_eq!(self.rebuild_positions.len(), 3 * positions.len());
        // Only a displacement past `threshold^2` is tested for staleness
        // (one square root each); the others only enter the maximum, whose
        // square root is the largest displacement (the root is monotone).
        let threshold2 = self.threshold * self.threshold;
        let mut max2 = 0.0_f64;
        for (&position, r) in positions
            .iter()
            .zip(self.rebuild_positions.as_chunks::<3>().0)
        {
            let d2 = distance2(position, *r, bl);
            max2 = max2.max(d2);
            if d2 > threshold2 {
                self.displacement_max = d2.sqrt();
                if !self.is_fresh() {
                    return;
                }
            }
        }
        self.displacement_max = max2.sqrt();
    }

    /// Scale the skin budget by `scale`: the net scale, every drift
    /// counter and the largest counter (the net displacements scale with
    /// the positions). List and grid stay valid: pair distances scale
    /// with the box and the cell assignment is unchanged.
    pub fn note_volume_accepted(&mut self, scale: f64) {
        self.volume_scale_since_rebuild *= scale;
        for d in &mut self.displacement_since_rebuild {
            *d *= scale;
        }
        self.displacement_max *= scale;
    }

    /// Rebuild grid and list for `(radius, threshold)`. The buffers are
    /// reused: after the first rebuilds this allocates nothing.
    fn rebuild(&mut self, positions: &[[f64; 3]], bl: [f64; 3], radius: f64, threshold: f64) {
        let n = positions.len();
        self.valid = true;
        self.grid_valid = true;
        self.radius = radius;
        self.threshold = threshold;
        self.displacement_max = 0.0;
        self.volume_scale_since_rebuild = 1.0;
        self.displacement_since_rebuild.clear();
        self.displacement_since_rebuild.resize(n, 0.0);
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
        for (i, &position) in positions.iter().enumerate() {
            self.push_cell_slot();
            self.link(i, self.cell_index(position, bl));
        }
        self.rebuild_positions
            .extend_from_slice(positions.as_flattened());

        // The list: every pair within the radius (a half list: `j > i`
        // only), from the stencil where it pays, else from one
        // contiguous pass over all pairs.
        let mut neighbors = std::mem::take(&mut self.neighbors);
        let mut offsets = std::mem::take(&mut self.offsets);
        neighbors.clear();
        offsets.clear();
        let soa = &self.rebuild_positions;
        let at = |k: usize| [soa[3 * k], soa[3 * k + 1], soa[3 * k + 2]];
        let radius2 = radius * radius;
        let half = self.half;
        let push = |neighbors: &mut Vec<u32>, i: usize, j: usize| {
            if (if half { j > i } else { j != i }) && distance2(at(j), at(i), bl) < radius2 {
                neighbors.push(j as u32);
            }
        };
        let use_stencil = self.stencil_pays();
        for i in 0..n {
            offsets.push(neighbors.len() as u32);
            if use_stencil {
                for_each_stencil_particle!(self, at(i), bl, |j| {
                    push(&mut neighbors, i, j);
                });
            } else {
                for j in 0..n {
                    push(&mut neighbors, i, j);
                }
            }
        }
        offsets.push(neighbors.len() as u32);
        self.neighbors = neighbors;
        self.offsets = offsets;
    }

    /// Push the just-appended last particle onto its cell chain (O(1))
    /// and dirty the list; its position is its reference.
    pub fn note_inserted(&mut self, positions: &[[f64; 3]], bl: [f64; 3]) {
        let n = positions.len();
        self.valid = false;
        if n == self.displacement_since_rebuild.len() + 1 {
            self.displacement_since_rebuild.push(0.0);
        }
        if self.rebuild_positions.len() == 3 * (n - 1) {
            let s = self.volume_scale_since_rebuild;
            self.rebuild_positions
                .extend(positions[n - 1].map(|x| x / s));
        }
        if !self.grid_valid || self.cell_nc[0] == 0 {
            return;
        }
        self.push_cell_slot();
        self.link(n - 1, self.cell_index(positions[n - 1], bl));
    }

    /// Move particle `index`, now at `position`, from its chain to the
    /// chain of its new cell (O(1)) and dirty the list: its list entries
    /// hold the neighbors of the old position. Its new position is its
    /// reference, its drift counter 0.
    pub fn note_relocated(&mut self, index: usize, position: [f64; 3], bl: [f64; 3]) {
        self.valid = false;
        if !self.grid_valid || self.cell_nc[0] == 0 {
            return;
        }
        self.unlink(index);
        self.link(index, self.cell_index(position, bl));
        let s = self.volume_scale_since_rebuild;
        if let Some(r) = self.rebuild_positions.get_mut(3 * index..3 * index + 3) {
            for (r, x) in r.iter_mut().zip(position) {
                *r = x / s;
            }
        }
        if let Some(d) = self.displacement_since_rebuild.get_mut(index) {
            *d = 0.0;
        }
    }

    /// Unlink particle `index` from its chain and relabel the moved last
    /// particle (same position, cell and reference) from `n - 1` to
    /// `index` (O(1)); dirty the list.
    pub fn note_removed(&mut self, index: usize) {
        self.valid = false;
        if index < self.displacement_since_rebuild.len() {
            self.displacement_since_rebuild.swap_remove(index);
        }
        let references = self.rebuild_positions.len() / 3;
        if index < references {
            let last = references - 1;
            self.rebuild_positions
                .copy_within(3 * last..3 * last + 3, 3 * index);
            self.rebuild_positions.truncate(3 * last);
        }
        let n = self.cell_next.len();
        if !self.grid_valid || n == 0 || self.cell_nc[0] == 0 {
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
