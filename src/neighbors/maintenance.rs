//! Keeping the neighbor list up to date: the skin policy, the lazy
//! rebuild (list and cell grid), and the bookkeeping of accepted moves,
//! insertions and removals. See the module docs of `crate::neighbors`.

use super::{SQRT_3, VerletList};
use crate::system::{Particle, System};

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

    /// The Verlet list policy of the pair list for trial displacements
    /// of at most `delta` per axis (see [`VerletList::policy`]). Returns
    /// `(radius, threshold)`.
    pub fn verlet_policy(&self, delta: f64) -> (f64, f64) {
        self.verlet.policy(self.max_pair_cutoff(), self.box_.length(), delta)
    }

    /// The Verlet list radius of the current policy (see
    /// [`System::verlet_policy`]).
    pub fn verlet_radius(&self, delta: f64) -> f64 {
        self.verlet_policy(delta).0
    }

    /// Ensure fresh neighbor lists for trial displacements of at most
    /// `delta` per axis: the pair list (cut-off: the largest pair
    /// cut-off) and, for a Kick potential, the coordination list
    /// (cut-off: the switch cut-off). Each list rebuilds, or switches
    /// itself off where it cannot pay, on its own (see
    /// [`VerletList::ensure`]); the coordination list is the shorter
    /// one, so it may be on while the pair list is off.
    pub fn ensure_neighbor_list(&mut self, delta: f64) {
        let bl = self.box_.length();
        let rcut = self.max_pair_cutoff();
        self.verlet.ensure(&self.particles, bl, rcut, delta);
        if let Some(pen) = self.coordination {
            self.verlet_coord.ensure(&self.particles, bl, pen.reach(), delta);
        }
    }

    /// Mark the lists and grids as needing a rebuild (the next
    /// [`System::ensure_neighbor_list`] rebuilds them). Called at the
    /// start of [`Ensemble::init`](crate::system::Ensemble::init) -
    /// the one event outside the moves that changes the geometry
    /// itself. Insertions and removals do *not* call this: they update
    /// the live grids in O(1) instead
    /// ([`System::note_inserted`], [`System::note_removed`]) and only
    /// dirty the lists. Accepted volume moves do not call it either:
    /// they fold their rescale into the drift budget
    /// ([`System::note_volume_accepted`]).
    pub fn invalidate_neighbor_list(&mut self) {
        self.verlet.invalidate();
        self.verlet_coord.invalidate();
    }

    /// Record the |delta r| of an accepted displacement of particle
    /// `index` in both lists (one add each per acceptance).
    pub fn note_accepted_move(&mut self, index: usize, distance: f64) {
        self.verlet.note_accepted_move(index, distance);
        if self.coordination.is_some() {
            self.verlet_coord.note_accepted_move(index, distance);
        }
    }

    /// Record an accepted volume move of linear scale `df` in both
    /// lists (see [`VerletList::note_volume_accepted`]).
    pub fn note_volume_accepted(&mut self, df: f64) {
        self.verlet.note_volume_accepted(df);
        if self.coordination.is_some() {
            self.verlet_coord.note_volume_accepted(df);
        }
    }

    /// Fold a just-appended particle into both lists (see
    /// [`VerletList::note_inserted`]). Called by [`System::add_particle`].
    pub fn note_inserted(&mut self) {
        let bl = self.box_.length();
        self.verlet.note_inserted(&self.particles, bl);
        if self.coordination.is_some() {
            self.verlet_coord.note_inserted(&self.particles, bl);
        }
    }

    /// Fold a just-removed particle out of both lists (see
    /// [`VerletList::note_removed`]). Called by [`System::remove_particle`].
    pub fn note_removed(&mut self, index: usize) {
        self.verlet.note_removed(index);
        if self.coordination.is_some() {
            self.verlet_coord.note_removed(index);
        }
    }
}

impl VerletList {
    /// The list policy for a cut-off `rcut` in a box of edge `bl` and
    /// trial displacements of at most `delta` per axis: the threshold is
    /// `skin_moves` full-size moves (`sqrt(3) * delta` each), capped so
    /// the list radius stays within half the box (a fatter list would
    /// hold every pair already); the radius follows from the exact skin
    /// bound `rcut + 2 * threshold + sqrt(3) * delta` (see the module
    /// docs). Returns `(radius, threshold)`.
    pub fn policy(&self, rcut: f64, bl: f64, delta: f64) -> (f64, f64) {
        let tmax = SQRT_3 * delta;
        let half = 0.5 * bl;
        let cap = ((half - rcut - tmax) / 2.0).max(0.0);
        let threshold = (self.skin_moves * tmax).min(cap);
        (rcut + 2.0 * threshold + tmax, threshold)
    }

    /// Ensure that this list is valid and fresh for the cut-off `rcut`
    /// and trial displacements of at most `delta` per axis (the policy
    /// of [`VerletList::policy`]): rebuild if the grid is dirty, if any
    /// particle has drifted more than the threshold since the last
    /// rebuild, or if the list was built for another radius - or switch
    /// the list off where it cannot pay.
    pub fn ensure(&mut self, particles: &[Particle], bl: f64, rcut: f64, delta: f64) {
        let (radius, threshold) = self.policy(rcut, bl, delta);

        // Not worth it: the list sphere holds more than
        // `max_list_fraction` of the box, the gather cannot pay for
        // the rebuild. Leave list and grid invalid - the probes fall
        // back to the full scan, the pre-list speed.
        let fraction = (4.0 * std::f64::consts::PI / 3.0) * radius.powi(3) / bl.powi(3);
        if fraction > self.max_list_fraction {
            self.valid = false;
            self.grid_valid = false;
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
        let stale = self.volume_scale_since_rebuild * self.radius - 2.0 * self.displacement_max
            < self.radius - 2.0 * self.threshold;
        let other_radius = (self.radius - radius).abs() > 1e-12;
        if !self.grid_valid || stale || other_radius {
            self.rebuild(particles, bl, radius, threshold);
        }
    }

    /// Mark list and grid as needing a rebuild.
    pub fn invalidate(&mut self) {
        self.valid = false;
        self.grid_valid = false;
    }

    /// Record the |delta r| of an accepted displacement of particle
    /// `index`: one add per acceptance, and the running maximum is the
    /// rebuild trigger.
    pub fn note_accepted_move(&mut self, index: usize, distance: f64) {
        if let Some(d) = self.displacement_since_rebuild.get_mut(index) {
            *d += distance;
            self.displacement_max = self.displacement_max.max(*d);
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
        self.volume_scale_since_rebuild *= df;
        let mut max = 0.0;
        for d in &mut self.displacement_since_rebuild {
            *d *= df;
            if *d > max {
                max = *d;
            }
        }
        self.displacement_max = max;
    }

    /// Rebuild the list (and the cell grid it is built from) with the
    /// policy `(radius, threshold)`. All buffers are reused: after the
    /// first rebuilds this allocates nothing (see `tests/memory.rs`).
    fn rebuild(&mut self, particles: &[Particle], bl: f64, radius: f64, threshold: f64) {
        let verlet = self;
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
    /// displacement counter, and dirty the list. Only touches the grid
    /// while it is live (between rebuilds the wholesale rebuild picks
    /// every particle up anyway).
    pub fn note_inserted(&mut self, particles: &[Particle], bl: f64) {
        let n = particles.len();
        let verlet = self;
        verlet.valid = false;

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
    /// is relabelled from `n-1` to `index` in its chain; the list is
    /// dirtied.
    pub fn note_removed(&mut self, index: usize) {
        let verlet = self;
        verlet.valid = false;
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
}
