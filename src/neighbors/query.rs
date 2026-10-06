//! Walking the coordination list (`System::verlet_coord`) and its grid,
//! for the coordination counts of the Kick potentials, under the same
//! validity rules and fallbacks as the energy probes of `crate::energy`
//! on the pair list: every particle within the switch cut-off is among
//! the candidates, plus some farther ones that the caller's own distance
//! test drops. A system without a coordination penalty never builds the
//! list, so every walk falls back to all particles.

use crate::system::System;

impl System {
    /// Call `f(j)` for every candidate neighbor `j` of a probe at
    /// `position`: the probe of particle `index` (its own or a trial
    /// position), or an insertion probe (`index = None`). The coordination
    /// list of `index` when valid, else the grid stencil around `position`,
    /// else all particles; `index` itself is never passed. Like the
    /// energy probes the caller must have ensured a fresh list.
    pub fn for_each_candidate(
        &self,
        index: Option<usize>,
        position: [f64; 3],
        mut f: impl FnMut(usize),
    ) {
        if let Some(i) = index
            && self.verlet_coord.valid
        {
            for &j in self.verlet_coord.neighbors_of(i) {
                f(j as usize);
            }
        } else if self.verlet_coord.grid_usable() {
            self.for_each_in_stencil(position, |j| {
                if Some(j) != index {
                    f(j);
                }
            });
        } else {
            for j in (0..self.npart()).filter(|&j| Some(j) != index) {
                f(j);
            }
        }
    }

    /// Call `f(i, j)` once for every candidate pair `i < j` of the
    /// configuration rescaled by `scale` relative to the current geometry
    /// (the volume moves rescale in place and pass their `df`; `1.0`
    /// otherwise): the list or the grid when the skin covers the
    /// rescale (the bound of `etot_list`, for the switch cut-off), else
    /// all pairs.
    pub fn for_each_candidate_pair(&self, scale: f64, mut f: impl FnMut(usize, usize)) {
        let v = &self.verlet_coord;
        let rcut = self.coordination.map_or(f64::INFINITY, |pen| pen.reach());
        let covers = v.radius > 0.0
            && scale * (v.volume_scale_since_rebuild * v.radius - 2.0 * v.displacement_max) >= rcut;
        let n = self.npart();
        if covers && v.valid {
            for i in 0..n {
                for &j in v.neighbors_of(i) {
                    if j as usize > i {
                        f(i, j as usize);
                    }
                }
            }
        } else if covers && v.grid_usable() {
            for i in 0..n {
                self.for_each_in_stencil(self.particles[i].position, |j| {
                    if j > i {
                        f(i, j);
                    }
                });
            }
        } else {
            for i in 0..n {
                for j in i + 1..n {
                    f(i, j);
                }
            }
        }
    }

    /// Call `f(j)` for every particle in the stencil of the coordination
    /// grid around `position`.
    fn for_each_in_stencil(&self, position: [f64; 3], mut f: impl FnMut(usize)) {
        let v = &self.verlet_coord;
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
