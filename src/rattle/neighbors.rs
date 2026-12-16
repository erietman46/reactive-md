//! A Verlet list of A-A pairs built with a cell list. Only the A sites
//! interact (`R_AA < r_c`), so the list of A sites within `r_c + skin` is
//! exact while no A site has moved more than `skin / 2` since the build.
//! The B sites enter only through the bond vectors of the listed pairs.

use super::state::{State, dot, sub};

/// The Verlet list.
#[derive(Debug, Clone, Default)]
pub struct NeighborList {
    /// The pairs `(i, j)`, `i < j`.
    pub pairs: Vec<(u32, u32)>,
    /// The list radius `r_c + skin`.
    pub radius: f64,
    /// The skin.
    pub skin: f64,
    /// Unwrapped A positions at the build.
    reference: Vec<[f64; 3]>,
    /// Builds done.
    pub builds: u64,
    head: Vec<i32>,
    next: Vec<i32>,
}

impl NeighborList {
    /// A list for the cutoff `rc` with the skin `skin`.
    pub fn new(rc: f64, skin: f64) -> NeighborList {
        NeighborList {
            radius: rc + skin,
            skin,
            ..NeighborList::default()
        }
    }

    /// Rebuild if some A site moved more than `skin / 2` since the last
    /// build (or the list is empty). Returns whether it rebuilt.
    pub fn update(&mut self, s: &State) -> bool {
        if self.reference.len() != s.len()
            || self.max_displacement2(s) > 0.25 * self.skin * self.skin
        {
            self.build(s);
            true
        } else {
            false
        }
    }

    fn max_displacement2(&self, s: &State) -> f64 {
        let mut m = 0.0_f64;
        for i in 0..s.len() {
            let d = sub(s.a_unwrapped(i), self.reference[i]);
            m = m.max(dot(d, d));
        }
        m
    }

    /// Build the list.
    pub fn build(&mut self, s: &State) {
        self.builds += 1;
        self.pairs.clear();
        self.reference = (0..s.len()).map(|i| s.a_unwrapped(i)).collect();
        let n = s.len();
        let r2 = self.radius * self.radius;
        let nc = (s.box_l / self.radius).floor() as usize;
        if nc < 3 {
            for i in 0..n {
                for j in i + 1..n {
                    let d = s.separation(i, j);
                    if dot(d, d) < r2 {
                        self.pairs.push((i as u32, j as u32));
                    }
                }
            }
            return;
        }
        self.build_cells(s, nc, r2);
        // A canonical order: the forces are summed in the same order whatever
        // the history of rebuilds, so a restarted run continues bit for bit.
        self.pairs.sort_unstable();
    }

    fn build_cells(&mut self, s: &State, nc: usize, r2: f64) {
        let n = s.len();
        let cell = s.box_l / nc as f64;
        let ncell = nc * nc * nc;
        self.head.clear();
        self.head.resize(ncell, -1);
        self.next.clear();
        self.next.resize(n, -1);
        let index = |x: [f64; 3]| -> [usize; 3] {
            std::array::from_fn(|k| ((x[k] / cell) as usize).min(nc - 1))
        };
        for i in 0..n {
            let c = index(s.pos_a[i]);
            let id = (c[0] * nc + c[1]) * nc + c[2];
            self.next[i] = self.head[id];
            self.head[id] = i as i32;
        }
        for i in 0..n {
            let c = index(s.pos_a[i]);
            for dx in [nc - 1, 0, 1] {
                for dy in [nc - 1, 0, 1] {
                    for dz in [nc - 1, 0, 1] {
                        let id =
                            (((c[0] + dx) % nc) * nc + (c[1] + dy) % nc) * nc + (c[2] + dz) % nc;
                        let mut j = self.head[id];
                        while j >= 0 {
                            let ju = j as usize;
                            if ju > i {
                                let d = s.separation(i, ju);
                                if dot(d, d) < r2 {
                                    self.pairs.push((i as u32, j as u32));
                                }
                            }
                            j = self.next[ju];
                        }
                    }
                }
            }
        }
    }
}
