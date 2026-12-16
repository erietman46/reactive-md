//! Equilibrium structure: the bond graph and its clusters at several bond
//! definitions, the angular distribution of bonded pairs, g(R) of the A
//! sites, and the homogeneity diagnostics (low-k structure factor of the
//! centres of mass, sub-cell occupancy dispersion).
//!
//! The equilibrium bond is `R_AA < r_bond` with `r_bond` the PMF barrier
//! top `r_t` of the model (the upper limit of the K integral), so that
//! counted dimers and the quadrature K use the same definition. The
//! committed-state kinetic definitions are separate (`kinetics.rs`).

use serde::{Deserialize, Serialize};

use super::neighbors::NeighborList;
use super::state::{State, dot};

/// Largest cluster size resolved in the histogram (bigger ones are pooled).
pub const MAX_CLUSTER: usize = 8;

/// The bond count and clusters of one configuration.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct BondSnapshot {
    /// Number of bonded pairs at each cutoff.
    pub pairs: Vec<u32>,
    /// Clusters by size 1..=MAX_CLUSTER (index 0: size 1) at the primary cutoff.
    pub clusters: [u32; MAX_CLUSTER],
    /// Monomers with more than one bond at the primary cutoff.
    pub multi_bonded: u32,
    /// The bonded pairs at the primary cutoff.
    pub bonded: Vec<(u32, u32)>,
}

fn find(parent: &mut [u32], mut x: u32) -> u32 {
    while parent[x as usize] != x {
        let p = parent[x as usize];
        parent[x as usize] = parent[p as usize];
        x = p;
    }
    x
}

/// Bonds at the cutoffs `cutoffs` (index `primary` defines the graph),
/// from the pairs of `list` (whose radius must exceed every cutoff).
pub fn bonds(s: &State, list: &NeighborList, cutoffs: &[f64], primary: usize) -> BondSnapshot {
    let mut snap = BondSnapshot {
        pairs: vec![0; cutoffs.len()],
        ..BondSnapshot::default()
    };
    let c2: Vec<f64> = cutoffs.iter().map(|c| c * c).collect();
    let n = s.len();
    let mut parent: Vec<u32> = (0..n as u32).collect();
    let mut degree = vec![0u32; n];
    for &(i, j) in &list.pairs {
        let r = s.separation(i as usize, j as usize);
        let r2 = dot(r, r);
        for (k, &c) in c2.iter().enumerate() {
            if r2 < c {
                snap.pairs[k] += 1;
            }
        }
        if r2 < c2[primary] {
            snap.bonded.push((i, j));
            degree[i as usize] += 1;
            degree[j as usize] += 1;
            let (a, b) = (find(&mut parent, i), find(&mut parent, j));
            if a != b {
                parent[a as usize] = b;
            }
        }
    }
    let mut size = vec![0u32; n];
    for i in 0..n as u32 {
        let r = find(&mut parent, i);
        size[r as usize] += 1;
    }
    for &sz in &size {
        if sz > 0 {
            let k = (sz as usize).min(MAX_CLUSTER) - 1;
            snap.clusters[k] += 1;
        }
    }
    snap.multi_bonded = degree.iter().filter(|&&d| d > 1).count() as u32;
    snap
}

/// Accumulated structural histograms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Structure {
    /// Bin width of g(R).
    pub dr: f64,
    /// Pair counts of the A-A distance (all pairs, not normalized).
    pub rdf_counts: Vec<f64>,
    /// Number of configurations in the histograms.
    pub frames: u64,
    /// Number of monomers (for the normalization).
    pub n: usize,
    /// Box edge.
    pub box_l: f64,
    /// Bin width of the cosine histograms of bonded pairs.
    pub dxi: f64,
    /// Histogram of xi_1 and xi_2 of the bonded pairs.
    pub xi_counts: Vec<f64>,
    /// Histogram of the angle between the two patch directions (cos, from -1 to 1).
    pub n1n2_counts: Vec<f64>,
    /// Sum of |rho_k|^2 / N for the smallest wave vectors (index m: |k| = 2 pi m / L along the axes).
    pub sk_sum: Vec<f64>,
    /// Sub-cell occupancy: divisions per edge.
    pub subcells: usize,
    /// Sum of the variance-to-mean ratio of sub-cell counts.
    pub dispersion_sum: f64,
}

impl Structure {
    /// Empty histograms up to `rmax`.
    pub fn new(n: usize, box_l: f64, rmax: f64, dr: f64) -> Structure {
        let nb = (rmax / dr).ceil() as usize;
        Structure {
            dr,
            rdf_counts: vec![0.0; nb],
            frames: 0,
            n,
            box_l,
            dxi: 0.005,
            xi_counts: vec![0.0; 400],
            n1n2_counts: vec![0.0; 400],
            sk_sum: vec![0.0; 6],
            subcells: (box_l / 5.0).floor().clamp(2.0, 8.0) as usize,
            dispersion_sum: 0.0,
        }
    }

    /// Add one configuration.
    pub fn add(&mut self, s: &State, list: &NeighborList, bonded: &[(u32, u32)]) {
        self.frames += 1;
        let rmax = self.dr * self.rdf_counts.len() as f64;
        for &(i, j) in &list.pairs {
            let r = dot(
                s.separation(i as usize, j as usize),
                s.separation(i as usize, j as usize),
            )
            .sqrt();
            if r < rmax {
                self.rdf_counts[(r / self.dr) as usize] += 1.0;
            }
        }
        for &(i, j) in bonded {
            let rv = s.separation(i as usize, j as usize);
            let r = dot(rv, rv).sqrt();
            let (d1, d2) = (s.bond[i as usize], s.bond[j as usize]);
            let l1 = dot(d1, d1).sqrt();
            let l2 = dot(d2, d2).sqrt();
            let xi1 = dot(d1, rv) / (r * l1);
            let xi2 = -dot(d2, rv) / (r * l2);
            for xi in [xi1, xi2] {
                let b = ((xi + 1.0) / self.dxi) as usize;
                if b < self.xi_counts.len() {
                    self.xi_counts[b] += 1.0;
                }
            }
            let c = dot(d1, d2) / (l1 * l2);
            let b = (((c + 1.0) / self.dxi) as usize).min(self.n1n2_counts.len() - 1);
            self.n1n2_counts[b] += 1.0;
        }
        // low-k structure factor of the centres of mass along the three axes
        let n = s.len();
        for m in 1..=self.sk_sum.len() {
            let k = 2.0 * std::f64::consts::PI * m as f64 / s.box_l;
            let mut tot = 0.0;
            for ax in 0..3 {
                let (mut re, mut im) = (0.0, 0.0);
                for i in 0..n {
                    let x = s.com_unwrapped(i)[ax];
                    let (sn, cs) = (k * x).sin_cos();
                    re += cs;
                    im += sn;
                }
                tot += (re * re + im * im) / n as f64;
            }
            self.sk_sum[m - 1] += tot / 3.0;
        }
        // sub-cell occupancy dispersion of the A sites
        let m = self.subcells;
        let mut counts = vec![0.0; m * m * m];
        let w = s.box_l / m as f64;
        for i in 0..n {
            let c: [usize; 3] = std::array::from_fn(|k| ((s.pos_a[i][k] / w) as usize).min(m - 1));
            counts[(c[0] * m + c[1]) * m + c[2]] += 1.0;
        }
        let mean = n as f64 / counts.len() as f64;
        let var = counts.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / counts.len() as f64;
        self.dispersion_sum += var / mean;
    }
}
