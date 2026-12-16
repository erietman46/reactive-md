//! The force pass over the Verlet list, with the interaction virials in
//! two independent forms and (on sampling steps) the per-molecule energies
//! and the pair records the heat current needs.
//!
//! * Site form: `W_site = sum_pairs [ d1 (x) f1B + R (x) f2A + (R + d2) (x) f2B ]`,
//!   the sum over sites of `r_s (x) f_s` written relative to `r_1A` (the four
//!   forces of a pair add up to zero, so the origin drops out; `R` is the
//!   minimum-image A-A vector, so the periodic images are consistent).
//! * Molecular form: `W_mol = sum_pairs X_12 (x) (f2A + f2B)` with `X_12 =
//!   R + c (d2 - d1)` the minimum-image centre-of-mass separation (`c = m_B/m`).
//!
//! The constraint forces enter only the site form of the pressure
//! (`observables.rs`); they cancel inside each molecule in the molecular form.

use super::neighbors::NeighborList;
use super::potential::Model;
use super::state::{State, axpy, sub};

/// What one pair contributes to the heat current.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairRecord {
    /// The first molecule.
    pub i: u32,
    /// The second molecule.
    pub j: u32,
    /// The minimum-image centre-of-mass separation `X_j - X_i`.
    pub x_ij: [f64; 3],
    /// The minimum-image A-A separation.
    pub r_ij: [f64; 3],
    /// The four site forces: 1A, 1B, 2A, 2B.
    pub f: [[f64; 3]; 4],
}

/// The forces and what the force pass measured.
#[derive(Debug, Clone, Default)]
pub struct Forces {
    /// Forces on the A sites.
    pub fa: Vec<[f64; 3]>,
    /// Forces on the B sites.
    pub fb: Vec<[f64; 3]>,
    /// The potential energy.
    pub energy: f64,
    /// The site interaction virial `sum r (x) f` (row: position, column: force).
    pub virial_site: [[f64; 3]; 3],
    /// The molecular interaction virial.
    pub virial_mol: [[f64; 3]; 3],
    /// Half of the pair energies of each molecule (sampling steps).
    pub epot_mol: Vec<f64>,
    /// The interacting pairs (sampling steps).
    pub pairs: Vec<PairRecord>,
    /// Pairs evaluated inside the cutoff.
    pub interacting: usize,
    /// The largest pair `G1 G2 U0` contribution seen at a patch edge: a
    /// stiffness diagnostic (`(1 - G1 G2) U0` for pairs with `G1 G2 > 0`).
    pub max_edge_energy: f64,
}

impl Forces {
    /// Zeroed forces for `n` molecules.
    pub fn new(n: usize) -> Forces {
        Forces {
            fa: vec![[0.0; 3]; n],
            fb: vec![[0.0; 3]; n],
            epot_mol: vec![0.0; n],
            ..Forces::default()
        }
    }
}

/// Add `a (x) b` to `w`.
#[inline]
fn outer_add(w: &mut [[f64; 3]; 3], a: [f64; 3], b: [f64; 3]) {
    for p in 0..3 {
        for q in 0..3 {
            w[p][q] += a[p] * b[q];
        }
    }
}

/// The forces of the state `s` into `out`. With `detail`, also the
/// virials, the per-molecule energies and the pair records.
pub fn compute(s: &State, model: &Model, list: &NeighborList, out: &mut Forces, detail: bool) {
    let n = s.len();
    out.fa.clear();
    out.fa.resize(n, [0.0; 3]);
    out.fb.clear();
    out.fb.resize(n, [0.0; 3]);
    out.energy = 0.0;
    out.virial_site = [[0.0; 3]; 3];
    out.virial_mol = [[0.0; 3]; 3];
    out.pairs.clear();
    out.interacting = 0;
    out.max_edge_energy = 0.0;
    if detail {
        out.epot_mol.clear();
        out.epot_mol.resize(n, 0.0);
    }
    let rc2 = model.params.r_c * model.params.r_c;
    let c = s.mech.com_fraction();
    for &(i, j) in &list.pairs {
        let (i, j) = (i as usize, j as usize);
        let rv = s.separation(i, j);
        let r2 = rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2];
        if r2 >= rc2 {
            continue;
        }
        out.interacting += 1;
        let (d1, d2) = (s.bond[i], s.bond[j]);
        let p = model.pair(rv, d1, d2);
        out.energy += p.u;
        for k in 0..3 {
            out.fa[i][k] += p.f1a[k];
            out.fb[i][k] += p.f1b[k];
            out.fa[j][k] += p.f2a[k];
            out.fb[j][k] += p.f2b[k];
        }
        if p.g > 0.0 && p.r < model.r_0 {
            let (u0, _) = model.core(p.r);
            out.max_edge_energy = out.max_edge_energy.max((1.0 - p.g) * u0);
        }
        if detail {
            out.epot_mol[i] += 0.5 * p.u;
            out.epot_mol[j] += 0.5 * p.u;
            outer_add(&mut out.virial_site, d1, p.f1b);
            outer_add(&mut out.virial_site, rv, p.f2a);
            outer_add(&mut out.virial_site, axpy(rv, 1.0, d2), p.f2b);
            let x = axpy(rv, c, sub(d2, d1));
            let f2 = axpy(p.f2a, 1.0, p.f2b);
            outer_add(&mut out.virial_mol, x, f2);
            out.pairs.push(PairRecord {
                i: i as u32,
                j: j as u32,
                x_ij: x,
                r_ij: rv,
                f: [p.f1a, p.f1b, p.f2a, p.f2b],
            });
        }
    }
}
