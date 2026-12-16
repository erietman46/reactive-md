//! Microscopic currents of the constrained two-site monomers
//! (derivation: docs/rattle-transport.md).
//!
//! **Pressure tensor**, two forms with the same equilibrium average and the
//! same Green-Kubo integrals (they differ by the time derivative of the
//! bounded `sum_s m_s (r_s - X_i)(v_s - V_i)`):
//!
//! * site form: `P V = sum_s m_s v_s (x) v_s + W_site + sum_i d_i (x) G_iB`,
//!   with the constraint forces `G` of [`constraint_forces`];
//! * molecular form: `P V = sum_i M V_i (x) V_i + W_mol` (centres of mass;
//!   the constraint forces cancel inside each rigid monomer).
//!
//! **Energy current** with the energy of each monomer, `e_i = K_i + (1/2)
//! sum_j u_ij` (`K_i` its full site kinetic energy, translation and
//! rotation), located at its centre of mass `X_i`. From `d e_i / dt = (1/2)
//! sum_j (P_{i<-j} - P_{j<-i})`, `P_{i<-j} = sum_{s in i} v_s . f_s^{(ij)}`
//! the power that pair delivers to `i` (the constraint forces do no net
//! work on a rigid monomer),
//!
//! `J = d/dt sum_i X_i e_i = sum_i e_i V_i + (1/2) sum_{i<j} X_ij (P_{j<-i} - P_{i<-j})`,
//!
//! split into `J_kin = sum K_i V_i`, `J_pot = sum (1/2) u_i V_i` and
//! `J_vir`. The same derivation with the energy on site A (`X -> r_A`,
//! `V -> v_A`) gives `J_A`, an independent localization with the same
//! Green-Kubo integral. The reaction energy is carried by the continuous
//! potential (a dimer carries lower `e_i`); nothing is added by hand when
//! a bond forms.
//!
//! [`constraint_forces`]: super::integrator::constraint_forces

use super::forces::Forces;
use super::integrator::constraint_forces;
use super::state::{State, dot, sub};

/// Everything a sample records about the currents.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Currents {
    /// `P V`, site form (with the kinetic and constraint parts), row-major.
    pub pv_site: [f64; 9],
    /// `P V`, molecular form, row-major.
    pub pv_mol: [f64; 9],
    /// The energy current (centre-of-mass localization).
    pub j: [f64; 3],
    /// Its convective kinetic part.
    pub j_kin: [f64; 3],
    /// Its convective potential part.
    pub j_pot: [f64; 3],
    /// Its interaction (virial) part.
    pub j_vir: [f64; 3],
    /// The energy current with the energy on site A.
    pub j_a: [f64; 3],
    /// The constraint virial `sum_i d_i . G_iB` (its trace part).
    pub constraint_virial: f64,
}

/// The currents of the synchronized state `s` with the detailed forces `f`
/// of its positions.
pub fn currents(s: &State, f: &Forces) -> Currents {
    let n = s.len();
    let (ma, mb) = (s.mech.m_a, s.mech.m_b);
    let m = ma + mb;
    let mut c = Currents::default();
    // kinetic parts and constraint virial
    let g = constraint_forces(s, f);
    let mut e_mol = vec![0.0; n];
    for i in 0..n {
        let (va, vb) = (s.vel_a[i], s.vel_b[i]);
        let v = s.com_velocity(i);
        let d = s.bond[i];
        for p in 0..3 {
            for q in 0..3 {
                c.pv_site[3 * p + q] += ma * va[p] * va[q] + mb * vb[p] * vb[q] + d[p] * g[i][q];
                c.pv_mol[3 * p + q] += m * v[p] * v[q];
            }
        }
        c.constraint_virial += dot(d, g[i]);
        let k = 0.5 * (ma * dot(va, va) + mb * dot(vb, vb));
        let u = f.epot_mol.get(i).copied().unwrap_or(0.0);
        e_mol[i] = k + u;
        for q in 0..3 {
            c.j_kin[q] += k * v[q];
            c.j_pot[q] += u * v[q];
            c.j_a[q] += (k + u) * va[q];
        }
    }
    for p in 0..3 {
        for q in 0..3 {
            c.pv_site[3 * p + q] += f.virial_site[p][q];
            c.pv_mol[3 * p + q] += f.virial_mol[p][q];
        }
    }
    for rec in &f.pairs {
        let (i, j) = (rec.i as usize, rec.j as usize);
        let p_ij = dot(rec.f[2], s.vel_a[j]) + dot(rec.f[3], s.vel_b[j]); // power into j
        let p_ji = dot(rec.f[0], s.vel_a[i]) + dot(rec.f[1], s.vel_b[i]); // power into i
        let w = 0.5 * (p_ij - p_ji);
        for q in 0..3 {
            c.j_vir[q] += rec.x_ij[q] * w;
            c.j_a[q] += rec.r_ij[q] * w;
        }
    }
    for q in 0..3 {
        c.j[q] = c.j_kin[q] + c.j_pot[q] + c.j_vir[q];
    }
    c
}

/// `sum_i X_i e_i` with the unwrapped centres (for the conservation test
/// of the energy current in an isolated, non-wrapping cluster).
pub fn energy_moment(s: &State, f: &Forces) -> [f64; 3] {
    let (ma, mb) = (s.mech.m_a, s.mech.m_b);
    let mut out = [0.0; 3];
    for i in 0..s.len() {
        let (va, vb) = (s.vel_a[i], s.vel_b[i]);
        let e = 0.5 * (ma * dot(va, va) + mb * dot(vb, vb)) + f.epot_mol[i];
        let x = s.com_unwrapped(i);
        for q in 0..3 {
            out[q] += x[q] * e;
        }
    }
    out
}

/// The scalar pressure `tr(P V) / (3 V)` of a `P V` tensor.
pub fn pressure(pv: &[f64; 9], volume: f64) -> f64 {
    (pv[0] + pv[4] + pv[8]) / (3.0 * volume)
}

/// `sum_i m_s (r_s - X_i)(v_s - V_i)` summed over sites, whose time
/// derivative is the difference of the two pressure forms (a test helper).
pub fn internal_moment(s: &State) -> [f64; 9] {
    let (ma, mb) = (s.mech.m_a, s.mech.m_b);
    let c = s.mech.com_fraction();
    let mut out = [0.0; 9];
    for i in 0..s.len() {
        let v = s.com_velocity(i);
        let d = s.bond[i];
        let ra = d.map(|x| -c * x);
        let rb = d.map(|x| (1.0 - c) * x);
        let ua = sub(s.vel_a[i], v);
        let ub = sub(s.vel_b[i], v);
        for p in 0..3 {
            for q in 0..3 {
                out[3 * p + q] += ma * ra[p] * ua[q] + mb * rb[p] * ub[q];
            }
        }
    }
    out
}
