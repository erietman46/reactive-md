//! The KickAnchored pair potential of the two-bead NO2 rods, with the
//! KickQuintic on-axis double well (the model of
//! `docs/kick-anchored.md`, after "KickAnchored two-bead NO2 model for 2
//! NO2 <-> N2O4 with a KickQuintic double well").
//!
//! Each molecule is a rigid rod of two beads `A` and `B` (mass `m/2`
//! each, `|A - B| = 2 l`, `crate::md::molecules`). Its Lennard-Jones
//! centre and its chemical-bond anchor are massless virtual sites:
//!
//! ```text
//! c = (A + B) / 2,        a = c + d e,        e = (A - B) / 2l.
//! ```
//!
//! This module only sees the two virtual sites: a pair `i, j` interacts
//! through the centre displacement `R = c_j - c_i` and the anchor
//! displacement `s = a_j - a_i = R + d (e_j - e_i)`, `R = |R|`, `s =
//! |s|`:
//!
//! ```text
//! U(R, s) = u_LJ(R) + w(s),
//! w(s)    = U_axis(s + 2d) - u_LJ(s + 2d)   for s < s_c = 2^(1/6) sigma - 2d,   0 beyond.
//! ```
//!
//! When the anchors face each other (`s = R - 2d`) the LJ terms cancel
//! and `U = U_axis(R)`; any other orientation has `s + 2d > R` and pays
//! the misalignment penalty `u_LJ(R) - u_LJ(s + 2d) + U_axis(s + 2d) -
//! U_axis(R)`. Since `s >= R - 2d`, every pair at `R >= 2^(1/6) sigma` is
//! exactly plain Lennard-Jones.
//!
//! **The on-axis double well.** With `x = r^2` and the three nodes
//! `x_1 = r_b^2`, `x_2 = r_h^2`, `x_3 = r_m^2` (`r_m = 2^(1/6) sigma`, the
//! LJ minimum),
//!
//! ```text
//!              { -delta + A [(r_b / r)^6 - 1]^2      r <= r_b   (r^-12 inner wall)
//! U_axis(r) =  { H_1(r^2)                            r_b < r < r_h
//!              { H_2(r^2)                            r_h <= r < r_m
//!              { u_LJ(r)                             r >= r_m
//!
//! H_i(x) = E_i + (E_{i+1} - E_i) S(t) + q_i0 t^2 (1 - t)^3 / 2 + q_i1 t^3 (1 - t)^2 / 2,
//! t = (x - x_i) / L_i,  L_i = x_{i+1} - x_i,  S(t) = t^3 (10 - 15 t + 6 t^2),
//! ```
//!
//! with `(E_1, E_2, E_3) = (-delta, E_h, -epsilon)` and the end
//! curvatures in `x`: `q_10 = kappa_b L_1^2`, `q_11 = -kappa_h L_1^2`,
//! `q_20 = -kappa_h L_2^2`, `q_21 = kappa_f L_2^2`,
//!
//! ```text
//! kappa_b = 10 |E_h + delta| / L_1^2,   kappa_h = min(4 kappa_f / 9, kappa_b),
//! kappa_f = u_LJ''(r_m) / (4 r_m^2),    A = kappa_b r_b^4 / 18.
//! ```
//!
//! Every quintic has zero slope at both ends and matches value and
//! curvature there, so `U_axis` and `w` are C2; `w` goes to zero with
//! zero slope and curvature at `s_c`. `U_axis` has no extremum but its
//! three nodes as long as `E_h > E_h^min = [3/4 (|q_20| + q_21) -
//! sqrt(|q_20| q_21)] / 15 - epsilon`
//! ([`KickAnchoredParams::barrier_energy_min`], a fixed point since
//! `kappa_h` depends on `E_h` through `kappa_b`).
//!
//! **Forces.** With `u_R = dU/dR = u_LJ'(R)` (tail included) and `u_s =
//! dU/ds = w'(s)`, the forces on the virtual sites of `i` are `u_R R^` on
//! the centre and `u_s s^` on the anchor; their negatives act on `j`.
//! `crate::md::anchor_forces` spreads them onto the beads. The anchor
//! force is exactly zero for `s >= s_c`.
//!
//! **Cut-off.** The cut-off `r_c` of the centre distance must lie beyond
//! `r_m`, so the tail shifts ([`AnchorTail`]) are plain-LJ values,
//! computed once. They act on `u_LJ(R)` only; `w` uses the plain `u_LJ`.
//!
//! **Virial.** The site virial tensor of the virtual sites is `W = R ⊗
//! f_j,centre + s ⊗ f_j,anchor = -(u_R / R) R ⊗ R - (u_s / s) s ⊗ s`
//! (symmetric; the Lennard-Jones and the anchor parts are the "core"
//! and "patch" terms of the stress tensor), `tr W = -R u_R - s u_s`: the
//! convention of `crate::energy::forces`. The virtual sites are linear
//! combinations of the beads with weights summing to one, so the bead
//! virial is the same tensor.
//!
//! Units: lengths in Angstrom, energies in Kelvin, forces in
//! Kelvin/Angstrom.

use crate::system::norm2;

/// The NO2 size `sigma` in Angstrom (Polat et al. 2024).
pub const NO2_SIGMA: f64 = 3.727;

/// The NO2 well depth `epsilon / k_B` in Kelvin (Polat et al. 2024).
pub const NO2_EPSILON: f64 = 262.17;

/// `2^(1/6)`: the LJ minimum in units of `sigma`.
pub const LJ_MINIMUM: f64 = 1.122_462_048_309_373;

crate::input::input_enum! {
    /// The treatment of the Lennard-Jones tail at the cut-off `r_c` (the
    /// input's `ForceField.Tail`).
    #[derive(Default)]
    pub enum AnchorTail {
        /// Cut at `r_c`: the energy jumps there.
        Truncated = "Truncated",
        /// Shifted by `u_LJ(r_c)`: the energy is continuous, the force
        /// jumps.
        Shifted = "Shifted",
        /// Shifted by `u_LJ(r_c) + (R - r_c) u_LJ'(r_c)`: energy and force
        /// are continuous at `r_c`.
        #[default]
        ShiftedForce = "ShiftedForce",
    }
}

/// The parameters of a KickAnchored potential, validated by
/// [`KickAnchored::new`]. Lengths in Angstrom, energies in Kelvin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KickAnchoredParams {
    /// `sigma`: the Lennard-Jones size.
    pub sigma: f64,
    /// `epsilon`: the Lennard-Jones depth.
    pub epsilon: f64,
    /// `d`: the anchor offset from the centre along the rod.
    pub anchor_offset: f64,
    /// `delta`: the depth of the on-axis bond minimum.
    pub bond_depth: f64,
    /// `r_b`: the on-axis bond minimum.
    pub bond_length: f64,
    /// `r_h`: the on-axis barrier node.
    pub barrier_length: f64,
    /// `E_h`: the energy of the barrier node (above
    /// [`KickAnchoredParams::barrier_energy_min`]).
    pub barrier_energy: f64,
    /// The cut-off `r_c` of the centre distance.
    pub cutoff: f64,
    /// The tail treatment at the cut-off.
    pub tail: AnchorTail,
}

/// The curvature `kappa_f = u_LJ''(r_m) / (4 r_m^2)` of the LJ minimum in
/// `x = r^2`.
fn lj_curvature(sigma: f64, epsilon: f64) -> f64 {
    let rm = LJ_MINIMUM * sigma;
    let q = sigma / rm;
    let second = 4.0 * epsilon * (156.0 * q.powi(12) - 42.0 * q.powi(6)) / (rm * rm);
    second / (4.0 * rm * rm)
}

impl KickAnchoredParams {
    /// The NO2 model in reduced units (`sigma = epsilon = 1`, Table 1 of
    /// the model description), with the cut-off `2.5 sigma` and a
    /// shifted-force tail.
    pub fn no2_reduced() -> KickAnchoredParams {
        KickAnchoredParams {
            sigma: 1.0,
            epsilon: 1.0,
            anchor_offset: 0.028_58,
            bond_depth: 28.1808,
            bond_length: 0.644_86,
            barrier_length: 0.744_86,
            barrier_energy: -0.7434,
            cutoff: 2.5,
            tail: AnchorTail::ShiftedForce,
        }
    }

    /// The NO2 model in Angstrom and Kelvin:
    /// [`KickAnchoredParams::no2_reduced`] scaled by [`NO2_SIGMA`] and
    /// [`NO2_EPSILON`].
    pub fn no2_baseline() -> KickAnchoredParams {
        KickAnchoredParams::no2_reduced().scaled(NO2_SIGMA, NO2_EPSILON)
    }

    /// These parameters with every length times `length` and every
    /// energy times `energy` (reduced units to physical ones).
    #[must_use]
    pub fn scaled(self, length: f64, energy: f64) -> KickAnchoredParams {
        KickAnchoredParams {
            sigma: self.sigma * length,
            epsilon: self.epsilon * energy,
            anchor_offset: self.anchor_offset * length,
            bond_depth: self.bond_depth * energy,
            bond_length: self.bond_length * length,
            barrier_length: self.barrier_length * length,
            barrier_energy: self.barrier_energy * energy,
            cutoff: self.cutoff * length,
            tail: self.tail,
        }
    }

    /// The centre distance `r_m = 2^(1/6) sigma` at and beyond which every
    /// pair is plain Lennard-Jones.
    pub fn plain_lj_distance(&self) -> f64 {
        LJ_MINIMUM * self.sigma
    }

    /// The anchor distance `s_c = 2^(1/6) sigma - 2d` at and beyond which
    /// `w = 0`.
    pub fn anchor_reach(&self) -> f64 {
        self.plain_lj_distance() - 2.0 * self.anchor_offset
    }

    /// The curvatures `(kappa_b, kappa_h)` in `x = r^2` at the bond
    /// minimum and the barrier node for the barrier energy `eh`.
    fn curvatures(&self, eh: f64) -> (f64, f64) {
        let l1 = self.barrier_length.powi(2) - self.bond_length.powi(2);
        let kb = 10.0 * (eh + self.bond_depth).abs() / (l1 * l1);
        let kh = (4.0 / 9.0 * lj_curvature(self.sigma, self.epsilon)).min(kb);
        (kb, kh)
    }

    /// The KickQuintic bound `E_h^min`: the smallest barrier energy for
    /// which the outer quintic falls monotonically from `r_h` into the LJ
    /// well (the fixed point of `E = [3/4 (|q_20| + q_21) - sqrt(|q_20|
    /// q_21)] / 15 - epsilon`, `q_20` depending on `E` through
    /// `kappa_h`), in Kelvin.
    pub fn barrier_energy_min(&self) -> f64 {
        let l2 = self.plain_lj_distance().powi(2) - self.barrier_length.powi(2);
        let kf = lj_curvature(self.sigma, self.epsilon);
        let bound = |eh: f64| {
            let (_, kh) = self.curvatures(eh);
            let (q0, q2) = (kh * l2 * l2, kf * l2 * l2);
            (0.75 * (q0 + q2) - (q0 * q2).sqrt()) / 15.0 - self.epsilon
        };
        let at_zero = bound(0.0);
        if self.curvatures(at_zero).0 >= 4.0 / 9.0 * kf {
            return at_zero;
        }
        // eh - bound(eh) rises through zero: bisect, as the generator does.
        let (mut lo, mut hi) = (-self.epsilon, 50.0 * self.epsilon);
        while hi - bound(hi) <= 0.0 {
            hi *= 2.0;
        }
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid - bound(mid) > 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        hi
    }
}

/// The energy and forces of one pair (see
/// [`KickAnchored::forces_virial_energy`]). The forces on centre `j` and
/// anchor `j` are the negatives of those on `i`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct AnchorPair {
    /// The pair energy in Kelvin, tail treatment included.
    pub upot: f64,
    /// The force on centre `i`, `u_R R^`, in Kelvin/Angstrom.
    pub f_core: [f64; 3],
    /// The force on anchor `i`, `u_s s^`, in Kelvin/Angstrom.
    pub f_patch: [f64; 3],
    /// The site virial tensor `W` in Kelvin (symmetric, see the module
    /// documentation).
    pub virial: [[f64; 3]; 3],
    /// Its trace `-R u_R - s u_s`, the scalar virial of
    /// `crate::energy::forces`.
    pub vir: f64,
}

/// The precomputed KickAnchored pair kernel: the derived constants
/// folded in, so the plain-LJ region (most pairs of a fluid) costs one
/// division and no square root.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KickAnchored {
    params: KickAnchoredParams,
    /// `d`, `2d`.
    d: f64,
    two_d: f64,
    /// `r_c^2`.
    rc2: f64,
    /// `s_c` and its square: at and beyond it `w = 0`.
    sc: f64,
    sc2: f64,
    /// `4 epsilon sigma^12` and `4 epsilon sigma^6`.
    lj12: f64,
    lj6: f64,
    /// The nodes `x_1 = r_b^2`, `x_2 = r_h^2`, `x_3 = r_m^2`.
    x1: f64,
    x2: f64,
    x3: f64,
    /// `1 / L_1`, `1 / L_2`.
    inv_l1: f64,
    inv_l2: f64,
    /// The polynomial coefficients of `H_1` and `H_2` in `t`.
    h1: [f64; 6],
    h2: [f64; 6],
    /// `delta` and the wall prefactor `A`.
    delta: f64,
    wall: f64,
    /// `kappa_b`, `kappa_h`, `kappa_f`.
    kappa: [f64; 3],
    /// The tail: `r_c`, the energy shift `u_LJ(r_c)` (0 when truncated)
    /// and the shifted-force slope `u_LJ'(r_c)` (0 unless shifted-force).
    rc: f64,
    energy_shift: f64,
    force_shift: f64,
}

/// The coefficients in `t` of the quintic from `(x_1, e_1)` to `(x_2,
/// e_2)` with zero slope at both ends and the curvatures `c_1`, `c_2` in
/// `x` there.
fn quintic(x1: f64, e1: f64, c1: f64, x2: f64, e2: f64, c2: f64) -> [f64; 6] {
    let l = x2 - x1;
    let de = e2 - e1;
    let h1 = 0.5 * c1 * l * l;
    let h2 = 0.5 * c2 * l * l;
    [
        e1,
        0.0,
        h1,
        10.0 * de - 3.0 * h1 + h2,
        -15.0 * de + 3.0 * h1 - 2.0 * h2,
        6.0 * de - h1 + h2,
    ]
}

/// The polynomial `c` at `t` and its derivative in `t`.
#[inline]
fn horner(c: &[f64; 6], t: f64) -> (f64, f64) {
    let value = c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * (c[4] + t * c[5]))));
    let slope = c[1] + t * (2.0 * c[2] + t * (3.0 * c[3] + t * (4.0 * c[4] + t * 5.0 * c[5])));
    (value, slope)
}

/// `c v`.
#[inline]
fn scale(c: f64, v: [f64; 3]) -> [f64; 3] {
    [c * v[0], c * v[1], c * v[2]]
}

/// The pair energy and its force coefficients inside the cut-off:
/// `u`, `u_R / R` and `u_s / s`.
#[derive(Debug, Clone, Copy)]
struct Terms {
    u: f64,
    u_r_over_r: f64,
    u_s_over_s: f64,
}

impl KickAnchored {
    /// The kernel of the parameters `p`.
    ///
    /// # Errors
    ///
    /// `Error KickAnchored !!! ...`: a non-finite parameter; `sigma`,
    /// `epsilon`, `delta`, `d` or `r_b` not positive; not `r_b < r_h <
    /// 2^(1/6) sigma`; `2d` not below `2^(1/6) sigma`; `E_h` not above the
    /// KickQuintic bound `E_h^min` (the double well would have extra
    /// extrema); a cut-off not beyond `2^(1/6) sigma`.
    pub fn new(p: KickAnchoredParams) -> Result<KickAnchored, String> {
        let err = |msg: String| Err(format!("Error KickAnchored !!! {msg}"));
        let named = [
            ("sigma", p.sigma),
            ("epsilon", p.epsilon),
            ("bond_depth", p.bond_depth),
            ("anchor_offset", p.anchor_offset),
            ("bond_length", p.bond_length),
            ("barrier_length", p.barrier_length),
            ("barrier_energy", p.barrier_energy),
            ("cutoff", p.cutoff),
        ];
        for (name, value) in named {
            if !value.is_finite() {
                return err(format!("{name} must be a finite number, not {value}"));
            }
        }
        for (name, value) in &named[..5] {
            if *value <= 0.0 {
                return err(format!("{name} must be positive"));
            }
        }
        let rm = p.plain_lj_distance();
        if !(p.bond_length < p.barrier_length && p.barrier_length < rm) {
            return err(format!(
                "Need bond_length < barrier_length < 2^(1/6) sigma = {rm}, not {} and {}",
                p.bond_length, p.barrier_length
            ));
        }
        if 2.0 * p.anchor_offset >= rm {
            return err(format!(
                "Twice the anchor_offset {} must lie below 2^(1/6) sigma = {rm}",
                p.anchor_offset
            ));
        }
        let eh_min = p.barrier_energy_min();
        if p.barrier_energy <= eh_min {
            return err(format!(
                "The barrier_energy {} must exceed the KickQuintic bound E_h^min = {eh_min}: below it U_axis has extra extrema",
                p.barrier_energy
            ));
        }
        if p.cutoff <= rm {
            return err(format!(
                "The cutoff {} must lie beyond 2^(1/6) sigma = {rm}, where every pair is plain Lennard-Jones",
                p.cutoff
            ));
        }

        let sigma6 = p.sigma.powi(6);
        let (x1, x2, x3) = (p.bond_length.powi(2), p.barrier_length.powi(2), rm * rm);
        let (kb, kh) = p.curvatures(p.barrier_energy);
        let kf = lj_curvature(p.sigma, p.epsilon);
        let sc = p.anchor_reach();
        let mut kernel = KickAnchored {
            params: p,
            d: p.anchor_offset,
            two_d: 2.0 * p.anchor_offset,
            rc2: p.cutoff * p.cutoff,
            sc,
            sc2: sc * sc,
            lj12: 4.0 * p.epsilon * sigma6 * sigma6,
            lj6: 4.0 * p.epsilon * sigma6,
            x1,
            x2,
            x3,
            inv_l1: 1.0 / (x2 - x1),
            inv_l2: 1.0 / (x3 - x2),
            h1: quintic(x1, -p.bond_depth, kb, x2, p.barrier_energy, -kh),
            h2: quintic(x2, p.barrier_energy, -kh, x3, -p.epsilon, kf),
            delta: p.bond_depth,
            wall: kb * x1 * x1 / 18.0,
            kappa: [kb, kh, kf],
            rc: p.cutoff,
            energy_shift: 0.0,
            force_shift: 0.0,
        };
        let (u_rc, du_rc) = kernel.lj(p.cutoff);
        if p.tail != AnchorTail::Truncated {
            kernel.energy_shift = u_rc;
        }
        if p.tail == AnchorTail::ShiftedForce {
            kernel.force_shift = du_rc;
        }
        Ok(kernel)
    }

    /// The NO2 kernel in Angstrom and Kelvin
    /// ([`KickAnchoredParams::no2_baseline`]).
    ///
    /// # Panics
    ///
    /// Never: the baseline is valid.
    pub fn no2_baseline() -> KickAnchored {
        KickAnchored::new(KickAnchoredParams::no2_baseline()).expect("the NO2 baseline is valid")
    }

    /// The kernel without its bond correction: plain Lennard-Jones of the
    /// centres (`w = 0` for every anchor distance), cut at `cutoff` with
    /// the tail `tail`. The anchors feel no force: the benchmark of rigid
    /// rods against point particles (and the ideal gas of noninteracting
    /// rods when `epsilon` is tiny).
    ///
    /// # Panics
    ///
    /// For parameters [`KickAnchored::new`] rejects with the NO2 well
    /// scaled to them, e.g. a cut-off not beyond `2^(1/6) sigma`.
    pub fn lennard_jones(sigma: f64, epsilon: f64, cutoff: f64, tail: AnchorTail) -> KickAnchored {
        let params = KickAnchoredParams {
            cutoff: cutoff / sigma,
            tail,
            ..KickAnchoredParams::no2_reduced()
        }
        .scaled(sigma, epsilon);
        let mut kernel = KickAnchored::new(params).expect("a valid Lennard-Jones limit");
        kernel.sc = 0.0;
        kernel.sc2 = 0.0;
        kernel
    }

    /// The parameters of the kernel.
    pub fn params(&self) -> &KickAnchoredParams {
        &self.params
    }

    /// The anchor offset `d` in Angstrom.
    pub fn anchor_offset(&self) -> f64 {
        self.d
    }

    /// The Lennard-Jones size `sigma` in Angstrom.
    pub fn sigma(&self) -> f64 {
        self.params.sigma
    }

    /// The cut-off radius `r_c` of the centre distance in Angstrom.
    pub fn cutoff(&self) -> f64 {
        self.rc
    }

    /// The tail treatment.
    pub fn tail(&self) -> AnchorTail {
        self.params.tail
    }

    /// The curvatures `[kappa_b, kappa_h, kappa_f]` in `x = r^2`, in
    /// Kelvin/Angstrom^4.
    pub fn curvatures(&self) -> [f64; 3] {
        self.kappa
    }

    /// The prefactor `A` of the inner wall in Kelvin.
    pub fn wall_prefactor(&self) -> f64 {
        self.wall
    }

    /// The anchor distance `r_h - 2d` in Angstrom of the on-axis barrier
    /// node: below it the facing anchors are inside the bonded basin
    /// (a chemical bond).
    pub fn barrier_anchor_distance(&self) -> f64 {
        self.params.barrier_length - self.two_d
    }

    /// The anchor distance `s_c` in Angstrom at and beyond which `w = 0`:
    /// the anchors no longer act.
    pub fn anchor_reach(&self) -> f64 {
        self.sc
    }

    /// The pair energy in Kelvin of the on-axis bond minimum: the anchors
    /// facing (`s = r_b - 2d`) at the centre distance `r_b`, tail shift
    /// included (`-delta` less the small shifts).
    pub fn bond_minimum(&self) -> f64 {
        let rb = self.params.bond_length;
        self.energy_rs(rb, rb - self.two_d)
    }

    /// The plain Lennard-Jones energy and its derivative at `r`, no tail.
    #[inline]
    fn lj(&self, r: f64) -> (f64, f64) {
        let t = self.lj_terms(r * r);
        (t.u, t.u_r_over_r * r)
    }

    /// The on-axis profile `U_axis(r)` and its derivative `dU_axis/dr`.
    #[inline]
    pub fn axis(&self, r: f64) -> (f64, f64) {
        let x = r * r;
        if x >= self.x3 {
            return self.lj(r);
        }
        if x <= self.x1 {
            let y = self.x1 / x;
            let y = y * y * y;
            return (
                -self.delta + self.wall * (y - 1.0) * (y - 1.0),
                -12.0 * self.wall * (y - 1.0) * y / r,
            );
        }
        let (coefficients, x0, inv_l) = if x < self.x2 {
            (&self.h1, self.x1, self.inv_l1)
        } else {
            (&self.h2, self.x2, self.inv_l2)
        };
        let (value, slope) = horner(coefficients, (x - x0) * inv_l);
        (value, slope * inv_l * 2.0 * r)
    }

    /// The bond correction `w(s)` and its derivative `w'(s)`: zero at
    /// and beyond `s_c`.
    #[inline]
    pub fn bond_correction(&self, s: f64) -> (f64, f64) {
        if s >= self.sc {
            return (0.0, 0.0);
        }
        let r = s + self.two_d;
        let (axis, daxis) = self.axis(r);
        let (lj, dlj) = self.lj(r);
        (axis - lj, daxis - dlj)
    }

    /// The energy, the forces on centre `i` and anchor `i` and the site
    /// virial of the pair with centre displacement `r = c_j - c_i`
    /// (minimum image) and orientations `e_i`, `e_j` (unit vectors). All
    /// zero at and beyond the cut-off.
    #[inline]
    pub fn forces_virial_energy(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> AnchorPair {
        self.forces_virial_energy_sites(r, self.anchor_displacement(r, e_i, e_j))
    }

    /// [`KickAnchored::forces_virial_energy`] from the centre displacement
    /// `r = c_j - c_i` and the anchor displacement `s = a_j - a_i`.
    #[inline]
    pub fn forces_virial_energy_sites(&self, r: [f64; 3], s: [f64; 3]) -> AnchorPair {
        let r2 = norm2(r);
        if r2 >= self.rc2 {
            return AnchorPair::default();
        }
        let s2 = norm2(s);
        let t = self.terms(r2, s2);
        let f_core = scale(t.u_r_over_r, r);
        let f_patch = scale(t.u_s_over_s, s);
        // Products of components first, so the tensor is exactly
        // symmetric.
        let virial = std::array::from_fn(|a| {
            std::array::from_fn(|b| -(r[a] * r[b] * t.u_r_over_r + s[a] * s[b] * t.u_s_over_s))
        });
        AnchorPair {
            upot: t.u,
            f_core,
            f_patch,
            virial,
            vir: -(t.u_r_over_r * r2 + t.u_s_over_s * s2),
        }
    }

    /// The pair energy alone (Monte Carlo), arguments as in
    /// [`KickAnchored::forces_virial_energy`].
    #[inline]
    pub fn energy(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> f64 {
        self.energy_sites(r, self.anchor_displacement(r, e_i, e_j))
    }

    /// The pair energy alone from the centre and anchor displacements.
    #[inline]
    pub fn energy_sites(&self, r: [f64; 3], s: [f64; 3]) -> f64 {
        let r2 = norm2(r);
        if r2 >= self.rc2 {
            return 0.0;
        }
        self.terms(r2, norm2(s)).u
    }

    /// The pair energy `U(R, s)` (tail treatment included) at the centre
    /// distance `r` and the anchor distance `s`.
    pub fn energy_rs(&self, r: f64, s: f64) -> f64 {
        self.energy_sites([r, 0.0, 0.0], [s, 0.0, 0.0])
    }

    /// `s = r + d (e_j - e_i)`.
    #[inline]
    pub fn anchor_displacement(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|k| r[k] + self.d * (e_j[k] - e_i[k]))
    }

    /// The energy and force coefficients inside the cut-off at the squared
    /// centre distance `r2` and squared anchor distance `s2`, tail
    /// included.
    #[inline]
    fn terms(&self, r2: f64, s2: f64) -> Terms {
        let mut t = self.lj_terms(r2);
        t.u -= self.energy_shift;
        if self.force_shift != 0.0 {
            let r = r2.sqrt();
            t.u -= (r - self.rc) * self.force_shift;
            t.u_r_over_r -= self.force_shift / r;
        }
        // Comparing squares keeps the square root of s out of the
        // plain-LJ region.
        if s2 < self.sc2 {
            let s = s2.sqrt();
            let (w, dw) = self.bond_correction(s);
            t.u += w;
            // s = 0 needs R <= 2d, a complete overlap; the direction s^
            // is undefined there.
            t.u_s_over_s = if s > 0.0 { dw / s } else { 0.0 };
        }
        t
    }

    /// Plain Lennard-Jones at the squared distance `r2`, no tail: a
    /// function of `r2` alone, so no square root.
    #[inline]
    fn lj_terms(&self, r2: f64) -> Terms {
        let inv2 = 1.0 / r2;
        let inv6 = inv2 * inv2 * inv2;
        Terms {
            u: inv6 * (self.lj12 * inv6 - self.lj6),
            u_r_over_r: -6.0 * inv2 * inv6 * (2.0 * self.lj12 * inv6 - self.lj6),
            u_s_over_s: 0.0,
        }
    }
}

#[cfg(test)]
mod tests;
