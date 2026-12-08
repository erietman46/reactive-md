//! The KickAnchored pair potential of the two-bead NO2 rods, with the
//! controlled-barrier on-axis double well (the model of
//! `docs/molecules.md`, after "KickAnchored two-bead NO2 model for 2 NO2
//! <-> N2O4 with a controlled-barrier double well").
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
//! the misalignment penalty. Since `s >= R - 2d`, every pair at `R >=
//! 2^(1/6) sigma` is exactly plain Lennard-Jones.
//!
//! **The on-axis double well** ([`AxisProfile`]) is temperature
//! independent and C2:
//!
//! ```text
//!              { E0 + A [(r0 / r)^p - 1]     r < r0 = 0.15 sigma           (repulsive core)
//! U_axis(r) =  { S(r)                        r0 <= r < r_m = 2^(1/6) sigma (quintic spline)
//!              { u_LJ(r)                     r >= r_m
//! ```
//!
//! `S` is the quintic Hermite spline through 98 knots `r_k = r0 + k h`
//! (`k = 0 ... 96`, `h = 0.01 sigma`) and `r_97 = r_m`, each with a
//! value, slope and curvature `(U_k, U_k', U_k'')`. On interval `i =
//! min(floor((r - r0) / h), 96)`, of width `h_i`, with `t = (r - r_i) /
//! h_i`, it is the Bernstein quintic with the control values
//!
//! ```text
//! c0 = U_i,  c1 = U_i + h_i U_i'/5,  c2 = U_i + 2 h_i U_i'/5 + h_i^2 U_i''/20,
//! c3 = U_{i+1} - 2 h_i U_{i+1}'/5 + h_i^2 U_{i+1}''/20,  c4 = U_{i+1} - h_i U_{i+1}'/5,  c5 = U_{i+1},
//! ```
//!
//! kept here in the power basis of `t` (Horner form). The closing knot
//! carries the LJ values at its minimum, `(-epsilon, 0, 72 2^(-1/3)
//! epsilon / sigma^2)`, and the core continues knot 0 with C2
//! continuity: `E0 = U_0`, `p = -r0 U_0'' / U_0' - 1`, `A = -r0 U_0' /
//! p`. The model is fully defined by `d` and the 97 tabulated knots: the
//! NO2 model and the 190 toy models of the controlled-barrier generator
//! (`models/controlled_barrier/`).
//!
//! **Cost.** Every interval is one 64-byte record (its start, its inverse
//! width and six coefficients: one cache line), found by one
//! multiplication and a saturating conversion, without a search and
//! without a branch. The pair kernel takes `r^2` and `s^2`: the plain-LJ
//! region (most pairs of a fluid) needs no square root of `s`; the
//! cut-off is applied as a mask (no data-dependent branch); only pairs
//! with `s < s_c` (a few percent) enter the spline.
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
//! convention of `crate::energy::forces`.
//!
//! Units: lengths in Angstrom, energies in Kelvin, forces in
//! Kelvin/Angstrom. The knot tables are in reduced units (`epsilon =
//! sigma = 1`) and scaled when the kernel is built.

use crate::system::norm2;
use std::sync::OnceLock;

/// The NO2 size `sigma` in Angstrom (Polat et al. 2024).
pub const NO2_SIGMA: f64 = 3.727;

/// The NO2 well depth `epsilon / k_B` in Kelvin (Polat et al. 2024).
pub const NO2_EPSILON: f64 = 262.17;

/// `2^(1/6)`: the LJ minimum in units of `sigma`.
pub const LJ_MINIMUM: f64 = 1.122_462_048_309_373;

/// The start `r0` of the spline grid in units of `sigma`.
pub const AXIS_GRID_START: f64 = 0.15;

/// The spacing `h` of the uniform spline grid in units of `sigma`.
pub const AXIS_GRID_STEP: f64 = 0.01;

/// The tabulated knots `k = 0 ... 96` (`r_k = r0 + k h`); the closing
/// knot `r_97 = r_m` is fixed.
pub const AXIS_KNOTS: usize = 97;

/// The intervals of the spline: 96 uniform ones and the closing one.
const AXIS_INTERVALS: usize = AXIS_KNOTS;

/// The anchor offset `d / sigma` of the NO2 model (Table 1).
pub const NO2_ANCHOR_OFFSET: f64 = 0.05589;

/// The bond criterion `R_c / sigma` of the NO2 model: the top of the
/// barrier of the free energy `F(R)`.
pub const NO2_BOND_CUTOFF: f64 = 0.86;

/// The anchor offset `d / sigma` of every controlled-barrier toy model.
pub const TOY_ANCHOR_OFFSET: f64 = 1e-4;

/// The bond criterion `R_c / sigma` of every controlled-barrier toy model.
pub const TOY_BOND_CUTOFF: f64 = 0.78;

/// The knot table of the NO2 model (Table A1 of the model description).
const NO2_KNOTS_CSV: &str = include_str!("../../models/controlled_barrier/NO2_Uaxis_knots.csv");

/// The 190 toy models of the controlled-barrier generator (D = 1, 1.5,
/// ... 10; B = 1 ... 10, in `k_B T*` with `k_B T* = epsilon`).
const TOY_MODELS_CSV: &str =
    include_str!("../../models/controlled_barrier/toy_models_D1-10_B1-10.csv");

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

/// The on-axis profile `U_axis` in reduced units (`epsilon = sigma = 1`):
/// the value, slope and curvature `(U_k, U_k', U_k'')` at the knots `r_k
/// = 0.15 + 0.01 k`, `k = 0 ... 96`. The closing knot at `r_m` and the
/// core follow from them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxisProfile {
    /// `[U_k, U_k', U_k'']` per knot.
    pub knots: [[f64; 3]; AXIS_KNOTS],
}

/// A tabulated toy model of the controlled-barrier generator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ToyModel {
    /// The well depth `D` in `k_B T*` (`= epsilon`).
    pub depth: f64,
    /// The barrier `B` in `k_B T*`.
    pub barrier: f64,
    /// Its profile.
    pub axis: AxisProfile,
}

/// Parse `name,...` CSV rows of numbers, skipping the header.
fn csv_rows(text: &str) -> impl Iterator<Item = Vec<f64>> + '_ {
    text.lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            l.split(',')
                .map(|x| x.trim().parse::<f64>().expect("a number in a model table"))
                .collect()
        })
}

impl AxisProfile {
    /// The NO2 model (Table A1).
    ///
    /// # Panics
    ///
    /// Never: the embedded table is checked by the tests.
    pub fn no2() -> AxisProfile {
        static NO2: OnceLock<AxisProfile> = OnceLock::new();
        *NO2.get_or_init(|| {
            let mut knots = [[0.0; 3]; AXIS_KNOTS];
            let mut seen = 0;
            for row in csv_rows(NO2_KNOTS_CSV) {
                knots[row[0] as usize] = [row[2], row[3], row[4]];
                seen += 1;
            }
            assert_eq!(seen, AXIS_KNOTS, "the NO2 knot table");
            AxisProfile { knots }
        })
    }

    /// The 190 toy models of the controlled-barrier generator, in the
    /// order of the table (by `D`, then `B`).
    ///
    /// # Panics
    ///
    /// Never: the embedded table is checked by the tests.
    pub fn toy_models() -> &'static [ToyModel] {
        static TOYS: OnceLock<Vec<ToyModel>> = OnceLock::new();
        TOYS.get_or_init(|| {
            csv_rows(TOY_MODELS_CSV)
                .map(|row| {
                    // D, B, core E0, A, p, then (U, U', U'') per knot.
                    assert_eq!(row.len(), 5 + 3 * AXIS_KNOTS, "a toy model row");
                    let knots =
                        std::array::from_fn(|k| [row[5 + 3 * k], row[6 + 3 * k], row[7 + 3 * k]]);
                    ToyModel {
                        depth: row[0],
                        barrier: row[1],
                        axis: AxisProfile { knots },
                    }
                })
                .collect()
        })
    }

    /// The toy model of well depth `depth` and barrier `barrier` (in
    /// `k_B T*`).
    ///
    /// # Errors
    ///
    /// `Error KickAnchored !!! ...` when the table has no such model.
    pub fn toy(depth: f64, barrier: f64) -> Result<AxisProfile, String> {
        AxisProfile::toy_models()
            .iter()
            .find(|m| (m.depth - depth).abs() < 1e-9 && (m.barrier - barrier).abs() < 1e-9)
            .map(|m| m.axis)
            .ok_or_else(|| {
                format!(
                    "Error KickAnchored !!! No tabulated toy model D = {depth}, B = {barrier}: D = 1, 1.5, ... 10 and B = 1, 2, ... 10"
                )
            })
    }

    /// The model called `name`: `NO2` or `D=<D>,B=<B>` (a toy model).
    /// Returns the profile, the anchor offset and the bond criterion in
    /// units of `sigma`.
    ///
    /// # Errors
    ///
    /// `Error KickAnchored !!! ...` for another name.
    pub fn named(name: &str) -> Result<(AxisProfile, f64, f64), String> {
        let clean: String = name.chars().filter(|c| !c.is_whitespace()).collect();
        if clean.eq_ignore_ascii_case("NO2") {
            return Ok((AxisProfile::no2(), NO2_ANCHOR_OFFSET, NO2_BOND_CUTOFF));
        }
        let bad = || {
            format!(
                "Error KickAnchored !!! Unknown AxisModel {name:?}: NO2 or D=<D>,B=<B> (a toy model, e.g. D=4,B=3)"
            )
        };
        let mut depth = None;
        let mut barrier = None;
        for part in clean.split(',') {
            let (key, value) = part.split_once('=').ok_or_else(bad)?;
            let value: f64 = value.parse().map_err(|_| bad())?;
            match key {
                "D" | "d" => depth = Some(value),
                "B" | "b" => barrier = Some(value),
                _ => return Err(bad()),
            }
        }
        let (Some(d), Some(b)) = (depth, barrier) else {
            return Err(bad());
        };
        Ok((AxisProfile::toy(d, b)?, TOY_ANCHOR_OFFSET, TOY_BOND_CUTOFF))
    }

    /// The closing knot `(U, U', U'')` at `r_m` in reduced units: the LJ
    /// minimum.
    pub fn closing_knot() -> [f64; 3] {
        [-1.0, 0.0, 72.0 * 2f64.powf(-1.0 / 3.0)]
    }

    /// The core `(E0, A, p)` in reduced units: the C2 continuation of knot
    /// 0.
    pub fn core(&self) -> (f64, f64, f64) {
        let [u, du, d2u] = self.knots[0];
        let p = -AXIS_GRID_START * d2u / du - 1.0;
        (u, -AXIS_GRID_START * du / p, p)
    }

    /// The position `r_k` of knot `k = 0 ... 97` in units of `sigma`.
    pub fn knot_position(k: usize) -> f64 {
        if k >= AXIS_KNOTS {
            LJ_MINIMUM
        } else {
            AXIS_GRID_START + AXIS_GRID_STEP * k as f64
        }
    }
}

/// The parameters of a KickAnchored potential, validated by
/// [`KickAnchored::new`]. Lengths in Angstrom, energies in Kelvin; the
/// profile is reduced and scaled by `sigma` and `epsilon`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KickAnchoredParams {
    /// `sigma`: the Lennard-Jones size.
    pub sigma: f64,
    /// `epsilon`: the Lennard-Jones depth.
    pub epsilon: f64,
    /// `d`: the anchor offset from the centre along the rod.
    pub anchor_offset: f64,
    /// The on-axis double well (reduced units).
    pub axis: AxisProfile,
    /// The bond criterion `R_c` of the model: a pair at a centre distance
    /// below it is bonded (the default of the AVBMC bonded region).
    pub bond_cutoff: f64,
    /// The cut-off `r_c` of the centre distance.
    pub cutoff: f64,
    /// The tail treatment at the cut-off.
    pub tail: AnchorTail,
}

impl KickAnchoredParams {
    /// The NO2 model in reduced units (`sigma = epsilon = 1`, Table 1 of
    /// the model description), with the cut-off `2.5 sigma` and a
    /// shifted-force tail.
    pub fn no2_reduced() -> KickAnchoredParams {
        KickAnchoredParams {
            sigma: 1.0,
            epsilon: 1.0,
            anchor_offset: NO2_ANCHOR_OFFSET,
            axis: AxisProfile::no2(),
            bond_cutoff: NO2_BOND_CUTOFF,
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

    /// The toy model `D`, `B` of the controlled-barrier generator in
    /// reduced units (cut-off `2.5 sigma`, shifted-force tail).
    ///
    /// # Errors
    ///
    /// No such tabulated model.
    pub fn toy_reduced(depth: f64, barrier: f64) -> Result<KickAnchoredParams, String> {
        Ok(KickAnchoredParams {
            anchor_offset: TOY_ANCHOR_OFFSET,
            axis: AxisProfile::toy(depth, barrier)?,
            bond_cutoff: TOY_BOND_CUTOFF,
            ..KickAnchoredParams::no2_reduced()
        })
    }

    /// The toy model `D`, `B` with the NO2 `sigma` and `epsilon` (Angstrom
    /// and Kelvin; the design temperature is `epsilon / k_B` = 262.17 K).
    ///
    /// # Errors
    ///
    /// No such tabulated model.
    pub fn toy(depth: f64, barrier: f64) -> Result<KickAnchoredParams, String> {
        Ok(KickAnchoredParams::toy_reduced(depth, barrier)?.scaled(NO2_SIGMA, NO2_EPSILON))
    }

    /// These parameters with every length times `length` and every
    /// energy times `energy` (reduced units to physical ones). The
    /// profile stays reduced.
    #[must_use]
    pub fn scaled(self, length: f64, energy: f64) -> KickAnchoredParams {
        KickAnchoredParams {
            sigma: self.sigma * length,
            epsilon: self.epsilon * energy,
            anchor_offset: self.anchor_offset * length,
            axis: self.axis,
            bond_cutoff: self.bond_cutoff * length,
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

/// One interval of the spline: its start `r_i`, its inverse width and the
/// power-basis coefficients of `U = a0 + t (a1 + t (a2 + ...))` in
/// Kelvin, `t = (r - r_i) / h_i`. Exactly one cache line.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[repr(C, align(64))]
struct Segment {
    r: f64,
    inv_w: f64,
    a: [f64; 6],
}

/// The pair energy and its force coefficients inside the cut-off:
/// `u`, `u_R / R` and `u_s / s` (0 for `s >= s_c`).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PairTerms {
    /// The pair energy in Kelvin.
    pub u: f64,
    /// `u_R / R` in Kelvin/Angstrom^2.
    pub u_r_over_r: f64,
    /// `u_s / s` in Kelvin/Angstrom^2.
    pub u_s_over_s: f64,
}

/// The precomputed KickAnchored pair kernel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KickAnchored {
    params: KickAnchoredParams,
    /// `d`, `2d`.
    d: f64,
    two_d: f64,
    /// `r_c` and `r_c^2`.
    rc: f64,
    rc2: f64,
    /// `s_c` and its square: at and beyond it `w = 0`.
    sc: f64,
    sc2: f64,
    /// `4 epsilon sigma^12` and `4 epsilon sigma^6`.
    lj12: f64,
    lj6: f64,
    /// The tail: the energy shift `u_LJ(r_c)` (0 when truncated) and the
    /// shifted-force slope `u_LJ'(r_c)` (0 unless shifted-force).
    energy_shift: f64,
    force_shift: f64,
    /// `r0` and `1 / h` in Angstrom and 1/Angstrom.
    r0: f64,
    inv_h: f64,
    /// `r_m` in Angstrom.
    rm: f64,
    /// The core `E0`, `A` in Kelvin and `p`.
    core: [f64; 3],
    /// The intervals of the spline.
    segments: [Segment; AXIS_INTERVALS],
    /// The on-axis minimum `(r, U_axis)` in Angstrom and Kelvin.
    minimum: (f64, f64),
    /// The interior on-axis maximum beyond the minimum, if any.
    maximum: Option<(f64, f64)>,
}

/// `c v`.
#[inline]
fn scale(c: f64, v: [f64; 3]) -> [f64; 3] {
    [c * v[0], c * v[1], c * v[2]]
}

/// The power-basis coefficients in `t` of the quintic Hermite interval
/// of width `h` between the knots `k0` and `k1` (value, slope, curvature).
fn hermite(h: f64, k0: [f64; 3], k1: [f64; 3]) -> [f64; 6] {
    let c = [
        k0[0],
        k0[0] + h * k0[1] / 5.0,
        k0[0] + 2.0 * h * k0[1] / 5.0 + h * h * k0[2] / 20.0,
        k1[0] - 2.0 * h * k1[1] / 5.0 + h * h * k1[2] / 20.0,
        k1[0] - h * k1[1] / 5.0,
        k1[0],
    ];
    [
        c[0],
        5.0 * (c[1] - c[0]),
        10.0 * (c[2] - 2.0 * c[1] + c[0]),
        10.0 * (c[3] - 3.0 * c[2] + 3.0 * c[1] - c[0]),
        5.0 * (c[4] - 4.0 * c[3] + 6.0 * c[2] - 4.0 * c[1] + c[0]),
        c[5] - 5.0 * c[4] + 10.0 * c[3] - 10.0 * c[2] + 5.0 * c[1] - c[0],
    ]
}

impl KickAnchored {
    /// The kernel of the parameters `p`.
    ///
    /// # Errors
    ///
    /// `Error KickAnchored !!! ...`: a non-finite parameter or knot;
    /// `sigma` or `epsilon` not positive; a negative `d` or `2d` not
    /// below `2^(1/6) sigma`; a core that is not repulsive (`U_0' >= 0`
    /// or `p <= 0`); a cut-off not beyond `2^(1/6) sigma`.
    #[allow(clippy::too_many_lines)]
    pub fn new(p: KickAnchoredParams) -> Result<KickAnchored, String> {
        let err = |msg: String| Err(format!("Error KickAnchored !!! {msg}"));
        let named = [
            ("sigma", p.sigma),
            ("epsilon", p.epsilon),
            ("anchor_offset", p.anchor_offset),
            ("cutoff", p.cutoff),
            ("bond_cutoff", p.bond_cutoff),
        ];
        for (name, value) in named {
            if !value.is_finite() {
                return err(format!("{name} must be a finite number, not {value}"));
            }
        }
        for (name, value) in &named[..2] {
            if *value <= 0.0 {
                return err(format!("{name} must be positive"));
            }
        }
        if p.anchor_offset < 0.0 {
            return err("anchor_offset must not be negative".to_string());
        }
        if let Some(k) = p
            .axis
            .knots
            .iter()
            .position(|k| k.iter().any(|x| !x.is_finite()))
        {
            return err(format!("knot {k} of the axis profile is not finite"));
        }
        let rm = p.plain_lj_distance();
        if 2.0 * p.anchor_offset >= rm {
            return err(format!(
                "Twice the anchor_offset {} must lie below 2^(1/6) sigma = {rm}",
                p.anchor_offset
            ));
        }
        let (e0, a, power) = p.axis.core();
        if !(p.axis.knots[0][1] < 0.0 && power > 0.0 && a > 0.0) {
            return err(format!(
                "The core needs a falling profile at r0 with p = -r0 U0''/U0' - 1 > 0, not U0' = {} and p = {power}",
                p.axis.knots[0][1]
            ));
        }
        if p.cutoff <= rm {
            return err(format!(
                "The cutoff {} must lie beyond 2^(1/6) sigma = {rm}, where every pair is plain Lennard-Jones",
                p.cutoff
            ));
        }

        let (sig, eps) = (p.sigma, p.epsilon);
        let physical = |k: [f64; 3]| [k[0] * eps, k[1] * eps / sig, k[2] * eps / (sig * sig)];
        let knot = |k: usize| {
            if k < AXIS_KNOTS {
                physical(p.axis.knots[k])
            } else {
                physical(AxisProfile::closing_knot())
            }
        };
        let segments = std::array::from_fn(|i| {
            let (r_lo, r_hi) = (
                AxisProfile::knot_position(i) * sig,
                AxisProfile::knot_position(i + 1) * sig,
            );
            let h = r_hi - r_lo;
            Segment {
                r: r_lo,
                inv_w: 1.0 / h,
                a: hermite(h, knot(i), knot(i + 1)),
            }
        });
        let sigma6 = sig.powi(6);
        let sc = p.anchor_reach();
        let mut kernel = KickAnchored {
            params: p,
            d: p.anchor_offset,
            two_d: 2.0 * p.anchor_offset,
            rc: p.cutoff,
            rc2: p.cutoff * p.cutoff,
            sc,
            sc2: sc * sc,
            lj12: 4.0 * eps * sigma6 * sigma6,
            lj6: 4.0 * eps * sigma6,
            energy_shift: 0.0,
            force_shift: 0.0,
            r0: AXIS_GRID_START * sig,
            inv_h: 1.0 / (AXIS_GRID_STEP * sig),
            rm,
            core: [e0 * eps, a * eps, power],
            segments,
            minimum: (0.0, 0.0),
            maximum: None,
        };
        let (u_rc, du_rc) = kernel.lj(p.cutoff);
        if p.tail != AnchorTail::Truncated {
            kernel.energy_shift = u_rc;
        }
        if p.tail == AnchorTail::ShiftedForce {
            kernel.force_shift = du_rc;
        }
        (kernel.minimum, kernel.maximum) = kernel.extrema();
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
    /// For a cut-off not beyond `2^(1/6) sigma`.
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

    /// The on-axis minimum and the largest interior maximum beyond it,
    /// from a scan of the spline refined by bisection on the slope.
    fn extrema(&self) -> ((f64, f64), Option<(f64, f64)>) {
        let n = 20 * AXIS_INTERVALS;
        let (lo, hi) = (self.r0, self.rm);
        let at = |k: usize| lo + (hi - lo) * k as f64 / n as f64;
        let refine = |mut a: f64, mut b: f64, rising_first: bool| {
            for _ in 0..80 {
                let m = 0.5 * (a + b);
                let slope = self.axis(m).1;
                if (slope < 0.0) == rising_first {
                    b = m;
                } else {
                    a = m;
                }
            }
            let r = 0.5 * (a + b);
            (r, self.axis(r).0)
        };
        let mut minimum = (hi, self.axis(hi).0);
        let mut maximum: Option<(f64, f64)> = None;
        for k in 0..n {
            let (s0, s1) = (self.axis(at(k)).1, self.axis(at(k + 1)).1);
            if s0 < 0.0 && s1 >= 0.0 {
                let m = refine(at(k), at(k + 1), false);
                if m.1 < minimum.1 {
                    minimum = m;
                }
            } else if s0 > 0.0 && s1 <= 0.0 {
                let m = refine(at(k), at(k + 1), true);
                if maximum.is_none_or(|x| m.1 > x.1) {
                    maximum = Some(m);
                }
            }
        }
        (minimum, maximum.filter(|m| m.0 > minimum.0))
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

    /// The core `(E0, A, p)`, `E0` and `A` in Kelvin.
    pub fn core(&self) -> [f64; 3] {
        self.core
    }

    /// The anchor distance `s_c` in Angstrom at and beyond which `w = 0`:
    /// the anchors no longer act.
    pub fn anchor_reach(&self) -> f64 {
        self.sc
    }

    /// The bond criterion `R_c` of the model in Angstrom.
    pub fn bond_cutoff(&self) -> f64 {
        self.params.bond_cutoff
    }

    /// The on-axis minimum `(r, U_axis(r))` in Angstrom and Kelvin.
    pub fn axis_minimum(&self) -> (f64, f64) {
        self.minimum
    }

    /// The interior on-axis maximum beyond the minimum, if `U_axis` has
    /// one (the toys do; NO2 rises monotonically into the LJ minimum).
    pub fn axis_maximum(&self) -> Option<(f64, f64)> {
        self.maximum
    }

    /// The pair energy in Kelvin of the on-axis bond minimum: the anchors
    /// facing at the minimum of `U_axis`, tail shift included.
    pub fn bond_minimum(&self) -> f64 {
        let r = self.minimum.0;
        self.energy_rs(r, r - self.two_d)
    }

    /// The plain Lennard-Jones energy and its derivative at `r`, no tail.
    #[inline]
    fn lj(&self, r: f64) -> (f64, f64) {
        let t = self.lj_terms(r * r);
        (t.u, t.u_r_over_r * r)
    }

    /// The on-axis profile `U_axis(r)` and its derivative `dU_axis/dr`,
    /// everywhere.
    pub fn axis(&self, r: f64) -> (f64, f64) {
        if r >= self.rm {
            return self.lj(r);
        }
        self.axis_inside(r)
    }

    /// The core `E0 + A [(r0/r)^p - 1]` and its derivative: reached only
    /// in overlaps far up the repulsive wall.
    #[cold]
    #[inline(never)]
    fn core_at(&self, r: f64) -> (f64, f64) {
        let [e0, a, p] = self.core;
        let y = (self.r0 / r).powf(p);
        (e0 + a * (y - 1.0), -a * p * y / r)
    }

    /// `U_axis` and its slope for `r < r_m`: the spline by direct index
    /// (no search, no branch), the core below `r0`.
    #[inline]
    fn axis_inside(&self, r: f64) -> (f64, f64) {
        if r < self.r0 {
            return self.core_at(r);
        }
        // The saturating conversion and min clamp the index to the
        // closing interval without a branch.
        let i = (((r - self.r0) * self.inv_h) as usize).min(AXIS_INTERVALS - 1);
        let seg = &self.segments[i];
        let t = (r - seg.r) * seg.inv_w;
        let a = &seg.a;
        let u = a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * (a[4] + t * a[5]))));
        let du = a[1] + t * (2.0 * a[2] + t * (3.0 * a[3] + t * (4.0 * a[4] + t * 5.0 * a[5])));
        (u, du * seg.inv_w)
    }

    /// The bond correction `w(s)` and its derivative `w'(s)`: zero at
    /// and beyond `s_c`.
    #[inline]
    pub fn bond_correction(&self, s: f64) -> (f64, f64) {
        if s >= self.sc {
            return (0.0, 0.0);
        }
        let r = s + self.two_d;
        let (axis, daxis) = self.axis_inside(r);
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
        let s2 = norm2(s);
        let t = self.pair_terms(r2, s2);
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

    /// The pair energy alone from the centre and anchor displacements
    /// (zero at and beyond the cut-off).
    #[inline]
    pub fn energy_sites(&self, r: [f64; 3], s: [f64; 3]) -> f64 {
        let r2 = norm2(r);
        // The cut-off as a mask: no data-dependent branch for the
        // plain-LJ pairs.
        let inside = f64::from(u8::from(r2 < self.rc2));
        let mut u = inside * (self.lj_energy(r2) - self.energy_shift);
        if self.force_shift != 0.0 {
            u -= inside * (r2.sqrt() - self.rc) * self.force_shift;
        }
        let s2 = norm2(s);
        if s2 < self.sc2 {
            u += self.bond_correction(s2.sqrt()).0;
        }
        u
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

    /// The energy and force coefficients at the squared centre distance
    /// `r2` and squared anchor distance `s2`, tail included, zero at and
    /// beyond the cut-off. The cut-off is a mask (no data-dependent
    /// branch); the bond correction is evaluated only for `s < s_c`,
    /// which implies `R < r_m < r_c`.
    #[inline]
    pub fn pair_terms(&self, r2: f64, s2: f64) -> PairTerms {
        let inside = f64::from(u8::from(r2 < self.rc2));
        let mut t = self.lj_terms(r2);
        t.u -= self.energy_shift;
        // A property of the kernel, the same for every pair: predicted.
        if self.force_shift != 0.0 {
            let r = r2.sqrt();
            t.u -= (r - self.rc) * self.force_shift;
            t.u_r_over_r -= self.force_shift / r;
        }
        t.u *= inside;
        t.u_r_over_r *= inside;
        // Comparing squares keeps the square root of s out of the
        // plain-LJ region.
        if s2 < self.sc2 {
            let s = s2.sqrt();
            let (w, dw) = self.bond_correction(s);
            t.u += w;
            // s = 0 needs R <= 2d, a complete overlap; the direction s^
            // is undefined there. A select, not a branch.
            t.u_s_over_s = if s > 0.0 { dw / s } else { 0.0 };
        }
        t
    }

    /// The plain Lennard-Jones energy at the squared distance `r2`.
    #[inline]
    fn lj_energy(&self, r2: f64) -> f64 {
        let inv2 = 1.0 / r2;
        let inv6 = inv2 * inv2 * inv2;
        inv6 * (self.lj12 * inv6 - self.lj6)
    }

    /// Plain Lennard-Jones at the squared distance `r2`, no tail: a
    /// function of `r2` alone, so no square root.
    #[inline]
    fn lj_terms(&self, r2: f64) -> PairTerms {
        let inv2 = 1.0 / r2;
        let inv6 = inv2 * inv2 * inv2;
        PairTerms {
            u: inv6 * (self.lj12 * inv6 - self.lj6),
            u_r_over_r: -6.0 * inv2 * inv6 * (2.0 * self.lj12 * inv6 - self.lj6),
            u_s_over_s: 0.0,
        }
    }
}

#[cfg(test)]
mod tests;
