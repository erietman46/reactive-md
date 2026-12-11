//! The patchy Lennard-Jones pair potential (PatchyLJ) of the rigid rods:
//! an isotropic Lennard-Jones core with one bonding patch per molecule,
//! the controlled-barrier patchy model of
//! `models/patchy_lj/patchy_K_barrier.html`.
//!
//! Each molecule is the rigid two-bead rod of `crate::md::molecules`
//! (beads `A`, `B`, centre `c = (A + B)/2`, orientation `e = (A - B) /
//! 2l`); its patch points along `e`. A pair `i, j` with the centre
//! displacement `R = c_j - c_i`, `r = |R|`, `R^ = R / r`, interacts
//! through
//!
//! ```text
//! U = U_0(r) + g(c_i) g(c_j) B(r) [U_b(r) - U_0(r)],     c_i = e_i . R^,   c_j = -e_j . R^,
//! ```
//!
//! - `U_0`: Lennard-Jones of `sigma`, `epsilon` (the core; the tail
//!   treatment acts on it, [`RodTail`]);
//! - `U_b`: Lennard-Jones of depth `epsilon_b` with its minimum at the
//!   bond length `r_b` (`sigma_b = r_b / 2^(1/6)`), plain;
//! - `B(r) = 1 - S((r - r_b) / w_b)`: 1 inside `r_b`, 0 beyond `r_b +
//!   w_b`;
//! - `g(c) = S((c - c_out) / (c_in - c_out))`, `c_out = cos(theta_max +
//!   dtheta)`, `c_in = cos(max(0, theta_max - dtheta))`: 1 when the patch
//!   points within `theta_max - dtheta` of the partner, 0 beyond
//!   `theta_max + dtheta`;
//! - `S(x) = x^3 (10 - 15 x + 6 x^2)` on `[0, 1]` (0 below, 1 above): the
//!   C2 smootherstep, so `U` is C2 everywhere.
//!
//! Since `0 <= g_i g_j B <= 1`, `U` interpolates between the core and the
//! bond: two facing patches inside `r_b` feel `U_b` alone. Every pair at
//! `r >= r_b + w_b` (the *bond reach*) or with a patch turned away
//! (`c <= c_out`) is plain Lennard-Jones.
//!
//! **Forces.** With `phi = g_i g_j B`, `Delta = U_b - U_0` (plain) and the
//! partial derivatives at fixed cosines `U_r = U_0' + g_i g_j (B' Delta + B
//! Delta')`, `U_ci = g_i' g_j B Delta`, `U_cj = g_i g_j' B Delta`, the
//! gradient of `U` with respect to `R` is
//!
//! ```text
//! G = U_r R^ + U_ci (e_i - c_i R^) / r + U_cj (-e_j - c_j R^) / r,
//! ```
//!
//! the force on centre `i` (`-dU/dc_i = G`; `-G` on `j`), and the
//! orientations take the generalized forces `t_i = -dU/de_i = -U_ci R^`
//! and `t_j = -dU/de_j = U_cj R^`. With `e = (A - B) / 2l` linear in the
//! beads, `t` puts `+t / 2l` on bead `A` and `-t / 2l` on bead `B`
//! (`crate::md::rod_forces`); the part of `t` along the rod is taken
//! up by the constraint.
//!
//! **Virial.** The site virial of the pair, `sum_sites x (x) f = R (x)
//! (-G) + e_i (x) t_i + e_j (x) t_j`, is symmetric (the energy is
//! invariant under rotations):
//!
//! ```text
//! W = -r U_r R^R^ - U_ci (R^ e_i + e_i R^ - c_i R^R^) + U_cj (R^ e_j + e_j R^ + c_j R^R^)
//! ```
//!
//! (`ab` the outer product). Its `U_0` part, `-r U_0' R^R^`, is the
//! "core" term of the stress tensor; the rest, the patch term, vanishes
//! for every pair without a bond contribution. The molecular virial of
//! the pair is `R (x) (-G)`.
//!
//! **The models.** `PatchModel: "D=4,B=3"` takes `epsilon_b`, `w_b`,
//! `r_b`, `theta_max` and `dtheta` of one of the 190 toys of the
//! controlled-barrier patchy generator
//! (`models/patchy_lj/toy_patchyLJ_controlled_barrier_D1-10_B1-10.csv`:
//! `D = 1, 1.5, ... 10`, `B = 1 ... 10`, designed at `k_B T = epsilon`
//! with the tabulated association constant `K` of its well depth label
//! `D` and the barrier label `B`), in reduced units scaled by `sigma` and
//! `epsilon`; the bond criterion of a model is its PMF barrier top
//! `r_top`.
//!
//! **Patch site.** For the clusters sampler (the patch contacts and the
//! snapshots) every rod has a *patch site* on its axis, `c + p e` with `p
//! = r_b / 2`: the point where the patches of a bond at `r_b` meet.
//!
//! Units: lengths in Angstrom, energies in Kelvin, angles in degrees in
//! the parameters.

use crate::system::{dot, norm2};
use std::sync::OnceLock;

/// The length scale `sigma` of the toys in Angstrom: the NO2 size of
/// Polat et al. (2024).
pub const TOY_SIGMA: f64 = 3.727;

/// The energy scale `epsilon / k_B` of the toys in Kelvin: the NO2 well
/// depth of Polat et al. (2024), the design temperature of the toys.
pub const TOY_EPSILON: f64 = 262.17;

/// `2^(1/6)`: the LJ minimum in units of `sigma`.
pub const LJ_MINIMUM: f64 = 1.122_462_048_309_373;

crate::input::input_enum! {
    /// The treatment of the Lennard-Jones tail of the core at the cut-off
    /// `r_c` (the input's `ForceField.Tail`).
    #[derive(Default)]
    pub enum RodTail {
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

/// The 190 toy models of the controlled-barrier patchy generator.
const PATCHY_MODELS_CSV: &str =
    include_str!("../../models/patchy_lj/toy_patchyLJ_controlled_barrier_D1-10_B1-10.csv");

/// The smootherstep `S(x) = x^3 (10 - 15 x + 6 x^2)` clamped to `[0, 1]`
/// and its derivative.
#[inline]
fn smootherstep(x: f64) -> (f64, f64) {
    if x <= 0.0 {
        (0.0, 0.0)
    } else if x >= 1.0 {
        (1.0, 0.0)
    } else {
        let y = 1.0 - x;
        (
            x * x * x * (10.0 + x * (6.0 * x - 15.0)),
            30.0 * x * x * y * y,
        )
    }
}

/// A tabulated toy model of the patchy generator, reduced units
/// (`sigma = epsilon = 1`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PatchyModel {
    /// The well depth label `D` (it sets the design `K`).
    pub depth: f64,
    /// The barrier label `B`.
    pub barrier: f64,
    /// The design association constant `K` in `sigma^3` (plain LJ, no tail).
    pub k: f64,
    /// The PMF barrier `Delta W = w(r_top) - w(outer minimum)` in `k_B T`.
    pub delta_w: f64,
    /// `epsilon_b`.
    pub bond_epsilon: f64,
    /// `w_b`.
    pub bond_width: f64,
    /// `r_b`.
    pub bond_distance: f64,
    /// `theta_max` in degrees.
    pub patch_angle: f64,
    /// `dtheta` in degrees.
    pub patch_width: f64,
    /// The inner PMF minimum `(r_1, w_1 / k_B T)`.
    pub inner_minimum: (f64, f64),
    /// The PMF barrier top `(r_top, w_top / k_B T)`: the bond criterion.
    pub barrier_top: (f64, f64),
}

impl PatchyModel {
    /// The 190 models, in the order of the table (by `D`, then `B`).
    ///
    /// # Panics
    ///
    /// Never: the embedded table is checked by the tests.
    pub fn all() -> &'static [PatchyModel] {
        static MODELS: OnceLock<Vec<PatchyModel>> = OnceLock::new();
        MODELS.get_or_init(|| {
            let mut lines = PATCHY_MODELS_CSV.lines().filter(|l| !l.trim().is_empty());
            let header: Vec<&str> = lines
                .next()
                .expect("a header")
                .split(',')
                .map(str::trim)
                .collect();
            let col = |name: &str| {
                header
                    .iter()
                    .position(|h| *h == name)
                    .unwrap_or_else(|| panic!("column {name} of the patchy model table"))
            };
            let cols = [
                "D",
                "B",
                "K_sigma3",
                "dW_kT",
                "eps_b",
                "w_b",
                "r_b",
                "theta_max_deg",
                "dtheta_deg",
                "toy_r1",
                "toy_w1",
                "toy_r_top",
                "toy_w_top",
            ]
            .map(col);
            lines
                .map(|l| {
                    let row: Vec<f64> = l
                        .split(',')
                        .map(|x| x.trim().parse::<f64>().expect("a number in a model table"))
                        .collect();
                    let v = cols.map(|c| row[c]);
                    PatchyModel {
                        depth: v[0],
                        barrier: v[1],
                        k: v[2],
                        delta_w: v[3],
                        bond_epsilon: v[4],
                        bond_width: v[5],
                        bond_distance: v[6],
                        patch_angle: v[7],
                        patch_width: v[8],
                        inner_minimum: (v[9], v[10]),
                        barrier_top: (v[11], v[12]),
                    }
                })
                .collect()
        })
    }

    /// The model of well depth `depth` and barrier `barrier`.
    ///
    /// # Errors
    ///
    /// `Error PatchyLJ !!! ...` when the table has no such model.
    pub fn toy(depth: f64, barrier: f64) -> Result<PatchyModel, String> {
        PatchyModel::all()
            .iter()
            .find(|m| (m.depth - depth).abs() < 1e-9 && (m.barrier - barrier).abs() < 1e-9)
            .copied()
            .ok_or_else(|| {
                format!(
                    "Error PatchyLJ !!! No tabulated patchy model D = {depth}, B = {barrier}: D = 1, 1.5, ... 10 and B = 1, 2, ... 10"
                )
            })
    }

    /// The model called `name`, `D=<D>,B=<B>`.
    ///
    /// # Errors
    ///
    /// `Error PatchyLJ !!! ...` for another name.
    pub fn named(name: &str) -> Result<PatchyModel, String> {
        let clean: String = name.chars().filter(|c| !c.is_whitespace()).collect();
        let bad = || {
            format!("Error PatchyLJ !!! Unknown PatchModel {name:?}: D=<D>,B=<B> (e.g. D=4,B=3)")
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
        PatchyModel::toy(d, b)
    }

    /// The reduced parameters of the model (cut-off `2.5 sigma`,
    /// shifted-force tail; bond criterion its barrier top).
    pub fn params(&self) -> PatchyLjParams {
        PatchyLjParams {
            sigma: 1.0,
            epsilon: 1.0,
            bond_epsilon: self.bond_epsilon,
            bond_distance: self.bond_distance,
            bond_width: self.bond_width,
            patch_angle: self.patch_angle,
            patch_width: self.patch_width,
            bond_cutoff: self.barrier_top.0,
            cutoff: 2.5,
            tail: RodTail::ShiftedForce,
        }
    }
}

/// The parameters of a PatchyLJ potential, validated by [`PatchyLj::new`].
/// Lengths in Angstrom, energies in Kelvin, angles in degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PatchyLjParams {
    /// `sigma`: the core Lennard-Jones size.
    pub sigma: f64,
    /// `epsilon`: the core Lennard-Jones depth.
    pub epsilon: f64,
    /// `epsilon_b`: the depth of the bond.
    pub bond_epsilon: f64,
    /// `r_b`: the bond length (the minimum of `U_b`).
    pub bond_distance: f64,
    /// `w_b`: the radial switching width of the bond beyond `r_b`.
    pub bond_width: f64,
    /// `theta_max`: the patch half-angle, degrees.
    pub patch_angle: f64,
    /// `dtheta`: the half-width of the angular switch, degrees.
    pub patch_width: f64,
    /// The bond criterion `R_c` (the default of the AVBMC bonded region).
    pub bond_cutoff: f64,
    /// The cut-off `r_c` of the centre distance.
    pub cutoff: f64,
    /// The tail treatment of the core at the cut-off.
    pub tail: RodTail,
}

impl PatchyLjParams {
    /// The toy `D`, `B` in reduced units.
    ///
    /// # Errors
    ///
    /// No such tabulated model.
    pub fn toy_reduced(depth: f64, barrier: f64) -> Result<PatchyLjParams, String> {
        Ok(PatchyModel::toy(depth, barrier)?.params())
    }

    /// The toy `D`, `B` with [`TOY_SIGMA`] and [`TOY_EPSILON`] (Angstrom
    /// and Kelvin; the design temperature is `epsilon / k_B` = 262.17 K).
    ///
    /// # Errors
    ///
    /// No such tabulated model.
    pub fn toy(depth: f64, barrier: f64) -> Result<PatchyLjParams, String> {
        Ok(PatchyLjParams::toy_reduced(depth, barrier)?.scaled(TOY_SIGMA, TOY_EPSILON))
    }

    /// Every length times `length`, every energy times `energy` (the
    /// angles stay).
    #[must_use]
    pub fn scaled(self, length: f64, energy: f64) -> PatchyLjParams {
        PatchyLjParams {
            sigma: self.sigma * length,
            epsilon: self.epsilon * energy,
            bond_epsilon: self.bond_epsilon * energy,
            bond_distance: self.bond_distance * length,
            bond_width: self.bond_width * length,
            bond_cutoff: self.bond_cutoff * length,
            cutoff: self.cutoff * length,
            ..self
        }
    }

    /// The bond reach `r_b + w_b`: at and beyond it every pair is plain
    /// Lennard-Jones.
    pub fn bond_reach(&self) -> f64 {
        self.bond_distance + self.bond_width
    }
}

/// The energy and the generalized forces of one PatchyLJ pair (see the
/// module documentation): all zero at and beyond the cut-off.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct PatchyPair {
    /// The pair energy in Kelvin, tail treatment included.
    pub upot: f64,
    /// `U_0'(r) / r` (tail included) in Kelvin/Angstrom^2: the core force
    /// on centre `i` is this times `R`.
    pub u_r_over_r: f64,
    /// Whether the bond term acts (`phi > 0`); without it every patch
    /// field below is zero.
    pub bonded: bool,
    /// The patch part of the force on centre `i` (the bond term of `G`),
    /// Kelvin/Angstrom.
    pub f_patch: [f64; 3],
    /// The generalized force `t_i = -dU/de_i` on the orientation of `i`,
    /// Kelvin.
    pub t_i: [f64; 3],
    /// The generalized force `t_j = -dU/de_j` on the orientation of `j`.
    pub t_j: [f64; 3],
    /// The patch part of the site virial (symmetric), Kelvin.
    pub virial_patch: [[f64; 3]; 3],
    /// The bond weight `phi = g_i g_j B` in `[0, 1]`.
    pub weight: f64,
}

/// The precomputed PatchyLJ pair kernel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PatchyLj {
    params: PatchyLjParams,
    rc: f64,
    rc2: f64,
    /// `4 epsilon sigma^12` and `4 epsilon sigma^6` of the core.
    lj12: f64,
    lj6: f64,
    /// `4 epsilon_b sigma_b^12` and `4 epsilon_b sigma_b^6` of the bond.
    b12: f64,
    b6: f64,
    /// The tail of the core.
    energy_shift: f64,
    force_shift: f64,
    rb: f64,
    inv_wb: f64,
    /// The bond reach `r_b + w_b` squared.
    reach2: f64,
    /// `c_out` and `1 / (c_in - c_out)`.
    c_out: f64,
    inv_dc: f64,
}

impl PatchyLj {
    /// The kernel of the parameters `p`.
    ///
    /// # Errors
    ///
    /// `Error PatchyLJ !!! ...`: a non-finite parameter; `sigma`,
    /// `epsilon`, `epsilon_b`, `r_b`, `w_b`, `theta_max`, `dtheta` or the
    /// bond criterion not positive; `theta_max + dtheta` beyond 180
    /// degrees; a cut-off not beyond the bond reach `r_b + w_b` and the
    /// core minimum `2^(1/6) sigma`.
    pub fn new(p: PatchyLjParams) -> Result<PatchyLj, String> {
        let err = |msg: String| Err(format!("Error PatchyLJ !!! {msg}"));
        let named = [
            ("sigma", p.sigma),
            ("epsilon", p.epsilon),
            ("bond_epsilon", p.bond_epsilon),
            ("bond_distance", p.bond_distance),
            ("bond_width", p.bond_width),
            ("patch_angle", p.patch_angle),
            ("patch_width", p.patch_width),
            ("bond_cutoff", p.bond_cutoff),
            ("cutoff", p.cutoff),
        ];
        for (name, value) in named {
            if !value.is_finite() {
                return err(format!("{name} must be a finite number, not {value}"));
            }
            if value <= 0.0 {
                return err(format!("{name} must be positive, not {value}"));
            }
        }
        if p.patch_angle + p.patch_width >= 180.0 {
            return err(format!(
                "patch_angle + patch_width must lie below 180 degrees, not {}",
                p.patch_angle + p.patch_width
            ));
        }
        let reach = p.bond_reach().max(LJ_MINIMUM * p.sigma);
        if p.cutoff <= reach {
            return err(format!(
                "The cutoff {} must lie beyond the bond reach r_b + w_b and 2^(1/6) sigma ({reach})",
                p.cutoff
            ));
        }
        let deg = std::f64::consts::PI / 180.0;
        let c_out = ((p.patch_angle + p.patch_width) * deg).cos();
        let c_in = ((p.patch_angle - p.patch_width).max(0.0) * deg).cos();
        let sigma_b = p.bond_distance / LJ_MINIMUM;
        let s6 = p.sigma.powi(6);
        let b6 = sigma_b.powi(6);
        let mut kernel = PatchyLj {
            params: p,
            rc: p.cutoff,
            rc2: p.cutoff * p.cutoff,
            lj12: 4.0 * p.epsilon * s6 * s6,
            lj6: 4.0 * p.epsilon * s6,
            b12: 4.0 * p.bond_epsilon * b6 * b6,
            b6: 4.0 * p.bond_epsilon * b6,
            energy_shift: 0.0,
            force_shift: 0.0,
            rb: p.bond_distance,
            inv_wb: 1.0 / p.bond_width,
            reach2: p.bond_reach() * p.bond_reach(),
            c_out,
            inv_dc: 1.0 / (c_in - c_out),
        };
        let (u_rc, du_rc) = kernel.core_plain(p.cutoff);
        if p.tail != RodTail::Truncated {
            kernel.energy_shift = u_rc;
        }
        if p.tail == RodTail::ShiftedForce {
            kernel.force_shift = du_rc;
        }
        Ok(kernel)
    }

    /// The toy `D`, `B` in Angstrom and Kelvin ([`PatchyLjParams::toy`]).
    ///
    /// # Errors
    ///
    /// No such tabulated model.
    pub fn toy(depth: f64, barrier: f64) -> Result<PatchyLj, String> {
        PatchyLj::new(PatchyLjParams::toy(depth, barrier)?)
    }

    /// The parameters.
    pub fn params(&self) -> &PatchyLjParams {
        &self.params
    }

    /// The core size `sigma` in Angstrom.
    pub fn sigma(&self) -> f64 {
        self.params.sigma
    }

    /// The cut-off `r_c` in Angstrom.
    pub fn cutoff(&self) -> f64 {
        self.rc
    }

    /// The tail treatment.
    pub fn tail(&self) -> RodTail {
        self.params.tail
    }

    /// The bond criterion `R_c` in Angstrom.
    pub fn bond_cutoff(&self) -> f64 {
        self.params.bond_cutoff
    }

    /// The bond reach `r_b + w_b` in Angstrom.
    pub fn bond_reach(&self) -> f64 {
        self.params.bond_reach()
    }

    /// The pair energy in Kelvin of two facing patches at the bond length
    /// `r_b` (tail included): the bond minimum.
    pub fn bond_minimum(&self) -> f64 {
        let r = self.rb;
        self.energy([r, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0])
    }

    /// The plain core `U_0` and its slope at `r`.
    #[inline]
    fn core_plain(&self, r: f64) -> (f64, f64) {
        let inv2 = 1.0 / (r * r);
        let inv6 = inv2 * inv2 * inv2;
        (
            inv6 * (self.lj12 * inv6 - self.lj6),
            -6.0 * inv6 * (2.0 * self.lj12 * inv6 - self.lj6) / r,
        )
    }

    /// `U_b - U_0` (plain) and its slope at `r`.
    #[inline]
    fn bond_difference(&self, r: f64) -> (f64, f64) {
        let inv2 = 1.0 / (r * r);
        let inv6 = inv2 * inv2 * inv2;
        let u = inv6 * ((self.b12 - self.lj12) * inv6 - (self.b6 - self.lj6));
        let du = -6.0 * inv6 * (2.0 * (self.b12 - self.lj12) * inv6 - (self.b6 - self.lj6)) / r;
        (u, du)
    }

    /// The angular switch `g(c)` and its slope.
    #[inline]
    pub fn patch_switch(&self, c: f64) -> (f64, f64) {
        let (s, ds) = smootherstep((c - self.c_out) * self.inv_dc);
        (s, ds * self.inv_dc)
    }

    /// The radial switch `B(r)` and its slope.
    #[inline]
    pub fn radial_switch(&self, r: f64) -> (f64, f64) {
        let (s, ds) = smootherstep((r - self.rb) * self.inv_wb);
        (1.0 - s, -ds * self.inv_wb)
    }

    /// The core energy and `U_0'/r` (tail included, zero beyond the
    /// cut-off) at the squared distance `r2`; no square root unless the
    /// tail is shifted-force.
    #[inline]
    fn core_terms(&self, r2: f64) -> (f64, f64) {
        let inside = f64::from(u8::from(r2 < self.rc2));
        let inv2 = 1.0 / r2;
        let inv6 = inv2 * inv2 * inv2;
        let mut u = inv6 * (self.lj12 * inv6 - self.lj6) - self.energy_shift;
        let mut u_r_over_r = -6.0 * inv2 * inv6 * (2.0 * self.lj12 * inv6 - self.lj6);
        if self.force_shift != 0.0 {
            let r = r2.sqrt();
            u -= (r - self.rc) * self.force_shift;
            u_r_over_r -= self.force_shift / r;
        }
        (u * inside, u_r_over_r * inside)
    }

    /// The bond weight `phi = g_i g_j B(r)` of the pair (0 beyond the bond
    /// reach), arguments as in [`PatchyLj::pair`].
    pub fn bond_weight(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> f64 {
        let r2 = norm2(r);
        if r2 >= self.reach2 || r2 <= 0.0 {
            return 0.0;
        }
        let d = r2.sqrt();
        let (ci, cj) = (dot(e_i, r) / d, -dot(e_j, r) / d);
        self.patch_switch(ci).0 * self.patch_switch(cj).0 * self.radial_switch(d).0
    }

    /// The pair energy alone (Monte Carlo) of the centre displacement `r
    /// = c_j - c_i` (minimum image) and the orientations `e_i`, `e_j`;
    /// zero at and beyond the cut-off.
    #[inline]
    pub fn energy(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> f64 {
        let r2 = norm2(r);
        let (mut u, _) = self.core_terms(r2);
        if r2 < self.reach2 && r2 > 0.0 {
            let d = r2.sqrt();
            let ci = dot(e_i, r) / d;
            let cj = -dot(e_j, r) / d;
            if ci > self.c_out && cj > self.c_out {
                let gi = self.patch_switch(ci).0;
                let gj = self.patch_switch(cj).0;
                let b = self.radial_switch(d).0;
                u += gi * gj * b * self.bond_difference(d).0;
            }
        }
        u
    }

    /// The energy, the forces and the virial of the pair with centre
    /// displacement `r = c_j - c_i` (minimum image) and orientations
    /// `e_i`, `e_j` (the rod unit vectors).
    #[inline]
    #[allow(clippy::similar_names)] // u_ci and u_cj: dU/dc_i and dU/dc_j
    pub fn pair(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> PatchyPair {
        let r2 = norm2(r);
        let (u, u_r_over_r) = self.core_terms(r2);
        let mut out = PatchyPair {
            upot: u,
            u_r_over_r,
            ..PatchyPair::default()
        };
        if !(r2 < self.reach2 && r2 > 0.0) {
            return out;
        }
        let d = r2.sqrt();
        let inv = 1.0 / d;
        let n = r.map(|x| x * inv);
        let ci = dot(e_i, n);
        let cj = -dot(e_j, n);
        if !(ci > self.c_out && cj > self.c_out) {
            return out;
        }
        let (gi, dgi) = self.patch_switch(ci);
        let (gj, dgj) = self.patch_switch(cj);
        let (b, db) = self.radial_switch(d);
        let (delta, delta_slope) = self.bond_difference(d);
        let gg = gi * gj;
        let weight = gg * b;
        if weight <= 0.0 && dgi * gj <= 0.0 && gi * dgj <= 0.0 {
            return out;
        }
        out.upot += weight * delta;
        let u_r = gg * (db * delta + b * delta_slope);
        let u_ci = dgi * gj * b * delta;
        let u_cj = gi * dgj * b * delta;
        out.bonded = true;
        out.weight = weight;
        out.f_patch = std::array::from_fn(|k| {
            u_r * n[k] + (u_ci * (e_i[k] - ci * n[k]) + u_cj * (-e_j[k] - cj * n[k])) * inv
        });
        out.t_i = n.map(|x| -u_ci * x);
        out.t_j = n.map(|x| u_cj * x);
        let radial = -d * u_r + u_ci * ci + u_cj * cj;
        out.virial_patch = std::array::from_fn(|a| {
            std::array::from_fn(|c| {
                radial * n[a] * n[c] - u_ci * (n[a] * e_i[c] + e_i[a] * n[c])
                    + u_cj * (n[a] * e_j[c] + e_j[a] * n[c])
            })
        });
        out
    }

    /// The input name of the potential.
    pub fn name(&self) -> &'static str {
        "PatchyLJ"
    }

    /// The patch-site offset `p = r_b / 2` in Angstrom (see the module
    /// documentation).
    pub fn patch_offset(&self) -> f64 {
        0.5 * self.params.bond_distance
    }

    /// The energy and the generalized forces of the pair: the total force
    /// `f` on centre `i` (`-f` on centre `j`) and the generalized forces
    /// `t_i = -dU/de_i`, `t_j = -dU/de_j` on the orientations, Kelvin and
    /// Kelvin/Angstrom. The beads of rod `i` (length `L`) take `f/2 +
    /// t_i/L` (`A`) and `f/2 - t_i/L` (`B`).
    pub fn generalized_forces(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> GeneralizedPair {
        let p = self.pair(r, e_i, e_j);
        GeneralizedPair {
            upot: p.upot,
            f: std::array::from_fn(|q| p.u_r_over_r * r[q] + p.f_patch[q]),
            t_i: p.t_i,
            t_j: p.t_j,
        }
    }
}

/// The energy and generalized forces of one pair of rods (see
/// [`PatchyLj::generalized_forces`]).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct GeneralizedPair {
    /// The pair energy in Kelvin.
    pub upot: f64,
    /// The force on centre `i` in Kelvin/Angstrom.
    pub f: [f64; 3],
    /// `-dU/de_i` in Kelvin.
    pub t_i: [f64; 3],
    /// `-dU/de_j` in Kelvin.
    pub t_j: [f64; 3],
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The generalized forces are the gradients of the energy with
    /// respect to the centre displacement and the orientations.
    #[test]
    fn the_generalized_forces_are_gradients() {
        let model = PatchyLj::toy(4.0, 3.0).unwrap();
        let s = model.sigma();
        let r = [0.84 * s, 0.05 * s, -0.03 * s];
        let n = r.map(|x| x / norm2(r).sqrt());
        // Tilted into the patch switch, where the orientations feel the pair.
        let e_i = unit([n[0], n[1] + 0.45, n[2] + 0.1]);
        let e_j = unit([-n[0] + 0.07, -n[1] - 0.1, -n[2] + 0.4]);
        let g = model.generalized_forces(r, e_i, e_j);
        assert!(norm2(g.t_i) > 0.0, "the orientations feel the pair");
        let h = 1e-6 * s;
        for axis in 0..3 {
            let at = |which: usize, step: f64| {
                let mut v = [r, e_i, e_j];
                v[which][axis] += step;
                model.energy(v[0], v[1], v[2])
            };
            let grad = |which| (at(which, h) - at(which, -h)) / (2.0 * h);
            let scale = 1e-5 * (1.0 + g.upot.abs()) / s;
            assert!((g.f[axis] - grad(0)).abs() < scale);
            assert!((g.t_i[axis] + grad(1)).abs() < scale * s);
            assert!((g.t_j[axis] + grad(2)).abs() < scale * s);
        }
    }

    fn unit(v: [f64; 3]) -> [f64; 3] {
        let n = norm2(v).sqrt();
        v.map(|x| x / n)
    }

    fn reduced(depth: f64, barrier: f64) -> PatchyLj {
        PatchyLj::new(PatchyLjParams::toy_reduced(depth, barrier).unwrap()).unwrap()
    }

    #[test]
    fn the_table_holds_the_190_models() {
        let all = PatchyModel::all();
        assert_eq!(all.len(), 190);
        let m = PatchyModel::named("D=4, B=3").unwrap();
        assert_eq!((m.depth, m.barrier), (4.0, 3.0));
        assert!((m.bond_epsilon - 25.4469).abs() < 1e-12);
        assert!((m.barrier_top.0 - 0.9475).abs() < 1e-12);
        assert!(PatchyModel::named("D=4,B=11").is_err());
        assert!(PatchyModel::named("X=4").is_err());
        for m in all {
            assert!(PatchyLj::new(m.params()).is_ok(), "{m:?}");
        }
    }

    #[test]
    fn facing_patches_inside_the_bond_length_feel_the_bond_alone() {
        let k = PatchyLj::new(PatchyLjParams {
            tail: RodTail::Truncated,
            ..PatchyLjParams::toy_reduced(4.0, 3.0).unwrap()
        })
        .unwrap();
        let rb = k.params().bond_distance;
        let eb = k.params().bond_epsilon;
        let u = k.energy([rb, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        assert!((u + eb).abs() < 1e-10, "{u} vs {}", -eb);
        // Turned away: plain LJ.
        let lj = |r: f64| 4.0 * (r.powi(-12) - r.powi(-6));
        let away = k.energy([rb, 0.0, 0.0], [-1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        assert!((away - lj(rb)).abs() < 1e-10);
        // Beyond the bond reach: plain LJ, whatever the orientations.
        let r = k.bond_reach() + 1e-9;
        let far = k.energy([0.0, r, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0]);
        assert!((far - lj(r)).abs() < 1e-12);
        assert_eq!(k.bond_minimum(), u);
    }

    /// The energy at `r`, `e_i`, `e_j` displaced by `h` along `axis` of
    /// the variable `which` (0: R, 1: e_i, 2: e_j).
    fn shifted(k: &PatchyLj, v: [[f64; 3]; 3], which: usize, axis: usize, h: f64) -> f64 {
        let mut w = v;
        w[which][axis] += h;
        k.energy(w[0], w[1], w[2])
    }

    #[allow(clippy::needless_range_loop)]
    #[test]
    fn the_forces_are_the_gradients_of_the_energy() {
        let mut rng_state = 12345u64;
        let mut next = || {
            rng_state = rng_state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (rng_state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        for (depth, barrier) in [(4.0, 3.0), (10.0, 10.0), (1.0, 1.0)] {
            let k = reduced(depth, barrier);
            let mut tested = 0;
            for _ in 0..4000 {
                let dist = 0.7 + 0.5 * (next() + 0.5);
                let n = unit([next(), next(), next()]);
                let r = n.map(|x| dist * x);
                // Patches near the bond direction, so the bond term acts.
                let e_i = unit(std::array::from_fn(|q| n[q] + 0.8 * next()));
                let e_j = unit(std::array::from_fn(|q| -n[q] + 0.8 * next()));
                let p = k.pair(r, e_i, e_j);
                if !p.bonded {
                    continue;
                }
                tested += 1;
                let v = [r, e_i, e_j];
                let h = 1e-6;
                for axis in 0..3 {
                    let grad = |which| {
                        (shifted(&k, v, which, axis, h) - shifted(&k, v, which, axis, -h))
                            / (2.0 * h)
                    };
                    let scale = 1.0 + p.upot.abs() + norm2(p.f_patch).sqrt();
                    // Force on centre i = dU/dR.
                    let f_centre = p.u_r_over_r * r[axis] + p.f_patch[axis];
                    assert!(
                        (f_centre - grad(0)).abs() < 1e-5 * scale,
                        "{f_centre} {}",
                        grad(0)
                    );
                    assert!((p.t_i[axis] + grad(1)).abs() < 1e-5 * scale);
                    assert!((p.t_j[axis] + grad(2)).abs() < 1e-5 * scale);
                }
                assert!((p.upot - k.energy(r, e_i, e_j)).abs() < 1e-12 * (1.0 + p.upot.abs()));
                // The site virial: symmetric, and the sum of r (x) f over
                // the sites.
                let g = p.f_patch;
                for a in 0..3 {
                    for b in 0..3 {
                        let want = -r[a] * g[b] + e_i[a] * p.t_i[b] + e_j[a] * p.t_j[b];
                        let got = p.virial_patch[a][b];
                        assert!(
                            (got - want).abs() < 1e-8 * (1.0 + got.abs()),
                            "{a}{b}: {got} vs {want}"
                        );
                        assert!((got - p.virial_patch[b][a]).abs() < 1e-9 * (1.0 + got.abs()));
                    }
                }
            }
            assert!(tested > 200, "{tested} bonded pairs");
        }
    }

    #[test]
    fn the_energy_is_continuous_at_the_switches() {
        let k = reduced(4.0, 3.0);
        let p = *k.params();
        let deg = std::f64::consts::PI / 180.0;
        let rb = p.bond_distance;
        // Across the outer angle and the bond reach.
        for theta in [p.patch_angle + p.patch_width, p.patch_angle - p.patch_width] {
            let at = |t: f64| {
                k.energy(
                    [rb, 0.0, 0.0],
                    [(t * deg).cos(), (t * deg).sin(), 0.0],
                    [-1.0, 0.0, 0.0],
                )
            };
            assert!((at(theta - 1e-7) - at(theta + 1e-7)).abs() < 1e-6);
        }
        let reach = k.bond_reach();
        let at = |r: f64| k.energy([r, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        assert!((at(reach - 1e-9) - at(reach + 1e-9)).abs() < 1e-6);
        // The cut-off: shifted-force, so zero there.
        assert!(at(2.5 - 1e-9).abs() < 1e-8);
        assert_eq!(at(2.5), 0.0);
    }

    #[test]
    fn the_parameters_are_checked() {
        let good = PatchyLjParams::toy_reduced(4.0, 3.0).unwrap();
        for bad in [
            PatchyLjParams {
                bond_epsilon: -1.0,
                ..good
            },
            PatchyLjParams {
                cutoff: 1.0,
                ..good
            },
            PatchyLjParams {
                patch_angle: 175.0,
                ..good
            },
            PatchyLjParams {
                bond_width: f64::NAN,
                ..good
            },
        ] {
            assert!(
                PatchyLj::new(bad)
                    .unwrap_err()
                    .starts_with("Error PatchyLJ !!!")
            );
        }
    }

    /// `K = 2 pi int_0^{r_top} r^2 <exp(-U/kT)>_orientations dr` of the
    /// plain-LJ kernel (no tail) reproduces the generator's `K` (the
    /// table's `K_sigma3`) at `k_B T = epsilon`.
    #[test]
    fn the_association_constant_matches_the_generator() {
        for (depth, barrier) in [(4.0, 3.0), (1.0, 10.0), (10.0, 1.0)] {
            let m = PatchyModel::toy(depth, barrier).unwrap();
            let k = PatchyLj::new(PatchyLjParams {
                tail: RodTail::Truncated,
                cutoff: 50.0,
                ..m.params()
            })
            .unwrap();
            // The orientation average: c_i, c_j uniform on [-1, 1]
            // (independent), by Gauss-Legendre per switch region.
            let p = *k.params();
            let deg = std::f64::consts::PI / 180.0;
            let ca = ((p.patch_angle + p.patch_width) * deg).cos();
            let cb = ((p.patch_angle - p.patch_width).max(0.0) * deg).cos();
            let (x, w) = gauss_legendre(24);
            let mut nodes = vec![(0.0, 1.0 + ca), (1.0, 1.0 - cb)];
            for (xi, wi) in x.iter().zip(&w) {
                let c = ca + (cb - ca) * (1.0 + xi) / 2.0;
                nodes.push((k.patch_switch(c).0, (cb - ca) / 2.0 * wi));
            }
            let average = |r: f64| {
                let (u0, _) = k.core_plain(r);
                let (delta, _) = k.bond_difference(r);
                let b = k.radial_switch(r).0;
                let mut s = 0.0;
                for &(gi, wi) in &nodes {
                    for &(gj, wj) in &nodes {
                        s += wi * wj * (-(u0 + gi * gj * b * delta)).exp();
                    }
                }
                s / 4.0
            };
            let top = m.barrier_top.0;
            let steps = 20_000;
            let h = (top - 0.5) / f64::from(steps);
            let integral: f64 = (0..=steps)
                .map(|i| {
                    let r = 0.5 + f64::from(i) * h;
                    let wgt = if i == 0 || i == steps {
                        1.0
                    } else if i % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    };
                    wgt * r * r * average(r)
                })
                .sum::<f64>()
                * h
                / 3.0;
            let kk = 2.0 * std::f64::consts::PI * integral;
            assert!(
                (kk.ln() - m.k.ln()).abs() < 5e-3,
                "D = {depth}, B = {barrier}: ln K {} vs {}",
                kk.ln(),
                m.k.ln()
            );
        }
    }

    fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
        let mut x = vec![0.0; n];
        let mut w = vec![0.0; n];
        for i in 0..n {
            let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            loop {
                let (mut p1, mut p2) = (1.0, 0.0);
                for j in 1..=n {
                    let p3 = p2;
                    p2 = p1;
                    p1 = ((2 * j - 1) as f64 * z * p2 - (j - 1) as f64 * p3) / j as f64;
                }
                let pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
                let dz = p1 / pp;
                z -= dz;
                if dz.abs() < 1e-15 {
                    x[i] = z;
                    w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
                    break;
                }
            }
        }
        (x, w)
    }
}
