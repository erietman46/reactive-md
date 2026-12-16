//! The patchy Lennard-Jones pair potential (PatchyLJ) of the patchy
//! monomers: an isotropic Lennard-Jones core with one bonding patch per
//! monomer and a C2 double-well bond (T. J. H. Vlugt, "A modified
//! single-bond patchy Lennard-Jones potential with a double-well bond
//! interaction", 2026; `models/patchy_lj/README.md`).
//!
//! Each monomer (`crate::md::molecules`) is one spherical bead: its
//! centre `c` carries the Lennard-Jones core and its unit orientation
//! vector `n` the patch. A pair `i, j` with the centre displacement `R =
//! c_j - c_i`, `r = |R|`, `R^ = R / r`, interacts through
//!
//! ```text
//! U = [1 - w] U_0(r) + w U_b(r),   w = g(c_i) g(c_j),   c_i = n_i . R^,   c_j = -n_j . R^,
//! ```
//!
//! (the same as `U_0 + w [U_b - U_0]`, evaluated in the weighted form:
//! the steep core is multiplied by `1 - w` and vanishes exactly for
//! facing patches, no difference of two large numbers; the angular
//! forces carry `U_b - U_0`)
//! (`c_i = cos theta_i`, `theta_i` the angle between the patch of `i` and
//! the direction to `j`; there is no radial switch, `B(r) = 1`):
//!
//! - `U_0`: Lennard-Jones of `sigma`, `epsilon`, cut at `r_c` (the tail
//!   treatment acts on it, [`CoreTail`]); its minimum `u_0 = -epsilon -
//!   U_shift` lies at `r_0 = 2^(1/6) sigma` (`U_shift` the energy shift
//!   of the tail, `U_LJ(r_c)` unless truncated);
//! - `U_b`: the double well, C2 in `r`, of the bond length `r_b`, the bond
//!   depth `epsilon_b`, the barrier position `r_h` and the barrier energy
//!   `u_h` (`r_b < r_h < r_0`, `u_h > max(-epsilon_b, u_0)`):
//!
//!   ```text
//!   r <= r_b         U_b = LJ(sigma_b, epsilon_b),   sigma_b = r_b / 2^(1/6)
//!   r_b < r <= r_h   U_b = -epsilon_b + dU_1 f(x; alpha_1),   x = (r - r_b) / L_1
//!   r_h < r < r_0    U_b = u_0 + dU_2 f(z; alpha_2),          z = (r_0 - r) / L_2
//!   r >= r_0         U_b = U_0
//!   ```
//!
//!   with `L_1 = r_h - r_b`, `dU_1 = u_h + epsilon_b`, `L_2 = r_0 - r_h`,
//!   `dU_2 = u_h - u_0`, the quintic Hermite S-curve `f(x; a) = S(x) + (a
//!   / 2) x^2 (1 - x)^3` (value 0, slope 0 and curvature `a` at 0; value
//!   1, slope 0 and curvature 0 at 1) and `alpha_1 = k_b L_1^2 / dU_1`,
//!   `alpha_2 = k_0 L_2^2 / dU_2`, the curvatures `k_b = 72 epsilon_b /
//!   r_b^2` and `k_0 = 72 epsilon / r_0^2` of the two LJ minima: value,
//!   slope and curvature of `U_b` are continuous at `r_b`, `r_h` and
//!   `r_0`. Each S-curve is monotonic (one inflection point) for `alpha <
//!   20`, which [`PatchyLj::new`] demands;
//! - `g(c) = S((c - c_out) / (c_in - c_out))`, `c_out = cos(theta_max +
//!   dtheta)`, `c_in = cos(max(0, theta_max - dtheta))`: 1 when the patch
//!   points within `theta_in = theta_max - dtheta` of the partner, 0
//!   beyond `theta_out = theta_max + dtheta`;
//! - `S(x) = x^3 (10 - 15 x + 6 x^2)` on `[0, 1]` (0 below, 1 above): the
//!   C2 smootherstep, so `U` is C2 everywhere (but at the cut-off).
//!
//! `U_b - U_0` vanishes to C2 order at `r_0`, so every pair at `r >= r_0`
//! (the *bond reach*) or with a patch turned away (`c <= c_out`) is plain
//! Lennard-Jones; two facing patches feel `U_b` alone. The outer branch
//! of `U_b` is built on the core as cut (`u_0` includes the energy shift
//! of the tail), so with the `Shifted` (default) and `Truncated` tails
//! `epsilon_b` and `u_h` are the exact pair energies of two facing
//! patches at `r_b` and `r_h`; `ShiftedForce` adds its small linear term
//! of the core to every pair.
//!
//! **No trimers.** With `theta_out <= 30` degrees at `r_b = 0.6 sigma` no
//! patch can face two partners at once (an equilateral triangle needs a
//! patch angle of 30 degrees at one corner at least, and an open V of
//! two bonds puts the two partners within `2 r_b sin 30 = r_b` of each
//! other, deep in their LJ wall): the monomers bond at most once.
//!
//! **Forces.** With `Delta = U_b - U_0` (the core as cut) and the partial
//! derivatives at fixed cosines `U_r = U_0' + g_i g_j Delta'`, `U_ci =
//! g_i' g_j Delta`, `U_cj = g_i g_j' Delta`, the gradient of `U` with
//! respect to `R` is
//!
//! ```text
//! G = U_r R^ + U_ci (n_i - c_i R^) / r + U_cj (-n_j - c_j R^) / r,
//! ```
//!
//! the force on centre `i` (`-dU/dc_i = G`; `-G` on `j`), and the
//! orientations take the generalized forces `t_i = -dU/dn_i = -U_ci R^`
//! and `t_j = -dU/dn_j = U_cj R^`: the torques `n_i x t_i` and `n_j x
//! t_j` (`crate::md::patchy_forces`).
//!
//! **Virial.** The monomers are their own centres of mass: the virial of
//! the pair is `R (x) (-G)`. Its `U_0` part, `-r U_0' R^R^`, is the
//! "core" term of the stress tensor; the rest, `R (x) (-G_patch)`, the
//! "patch" term, vanishes for every pair without a bond contribution. It
//! is not symmetric: the bond exerts torques. `R (x) (-G) + n_i (x) t_i +
//! n_j (x) t_j` is (the energy is invariant under rotations).
//!
//! **The models.** `PatchModel: "W1=-3,DW=7"` takes `epsilon_b` and `u_h`
//! of one of the 16 optimized single-bond models (Table 2 of the note:
//! the PMF inner minimum `w_1` in -2, -3, -4, -10 and the PMF barrier
//! `Delta W` in 6.5, 7, 8, 9, both in `k_B T` at `k_B T = epsilon`) with
//! `r_b = 0.6`, `r_h = 0.85`, `theta_max = 27`, `dtheta = 3` and the
//! truncated and shifted core at `r_c = 2.5`, in reduced units scaled by
//! `sigma` and `epsilon`; the bond criterion of a model is its PMF
//! barrier top `r_bar`.
//!
//! **PMF and association constant.** [`PatchyLj::pmf`] is the pair
//! potential of mean force `w(r) = -k_B T ln <exp(-U / k_B T)>` over the
//! two orientations (`c_i`, `c_j` independent and uniform on `[-1, 1]`)
//! and [`PatchyLj::association_constant`] `K = 2 pi int_0^{R_c} r^2
//! exp(-w / k_B T) dr = rho_D / rho_M^2` of the dilute gas, `R_c` the
//! bond criterion.
//!
//! Units: lengths in Angstrom, energies in Kelvin, angles in degrees in
//! the parameters.

use crate::system::{dot, norm2};

/// The length scale `sigma` of the models in Angstrom: the NO2 size of
/// Polat et al. (2024).
pub const MODEL_SIGMA: f64 = 3.727;

/// The energy scale `epsilon / k_B` of the models in Kelvin: the NO2 well
/// depth of Polat et al. (2024), the design temperature of the models.
pub const MODEL_EPSILON: f64 = 262.17;

/// `2^(1/6)`: the LJ minimum in units of `sigma`.
pub const LJ_MINIMUM: f64 = 1.122_462_048_309_373;

/// The largest dimensionless curvature `alpha` of a monotonic S-curve.
pub const ALPHA_MAX: f64 = 20.0;

crate::input::input_enum! {
    /// The treatment of the Lennard-Jones tail of the core at the cut-off
    /// `r_c` (the input's `ForceField.Tail`).
    #[derive(Default)]
    pub enum CoreTail {
        /// Cut at `r_c`: the energy jumps there.
        Truncated = "Truncated",
        /// Shifted by `u_LJ(r_c)`: the energy is continuous, the force
        /// jumps (the truncated and shifted core of the models).
        #[default]
        Shifted = "Shifted",
        /// Shifted by `u_LJ(r_c) + (R - r_c) u_LJ'(r_c)`: energy and force
        /// are continuous at `r_c`.
        ShiftedForce = "ShiftedForce",
    }
}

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

/// The quintic Hermite S-curve `f(x; a) = S(x) + (a / 2) x^2 (1 - x)^3`
/// on `[0, 1]` and its slope `f' = x (1 - x)^2 [a (1 - x) + (30 - 3 a /
/// 2) x]`.
#[inline]
fn s_curve(x: f64, alpha: f64) -> (f64, f64) {
    let y = 1.0 - x;
    let f = x * x * x * (10.0 + x * (6.0 * x - 15.0)) + 0.5 * alpha * x * x * y * y * y;
    let df = x * y * y * (alpha * y + (30.0 - 1.5 * alpha) * x);
    (f, df)
}

/// A single-bond model of Table 2 of the note, reduced units (`sigma =
/// epsilon = k_B T = 1`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PatchyModel {
    /// The target PMF inner minimum `w_1` in `k_B T`.
    pub well: f64,
    /// The target PMF barrier `Delta W = w(r_bar) - w(r_0)` in `k_B T`.
    pub barrier: f64,
    /// `epsilon_b`.
    pub bond_epsilon: f64,
    /// `u_h`.
    pub barrier_energy: f64,
    /// The inner PMF minimum `r_1`.
    pub inner_minimum: f64,
    /// The PMF barrier top `r_bar`: the bond criterion.
    pub barrier_top: f64,
}

/// The bond length `r_b` of the models.
pub const MODEL_BOND_DISTANCE: f64 = 0.6;
/// The barrier position `r_h` of the models.
pub const MODEL_BARRIER_DISTANCE: f64 = 0.85;
/// The patch half-angle `theta_max` of the models, degrees.
pub const MODEL_PATCH_ANGLE: f64 = 27.0;
/// The half-width `dtheta` of the angular switch of the models, degrees.
pub const MODEL_PATCH_WIDTH: f64 = 3.0;

/// Table 2 of the note: `(w_1, Delta W, epsilon_b, u_h, r_1, r_bar)`.
const MODELS: [(f64, f64, f64, f64, f64, f64); 16] = [
    (-2.0, 6.5, 8.2444, -0.5929, 0.6002, 0.8348),
    (-2.0, 7.0, 8.2444, -0.0907, 0.6002, 0.8358),
    (-2.0, 8.0, 8.2444, 0.9136, 0.6002, 0.8372),
    (-2.0, 9.0, 8.2444, 1.9179, 0.6002, 0.8380),
    (-3.0, 6.5, 9.2444, -0.5922, 0.6001, 0.8358),
    (-3.0, 7.0, 9.2444, -0.0900, 0.6001, 0.8366),
    (-3.0, 8.0, 9.2444, 0.9141, 0.6001, 0.8377),
    (-3.0, 9.0, 9.2444, 1.9183, 0.6001, 0.8385),
    (-4.0, 6.5, 10.2444, -0.5916, 0.6001, 0.8366),
    (-4.0, 7.0, 10.2444, -0.0895, 0.6001, 0.8372),
    (-4.0, 8.0, 10.2444, 0.9145, 0.6001, 0.8382),
    (-4.0, 9.0, 10.2444, 1.9186, 0.6001, 0.8388),
    (-10.0, 6.5, 16.2445, -0.5893, 0.6001, 0.8396),
    (-10.0, 7.0, 16.2445, -0.0875, 0.6001, 0.8399),
    (-10.0, 8.0, 16.2445, 0.9162, 0.6001, 0.8402),
    (-10.0, 9.0, 16.2445, 1.9201, 0.6001, 0.8405),
];

impl PatchyModel {
    /// The 16 models, by `w_1`, then `Delta W`.
    pub fn all() -> Vec<PatchyModel> {
        MODELS
            .iter()
            .map(|&(well, barrier, eb, uh, r1, rbar)| PatchyModel {
                well,
                barrier,
                bond_epsilon: eb,
                barrier_energy: uh,
                inner_minimum: r1,
                barrier_top: rbar,
            })
            .collect()
    }

    /// The model of PMF well `well` (`w_1`) and barrier `barrier` (`Delta
    /// W`).
    ///
    /// # Errors
    ///
    /// `Error PatchyLJ !!! ...` when the table has no such model.
    pub fn model(well: f64, barrier: f64) -> Result<PatchyModel, String> {
        PatchyModel::all()
            .into_iter()
            .find(|m| (m.well - well).abs() < 1e-9 && (m.barrier - barrier).abs() < 1e-9)
            .ok_or_else(|| {
                format!(
                    "Error PatchyLJ !!! No tabulated patchy model W1 = {well}, DW = {barrier}: W1 = -2, -3, -4, -10 and DW = 6.5, 7, 8, 9"
                )
            })
    }

    /// The model called `name`, `W1=<w_1>,DW=<Delta W>`.
    ///
    /// # Errors
    ///
    /// `Error PatchyLJ !!! ...` for another name.
    pub fn named(name: &str) -> Result<PatchyModel, String> {
        let clean: String = name.chars().filter(|c| !c.is_whitespace()).collect();
        let bad = || {
            format!(
                "Error PatchyLJ !!! Unknown PatchModel {name:?}: W1=<w_1>,DW=<Delta W> (e.g. W1=-3,DW=7)"
            )
        };
        let mut well = None;
        let mut barrier = None;
        for part in clean.split(',') {
            let (key, value) = part.split_once('=').ok_or_else(bad)?;
            let value: f64 = value.parse().map_err(|_| bad())?;
            match key.to_ascii_uppercase().as_str() {
                "W1" => well = Some(value),
                "DW" => barrier = Some(value),
                _ => return Err(bad()),
            }
        }
        let (Some(w), Some(b)) = (well, barrier) else {
            return Err(bad());
        };
        PatchyModel::model(w, b)
    }

    /// The reduced parameters of the model (the truncated and shifted core
    /// at `2.5 sigma`; bond criterion its barrier top).
    pub fn params(&self) -> PatchyLjParams {
        PatchyLjParams {
            sigma: 1.0,
            epsilon: 1.0,
            bond_epsilon: self.bond_epsilon,
            bond_distance: MODEL_BOND_DISTANCE,
            barrier_distance: MODEL_BARRIER_DISTANCE,
            barrier_energy: self.barrier_energy,
            patch_angle: MODEL_PATCH_ANGLE,
            patch_width: MODEL_PATCH_WIDTH,
            bond_cutoff: self.barrier_top,
            cutoff: 2.5,
            tail: CoreTail::Shifted,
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
    /// `epsilon_b`: the depth of the bond (`U_b(r_b) = -epsilon_b`).
    pub bond_epsilon: f64,
    /// `r_b`: the bond length (the inner minimum of `U_b`).
    pub bond_distance: f64,
    /// `r_h`: the position of the barrier of `U_b`.
    pub barrier_distance: f64,
    /// `u_h`: the barrier energy `U_b(r_h)` (may be negative).
    pub barrier_energy: f64,
    /// `theta_max`: the patch half-angle, degrees.
    pub patch_angle: f64,
    /// `dtheta`: the half-width of the angular switch, degrees.
    pub patch_width: f64,
    /// The bond criterion `R_c` (the default of the AVBMC bonded region).
    pub bond_cutoff: f64,
    /// The cut-off `r_c` of the centre distance.
    pub cutoff: f64,
    /// The tail treatment of the core at the cut-off.
    pub tail: CoreTail,
}

impl PatchyLjParams {
    /// The model `w_1`, `Delta W` in reduced units.
    ///
    /// # Errors
    ///
    /// No such tabulated model.
    pub fn model_reduced(well: f64, barrier: f64) -> Result<PatchyLjParams, String> {
        Ok(PatchyModel::model(well, barrier)?.params())
    }

    /// The model `w_1`, `Delta W` with [`MODEL_SIGMA`] and
    /// [`MODEL_EPSILON`] (Angstrom and Kelvin; the design temperature is
    /// `epsilon / k_B` = 262.17 K).
    ///
    /// # Errors
    ///
    /// No such tabulated model.
    pub fn model(well: f64, barrier: f64) -> Result<PatchyLjParams, String> {
        Ok(PatchyLjParams::model_reduced(well, barrier)?.scaled(MODEL_SIGMA, MODEL_EPSILON))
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
            barrier_distance: self.barrier_distance * length,
            barrier_energy: self.barrier_energy * energy,
            bond_cutoff: self.bond_cutoff * length,
            cutoff: self.cutoff * length,
            ..self
        }
    }

    /// The bond reach `r_0 = 2^(1/6) sigma`: at and beyond it every pair
    /// is plain Lennard-Jones.
    pub fn bond_reach(&self) -> f64 {
        LJ_MINIMUM * self.sigma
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
    /// Whether the bond term acts (`phi > 0` or a patch in its switch);
    /// without it every patch field below is zero.
    pub bonded: bool,
    /// The patch part of the force on centre `i` (the bond term of `G`),
    /// Kelvin/Angstrom.
    pub f_patch: [f64; 3],
    /// The generalized force `t_i = -dU/dn_i` on the orientation of `i`,
    /// Kelvin: the torque on `i` is `n_i x t_i`.
    pub t_i: [f64; 3],
    /// The generalized force `t_j = -dU/dn_j` on the orientation of `j`.
    pub t_j: [f64; 3],
    /// The bond weight `phi = g_i g_j` in `[0, 1]` (0 at and beyond the
    /// bond reach).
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
    /// `4 epsilon_b sigma_b^12` and `4 epsilon_b sigma_b^6` of the inner
    /// wall.
    b12: f64,
    b6: f64,
    /// The tail of the core.
    energy_shift: f64,
    force_shift: f64,
    rb: f64,
    rh: f64,
    r0: f64,
    /// The core minimum `u_0` (energy shift included).
    u0: f64,
    /// `L_1`, `dU_1`, `alpha_1` and `L_2`, `dU_2`, `alpha_2`.
    l1: f64,
    du1: f64,
    alpha1: f64,
    l2: f64,
    du2: f64,
    alpha2: f64,
    /// The bond reach `r_0` squared.
    reach2: f64,
    /// `c_out` and `1 / (c_in - c_out)`.
    c_out: f64,
    inv_dc: f64,
}
/// The checks of the parameters that need no kernel: finite and
/// positive values, the patch below 180 degrees, `r_b < r_h < r_0`
/// and a cut-off beyond `r_0`.
fn check_geometry(p: &PatchyLjParams) -> Result<(), String> {
    let err = |msg: String| Err(format!("Error PatchyLJ !!! {msg}"));
    let named = [
        ("sigma", p.sigma),
        ("epsilon", p.epsilon),
        ("bond_epsilon", p.bond_epsilon),
        ("bond_distance", p.bond_distance),
        ("barrier_distance", p.barrier_distance),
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
    if !p.barrier_energy.is_finite() {
        return err(format!(
            "barrier_energy must be a finite number, not {}",
            p.barrier_energy
        ));
    }
    if p.patch_angle + p.patch_width >= 180.0 {
        return err(format!(
            "patch_angle + patch_width must lie below 180 degrees, not {}",
            p.patch_angle + p.patch_width
        ));
    }
    let r0 = p.bond_reach();
    if !(p.bond_distance < p.barrier_distance && p.barrier_distance < r0) {
        return err(format!(
            "The bond length r_b = {}, the barrier r_h = {} and the core minimum r_0 = 2^(1/6) sigma = {r0} must be ordered r_b < r_h < r_0",
            p.bond_distance, p.barrier_distance
        ));
    }
    if p.cutoff <= r0 {
        return err(format!(
            "The cutoff {} must lie beyond the core minimum 2^(1/6) sigma ({r0})",
            p.cutoff
        ));
    }
    Ok(())
}

impl PatchyLj {
    /// The kernel of the parameters `p`.
    ///
    /// # Errors
    ///
    /// `Error PatchyLJ !!! ...`: a non-finite parameter; `sigma`,
    /// `epsilon`, `epsilon_b`, `r_b`, `r_h`, `theta_max`, `dtheta`, the
    /// bond criterion or the cut-off not positive; `theta_max + dtheta` at
    /// or beyond 180 degrees; not `r_b < r_h < r_0 = 2^(1/6) sigma`; `u_h`
    /// not above both minima `-epsilon_b` and `u_0`; an S-curve that is
    /// not monotonic (`alpha_1` or `alpha_2` at or above 20: the barrier
    /// too low or too close to a minimum); a cut-off not beyond `r_0`.
    pub fn new(p: PatchyLjParams) -> Result<PatchyLj, String> {
        let err = |msg: String| Err(format!("Error PatchyLJ !!! {msg}"));
        check_geometry(&p)?;
        let r0 = p.bond_reach();
        let s6 = p.sigma.powi(6);
        let sigma_b = p.bond_distance / LJ_MINIMUM;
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
            rh: p.barrier_distance,
            r0,
            u0: -p.epsilon,
            l1: p.barrier_distance - p.bond_distance,
            du1: 0.0,
            alpha1: 0.0,
            l2: r0 - p.barrier_distance,
            du2: 0.0,
            alpha2: 0.0,
            reach2: r0 * r0,
            c_out: 0.0,
            inv_dc: 0.0,
        };
        let (u_rc, du_rc) = kernel.core_plain(p.cutoff);
        if p.tail != CoreTail::Truncated {
            kernel.energy_shift = u_rc;
        }
        if p.tail == CoreTail::ShiftedForce {
            kernel.force_shift = du_rc;
        }
        kernel.u0 = -p.epsilon - kernel.energy_shift;
        kernel.du1 = p.barrier_energy + p.bond_epsilon;
        kernel.du2 = p.barrier_energy - kernel.u0;
        if kernel.du1 <= 0.0 || kernel.du2 <= 0.0 {
            return err(format!(
                "The barrier energy u_h = {} must lie above the bond minimum -epsilon_b = {} and the core minimum u_0 = {}",
                p.barrier_energy, -p.bond_epsilon, kernel.u0
            ));
        }
        let k_b = 72.0 * p.bond_epsilon / (p.bond_distance * p.bond_distance);
        let k_0 = 72.0 * p.epsilon / (r0 * r0);
        kernel.alpha1 = k_b * kernel.l1 * kernel.l1 / kernel.du1;
        kernel.alpha2 = k_0 * kernel.l2 * kernel.l2 / kernel.du2;
        for (name, alpha) in [("inner", kernel.alpha1), ("outer", kernel.alpha2)] {
            if alpha >= ALPHA_MAX {
                return err(format!(
                    "The {name} slope of the bond is not monotonic: alpha = {alpha} must lie below {ALPHA_MAX} (raise the barrier energy or move the barrier away from the minimum)"
                ));
            }
        }
        let deg = std::f64::consts::PI / 180.0;
        kernel.c_out = ((p.patch_angle + p.patch_width) * deg).cos();
        let c_in = ((p.patch_angle - p.patch_width).max(0.0) * deg).cos();
        kernel.inv_dc = 1.0 / (c_in - kernel.c_out);
        Ok(kernel)
    }

    /// The model `w_1`, `Delta W` in Angstrom and Kelvin
    /// ([`PatchyLjParams::model`]).
    ///
    /// # Errors
    ///
    /// No such tabulated model.
    pub fn model(well: f64, barrier: f64) -> Result<PatchyLj, String> {
        PatchyLj::new(PatchyLjParams::model(well, barrier)?)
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
    pub fn tail(&self) -> CoreTail {
        self.params.tail
    }

    /// The bond criterion `R_c` in Angstrom.
    pub fn bond_cutoff(&self) -> f64 {
        self.params.bond_cutoff
    }

    /// The bond reach `r_0 = 2^(1/6) sigma` in Angstrom.
    pub fn bond_reach(&self) -> f64 {
        self.r0
    }

    /// The dimensionless curvatures `(alpha_1, alpha_2)` of the two
    /// S-curves (each below 20).
    pub fn alphas(&self) -> (f64, f64) {
        (self.alpha1, self.alpha2)
    }

    /// The pair energy in Kelvin of two facing patches at the bond length
    /// `r_b` (tail included): the bond minimum.
    pub fn bond_minimum(&self) -> f64 {
        let r = self.rb;
        self.energy([r, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0])
    }

    /// The plain core `U_LJ` and its slope at `r`.
    #[inline]
    fn core_plain(&self, r: f64) -> (f64, f64) {
        let inv2 = 1.0 / (r * r);
        let inv6 = inv2 * inv2 * inv2;
        (
            inv6 * (self.lj12 * inv6 - self.lj6),
            -6.0 * inv6 * (2.0 * self.lj12 * inv6 - self.lj6) / r,
        )
    }

    /// The double well `U_b` and its slope at `r` (the energy shift of the
    /// tail in its outer branch, no force shift).
    pub fn bond_potential(&self, r: f64) -> (f64, f64) {
        if r <= self.rb {
            let inv2 = 1.0 / (r * r);
            let inv6 = inv2 * inv2 * inv2;
            (
                inv6 * (self.b12 * inv6 - self.b6),
                -6.0 * inv6 * (2.0 * self.b12 * inv6 - self.b6) / r,
            )
        } else if r <= self.rh {
            let (f, df) = s_curve((r - self.rb) / self.l1, self.alpha1);
            (
                -self.params.bond_epsilon + self.du1 * f,
                self.du1 * df / self.l1,
            )
        } else if r < self.r0 {
            let (f, df) = s_curve((self.r0 - r) / self.l2, self.alpha2);
            (self.u0 + self.du2 * f, -self.du2 * df / self.l2)
        } else {
            let (u, du) = self.core_plain(r);
            (u - self.energy_shift, du)
        }
    }

    /// The facing-pair energy `U_b` as the pair sees it (the energy shift
    /// of the tail and, shifted-force, its linear term) and its slope at
    /// `r < r_0`.
    #[inline]
    fn bond_terms(&self, r: f64) -> (f64, f64) {
        let (ub, dub) = self.bond_potential(r);
        (
            ub - (r - self.rc) * self.force_shift,
            dub - self.force_shift,
        )
    }

    /// The angular switch `g(c)` and its slope.
    #[inline]
    pub fn patch_switch(&self, c: f64) -> (f64, f64) {
        let (s, ds) = smootherstep((c - self.c_out) * self.inv_dc);
        (s, ds * self.inv_dc)
    }

    /// `1 - g(c)`, computed as `S(1 - t)` (`1 - S(t) = S(1 - t)`): no
    /// difference of nearly equal numbers near an aligned patch.
    #[inline]
    fn patch_complement(&self, c: f64) -> f64 {
        smootherstep(1.0 - (c - self.c_out) * self.inv_dc).0
    }

    /// `1 - g_i g_j = q_i + g_i q_j` with `q = 1 - g` ([`Self::patch_complement`]).
    #[inline]
    fn unbonded_weight(&self, ci: f64, cj: f64, gi: f64) -> f64 {
        self.patch_complement(ci) + gi * self.patch_complement(cj)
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

    /// The bond weight `phi = g_i g_j` of the pair (0 at and beyond the
    /// bond reach `r_0`), arguments as in [`PatchyLj::pair`].
    pub fn bond_weight(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> f64 {
        let r2 = norm2(r);
        if r2 >= self.reach2 || r2 <= 0.0 {
            return 0.0;
        }
        let d = r2.sqrt();
        let (ci, cj) = (dot(e_i, r) / d, -dot(e_j, r) / d);
        self.patch_switch(ci).0 * self.patch_switch(cj).0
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
                let w = gi * self.patch_switch(cj).0;
                // the weighted form: the core is multiplied by 1 - w, no
                // difference of two large numbers
                u = self.unbonded_weight(ci, cj, gi) * u + w * self.bond_terms(d).0;
            }
        }
        u
    }

    /// The energy and the forces of the pair with centre displacement `r
    /// = c_j - c_i` (minimum image) and orientations `e_i`, `e_j` (the
    /// unit patch vectors `n_i`, `n_j` of the monomers).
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
        let weight = gi * gj;
        if weight <= 0.0 && dgi * gj <= 0.0 && gi * dgj <= 0.0 {
            return out;
        }
        // The weighted form U = (1 - w) U_0 + w U_b: the core and its force
        // are multiplied by 1 - w, the bond's by w; the angular forces
        // carry U_b - U_0.
        let (ub, ub_slope) = self.bond_terms(d);
        let delta = ub - u;
        let rest = self.unbonded_weight(ci, cj, gi);
        out.upot = rest * u + weight * ub;
        out.u_r_over_r = rest * u_r_over_r;
        let u_r = weight * ub_slope;
        let u_ci = dgi * gj * delta;
        let u_cj = gi * dgj * delta;
        out.bonded = true;
        out.weight = weight;
        out.f_patch = std::array::from_fn(|k| {
            u_r * n[k] + (u_ci * (e_i[k] - ci * n[k]) + u_cj * (-e_j[k] - cj * n[k])) * inv
        });
        out.t_i = n.map(|x| -u_ci * x);
        out.t_j = n.map(|x| u_cj * x);
        out
    }

    /// The input name of the potential.
    pub fn name(&self) -> &'static str {
        "PatchyLJ"
    }

    /// The energy and the generalized forces of the pair: the total force
    /// `f` on centre `i` (`-f` on centre `j`) and the generalized forces
    /// `t_i = -dU/dn_i`, `t_j = -dU/dn_j` on the orientations, Kelvin and
    /// Kelvin/Angstrom; the torques are `n_i x t_i` and `n_j x t_j`.
    pub fn generalized_forces(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> GeneralizedPair {
        let p = self.pair(r, e_i, e_j);
        GeneralizedPair {
            upot: p.upot,
            f: std::array::from_fn(|q| p.u_r_over_r * r[q] + p.f_patch[q]),
            t_i: p.t_i,
            t_j: p.t_j,
        }
    }

    /// The energy and the forces of the pair in the two-site form of the
    /// monomers: each monomer is its Lennard-Jones centre `A` and a dummy
    /// site `B` that marks the patch, `n = (B - A) / |B - A|` (the
    /// distance `|B - A|` held by a constraint). Arguments: `A_j - A_i`
    /// (minimum image) and the bond vectors `d_i = B_i - A_i`, `d_j = B_j
    /// - A_j`. With `f`, `t_i`, `t_j` of [`PatchyLj::generalized_forces`]
    /// and `P_i = 1 - n_i n_i`:
    ///
    /// ```text
    /// F_Bi = P_i t_i / |d_i|,   F_Ai = f - F_Bi,
    /// F_Bj = P_j t_j / |d_j|,   F_Aj = -f - F_Bj,
    /// ```
    ///
    /// the exact gradients `-dU/dr` of the four site positions: they sum
    /// to zero and exert no net torque.
    pub fn site_forces(&self, r: [f64; 3], d_i: [f64; 3], d_j: [f64; 3]) -> SitePair {
        let (li, lj) = (norm2(d_i).sqrt(), norm2(d_j).sqrt());
        let (n_i, n_j) = (d_i.map(|x| x / li), d_j.map(|x| x / lj));
        let g = self.generalized_forces(r, n_i, n_j);
        let project = |t: [f64; 3], n: [f64; 3], l: f64| -> [f64; 3] {
            let tn = dot(t, n);
            std::array::from_fn(|k| (t[k] - tn * n[k]) / l)
        };
        let dummy = [project(g.t_i, n_i, li), project(g.t_j, n_j, lj)];
        SitePair {
            upot: g.upot,
            f_ai: std::array::from_fn(|k| g.f[k] - dummy[0][k]),
            f_bi: dummy[0],
            f_aj: std::array::from_fn(|k| -g.f[k] - dummy[1][k]),
            f_bj: dummy[1],
        }
    }

    /// The pair potential of mean force `w(r)` in Kelvin at the
    /// temperature `temperature` (Kelvin): `-T ln <exp(-U / T)>` over two
    /// independent uniform orientations (48-point Gauss-Legendre over the
    /// patch switch). `w = U_0` at and beyond the bond reach.
    pub fn pmf(&self, r: f64, temperature: f64) -> f64 {
        self.pmf_over(&self.orientation_nodes(), r, temperature)
    }

    /// [`PatchyLj::pmf`] over the cosine nodes `nodes`.
    fn pmf_over(&self, nodes: &[(f64, f64)], r: f64, temperature: f64) -> f64 {
        let (u0, _) = self.core_terms(r * r);
        if r >= self.r0 {
            return u0;
        }
        let ub = self.bond_terms(r).0;
        let mut terms = Vec::with_capacity(nodes.len() * nodes.len());
        for &(gi, pi) in nodes {
            for &(gj, pj) in nodes {
                let w = gi * gj;
                terms.push((pi * pj, -((1.0 - w) * u0 + w * ub) / temperature));
            }
        }
        let top = terms.iter().map(|t| t.1).fold(f64::NEG_INFINITY, f64::max);
        let sum: f64 = terms.iter().map(|&(p, e)| p * (e - top).exp()).sum();
        -temperature * (top + sum.ln())
    }

    /// The `(g, probability)` nodes of one cosine uniform on `[-1, 1]`:
    /// inside the patch, turned away, and the Gauss-Legendre nodes of the
    /// switch.
    fn orientation_nodes(&self) -> Vec<(f64, f64)> {
        let c_in = self.c_out + 1.0 / self.inv_dc;
        let (x, w) = gauss_legendre(48);
        let mut nodes = vec![
            (1.0, (1.0 - c_in) / 2.0),
            (0.0, f64::midpoint(1.0, self.c_out)),
        ];
        for (xi, wi) in x.iter().zip(&w) {
            let c = self.c_out + (c_in - self.c_out) * (1.0 + xi) / 2.0;
            nodes.push((self.patch_switch(c).0, (c_in - self.c_out) / 4.0 * wi));
        }
        nodes
    }

    /// The association constant `K = 2 pi int_0^{R_c} r^2 exp(-w(r) / T)
    /// dr` in Angstrom^3 at the temperature `temperature` (Kelvin), `R_c`
    /// the bond criterion: `rho_D / rho_M^2` of the dilute gas (Simpson,
    /// from `r_b / 2`, where the inner wall leaves nothing).
    pub fn association_constant(&self, temperature: f64) -> f64 {
        let (a, b) = (0.5 * self.rb, self.params.bond_cutoff);
        let nodes = self.orientation_nodes();
        let panels = 8000;
        let h = (b - a) / f64::from(panels);
        let integral: f64 = (0..=panels)
            .map(|i| {
                let r = a + f64::from(i) * h;
                let weight = if i == 0 || i == panels {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                weight * r * r * (-self.pmf_over(&nodes, r, temperature) / temperature).exp()
            })
            .sum::<f64>()
            * h
            / 3.0;
        2.0 * std::f64::consts::PI * integral
    }
}

/// The nodes and weights of the `n`-point Gauss-Legendre rule on `[-1,
/// 1]`.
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

/// The energy and generalized forces of one pair of monomers (see
/// [`PatchyLj::generalized_forces`]).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct GeneralizedPair {
    /// The pair energy in Kelvin.
    pub upot: f64,
    /// The force on centre `i` in Kelvin/Angstrom.
    pub f: [f64; 3],
    /// `-dU/dn_i` in Kelvin.
    pub t_i: [f64; 3],
    /// `-dU/dn_j` in Kelvin.
    pub t_j: [f64; 3],
}

/// The energy and the forces on the four sites of a pair of two-site
/// monomers (see [`PatchyLj::site_forces`]); Kelvin and Kelvin/Angstrom.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SitePair {
    /// The pair energy.
    pub upot: f64,
    /// The force on the Lennard-Jones centre `A_i`.
    pub f_ai: [f64; 3],
    /// The force on the dummy site `B_i`.
    pub f_bi: [f64; 3],
    /// The force on `A_j`.
    pub f_aj: [f64; 3],
    /// The force on `B_j`.
    pub f_bj: [f64; 3],
}

#[cfg(test)]
mod tests;
