//! The anchor potential: an orientation-dependent core + patch pair
//! interaction (the NO2 dimerisation model). Molecule `i` has a
//! Lennard-Jones core at `r_i` and a patch at `p_i = r_i + a n_i` (`n_i`
//! a unit vector). A pair `i, j` interacts through the core distance and
//! the patch distance:
//!
//! ```text
//! R = r_j - r_i                        (the minimum-image core displacement)
//! s = p_j - p_i = R + a (n_j - n_i)    R = |R|, s = |s|
//!
//! U(R, s) = 4 eps(s) [(k(s)/R)^12 - (k(s)/R)^6]
//! k(s)    = k0    + (sigma   - k0)    S((s - s_lo) / (s_hi - s_lo))
//! eps(s)  = delta + (epsilon - delta) S((s - z_lo) / (z_hi - z_lo))
//! S(y)    = 6 y^5 - 15 y^4 + 10 y^3 on [0, 1], 0 below, 1 above
//! ```
//!
//! When the patches meet (`s` small) the pair is a short, deep well of
//! size `k0` and depth `delta`; when they are apart (`s >= s_max =
//! max(s_hi, z_hi)`) it is plain Lennard-Jones. The switch `S` is C²
//! (`S' = 30 y^2 (1 - y)^2` and `S''` vanish at both ends), so `U` is C²
//! in `s`. With `q = k / R` the two partial derivatives are
//!
//! ```text
//! u_r = dU/dR|_s = 24 eps / R (q^6 - 2 q^12)
//! u_s = dU/ds|_R = 4 eps'(s) (q^12 - q^6) + 24 eps k'(s) / k (2 q^12 - q^6)
//! ```
//!
//! and the four site forces are `u_r R^` on core `i`, `u_s s^` on patch
//! `i`, and their negatives on core and patch `j`. The patch force is
//! exactly zero for `s >= s_max` and at `s = 0` (where `u_s = 0`).
//!
//! **Cut-off.** Since `s >= R - 2a`, every pair with `R >= 2a + s_max`
//! (`1.20 sigma` for NO2) is plain Lennard-Jones. The cut-off `r_c` must
//! lie beyond that, so the [`AnchorTail`] shift constants are those of
//! plain Lennard-Jones, computed once. Beyond `r_c` everything is zero.
//!
//! **Virial.** The site virial tensor is `W = sum_sites x (x) f = R (x)
//! f_j,core + s (x) f_j,patch = -(u_r / R) R (x) R - (u_s / s) s (x) s`
//! (symmetric), so `tr W = -R u_r - s u_s`: the convention of
//! `crate::energy::forces`, where a pair's virial is `-r dU/dr`
//! (positive for repulsion). It is the derivative under an affine
//! deformation of all four sites, `a` included. For rigid molecules
//! with `a` fixed the molecular virial (deforming the cores only) is
//! `W + (R - s) (x) f_j,patch = W - a (n_j - n_i) (x) f_j,patch`.
//!
//! Units: lengths in Angstrom, energies in Kelvin, forces in
//! Kelvin/Angstrom.

use crate::system::norm2;

/// The NO2 size `sigma` in Angstrom.
pub const NO2_SIGMA: f64 = 3.727;

/// The NO2 well depth `epsilon / k_B` in Kelvin.
pub const NO2_EPSILON: f64 = 262.17;

crate::input::input_enum! {
    /// The treatment of the Lennard-Jones tail at the cut-off `r_c` (the
    /// input's `ForceField.Tail`).
    #[derive(Default)]
    pub enum AnchorTail {
        /// Cut at `r_c`: the energy jumps there.
        Truncated = "Truncated",
        /// Shifted by `U_LJ(r_c)`: the energy is continuous, the force
        /// jumps.
        Shifted = "Shifted",
        /// Shifted by `U_LJ(r_c) + (R - r_c) U_LJ'(r_c)`: energy and force
        /// are continuous at `r_c`.
        #[default]
        ShiftedForce = "ShiftedForce",
    }
}

/// The parameters of an anchor potential, validated by [`Anchor::new`].
/// Lengths in Angstrom, energies in Kelvin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AnchorParams {
    /// `sigma`: the Lennard-Jones size of separated patches.
    pub sigma: f64,
    /// `epsilon`: the Lennard-Jones depth of separated patches.
    pub epsilon: f64,
    /// `a`: the distance of the patch from the core.
    pub a: f64,
    /// `k0`: the size of the pair when the patches meet.
    pub k0: f64,
    /// `delta`: the depth of the pair when the patches meet.
    pub delta: f64,
    /// `s_lo`: where the size switch starts.
    pub s_lo: f64,
    /// `s_hi`: where the size switch ends.
    pub s_hi: f64,
    /// `z_lo`: where the depth switch starts.
    pub z_lo: f64,
    /// `z_hi`: where the depth switch ends.
    pub z_hi: f64,
    /// The cut-off `r_c` of the core distance.
    pub cutoff: f64,
    /// The tail treatment at the cut-off.
    pub tail: AnchorTail,
}

impl AnchorParams {
    /// The NO2 baseline in reduced units (`sigma = epsilon = 1`), with
    /// the cut-off `2.5 sigma` and a shifted-force tail.
    pub fn no2_reduced() -> AnchorParams {
        AnchorParams {
            sigma: 1.0,
            epsilon: 1.0,
            a: 0.325,
            k0: 0.5906,
            delta: 26.975,
            s_lo: 0.005_397,
            s_hi: 0.55,
            z_lo: 0.005_397,
            z_hi: 0.072_561,
            cutoff: 2.5,
            tail: AnchorTail::ShiftedForce,
        }
    }

    /// The NO2 baseline in Angstrom and Kelvin: [`AnchorParams::no2_reduced`]
    /// scaled by [`NO2_SIGMA`] and [`NO2_EPSILON`].
    pub fn no2_baseline() -> AnchorParams {
        AnchorParams::no2_reduced().scaled(NO2_SIGMA, NO2_EPSILON)
    }

    /// These parameters with every length times `length` and every
    /// energy times `energy` (reduced units to physical ones).
    #[must_use]
    pub fn scaled(self, length: f64, energy: f64) -> AnchorParams {
        AnchorParams {
            sigma: self.sigma * length,
            epsilon: self.epsilon * energy,
            a: self.a * length,
            k0: self.k0 * length,
            delta: self.delta * energy,
            s_lo: self.s_lo * length,
            s_hi: self.s_hi * length,
            z_lo: self.z_lo * length,
            z_hi: self.z_hi * length,
            cutoff: self.cutoff * length,
            tail: self.tail,
        }
    }

    /// The core distance `2a + max(s_hi, z_hi)` beyond which every pair is
    /// plain Lennard-Jones.
    pub fn plain_lj_distance(&self) -> f64 {
        2.0 * self.a + self.s_hi.max(self.z_hi)
    }
}

/// The energy and forces of one pair (see [`Anchor::forces_virial_energy`]).
/// The forces on core `j` and patch `j` are the negatives of those on `i`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct AnchorPair {
    /// The pair energy in Kelvin, tail treatment included.
    pub upot: f64,
    /// The force on core `i`, `u_r R^`, in Kelvin/Angstrom.
    pub f_core: [f64; 3],
    /// The force on patch `i`, `u_s s^`, in Kelvin/Angstrom.
    pub f_patch: [f64; 3],
    /// The site virial tensor `W` in Kelvin (symmetric, see the module
    /// documentation).
    pub virial: [[f64; 3]; 3],
    /// Its trace `-R u_r - s u_s`, the scalar virial of
    /// `crate::energy::forces`.
    pub vir: f64,
}

/// The precomputed anchor pair kernel: every derived constant folded
/// in, so the hot loop does one division in the plain Lennard-Jones
/// region and takes square roots only where it must.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Anchor {
    /// `a`.
    a: f64,
    /// `r_c^2`.
    rc2: f64,
    /// `max(s_hi, z_hi)` and its square: at and beyond it the pair is
    /// plain LJ.
    smax: f64,
    smax2: f64,
    /// `4 epsilon sigma^12` and `4 epsilon sigma^6`.
    lj12: f64,
    lj6: f64,
    /// The size switch `k(s) = sigma - (sigma - k0) (1 - S)`; written
    /// from the `sigma` end so `k = sigma` exactly where the switch ends.
    sigma: f64,
    sigma_minus_k0: f64,
    s_lo: f64,
    inv_s_width: f64,
    /// The depth switch `eps(s) = epsilon - (epsilon - delta) (1 - S)`.
    epsilon: f64,
    epsilon_minus_delta: f64,
    z_lo: f64,
    inv_z_width: f64,
    /// `z_hi`: below it the depth has switched towards `delta`.
    z_hi: f64,
    /// The tail: `r_c`, the energy shift `U_LJ(r_c)` (0 when truncated)
    /// and the shifted-force slope `U_LJ'(r_c)` (0 unless shifted-force).
    rc: f64,
    energy_shift: f64,
    force_shift: f64,
    tail: AnchorTail,
}

/// The switch `S(y)` and its derivative `S'(y)` for `y` already clamped
/// to `[0, 1]` (where both are flat: `S'(0) = S'(1) = 0`).
#[inline]
fn switch(y: f64) -> (f64, f64) {
    let y2 = y * y;
    let one_minus_y = 1.0 - y;
    (
        y2 * y * (10.0 + y * (-15.0 + 6.0 * y)),
        30.0 * y2 * one_minus_y * one_minus_y,
    )
}

/// The argument `(x - lo) / width` of the switch, clamped to `[0, 1]`.
#[inline]
fn switch_argument(x: f64, lo: f64, inv_width: f64) -> f64 {
    ((x - lo) * inv_width).clamp(0.0, 1.0)
}

/// `a + c b` per component.
#[inline]
fn add_scaled(a: [f64; 3], c: f64, b: [f64; 3]) -> [f64; 3] {
    [a[0] + c * b[0], a[1] + c * b[1], a[2] + c * b[2]]
}

/// `c v`.
#[inline]
fn scale(c: f64, v: [f64; 3]) -> [f64; 3] {
    [c * v[0], c * v[1], c * v[2]]
}

/// The pair energy and its force coefficients inside the cut-off:
/// `u`, `u_r / R` and `u_s / s` (the force coefficients of the
/// displacement vectors).
#[derive(Debug, Clone, Copy)]
struct Terms {
    u: f64,
    u_r_over_r: f64,
    u_s_over_s: f64,
}

impl Anchor {
    /// The kernel of the parameters `p`.
    ///
    /// # Errors
    ///
    /// `Error Anchor !!! ...`: a non-finite parameter; `sigma`,
    /// `epsilon`, `delta`, `a` or `k0` not positive; a switch interval
    /// not `0 <= lo < hi`; a cut-off not beyond `2a + max(s_hi, z_hi)`,
    /// where the patches stop acting.
    pub fn new(p: AnchorParams) -> Result<Anchor, String> {
        let err = |msg: String| Err(format!("Error Anchor !!! {msg}"));
        let named = [
            ("sigma", p.sigma),
            ("epsilon", p.epsilon),
            ("a", p.a),
            ("k0", p.k0),
            ("delta", p.delta),
            ("s_lo", p.s_lo),
            ("s_hi", p.s_hi),
            ("z_lo", p.z_lo),
            ("z_hi", p.z_hi),
            ("cutoff", p.cutoff),
        ];
        // Every input a number first: the checks below are then plain
        // comparisons (NaN passes every `<=`).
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
        for (lo_name, lo, hi_name, hi) in [
            ("s_lo", p.s_lo, "s_hi", p.s_hi),
            ("z_lo", p.z_lo, "z_hi", p.z_hi),
        ] {
            if lo < 0.0 || lo >= hi {
                return err(format!(
                    "Need 0 <= {lo_name} < {hi_name}, not {lo} and {hi}"
                ));
            }
        }
        let plain = p.plain_lj_distance();
        if p.cutoff <= plain {
            return err(format!(
                "The cutoff {} must lie beyond 2a + max(s_hi, z_hi) = {plain}, where the pair is plain Lennard-Jones",
                p.cutoff
            ));
        }

        let sigma6 = p.sigma.powi(6);
        let smax = p.s_hi.max(p.z_hi);
        let mut kernel = Anchor {
            a: p.a,
            rc2: p.cutoff * p.cutoff,
            smax,
            smax2: smax * smax,
            lj12: 4.0 * p.epsilon * sigma6 * sigma6,
            lj6: 4.0 * p.epsilon * sigma6,
            sigma: p.sigma,
            sigma_minus_k0: p.sigma - p.k0,
            s_lo: p.s_lo,
            inv_s_width: 1.0 / (p.s_hi - p.s_lo),
            epsilon: p.epsilon,
            epsilon_minus_delta: p.epsilon - p.delta,
            z_lo: p.z_lo,
            inv_z_width: 1.0 / (p.z_hi - p.z_lo),
            z_hi: p.z_hi,
            rc: p.cutoff,
            energy_shift: 0.0,
            force_shift: 0.0,
            tail: p.tail,
        };
        // The shifts are plain-LJ values: r_c lies in the plain-LJ region.
        let at_rc = kernel.plain_lj(kernel.rc2);
        if p.tail != AnchorTail::Truncated {
            kernel.energy_shift = at_rc.u;
        }
        if p.tail == AnchorTail::ShiftedForce {
            kernel.force_shift = at_rc.u_r_over_r * p.cutoff;
        }
        Ok(kernel)
    }

    /// The NO2 baseline kernel in Angstrom and Kelvin
    /// ([`AnchorParams::no2_baseline`]).
    ///
    /// # Panics
    ///
    /// Never: the baseline is valid.
    pub fn no2_baseline() -> Anchor {
        Anchor::new(AnchorParams::no2_baseline()).expect("the NO2 baseline is valid")
    }

    /// The patch distance `a` in Angstrom.
    pub fn a(&self) -> f64 {
        self.a
    }

    /// The Lennard-Jones size `sigma` of separated patches in Angstrom.
    pub fn sigma(&self) -> f64 {
        self.sigma
    }

    /// The cut-off radius `r_c` of the core distance in Angstrom.
    pub fn cutoff(&self) -> f64 {
        self.rc
    }

    /// The tail treatment.
    pub fn tail(&self) -> AnchorTail {
        self.tail
    }

    /// The patch distance `z_hi` in Angstrom below which the depth of the
    /// pair has switched from `epsilon` towards the bond depth `delta`:
    /// the patches are in chemical contact.
    pub fn depth_switch_end(&self) -> f64 {
        self.z_hi
    }

    /// The patch distance `max(s_hi, z_hi)` in Angstrom at and beyond
    /// which the pair is plain Lennard-Jones: the patches no longer act.
    pub fn patch_reach(&self) -> f64 {
        self.smax
    }

    /// The pair energy in Kelvin of the bonded minimum: the patches
    /// together (`s = 0`) and the cores at `2^(1/6) k0`, the minimum of
    /// the well of size `k0` and depth `delta` (tail included).
    pub fn bond_minimum(&self) -> f64 {
        let k0 = self.sigma - self.sigma_minus_k0;
        self.energy_rs(2.0_f64.powf(1.0 / 6.0) * k0, 0.0)
    }

    /// The energy, the forces on core `i` and patch `i` and the site
    /// virial of the pair with core displacement `r = r_j - r_i`
    /// (minimum image) and orientations `n_i`, `n_j` (unit vectors).
    /// All zero at and beyond the cut-off.
    #[inline]
    pub fn forces_virial_energy(&self, r: [f64; 3], n_i: [f64; 3], n_j: [f64; 3]) -> AnchorPair {
        self.forces_virial_energy_sites(r, self.patch_displacement(r, n_i, n_j))
    }

    /// [`Anchor::forces_virial_energy`] from the core displacement `r =
    /// r_j - r_i` and the patch displacement `s = p_j - p_i`.
    #[inline]
    pub fn forces_virial_energy_sites(&self, r: [f64; 3], s: [f64; 3]) -> AnchorPair {
        let r2 = norm2(r);
        if r2 >= self.rc2 {
            return AnchorPair::default();
        }
        let t = self.terms(r2, norm2(s));
        let f_core = scale(t.u_r_over_r, r);
        let f_patch = scale(t.u_s_over_s, s);
        // -(u_r/R) R (x) R - (u_s/s) s (x) s, with the products of
        // components first so the tensor is exactly symmetric.
        let virial = std::array::from_fn(|a| {
            std::array::from_fn(|b| -(r[a] * r[b] * t.u_r_over_r + s[a] * s[b] * t.u_s_over_s))
        });
        AnchorPair {
            upot: t.u,
            f_core,
            f_patch,
            virial,
            vir: -(t.u_r_over_r * r2 + t.u_s_over_s * norm2(s)),
        }
    }

    /// The pair energy alone (Monte Carlo), arguments as in
    /// [`Anchor::forces_virial_energy`].
    #[inline]
    pub fn energy(&self, r: [f64; 3], n_i: [f64; 3], n_j: [f64; 3]) -> f64 {
        self.energy_sites(r, self.patch_displacement(r, n_i, n_j))
    }

    /// The pair energy alone from the core and patch displacements.
    #[inline]
    pub fn energy_sites(&self, r: [f64; 3], s: [f64; 3]) -> f64 {
        let r2 = norm2(r);
        if r2 >= self.rc2 {
            return 0.0;
        }
        // The force terms are pure arithmetic: inlined here, the
        // optimiser drops them.
        self.terms(r2, norm2(s)).u
    }

    /// The pair energy `U(R, s)` (tail treatment included) at the core
    /// distance `r` and the patch distance `s`.
    pub fn energy_rs(&self, r: f64, s: f64) -> f64 {
        self.energy_sites([r, 0.0, 0.0], [s, 0.0, 0.0])
    }

    /// `s = r + a (n_j - n_i)`.
    #[inline]
    fn patch_displacement(&self, r: [f64; 3], n_i: [f64; 3], n_j: [f64; 3]) -> [f64; 3] {
        add_scaled(add_scaled(r, self.a, n_j), -self.a, n_i)
    }

    /// The energy and force coefficients inside the cut-off at the squared
    /// core distance `r2` and squared patch distance `s2`, tail included.
    #[inline]
    fn terms(&self, r2: f64, s2: f64) -> Terms {
        // Comparing squares keeps the square root of s out of the
        // plain-LJ region, where most pairs of a fluid are.
        let mut t = if s2 >= self.smax2 {
            self.plain_lj(r2)
        } else {
            self.switched(r2, s2)
        };
        t.u -= self.energy_shift;
        if self.tail == AnchorTail::ShiftedForce {
            // Linear in R: the only place outside the switch region that
            // needs R itself.
            let r = r2.sqrt();
            t.u -= (r - self.rc) * self.force_shift;
            t.u_r_over_r -= self.force_shift / r;
        }
        t
    }

    /// Plain Lennard-Jones, no tail: a function of `r2` alone, so no
    /// square root.
    #[inline]
    fn plain_lj(&self, r2: f64) -> Terms {
        let inv2 = 1.0 / r2;
        let inv6 = inv2 * inv2 * inv2;
        Terms {
            u: inv6 * (self.lj12 * inv6 - self.lj6),
            u_r_over_r: -6.0 * inv2 * inv6 * (2.0 * self.lj12 * inv6 - self.lj6),
            u_s_over_s: 0.0,
        }
    }

    /// The switch region `s < max(s_hi, z_hi)`, no tail.
    #[inline]
    fn switched(&self, r2: f64, s2: f64) -> Terms {
        let s = s2.sqrt();
        let (s_k, ds_k) = switch(switch_argument(s, self.s_lo, self.inv_s_width));
        let (s_e, ds_e) = switch(switch_argument(s, self.z_lo, self.inv_z_width));
        let k = self.sigma - self.sigma_minus_k0 * (1.0 - s_k);
        let dk = self.sigma_minus_k0 * self.inv_s_width * ds_k;
        let eps = self.epsilon - self.epsilon_minus_delta * (1.0 - s_e);
        let deps = self.epsilon_minus_delta * self.inv_z_width * ds_e;

        let inv2 = 1.0 / r2;
        let q2 = k * k * inv2;
        let q6 = q2 * q2 * q2;
        let q12 = q6 * q6;
        let u_s = 4.0 * deps * (q12 - q6) + 24.0 * eps * dk / k * (2.0 * q12 - q6);
        Terms {
            u: 4.0 * eps * (q12 - q6),
            u_r_over_r: 24.0 * eps * inv2 * (q6 - 2.0 * q12),
            // u_s = 0 at s = 0 (both switches are flat below their start),
            // where the direction s^ is undefined.
            u_s_over_s: if s > 0.0 { u_s / s } else { 0.0 },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::RngExt;
    use rand_mt::Mt;

    /// Four site positions: core `i`, core `j`, patch `i`, patch `j`.
    type Sites = [[f64; 3]; 4];

    fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }

    fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    }

    fn unit(v: [f64; 3]) -> [f64; 3] {
        scale(1.0 / norm2(v).sqrt(), v)
    }

    /// The unit vector along axis `a`.
    fn unit_vector(a: usize) -> [f64; 3] {
        let mut e = [0.0; 3];
        e[a] = 1.0;
        e
    }

    /// The largest magnitude of `values`, at least 1: the scale of an
    /// absolute tolerance.
    fn largest<'a>(values: impl IntoIterator<Item = &'a f64>) -> f64 {
        values.into_iter().fold(1.0, |m, v| m.max(v.abs()))
    }

    /// Asserts `got` and `want` agree to `tol` component by component.
    fn assert_all_close(got: &[f64], want: &[f64], tol: f64, what: &str) {
        assert_eq!(got.len(), want.len(), "{what}");
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() <= tol, "{what}: {got:?} vs {want:?}");
        }
    }

    fn reduced(tail: AnchorTail) -> Anchor {
        Anchor::new(AnchorParams {
            tail,
            ..AnchorParams::no2_reduced()
        })
        .unwrap()
    }

    const TAILS: [AnchorTail; 3] = [
        AnchorTail::Truncated,
        AnchorTail::Shifted,
        AnchorTail::ShiftedForce,
    ];

    /// The sites of a pair: core `i` at `origin`, core `j` at `origin +
    /// r`, the patches at `a n` from their cores.
    fn sites(k: &Anchor, origin: [f64; 3], r: [f64; 3], n_i: [f64; 3], n_j: [f64; 3]) -> Sites {
        let r_j = add_scaled(origin, 1.0, r);
        [
            origin,
            r_j,
            add_scaled(origin, k.a(), n_i),
            add_scaled(r_j, k.a(), n_j),
        ]
    }

    fn energy_of(k: &Anchor, x: &Sites) -> f64 {
        k.energy_sites(sub(x[1], x[0]), sub(x[3], x[2]))
    }

    fn pair_of(k: &Anchor, x: &Sites) -> AnchorPair {
        k.forces_virial_energy_sites(sub(x[1], x[0]), sub(x[3], x[2]))
    }

    /// The forces on the four sites, in the order of [`Sites`].
    fn site_forces(p: &AnchorPair) -> [[f64; 3]; 4] {
        [
            p.f_core,
            scale(-1.0, p.f_core),
            p.f_patch,
            scale(-1.0, p.f_patch),
        ]
    }

    /// The facing pair along x (`n_i = x`, `n_j = -x`) at the patch
    /// distance `s = R - 2a`.
    fn facing(k: &Anchor, s: f64) -> Sites {
        let r = 2.0 * k.a() + s;
        sites(
            k,
            [0.0; 3],
            [r, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
        )
    }

    /// The named configurations of the force tests, in reduced units.
    fn configurations(k: &Anchor) -> Vec<(String, Sites)> {
        let p = AnchorParams::no2_reduced();
        let origin = [0.3, -0.7, 1.1];
        let mut out: Vec<(String, Sites)> = Vec::new();
        for (name, s) in [
            ("s ~ 0", 1e-9),
            ("below both switches", 0.5 * p.s_lo),
            ("at s_lo = z_lo", p.s_lo),
            ("inside both switches", 0.04),
            ("at z_hi", p.z_hi),
            ("inside the size switch", 0.3),
            ("at s_hi", p.s_hi),
            ("plain LJ just beyond s_hi", 0.6),
        ] {
            out.push((format!("facing, {name}"), facing(k, s)));
        }
        let tilt = unit([1.0, 0.4, -0.2]);
        let back = unit([-0.9, 0.3, 0.5]);
        out.push((
            "tilted".to_string(),
            sites(k, origin, [0.8, 0.1, -0.05], tilt, back),
        ));
        out.push((
            "parallel".to_string(),
            sites(k, origin, [0.3, 0.35, 0.2], tilt, tilt),
        ));
        out.push((
            "plain LJ region".to_string(),
            sites(k, origin, [1.0, 0.9, 0.4], tilt, back),
        ));
        let rc = k.cutoff();
        out.push((
            "just inside r_c".to_string(),
            sites(k, origin, [rc - 1e-3, 0.0, 0.0], tilt, back),
        ));
        out
    }

    /// Asserts the 12 site-force components against central differences
    /// of the energy, each site moved on its own.
    fn assert_forces_match_finite_differences(k: &Anchor, what: &str, x: &Sites, h: f64) {
        let forces = site_forces(&pair_of(k, x));
        let minus_gradient: [[f64; 3]; 4] = std::array::from_fn(|site| {
            std::array::from_fn(|axis| {
                let moved = |d: f64| {
                    let mut y = *x;
                    y[site][axis] += d;
                    energy_of(k, &y)
                };
                -(moved(h) - moved(-h)) / (2.0 * h)
            })
        });
        let tol = 1e-6 * largest(forces.as_flattened());
        assert_all_close(
            forces.as_flattened(),
            minus_gradient.as_flattened(),
            tol,
            what,
        );
    }

    #[test]
    fn anchor_site_forces_are_minus_the_energy_gradient() {
        for tail in TAILS {
            let k = reduced(tail);
            for (what, x) in configurations(&k) {
                assert_forces_match_finite_differences(&k, &format!("{tail:?}, {what}"), &x, 1e-6);
            }
        }
        // The same in Angstrom and Kelvin.
        let k = Anchor::no2_baseline();
        for (what, x) in configurations(&reduced(AnchorTail::ShiftedForce)) {
            let x = x.map(|v| scale(NO2_SIGMA, v));
            assert_forces_match_finite_differences(
                &k,
                &format!("NO2, {what}"),
                &x,
                1e-6 * NO2_SIGMA,
            );
        }
    }

    #[test]
    fn anchor_patch_force_vanishes_beyond_the_switches_and_at_s_zero() {
        let k = reduced(AnchorTail::ShiftedForce);
        let p = AnchorParams::no2_reduced();
        for s in [0.0, p.s_hi, 0.6, 1.0] {
            assert_eq!(pair_of(&k, &facing(&k, s)).f_patch, [0.0; 3], "s = {s}");
        }
        let at_zero = pair_of(&k, &facing(&k, 0.0));
        assert!(at_zero.upot.is_finite() && at_zero.f_core.iter().all(|f| f.is_finite()));
    }

    #[test]
    fn the_bond_minimum_is_the_lowest_energy_of_patches_in_contact() {
        let k = Anchor::no2_baseline();
        let p = AnchorParams::no2_baseline();
        assert_eq!(k.depth_switch_end(), p.z_hi);
        assert_eq!(k.patch_reach(), p.s_hi.max(p.z_hi));
        let minimum = k.bond_minimum();
        // The depth delta less the small tail shifts.
        assert!((minimum + p.delta).abs() < 0.01 * p.delta, "{minimum}");
        for r in [0.95, 0.99, 1.01, 1.05].map(|f| f * 2.0_f64.powf(1.0 / 6.0) * p.k0) {
            for s in [0.0, 0.5 * p.z_lo, p.z_hi] {
                assert!(k.energy_rs(r, s) > minimum, "R = {r}, s = {s}");
            }
        }
    }

    /// The plain 12-6 Lennard-Jones energy.
    fn lennard_jones(p: &AnchorParams, r: f64) -> f64 {
        4.0 * p.epsilon * ((p.sigma / r).powi(12) - (p.sigma / r).powi(6))
    }

    #[test]
    fn anchor_is_plain_lennard_jones_beyond_the_switch_region() {
        let mut rng = Mt::new(7);
        for tail in TAILS {
            let p = AnchorParams {
                tail,
                ..AnchorParams::no2_reduced()
            };
            let k = Anchor::new(p).unwrap();
            let lj_rc = lennard_jones(&p, p.cutoff);
            let x6 = (p.sigma / p.cutoff).powi(6);
            let dlj_rc = 24.0 * p.epsilon / p.cutoff * (x6 - 2.0 * x6 * x6);
            for _ in 0..200 {
                let r = p.plain_lj_distance() + rng.random::<f64>() * (p.cutoff - 1.21);
                let pair = k.forces_virial_energy(
                    scale(r, random_unit(&mut rng)),
                    random_unit(&mut rng),
                    random_unit(&mut rng),
                );
                let expect = lennard_jones(&p, r)
                    - match tail {
                        AnchorTail::Truncated => 0.0,
                        AnchorTail::Shifted => lj_rc,
                        AnchorTail::ShiftedForce => lj_rc + (r - p.cutoff) * dlj_rc,
                    };
                assert!(
                    (pair.upot - expect).abs() < 1e-9,
                    "{tail:?}, R = {r}: {} vs {expect}",
                    pair.upot
                );
                assert_eq!(pair.f_patch, [0.0; 3]);
            }
        }
    }

    #[test]
    fn anchor_fast_and_switched_paths_agree_at_the_end_of_the_switches() {
        let k = reduced(AnchorTail::Truncated);
        for r in [0.9, 1.0, 1.2, 1.7, 2.4] {
            let r2 = r * r;
            let fast = k.plain_lj(r2);
            let slow = k.switched(r2, k.smax2);
            let fast = [fast.u, fast.u_r_over_r, fast.u_s_over_s];
            let slow = [slow.u, slow.u_r_over_r, slow.u_s_over_s];
            assert_all_close(&fast, &slow, 1e-13 * largest(&slow), &format!("R = {r}"));
        }
    }

    #[test]
    fn anchor_tail_treatments_are_continuous_as_promised_at_the_cut_off() {
        for tail in TAILS {
            let k = reduced(tail);
            let at =
                |r: f64| k.forces_virial_energy([r, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0]);
            let (inside, outside) = (at(k.cutoff() * (1.0 - 1e-12)), at(k.cutoff()));
            assert_eq!(outside, AnchorPair::default(), "{tail:?}");
            let energy_jump = inside.upot.abs();
            let force_jump = inside.f_core[0].abs();
            let (energy_continuous, force_continuous) = match tail {
                AnchorTail::Truncated => (false, false),
                AnchorTail::Shifted => (true, false),
                AnchorTail::ShiftedForce => (true, true),
            };
            assert_eq!(
                energy_jump < 1e-10,
                energy_continuous,
                "{tail:?}: {energy_jump}"
            );
            assert_eq!(
                force_jump < 1e-10,
                force_continuous,
                "{tail:?}: {force_jump}"
            );
        }
    }

    #[test]
    fn anchor_switch_is_c2_at_both_ends() {
        let h = 1e-6;
        let at = |y: f64| switch(y.clamp(0.0, 1.0));
        assert_eq!(at(0.0), (0.0, 0.0));
        assert_eq!(at(1.0), (1.0, 0.0));
        assert_eq!(at(-0.5), (0.0, 0.0));
        assert_eq!(at(1.5), (1.0, 0.0));
        for y in [0.0, 1.0] {
            // The second derivative from either side.
            let left = (at(y).1 - at(y - h).1) / h;
            let right = (at(y + h).1 - at(y).1) / h;
            assert!(left.abs() < 1e-4 && right.abs() < 1e-4, "S'' at {y}");
        }
        for y in [0.1, 0.5, 0.77] {
            let fd = (at(y + h).0 - at(y - h).0) / (2.0 * h);
            assert!((fd - at(y).1).abs() < 1e-8, "S' at {y}");
        }
    }

    #[test]
    fn anchor_net_force_and_torque_vanish() {
        let k = reduced(AnchorTail::ShiftedForce);
        for (what, x) in configurations(&k) {
            let forces = site_forces(&pair_of(&k, &x));
            let mut net = [0.0; 3];
            let mut torque = [0.0; 3];
            for (xs, f) in x.iter().zip(forces) {
                net = add_scaled(net, 1.0, f);
                torque = add_scaled(torque, 1.0, cross(*xs, f));
            }
            let tol = 1e-12 * largest(forces.as_flattened());
            assert_all_close(&net, &[0.0; 3], tol, &format!("{what}: net force"));
            assert_all_close(&torque, &[0.0; 3], tol, &format!("{what}: net torque"));
        }
    }

    #[test]
    fn anchor_is_translation_rotation_and_exchange_invariant() {
        let k = reduced(AnchorTail::ShiftedForce);
        let mut rng = Mt::new(11);
        let rotation = random_rotation(&mut rng);
        let rotate =
            |v: [f64; 3]| std::array::from_fn(|a| (0..3).map(|b| rotation[a][b] * v[b]).sum());
        for (what, x) in configurations(&k) {
            let pair = pair_of(&k, &x);
            let u_tol = 1e-10 * (1.0 + pair.upot.abs());
            let f_tol = 1e-10 * largest(pair.f_core.iter().chain(&pair.f_patch));

            let shifted = pair_of(&k, &x.map(|v| add_scaled(v, 1.0, [5.0, -3.0, 2.0])));
            let what_shifted = format!("{what}: translation");
            assert_all_close(&[shifted.upot], &[pair.upot], u_tol, &what_shifted);
            assert_all_close(&shifted.f_core, &pair.f_core, f_tol, &what_shifted);
            assert_all_close(&shifted.f_patch, &pair.f_patch, f_tol, &what_shifted);

            let rotated = pair_of(&k, &x.map(rotate));
            let what_rotated = format!("{what}: rotation");
            assert_all_close(&[rotated.upot], &[pair.upot], u_tol, &what_rotated);
            assert_all_close(&rotated.f_core, &rotate(pair.f_core), f_tol, &what_rotated);
            assert_all_close(
                &rotated.f_patch,
                &rotate(pair.f_patch),
                f_tol,
                &what_rotated,
            );

            // Exchanging i and j reverses R and s.
            let swapped = pair_of(&k, &[x[1], x[0], x[3], x[2]]);
            assert_eq!(swapped.upot, pair.upot, "{what}: exchange");
            assert_eq!(swapped.f_core, scale(-1.0, pair.f_core), "{what}: exchange");
            assert_eq!(
                swapped.f_patch,
                scale(-1.0, pair.f_patch),
                "{what}: exchange"
            );
            assert_eq!(swapped.virial, pair.virial, "{what}: exchange");
        }
    }

    #[test]
    fn anchor_virial_is_the_site_sum_and_the_affine_deformation_derivative() {
        let h = 1e-6;
        for tail in TAILS {
            let k = reduced(tail);
            for (what, x) in configurations(&k) {
                let what = format!("{tail:?}, {what}");
                let pair = pair_of(&k, &x);
                let w = pair.virial;
                let size = largest(w.as_flattened());
                let transposed: [[f64; 3]; 3] = std::array::from_fn(|a| w.map(|row| row[a]));
                assert_eq!(transposed, w, "{what}: symmetric");
                let trace = w[0][0] + w[1][1] + w[2][2];
                assert_all_close(&[trace], &[pair.vir], 1e-12 * size, &what);

                // W = sum_sites x (x) f, whatever the origin.
                let forces = site_forces(&pair);
                let site_sum: [[f64; 3]; 3] = std::array::from_fn(|a| {
                    std::array::from_fn(|b| x.iter().zip(&forces).map(|(xs, f)| xs[a] * f[b]).sum())
                });
                let w_flat = w.as_flattened();
                assert_all_close(site_sum.as_flattened(), w_flat, 1e-10 * size, &what);

                // x -> (I + d E) x with E = e_a e_b^T changes U by -d W_ba.
                let deformation_derivative: [[f64; 3]; 3] = std::array::from_fn(|b| {
                    std::array::from_fn(|a| {
                        let deformed = |d: f64| {
                            energy_of(&k, &x.map(|v| add_scaled(v, d * v[b], unit_vector(a))))
                        };
                        -(deformed(h) - deformed(-h)) / (2.0 * h)
                    })
                });
                let fd = deformation_derivative.as_flattened();
                assert_all_close(fd, w_flat, 1e-6 * size, &format!("{what}: deformation"));
            }
        }
    }

    #[test]
    fn anchor_rejects_what_cannot_be_built() {
        let base = AnchorParams::no2_reduced();
        let rejected = |p: AnchorParams, needle: &str| {
            let e = Anchor::new(p).unwrap_err();
            assert!(
                e.starts_with("Error Anchor !!! ") && e.contains(needle),
                "{e}"
            );
        };
        rejected(
            AnchorParams {
                a: f64::NAN,
                ..base
            },
            "a must be a finite number",
        );
        rejected(
            AnchorParams { sigma: 0.0, ..base },
            "sigma must be positive",
        );
        rejected(
            AnchorParams {
                delta: -1.0,
                ..base
            },
            "delta must be positive",
        );
        rejected(AnchorParams { k0: 0.0, ..base }, "k0 must be positive");
        rejected(AnchorParams { s_lo: 0.6, ..base }, "0 <= s_lo < s_hi");
        rejected(AnchorParams { z_lo: -0.1, ..base }, "0 <= z_lo < z_hi");
        rejected(
            AnchorParams {
                cutoff: 1.2,
                ..base
            },
            "cutoff",
        );
        assert!(
            Anchor::new(AnchorParams {
                s_lo: 0.0,
                z_lo: 0.0,
                ..base
            })
            .is_ok()
        );
        let no2 = Anchor::no2_baseline();
        assert!((AnchorParams::no2_baseline().plain_lj_distance() - 1.2 * NO2_SIGMA).abs() < 1e-12);
        assert_eq!(no2.tail(), AnchorTail::ShiftedForce);
    }

    fn random_unit(rng: &mut Mt) -> [f64; 3] {
        loop {
            let v: [f64; 3] = std::array::from_fn(|_| 2.0 * rng.random::<f64>() - 1.0);
            let n2 = norm2(v);
            if n2 > 1e-4 && n2 <= 1.0 {
                return scale(1.0 / n2.sqrt(), v);
            }
        }
    }

    /// A pair `(r, n_i, n_j)` at a core distance uniform in `[lo, hi)`,
    /// direction and orientations uniform.
    fn random_pair(rng: &mut Mt, lo: f64, hi: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
        let r = lo + rng.random::<f64>() * (hi - lo);
        (
            scale(r, random_unit(rng)),
            random_unit(rng),
            random_unit(rng),
        )
    }

    /// A pair with the patches pointing at each other up to a random
    /// tilt, at `R` from `2a` to `2a + s_hi`: mostly the switch region,
    /// often the depth switch.
    fn nearly_facing_pair(rng: &mut Mt, p: &AnchorParams) -> ([f64; 3], [f64; 3], [f64; 3]) {
        let axis = random_unit(rng);
        let r = 2.0 * p.a + rng.random::<f64>() * p.s_hi;
        let tilt = 0.2 * rng.random::<f64>();
        let n_i = unit(add_scaled(axis, tilt, random_unit(rng)));
        let n_j = unit(add_scaled(scale(-1.0, axis), tilt, random_unit(rng)));
        (scale(r, axis), n_i, n_j)
    }

    /// A random rotation matrix (from a random unit quaternion).
    fn random_rotation(rng: &mut Mt) -> [[f64; 3]; 3] {
        let [x, y, z] = random_unit(rng);
        let angle = rng.random::<f64>() * std::f64::consts::TAU;
        let (sin, w) = (0.5 * angle).sin_cos();
        let (x, y, z) = (x * sin, y * sin, z * sin);
        [
            [
                1.0 - 2.0 * (y * y + z * z),
                2.0 * (x * y - w * z),
                2.0 * (x * z + w * y),
            ],
            [
                2.0 * (x * y + w * z),
                1.0 - 2.0 * (x * x + z * z),
                2.0 * (y * z - w * x),
            ],
            [
                2.0 * (x * z - w * y),
                2.0 * (y * z + w * x),
                1.0 - 2.0 * (x * x + y * y),
            ],
        ]
    }

    /// A deliberately naive reference: the formulas of the module
    /// documentation term by term, square roots everywhere, no fast path.
    mod reference {
        use super::super::{AnchorParams, AnchorTail};

        fn s_of(y: f64) -> f64 {
            if y <= 0.0 {
                0.0
            } else if y >= 1.0 {
                1.0
            } else {
                6.0 * y.powi(5) - 15.0 * y.powi(4) + 10.0 * y.powi(3)
            }
        }

        fn ds_of(y: f64) -> f64 {
            if y <= 0.0 || y >= 1.0 {
                0.0
            } else {
                30.0 * y.powi(2) * (1.0 - y).powi(2)
            }
        }

        /// `(U, u_r, u_s)` of the untruncated potential.
        fn u_partials(p: &AnchorParams, r: f64, s: f64) -> (f64, f64, f64) {
            let ys = (s - p.s_lo) / (p.s_hi - p.s_lo);
            let yz = (s - p.z_lo) / (p.z_hi - p.z_lo);
            let k = p.k0 + (p.sigma - p.k0) * s_of(ys);
            let dk = (p.sigma - p.k0) * ds_of(ys) / (p.s_hi - p.s_lo);
            let eps = p.delta + (p.epsilon - p.delta) * s_of(yz);
            let deps = (p.epsilon - p.delta) * ds_of(yz) / (p.z_hi - p.z_lo);
            let q = k / r;
            let u = 4.0 * eps * (q.powi(12) - q.powi(6));
            let u_r = 24.0 * eps / r * (q.powi(6) - 2.0 * q.powi(12));
            let u_s = 4.0 * deps * (q.powi(12) - q.powi(6))
                + 24.0 * eps * dk / k * (2.0 * q.powi(12) - q.powi(6));
            (u, u_r, u_s)
        }

        /// `(U, f_core, f_patch, W)` of the pair `r`, `s` (displacements).
        pub fn pair(
            p: &AnchorParams,
            r: [f64; 3],
            s: [f64; 3],
        ) -> (f64, [f64; 3], [f64; 3], [[f64; 3]; 3]) {
            let rr = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
            let ss = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            if rr >= p.cutoff {
                return (0.0, [0.0; 3], [0.0; 3], [[0.0; 3]; 3]);
            }
            let (mut u, mut u_r, u_s) = u_partials(p, rr, ss);
            let (u_c, du_c, _) = u_partials(p, p.cutoff, p.cutoff);
            match p.tail {
                AnchorTail::Truncated => {}
                AnchorTail::Shifted => u -= u_c,
                AnchorTail::ShiftedForce => {
                    u -= u_c + (rr - p.cutoff) * du_c;
                    u_r -= du_c;
                }
            }
            let f_core = r.map(|c| u_r * c / rr);
            let f_patch = if ss > 0.0 {
                s.map(|c| u_s * c / ss)
            } else {
                [0.0; 3]
            };
            let w = std::array::from_fn(|a| {
                std::array::from_fn(|b| r[a] * -f_core[b] + s[a] * -f_patch[b])
            });
            (u, f_core, f_patch, w)
        }
    }

    #[test]
    fn anchor_kernel_matches_a_naive_reference_everywhere() {
        let mut rng = Mt::new(2024);
        // Visits per region: beyond r_c, plain LJ, the size switch alone,
        // both switches (s < z_hi).
        let mut regions = [0usize; 4];
        for tail in TAILS {
            let p = AnchorParams {
                tail,
                ..AnchorParams::no2_reduced()
            };
            let k = Anchor::new(p).unwrap();
            for n in 0..2000 {
                let (r_vec, n_i, n_j) = if n % 2 == 0 {
                    random_pair(&mut rng, 0.6, 1.05 * p.cutoff)
                } else {
                    nearly_facing_pair(&mut rng, &p)
                };
                let r = norm2(r_vec).sqrt();
                let s_vec = k.patch_displacement(r_vec, n_i, n_j);
                let s = norm2(s_vec).sqrt();
                let region = if r >= p.cutoff {
                    0
                } else if s >= p.s_hi {
                    1
                } else if s >= p.z_hi {
                    2
                } else {
                    3
                };
                regions[region] += 1;

                let pair = k.forces_virial_energy(r_vec, n_i, n_j);
                let (u, f_core, f_patch, w) = reference::pair(&p, r_vec, s_vec);
                let what = format!("{tail:?}, R = {r}, s = {s}");
                let u_tol = 1e-12 * (1.0 + u.abs());
                let f_tol = 1e-12 * largest(f_core.iter().chain(&f_patch));
                let energy = [pair.upot, k.energy(r_vec, n_i, n_j)];
                assert_all_close(&energy, &[u, u], u_tol, &format!("{what}: energy"));
                assert_all_close(&pair.f_core, &f_core, f_tol, &format!("{what}: core force"));
                assert_all_close(
                    &pair.f_patch,
                    &f_patch,
                    f_tol,
                    &format!("{what}: patch force"),
                );
                let w_tol = f_tol * r.max(s);
                let virial = pair.virial;
                assert_all_close(virial.as_flattened(), w.as_flattened(), w_tol, &what);
            }
        }
        assert!(regions.iter().all(|&n| n > 100), "{regions:?}");
    }
}
