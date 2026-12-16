//! The single-bond patchy Lennard-Jones pair potential with the C2 double
//! well, in reduced units (`sigma_0 = epsilon_0 = 1`), evaluated from the
//! four site positions of a pair (Tasks 3 and 4, Eqs. 2, 2a, 8-13):
//!
//! ```text
//! U = (1 - G1 G2) U0(R) + G1 G2 Ub(R),   1 - G1 G2 = H1 + G1 H2,   H = S((cos_in - xi)/(cos_in - cos_out))
//! ```
//!
//! with `R = |r2A - r1A|`, `xi1 = n1 . R^`, `xi2 = -n2 . R^`. The forces are
//! minus the gradient with respect to the four sites; the forces on the B
//! sites are perpendicular to their bonds and vanish outside the patch
//! switches.

use serde::{Deserialize, Serialize};

/// `2^(1/6)`.
pub const TWO_SIXTH: f64 = 1.122_462_048_309_373;

/// The parameters of one model (the varied ones are `eps_b` and `u_h`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModelParams {
    /// Depth of the inner (bond) Lennard-Jones well.
    pub eps_b: f64,
    /// Energy of the bond barrier top at `r_h`.
    pub u_h: f64,
    /// Bond distance (the inner minimum of `Ub`).
    #[serde(default = "default_rb")]
    pub r_b: f64,
    /// Position of the barrier top of `Ub`.
    #[serde(default = "default_rh")]
    pub r_h: f64,
    /// The cutoff of the truncated and shifted core.
    #[serde(default = "default_rc")]
    pub r_c: f64,
    /// Inner edge of the angular switch in degrees.
    #[serde(default = "default_tin")]
    pub theta_in_deg: f64,
    /// Outer edge of the angular switch in degrees.
    #[serde(default = "default_tout")]
    pub theta_out_deg: f64,
    /// `Ub = U0`: the patches are inert (the ordinary LJ limit).
    #[serde(default)]
    pub nonreactive: bool,
}

fn default_rb() -> f64 {
    0.6
}
fn default_rh() -> f64 {
    0.85
}
fn default_rc() -> f64 {
    2.5
}
fn default_tin() -> f64 {
    24.0
}
fn default_tout() -> f64 {
    30.0
}

impl ModelParams {
    /// A model with the default geometry.
    pub fn new(eps_b: f64, u_h: f64) -> ModelParams {
        ModelParams {
            eps_b,
            u_h,
            r_b: default_rb(),
            r_h: default_rh(),
            r_c: default_rc(),
            theta_in_deg: default_tin(),
            theta_out_deg: default_tout(),
            nonreactive: false,
        }
    }
}

/// A model with its derived constants, ready for the pair kernel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Model {
    /// The parameters.
    pub params: ModelParams,
    /// `sigma_b = r_b / 2^(1/6)`.
    pub sigma_b: f64,
    /// `r_0 = 2^(1/6)`.
    pub r_0: f64,
    /// `U0(r_0)`.
    pub u_0: f64,
    /// `U_LJ(r_c)`, subtracted from the core.
    pub u_shift: f64,
    /// `cos theta_in`.
    pub cos_in: f64,
    /// `cos theta_out`.
    pub cos_out: f64,
    /// `alpha_1`.
    pub alpha1: f64,
    /// `alpha_2`.
    pub alpha2: f64,
    rc2: f64,
    r02: f64,
    inv_width: f64,
    sb6: f64,
    l1: f64,
    l2: f64,
    du1: f64,
    du2: f64,
}

/// The energy and the four site forces of one pair.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct PairForces {
    /// The pair energy.
    pub u: f64,
    /// Force on site A of particle 1.
    pub f1a: [f64; 3],
    /// Force on site B of particle 1.
    pub f1b: [f64; 3],
    /// Force on site A of particle 2.
    pub f2a: [f64; 3],
    /// Force on site B of particle 2.
    pub f2b: [f64; 3],
    /// The A-A distance.
    pub r: f64,
    /// `G1 G2` (0 beyond `r_0`).
    pub g: f64,
}

/// The smootherstep `S(x)`, 0 below 0 and 1 above 1.
#[inline]
pub fn smoothstep(x: f64) -> f64 {
    if x <= 0.0 {
        0.0
    } else if x >= 1.0 {
        1.0
    } else {
        x * x * x * (10.0 + x * (-15.0 + 6.0 * x))
    }
}

/// `S'(x)`.
#[inline]
pub fn smoothstep_deriv(x: f64) -> f64 {
    if x > 0.0 && x < 1.0 {
        let o = 1.0 - x;
        30.0 * x * x * o * o
    } else {
        0.0
    }
}

#[inline]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl Model {
    /// The model of `params`.
    ///
    /// # Errors
    ///
    /// When the parameters do not give an S-shaped double well
    /// (`alpha_1`, `alpha_2` outside `(0, 20)`, `u_h` below a minimum, or
    /// an ordering of the distances that is not `r_b < r_h < r_0 < r_c`).
    pub fn new(params: ModelParams) -> Result<Model, String> {
        let p = params;
        let r_0 = TWO_SIXTH;
        let u_shift = 4.0 * (p.r_c.powi(-12) - p.r_c.powi(-6));
        let u_0 = -1.0 - u_shift;
        let l1 = p.r_h - p.r_b;
        let l2 = r_0 - p.r_h;
        let du1 = p.u_h + p.eps_b;
        let du2 = p.u_h - u_0;
        let alpha1 = 72.0 * p.eps_b * l1 * l1 / (p.r_b * p.r_b * du1);
        let alpha2 = 72.0 * l2 * l2 / (r_0 * r_0 * du2);
        if !p.nonreactive {
            if !(0.0 < p.r_b && p.r_b < p.r_h && p.r_h < r_0 && r_0 < p.r_c) {
                return Err(format!(
                    "need 0 < r_b < r_h < r_0 < r_c, got r_b = {}, r_h = {}, r_c = {}",
                    p.r_b, p.r_h, p.r_c
                ));
            }
            if du1 <= 0.0 || du2 <= 0.0 {
                return Err(format!(
                    "u_h = {} must lie above both minima (-eps_b = {}, u_0 = {u_0})",
                    p.u_h, -p.eps_b
                ));
            }
            if !(alpha1 > 0.0 && alpha1 < 20.0 && alpha2 > 0.0 && alpha2 < 20.0) {
                return Err(format!(
                    "alpha_1 = {alpha1}, alpha_2 = {alpha2}: the connecting branches are not monotonic (need 0 < alpha < 20)"
                ));
            }
        }
        if !(p.theta_in_deg < p.theta_out_deg && p.theta_out_deg < 180.0) {
            return Err("need theta_in < theta_out < 180 degrees".into());
        }
        let cos_in = p.theta_in_deg.to_radians().cos();
        let cos_out = p.theta_out_deg.to_radians().cos();
        let sigma_b = p.r_b / TWO_SIXTH;
        Ok(Model {
            params,
            sigma_b,
            r_0,
            u_0,
            u_shift,
            cos_in,
            cos_out,
            alpha1,
            alpha2,
            rc2: p.r_c * p.r_c,
            r02: r_0 * r_0,
            inv_width: 1.0 / (cos_in - cos_out),
            sb6: sigma_b.powi(6),
            l1,
            l2,
            du1,
            du2,
        })
    }

    /// The cutoff.
    pub fn cutoff(&self) -> f64 {
        self.params.r_c
    }

    /// `U0(r)` and `U0'(r)` (zero beyond the cutoff).
    #[inline]
    pub fn core(&self, r: f64) -> (f64, f64) {
        if r >= self.params.r_c {
            return (0.0, 0.0);
        }
        let q = 1.0 / (r * r * r * r * r * r);
        (
            4.0 * (q * q - q) - self.u_shift,
            (24.0 / r) * (q - 2.0 * q * q),
        )
    }

    /// `Ub(r)` and `Ub'(r)`.
    #[inline]
    pub fn bond(&self, r: f64) -> (f64, f64) {
        let p = &self.params;
        if p.nonreactive || r >= self.r_0 {
            return self.core(r);
        }
        if r <= p.r_b {
            let r6 = r * r * r * r * r * r;
            let q = self.sb6 / r6;
            (
                4.0 * p.eps_b * (q * q - q),
                (24.0 * p.eps_b / r) * (q - 2.0 * q * q),
            )
        } else if r <= p.r_h {
            let x = (r - p.r_b) / self.l1;
            let (f, df) = scurve(x, self.alpha1);
            (-p.eps_b + self.du1 * f, self.du1 / self.l1 * df)
        } else {
            let z = (self.r_0 - r) / self.l2;
            let (f, df) = scurve(z, self.alpha2);
            (self.u_0 + self.du2 * f, -self.du2 / self.l2 * df)
        }
    }

    /// `g(xi)`, `1 - g(xi)` (without subtraction) and `g'(xi)`.
    #[inline]
    pub fn switch(&self, xi: f64) -> (f64, f64, f64) {
        let t = (xi - self.cos_out) * self.inv_width;
        let h = (self.cos_in - xi) * self.inv_width;
        (
            smoothstep(t),
            smoothstep(h),
            smoothstep_deriv(t) * self.inv_width,
        )
    }

    /// The pair energy only, from `R = r2A - r1A` (minimum image) and the
    /// bond vectors `d_k = r_kB - r_kA`.
    #[inline]
    pub fn energy(&self, rv: [f64; 3], d1: [f64; 3], d2: [f64; 3]) -> f64 {
        let r2 = dot(rv, rv);
        if r2 >= self.rc2 {
            return 0.0;
        }
        let r = r2.sqrt();
        let (u0, _) = self.core(r);
        if r2 >= self.r02 {
            return u0;
        }
        let xi1 = dot(d1, rv) / (r * dot(d1, d1).sqrt());
        let xi2 = -dot(d2, rv) / (r * dot(d2, d2).sqrt());
        if xi1 <= self.cos_out || xi2 <= self.cos_out {
            return u0;
        }
        let (g1, h1, _) = self.switch(xi1);
        let (g2, h2, _) = self.switch(xi2);
        let (ub, _) = self.bond(r);
        (h1 + g1 * h2) * u0 + g1 * g2 * ub
    }

    /// The energy and the four site forces (Eq. 13) of one pair. The cosines
    /// use the actual bond lengths, so the forces are the exact gradient
    /// also off the constraint surface (`1/|d_k|` on the B forces).
    #[inline]
    pub fn pair(&self, rv: [f64; 3], d1: [f64; 3], d2: [f64; 3]) -> PairForces {
        let r2 = dot(rv, rv);
        if r2 >= self.rc2 {
            return PairForces {
                r: r2.sqrt(),
                ..PairForces::default()
            };
        }
        let r = r2.sqrt();
        let inv_r = 1.0 / r;
        let e = [rv[0] * inv_r, rv[1] * inv_r, rv[2] * inv_r];
        let (u0, du0) = self.core(r);
        let mut out = PairForces {
            r,
            ..PairForces::default()
        };
        if r2 < self.r02 {
            let il1 = 1.0 / dot(d1, d1).sqrt();
            let il2 = 1.0 / dot(d2, d2).sqrt();
            let n1 = [d1[0] * il1, d1[1] * il1, d1[2] * il1];
            let n2 = [d2[0] * il2, d2[1] * il2, d2[2] * il2];
            let xi1 = dot(n1, e);
            let xi2 = -dot(n2, e);
            if xi1 > self.cos_out && xi2 > self.cos_out {
                let (g1, h1, dg1) = self.switch(xi1);
                let (g2, h2, dg2) = self.switch(xi2);
                let (ub, dub) = self.bond(r);
                let g = g1 * g2;
                let q = h1 + g1 * h2;
                let u_r = q * du0 + g * dub;
                let diff = ub - u0;
                let u_x1 = dg1 * g2 * diff;
                let u_x2 = g1 * dg2 * diff;
                out.u = q * u0 + g * ub;
                out.g = g;
                for k in 0..3 {
                    let f = u_r * e[k]
                        + (u_x1 * (n1[k] - xi1 * e[k]) - u_x2 * (n2[k] + xi2 * e[k])) * inv_r;
                    let f1b = -u_x1 * (e[k] - xi1 * n1[k]) * il1;
                    let f2b = u_x2 * (e[k] + xi2 * n2[k]) * il2;
                    out.f1b[k] = f1b;
                    out.f2b[k] = f2b;
                    out.f1a[k] = f - f1b;
                    out.f2a[k] = -f - f2b;
                }
                return out;
            }
        }
        out.u = u0;
        for k in 0..3 {
            out.f1a[k] = du0 * e[k];
            out.f2a[k] = -du0 * e[k];
        }
        out
    }
}

/// `f(x; a) = S(x) + (a/2) x^2 (1 - x)^3` and `f'(x; a)` on `[0, 1]`.
#[inline]
fn scurve(x: f64, a: f64) -> (f64, f64) {
    let o = 1.0 - x;
    (
        smoothstep(x) + 0.5 * a * x * x * o * o * o,
        if x > 0.0 && x < 1.0 {
            x * o * o * (a * o + (30.0 - 1.5 * a) * x)
        } else {
            0.0
        },
    )
}

#[cfg(test)]
mod tests;
