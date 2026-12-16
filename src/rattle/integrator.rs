//! Velocity Verlet with RATTLE for the independent A-B constraints, on
//! Cartesian site positions and velocities only.
//!
//! One NVE step of `dt` (Andersen, J. Comput. Phys. 52, 24 (1983)):
//!
//! 1. `v_s += dt/2 f_s / m_s` for both sites of every monomer;
//! 2. the unconstrained drift `r_s' = r_s + dt v_s`; with `d = r_B - r_A`,
//!    `d' = d + dt (v_B - v_A)`;
//! 3. SHAKE along the old bond: `d'' = d' + lambda d`, with `lambda` the root
//!    of `|d' + lambda d|^2 = l^2` nearest zero (one constraint per
//!    monomer, so the solution is exact and needs no iteration); site A
//!    moves by `-(mu/m_A) lambda d`, site B by `+(mu/m_B) lambda d` (`mu`
//!    the reduced mass of the two sites), and the velocities by the same
//!    over `dt`. The constraint force of this stage on B is
//!    `g_B = 2 mu lambda d / dt^2` (on A `-g_B`);
//! 4. the forces at the new positions;
//! 5. `v_s += dt/2 f_s / m_s`, then the velocity constraint `d . (v_B - v_A) = 0`:
//!    `v_B -= (mu/m_B) k d`, `v_A += (mu/m_A) k d`, `k = d . (v_B - v_A) / |d|^2`.
//!
//! The corrections are equal and opposite impulses along the bond, so the
//! total momentum is conserved exactly and the angular momentum of an
//! isolated cluster to rounding. With a Langevin thermostat (preparation
//! only) the step is OBABO: before and after, every site velocity takes the
//! Ornstein-Uhlenbeck step `v = c v + sqrt((1 - c^2) T / m_s) xi`, `c =
//! exp(-gamma dt / 2)`, followed by the velocity projection, which is the
//! mass-metric projection onto the constraint tangent space and so leaves
//! the constrained Maxwell-Boltzmann distribution invariant.

use rand::Rng;
use serde::{Deserialize, Serialize};

use super::forces::{Forces, compute};
use super::neighbors::NeighborList;
use super::potential::Model;
use super::state::{State, dot, sub};
use crate::random::standard_normal;

/// The thermostat of a stage.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum Thermostat {
    /// None: NVE.
    None,
    /// Langevin on every site with friction `gamma` at `temperature`.
    Langevin {
        /// Friction rate.
        gamma: f64,
        /// Target temperature.
        temperature: f64,
    },
}

/// Diagnostics of a step.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct StepInfo {
    /// The neighbor list was rebuilt.
    pub rebuilt: bool,
    /// The largest `|lambda|` of the position stage (a constraint-stiffness diagnostic).
    pub max_lambda: f64,
    /// The largest relative constraint violation before SHAKE, `| |d'| - l | / l`.
    pub max_unconstrained: f64,
}

/// Errors of a step.
#[derive(Debug, Clone, PartialEq)]
pub enum StepError {
    /// The SHAKE quadratic has no real root for monomer `i` (the step is far too long).
    Shake(usize),
    /// A non-finite velocity or position (a blown-up step) for monomer `i`.
    NonFinite(usize),
}

impl std::fmt::Display for StepError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            StepError::Shake(i) => write!(
                f,
                "SHAKE has no solution for monomer {i}: the time step is too long"
            ),
            StepError::NonFinite(i) => {
                write!(f, "monomer {i} left the finite numbers: the step blew up")
            }
        }
    }
}

/// Velocity constraint of monomer `i`.
#[inline]
fn project_velocity(s: &mut State, i: usize) {
    if s.mech.point() {
        s.vel_b[i] = s.vel_a[i];
        return;
    }
    let (ma, mb, mu) = (s.mech.m_a, s.mech.m_b, s.mech.mu());
    let d = s.bond[i];
    let u = sub(s.vel_b[i], s.vel_a[i]);
    let k = dot(d, u) / dot(d, d);
    for q in 0..3 {
        s.vel_b[i][q] -= mu / mb * k * d[q];
        s.vel_a[i][q] += mu / ma * k * d[q];
    }
}

/// The OU step of the sites with the projection.
fn ornstein_uhlenbeck<R: Rng + ?Sized>(s: &mut State, c: f64, temperature: f64, rng: &mut R) {
    let sa = ((1.0 - c * c) * temperature / s.mech.m_a).sqrt();
    let sb = if s.mech.point() {
        0.0
    } else {
        ((1.0 - c * c) * temperature / s.mech.m_b).sqrt()
    };
    for i in 0..s.len() {
        for q in 0..3 {
            s.vel_a[i][q] = c * s.vel_a[i][q] + sa * standard_normal(rng);
            s.vel_b[i][q] = c * s.vel_b[i][q] + sb * standard_normal(rng);
        }
        project_velocity(s, i);
    }
}

/// `v += h f / m` for every site.
#[inline]
fn kick(s: &mut State, f: &Forces, h: f64) {
    let ia = h / s.mech.m_a;
    // point particles: B is a massless marker that moves with A
    let ib = if s.mech.point() { 0.0 } else { h / s.mech.m_b };
    for i in 0..s.len() {
        for q in 0..3 {
            s.vel_a[i][q] += ia * f.fa[i][q];
            s.vel_b[i][q] += ib * f.fb[i][q];
        }
    }
}

/// Steps 2-3: drift and SHAKE.
fn drift_shake(s: &mut State, dt: f64, info: &mut StepInfo) -> Result<(), StepError> {
    if s.mech.point() {
        for i in 0..s.len() {
            let va = s.vel_a[i];
            if !va.iter().all(|x| x.is_finite()) {
                return Err(StepError::NonFinite(i));
            }
            s.move_a(i, [dt * va[0], dt * va[1], dt * va[2]]);
        }
        return Ok(());
    }
    let (ma, mb, mu, l) = (s.mech.m_a, s.mech.m_b, s.mech.mu(), s.mech.l);
    let l2 = l * l;
    for i in 0..s.len() {
        let d = s.bond[i];
        let u = sub(s.vel_b[i], s.vel_a[i]);
        let dp = [d[0] + dt * u[0], d[1] + dt * u[1], d[2] + dt * u[2]];
        let a = dot(d, d);
        let b = dot(dp, d);
        let c = dot(dp, dp) - l2;
        info.max_unconstrained = info
            .max_unconstrained
            .max((dot(dp, dp).sqrt() - l).abs() / l);
        let disc = b * b - a * c;
        if disc.is_nan() || !b.is_finite() {
            return Err(StepError::NonFinite(i));
        }
        if disc < 0.0 {
            return Err(StepError::Shake(i));
        }
        // The root nearest zero, written without cancellation:
        // lambda = (-b + sqrt(b^2 - a c)) / a = -c / (b + sqrt(b^2 - a c)) for b > 0.
        let sq = disc.sqrt();
        let lambda = if b > 0.0 {
            -c / (b + sq)
        } else {
            (-b + sq) / a
        };
        info.max_lambda = info.max_lambda.max(lambda.abs());
        let (ca, cb) = (mu / ma * lambda / dt, mu / mb * lambda / dt);
        for q in 0..3 {
            s.vel_a[i][q] -= ca * d[q];
            s.vel_b[i][q] += cb * d[q];
        }
        let va = s.vel_a[i];
        let nb = [
            d[0] + dt * (s.vel_b[i][0] - va[0]),
            d[1] + dt * (s.vel_b[i][1] - va[1]),
            d[2] + dt * (s.vel_b[i][2] - va[2]),
        ];
        s.bond[i] = nb;
        s.move_a(i, [dt * va[0], dt * va[1], dt * va[2]]);
    }
    Ok(())
}

/// One time step (NVE, or OBABO with the Langevin thermostat). `forces`
/// must hold the forces of the current positions on entry; on exit it
/// holds those of the new positions (with the detail of `detail`).
///
/// # Errors
///
/// A blown-up step; the state is then part-way through the step.
pub fn step<R: Rng + ?Sized>(
    s: &mut State,
    forces: &mut Forces,
    model: &Model,
    list: &mut NeighborList,
    dt: f64,
    thermostat: Thermostat,
    rng: &mut R,
    detail: bool,
) -> Result<StepInfo, StepError> {
    let mut info = StepInfo::default();
    if let Thermostat::Langevin { gamma, temperature } = thermostat {
        ornstein_uhlenbeck(s, (-0.5 * gamma * dt).exp(), temperature, rng);
    }
    kick(s, forces, 0.5 * dt);
    drift_shake(s, dt, &mut info)?;
    info.rebuilt = list.update(s);
    compute(s, model, list, forces, detail);
    kick(s, forces, 0.5 * dt);
    for i in 0..s.len() {
        project_velocity(s, i);
    }
    if let Thermostat::Langevin { gamma, temperature } = thermostat {
        ornstein_uhlenbeck(s, (-0.5 * gamma * dt).exp(), temperature, rng);
    }
    s.time += dt;
    s.step += 1;
    Ok(info)
}

/// The number of kinetic degrees of freedom: 5 per monomer minus the 3 of
/// the total momentum when it is removed.
pub fn degrees_of_freedom(n: usize, momentum_removed: bool) -> f64 {
    5.0 * n as f64 - if momentum_removed { 3.0 } else { 0.0 }
}

/// The degrees of freedom of the state: 5 per rigid two-site monomer, 3
/// per point particle (the monatomic benchmark), minus 3 when the total
/// momentum is removed.
pub fn state_degrees_of_freedom(s: &State, momentum_removed: bool) -> f64 {
    let per = if s.mech.point() { 3.0 } else { 5.0 };
    per * s.len() as f64 - if momentum_removed { 3.0 } else { 0.0 }
}

/// The kinetic temperature `2 K / f`.
pub fn temperature(s: &State, momentum_removed: bool) -> f64 {
    let (kt, kr) = s.kinetic_energies();
    2.0 * (kt + kr) / state_degrees_of_freedom(s, momentum_removed)
}

/// Draw velocities from the constrained Maxwell-Boltzmann distribution at
/// `t`, remove the total momentum and scale to exactly `t` (with the
/// `5N - 3` degrees of freedom).
pub fn init_velocities<R: Rng + ?Sized>(s: &mut State, t: f64, rng: &mut R) {
    let sa = (t / s.mech.m_a).sqrt();
    let sb = if s.mech.point() {
        0.0
    } else {
        (t / s.mech.m_b).sqrt()
    };
    for i in 0..s.len() {
        for q in 0..3 {
            s.vel_a[i][q] = sa * standard_normal(rng);
            s.vel_b[i][q] = sb * standard_normal(rng);
        }
        project_velocity(s, i);
    }
    remove_momentum(s);
    let now = temperature(s, true);
    if now > 0.0 {
        scale_velocities(s, (t / now).sqrt());
    }
}

/// Subtract the mean centre-of-mass velocity from every site.
pub fn remove_momentum(s: &mut State) {
    let p = s.momentum();
    let m = s.mech.mass() * s.len() as f64;
    let v = p.map(|x| x / m);
    for i in 0..s.len() {
        for q in 0..3 {
            s.vel_a[i][q] -= v[q];
            s.vel_b[i][q] -= v[q];
        }
    }
}

/// Multiply every site velocity by `f`.
pub fn scale_velocities(s: &mut State, f: f64) {
    for i in 0..s.len() {
        for q in 0..3 {
            s.vel_a[i][q] *= f;
            s.vel_b[i][q] *= f;
        }
    }
}

/// The instantaneous constraint force on site B of each monomer (on A it
/// is minus this), from the synchronized positions, velocities and forces:
/// with `u = v_B - v_A` and `mu` the site reduced mass, the second time
/// derivative of `|d|^2` vanishes for
///
/// `G_B = -mu [ |u|^2 + d . (f_B/m_B - f_A/m_A) ] d / |d|^2`.
pub fn constraint_forces(s: &State, f: &Forces) -> Vec<[f64; 3]> {
    if s.mech.point() {
        return vec![[0.0; 3]; s.len()];
    }
    let (ma, mb, mu) = (s.mech.m_a, s.mech.m_b, s.mech.mu());
    (0..s.len())
        .map(|i| {
            let d = s.bond[i];
            let u = sub(s.vel_b[i], s.vel_a[i]);
            let rel = [
                f.fb[i][0] / mb - f.fa[i][0] / ma,
                f.fb[i][1] / mb - f.fa[i][1] / ma,
                f.fb[i][2] / mb - f.fa[i][2] / ma,
            ];
            let lam = -mu * (dot(u, u) + dot(d, rel)) / dot(d, d);
            d.map(|x| lam * x)
        })
        .collect()
}
