//! Time-step validation: equal-duration NVE runs from identical initial
//! conditions at every time step, for the six scenario types of the plan
//! (isolated monomer, isolated thermally rotating dimer, monomer-monomer,
//! monomer-dimer and dimer-dimer encounters, and an equilibrated fluid read
//! from a state file). Half of the encounters start with the patches turned
//! to the edge of the switch (17-33 degrees from the line of centres) and a
//! small impact parameter, so that patch-edge contacts are sampled on
//! purpose.
//!
//! Per run: the largest and final energy error, the drift (least-squares
//! slope of E(t)), the RMS fluctuation, the constraint errors, the mean
//! temperature, the momentum error, and the committed formations and
//! dissociations (artificial bond breaking shows up as extra dissociations
//! of the isolated dimer and as changed rates in the fluid).

use rand::SeedableRng;
use rand_xoshiro::Xoshiro256PlusPlus;
use serde::{Deserialize, Serialize};

use super::forces::{Forces, compute};
use super::integrator::{Thermostat, init_velocities, step, temperature};
use super::kinetics::Kinetics;
use super::neighbors::NeighborList;
use super::potential::Model;
use super::run::random_unit;
use super::state::{Mechanics, State, axpy, dot};
use crate::random::uniform;

/// The scenarios.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Scenario {
    /// One free monomer.
    Monomer,
    /// One bonded dimer at T.
    Dimer,
    /// Two monomers colliding.
    MonomerMonomer,
    /// A monomer hitting a dimer.
    MonomerDimer,
    /// Two dimers colliding.
    DimerDimer,
    /// A fluid from a state file.
    Fluid,
}

/// The scan specification.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScanConfig {
    /// The model.
    pub model: super::potential::ModelParams,
    /// The model id (provenance).
    #[serde(default)]
    pub model_id: String,
    /// The time steps.
    pub dts: Vec<f64>,
    /// The scenarios.
    pub scenarios: Vec<Scenario>,
    /// Initial conditions per scenario.
    pub replicas: usize,
    /// Duration of the few-body runs.
    pub duration: f64,
    /// Duration of the fluid runs.
    #[serde(default)]
    pub fluid_duration: f64,
    /// The fluid state file (an equilibrated state.json).
    #[serde(default)]
    pub fluid_state: Option<String>,
    /// Temperature.
    #[serde(default = "one")]
    pub temperature: f64,
    /// Seed.
    pub seed: u64,
    /// Committed kinetics surfaces.
    #[serde(default = "surfaces")]
    pub surfaces: [f64; 3],
    /// Energy samples per run.
    #[serde(default = "samples")]
    pub samples: usize,
}

fn one() -> f64 {
    1.0
}
fn surfaces() -> [f64; 3] {
    [0.70, 0.837, 1.30]
}
fn samples() -> usize {
    400
}

/// One run of the scan.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScanRun {
    /// Scenario.
    pub scenario: Scenario,
    /// Replica.
    pub replica: usize,
    /// Time step.
    pub dt: f64,
    /// Monomers.
    pub n: usize,
    /// Initial total energy.
    pub e0: f64,
    /// Largest |E - E0|.
    pub max_abs_de: f64,
    /// Final E - E0.
    pub final_de: f64,
    /// Least-squares slope of E(t).
    pub drift: f64,
    /// RMS of E - mean(E).
    pub rms: f64,
    /// Largest constraint errors (position, velocity).
    pub constraint: [f64; 2],
    /// Mean kinetic temperature.
    pub mean_t: f64,
    /// Largest |total momentum|.
    pub momentum: f64,
    /// Committed formations.
    pub formations: u64,
    /// Committed dissociations.
    pub dissociations: u64,
    /// Bound at the start (committed).
    pub bound_start: usize,
    /// Bound at the end.
    pub bound_end: usize,
    /// The run blew up (SHAKE failure or non-finite numbers).
    pub failed: Option<String>,
    /// Largest |lambda| of SHAKE.
    pub max_lambda: f64,
    /// Largest edge energy (1 - G1 G2) U0 met.
    pub max_edge_energy: f64,
    /// Wall seconds.
    pub wall_seconds: f64,
}

/// Facing directions with angles near the switch edge.
fn edge_direction<R: rand::Rng + ?Sized>(axis: [f64; 3], rng: &mut R) -> [f64; 3] {
    let theta = (17.0 + 16.0 * uniform(rng)).to_radians();
    let mut p = random_unit(rng);
    let a = dot(p, axis);
    p = axpy(p, -a, axis);
    let np = dot(p, p).sqrt();
    let p = p.map(|x| x / np);
    std::array::from_fn(|k| theta.cos() * axis[k] + theta.sin() * p[k])
}

/// A dimer: two monomers facing at `r` along `axis` with libration angles drawn
/// inside the patch, centred at `c`.
fn push_dimer<R: rand::Rng + ?Sized>(
    s: &mut State,
    c: [f64; 3],
    axis: [f64; 3],
    r: f64,
    rng: &mut R,
) {
    let a1 = axpy(c, -0.5 * r, axis);
    let a2 = axpy(c, 0.5 * r, axis);
    let tilt = |rng: &mut R, ax: [f64; 3]| {
        let th = (12.0 * uniform(rng)).to_radians();
        let mut p = random_unit(rng);
        let a = dot(p, ax);
        p = axpy(p, -a, ax);
        let np = dot(p, p).sqrt();
        std::array::from_fn(|k| th.cos() * ax[k] + th.sin() * p[k] / np)
    };
    let n1 = tilt(rng, axis);
    let n2 = tilt(rng, axis.map(|x| -x));
    s.push(a1, n1);
    s.push(a2, n2);
}

/// Build the initial state of a few-body scenario (box 40).
pub fn scenario_state(sc: Scenario, replica: usize, seed: u64, t: f64) -> State {
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(
        seed ^ (0x9E37_79B9_7F4A_7C15_u64.wrapping_mul(replica as u64 + 1)) ^ (sc as u64) << 56,
    );
    let mut s = State::new(40.0, Mechanics::default());
    let c = [20.0, 20.0, 20.0];
    let edge = replica % 2 == 1;
    let x = [1.0, 0.0, 0.0];
    match sc {
        Scenario::Monomer => s.push(c, random_unit(&mut rng)),
        Scenario::Dimer => push_dimer(&mut s, c, random_unit(&mut rng), 0.6, &mut rng),
        Scenario::MonomerMonomer | Scenario::MonomerDimer | Scenario::DimerDimer => {
            let b = if edge {
                0.3 * uniform(&mut rng)
            } else {
                1.2 * uniform(&mut rng)
            };
            let y = [0.0, 1.0, 0.0];
            let p1 = axpy(c, -2.0, x);
            let p2 = axpy(axpy(c, 2.0, x), b, y);
            let first_dimer = sc == Scenario::DimerDimer;
            let second_dimer = sc != Scenario::MonomerMonomer;
            if first_dimer {
                push_dimer(
                    &mut s,
                    axpy(p1, -0.3, x),
                    random_unit(&mut rng),
                    0.6,
                    &mut rng,
                );
            } else {
                s.push(
                    p1,
                    if edge {
                        edge_direction(x, &mut rng)
                    } else {
                        random_unit(&mut rng)
                    },
                );
            }
            if second_dimer {
                push_dimer(
                    &mut s,
                    axpy(p2, 0.3, x),
                    random_unit(&mut rng),
                    0.6,
                    &mut rng,
                );
            } else {
                s.push(
                    p2,
                    if edge {
                        edge_direction([-1.0, 0.0, 0.0], &mut rng)
                    } else {
                        random_unit(&mut rng)
                    },
                );
            }
        }
        Scenario::Fluid => unreachable!("the fluid comes from a state file"),
    }
    init_velocities(&mut s, t, &mut rng);
    if matches!(
        sc,
        Scenario::MonomerMonomer | Scenario::MonomerDimer | Scenario::DimerDimer
    ) {
        // give the two bodies a thermal closing speed along x
        let n = s.len();
        let half = if sc == Scenario::DimerDimer { 2 } else { 1 };
        let v = (2.0 * t).sqrt() * (1.0 + uniform(&mut rng));
        for i in 0..n {
            let sign = if i < half { 1.0 } else { -1.0 };
            let dv = [sign * 0.5 * v, 0.0, 0.0];
            s.vel_a[i] = axpy(s.vel_a[i], 1.0, dv);
            s.vel_b[i] = axpy(s.vel_b[i], 1.0, dv);
        }
    }
    s
}

/// Run one scan run from `s0`.
pub fn run_one(
    model: &Model,
    s0: &State,
    dt: f64,
    duration: f64,
    surfaces: [f64; 3],
    samples: usize,
) -> ScanRun {
    let started = std::time::Instant::now();
    let mut s = s0.clone();
    let mut list = NeighborList::new(model.params.r_c, 0.3);
    list.build(&s);
    let mut f = Forces::new(s.len());
    compute(&s, model, &list, &mut f, false);
    let (kt, kr) = s.kinetic_energies();
    let e0 = f.energy + kt + kr;
    let nsteps = (duration / dt).round() as u64;
    let every = (nsteps / samples as u64).max(1);
    let mut kin = Kinetics::new(surfaces[0], surfaces[1], surfaces[2]);
    kin.check(&s, &list);
    let bound_start = kin.bound();
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(0);
    let (mut ts, mut es) = (Vec::new(), Vec::new());
    let mut out = ScanRun {
        scenario: Scenario::Fluid,
        replica: 0,
        dt,
        n: s.len(),
        e0,
        max_abs_de: 0.0,
        final_de: 0.0,
        drift: 0.0,
        rms: 0.0,
        constraint: [0.0; 2],
        mean_t: 0.0,
        momentum: 0.0,
        formations: 0,
        dissociations: 0,
        bound_start,
        bound_end: 0,
        failed: None,
        max_lambda: 0.0,
        max_edge_energy: 0.0,
        wall_seconds: 0.0,
    };
    let p0 = s.momentum();
    let mut tsum = 0.0;
    let kin_every = ((0.001 / dt).round() as u64).max(1);
    for k in 1..=nsteps {
        match step(
            &mut s,
            &mut f,
            model,
            &mut list,
            dt,
            Thermostat::None,
            &mut rng,
            false,
        ) {
            Ok(info) => {
                out.max_lambda = out.max_lambda.max(info.max_lambda);
                out.max_edge_energy = out.max_edge_energy.max(f.max_edge_energy);
            }
            Err(e) => {
                out.failed = Some(e.to_string());
                break;
            }
        }
        if k % kin_every == 0 {
            kin.check(&s, &list);
        }
        if k % every == 0 || k == nsteps {
            let (kt, kr) = s.kinetic_energies();
            let e = f.energy + kt + kr;
            if !e.is_finite() {
                out.failed = Some("non-finite energy".into());
                break;
            }
            ts.push(s.time);
            es.push(e - e0);
            out.max_abs_de = out.max_abs_de.max((e - e0).abs());
            let (cp, cv) = s.constraint_errors();
            out.constraint[0] = out.constraint[0].max(cp);
            out.constraint[1] = out.constraint[1].max(cv);
            tsum += temperature(&s, false);
            let p = s.momentum();
            let dp =
                ((p[0] - p0[0]).powi(2) + (p[1] - p0[1]).powi(2) + (p[2] - p0[2]).powi(2)).sqrt();
            out.momentum = out.momentum.max(dp);
        }
    }
    let m = es.len() as f64;
    if m > 1.0 {
        let tm = ts.iter().sum::<f64>() / m;
        let em = es.iter().sum::<f64>() / m;
        let sxy: f64 = ts.iter().zip(&es).map(|(t, e)| (t - tm) * (e - em)).sum();
        let sxx: f64 = ts.iter().map(|t| (t - tm) * (t - tm)).sum();
        out.drift = if sxx > 0.0 { sxy / sxx } else { 0.0 };
        out.rms = (es.iter().map(|e| (e - em) * (e - em)).sum::<f64>() / m).sqrt();
        out.final_de = *es.last().expect("m > 1");
        out.mean_t = tsum / m;
    }
    out.formations = kin.formations;
    out.dissociations = kin.dissociations;
    out.bound_end = kin.bound();
    out.wall_seconds = started.elapsed().as_secs_f64();
    out
}

/// The sub-runs already done, from the partial file of an interrupted scan
/// (first line: the scan configuration; then one [`ScanRun`] per line). A
/// file written for a different configuration is ignored; so is a line cut
/// off by the kill.
fn load_partial(cfg: &ScanConfig, path: &std::path::Path) -> Vec<ScanRun> {
    let Ok(text) = std::fs::read_to_string(path) else {
        return Vec::new();
    };
    let mut lines = text.lines();
    let same = lines
        .next()
        .and_then(|l| serde_json::from_str::<serde_json::Value>(l).ok())
        .is_some_and(|v| serde_json::to_value(cfg).is_ok_and(|c| v == c));
    if !same {
        return Vec::new();
    }
    lines
        .filter_map(|l| serde_json::from_str::<ScanRun>(l).ok())
        .collect()
}

/// The whole scan. With `partial`, every finished sub-run (one scenario,
/// replica and time step) is appended to that file, and a restarted scan
/// takes the sub-runs found there instead of running them again: they are
/// deterministic (fixed seeds, no thermostat), so the result is the same as
/// that of an uninterrupted scan apart from `wall_seconds`. An interrupted
/// scan loses only the sub-run in progress.
///
/// # Errors
///
/// A bad model, an unreadable fluid state, or an unwritable partial file.
pub fn scan(
    cfg: &ScanConfig,
    base: &std::path::Path,
    partial: Option<&std::path::Path>,
) -> Result<Vec<ScanRun>, String> {
    use std::io::Write;
    let model = Model::new(cfg.model)?;
    let done = partial.map(|p| load_partial(cfg, p)).unwrap_or_default();
    let mut log = match partial {
        Some(p) => {
            let mut f = std::fs::File::create(p).map_err(|e| format!("{}: {e}", p.display()))?;
            let header = serde_json::to_string(cfg).map_err(|e| e.to_string())?;
            writeln!(f, "{header}").map_err(|e| e.to_string())?;
            for r in &done {
                writeln!(
                    f,
                    "{}",
                    serde_json::to_string(r).map_err(|e| e.to_string())?
                )
                .map_err(|e| e.to_string())?;
            }
            f.flush().map_err(|e| e.to_string())?;
            if !done.is_empty() {
                eprintln!("resuming: {} sub-runs done before", done.len());
            }
            Some(f)
        }
        None => None,
    };
    let mut runs = Vec::new();
    for &sc in &cfg.scenarios {
        let (reps, dur) = if sc == Scenario::Fluid {
            (cfg.replicas.min(4), cfg.fluid_duration)
        } else {
            (cfg.replicas, cfg.duration)
        };
        for rep in 0..reps {
            let todo: Vec<f64> = cfg
                .dts
                .iter()
                .copied()
                .filter(|&dt| {
                    !done.iter().any(|r| {
                        r.scenario == sc && r.replica == rep && r.dt.to_bits() == dt.to_bits()
                    })
                })
                .collect();
            let s0 = if todo.is_empty() {
                None
            } else if sc == Scenario::Fluid {
                let p = base.join(
                    cfg.fluid_state
                        .as_ref()
                        .ok_or("the fluid scenario needs fluid_state")?,
                );
                let mut s: State =
                    super::output::read_json(&p).map_err(|e| format!("{}: {e}", p.display()))?;
                let mut rng = Xoshiro256PlusPlus::seed_from_u64(cfg.seed + rep as u64);
                s.time = 0.0;
                s.step = 0;
                init_velocities(&mut s, cfg.temperature, &mut rng);
                Some(s)
            } else {
                Some(scenario_state(sc, rep, cfg.seed, cfg.temperature))
            };
            for &dt in &cfg.dts {
                if let Some(r) = done.iter().find(|r| {
                    r.scenario == sc && r.replica == rep && r.dt.to_bits() == dt.to_bits()
                }) {
                    runs.push(r.clone());
                    continue;
                }
                let s0 = s0.as_ref().expect("a state for every sub-run to do");
                let mut r = run_one(&model, s0, dt, dur, cfg.surfaces, cfg.samples);
                r.scenario = sc;
                r.replica = rep;
                eprintln!(
                    "{sc:?} replica {rep} dt {dt}: max|dE| {:.3e} drift {:.3e} diss {} form {}{} ({:.0} s)",
                    r.max_abs_de,
                    r.drift,
                    r.dissociations,
                    r.formations,
                    r.failed
                        .as_ref()
                        .map(|e| format!(" FAILED {e}"))
                        .unwrap_or_default(),
                    r.wall_seconds
                );
                if let Some(f) = log.as_mut() {
                    writeln!(
                        f,
                        "{}",
                        serde_json::to_string(&r).map_err(|e| e.to_string())?
                    )
                    .and_then(|()| f.flush())
                    .map_err(|e| e.to_string())?;
                }
                runs.push(r);
            }
        }
    }
    Ok(runs)
}
