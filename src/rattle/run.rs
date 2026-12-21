//! The MD run: stages, sampling, checkpoints, restarts.
//!
//! Files in the run directory:
//!
//! | file | content |
//! |---|---|
//! | `config.json` | the configuration (copied) |
//! | `status.json` | `running`, `incomplete` (stopped cleanly, restartable), `completed` or `failed`, with the time reached |
//! | `checkpoint.json` | the full restart state (positions, velocities, RNG, every accumulator, series row counts) |
//! | `thermo.bin` | energies, temperatures, pressures, constraint errors, bonds (every `thermo_every` steps, all stages) |
//! | `currents.bin` | pressure tensors, energy currents and the running time integrals `G_*` of the correlator channels (Helfand moments; production, every `currents_every * series_every` steps) |
//! | `bonds.bin` | bond counts at every cutoff, cluster sizes (production) |
//! | `events.bin` | committed formation/dissociation events with lifetimes (production) |
//! | `results.json` | the correlators (multiple-tau currents, MSD, VACF, intermittent bonds), structure, kinetics counters, timing |
//! | `state.json` | the final state |

use std::path::{Path, PathBuf};
use std::time::Instant;

use rand::SeedableRng;
use rand_xoshiro::Xoshiro256PlusPlus;
use serde::{Deserialize, Serialize};

use super::analysis::{MAX_CLUSTER, Structure, bonds};
use super::config::{Init, RunConfig, StageKind};
use super::correlate::{MultiTau, OrderN, Vacf};
use super::forces::{Forces, compute};
use super::integrator::{init_velocities, remove_momentum, scale_velocities, step, temperature};
use super::kinetics::{Intermittent, Kinetics};
use super::neighbors::NeighborList;
use super::observables::{Currents, currents, pressure};
use super::output::{Series, read_json, write_json_atomic};
use super::potential::Model;
use super::state::State;
use crate::random::uniform;
use crate::simulation::status::Stop;

/// Number of collective channels of the multiple-tau correlator.
pub const CHANNELS: usize = 30;

/// Names of the channels.
pub const CHANNEL_NAMES: [&str; CHANNELS] = [
    "Pmol_xx", "Pmol_yy", "Pmol_zz", "Pmol_xy", "Pmol_xz", "Pmol_yz", "Psite_xx", "Psite_yy",
    "Psite_zz", "Psite_xy", "Psite_xz", "Psite_yz", "dPV_mol", "dPV_site", "J_x", "J_y", "J_z",
    "Jkin_x", "Jkin_y", "Jkin_z", "Jpot_x", "Jpot_y", "Jpot_z", "Jvir_x", "Jvir_y", "Jvir_z",
    "JA_x", "JA_y", "JA_z", "dN_bonds",
];

/// The correlated channel pairs.
pub fn channel_pairs() -> Vec<(usize, usize)> {
    let mut p: Vec<(usize, usize)> = (0..12).map(|k| (k, k)).collect();
    p.extend([
        (12, 12),
        (13, 13),
        (12, 29),
        (29, 12),
        (29, 29),
        (13, 29),
        (12, 13),
    ]);
    p.extend([(14, 14), (15, 15), (16, 16), (26, 26), (27, 27), (28, 28)]);
    for a in 0..3 {
        for x in 0..3 {
            for y in 0..3 {
                p.push((17 + 3 * x + a, 17 + 3 * y + a));
            }
        }
    }
    p
}

/// The traceless symmetric parts (xx, yy, zz, xy, xz, yz) of a row-major tensor.
fn traceless(t: &[f64; 9]) -> [f64; 6] {
    let tr = (t[0] + t[4] + t[8]) / 3.0;
    [
        t[0] - tr,
        t[4] - tr,
        t[8] - tr,
        0.5 * (t[1] + t[3]),
        0.5 * (t[2] + t[6]),
        0.5 * (t[5] + t[7]),
    ]
}

/// Everything a restart needs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Checkpoint {
    /// The configuration of the run (a restart must use the same one).
    pub config: RunConfig,
    /// The state.
    pub state: State,
    /// The random stream.
    pub rng: Xoshiro256PlusPlus,
    /// The current stage.
    pub stage: usize,
    /// Steps done in the current stage.
    pub stage_step: u64,
    /// Rows of thermo, currents, bonds, events.
    pub rows: [u64; 4],
    /// The accumulators.
    pub acc: Accumulators,
    /// Wall seconds used so far (all segments).
    pub wall_seconds: f64,
    /// Number of run segments (restarts + 1).
    pub segments: u32,
    /// The checkpoint holds the accumulators before the open bond events were
    /// censored at the end of the run, so a longer last stage can continue it
    /// (false for checkpoints of completed runs written before 2026-12-21).
    #[serde(default)]
    pub extendable: bool,
}

/// The production accumulators.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Accumulators {
    /// Collective currents.
    pub multitau: MultiTau,
    /// Reference values subtracted from the pressure channels and the bond count.
    pub refs: Option<[f64; 3]>,
    /// MSD of the centres of mass.
    pub msd: OrderN,
    /// VACF.
    pub vacf: Vacf,
    /// Committed kinetics.
    pub kinetics: Kinetics,
    /// Intermittent bond correlation.
    pub intermittent: Intermittent,
    /// Structure.
    pub structure: Structure,
    /// Current samples taken.
    pub current_samples: u64,
    /// Sums for the means of the sampled thermodynamic quantities:
    /// [samples, E_pot, K_trans, K_rot, P_mol, P_site, N_bonds, N_bonds^2, E_tot, E_tot^2].
    pub sums: [f64; 10],
    /// Steps sampled in production.
    pub production_steps: u64,
    /// Running time integrals (trapezoid over the current samples) of the
    /// channels: the Helfand moments, stored in `currents.bin` so that the
    /// Einstein-Helfand cross-check is exact at any storage interval.
    #[serde(default)]
    pub integral: Vec<f64>,
    /// The channel values of the previous current sample.
    #[serde(default)]
    pub previous: Option<Vec<f64>>,
}

impl Accumulators {
    fn new(cfg: &RunConfig, box_l: f64) -> Accumulators {
        let s = &cfg.sampling;
        let dt_cur = cfg.dt * s.currents_every as f64;
        let dt_dif = cfg.dt * s.diffusion_every.max(1) as f64;
        Accumulators {
            multitau: MultiTau::new(
                CHANNELS,
                channel_pairs(),
                s.multitau_p,
                s.multitau_m,
                s.multitau_levels,
                dt_cur,
            ),
            refs: None,
            msd: OrderN::new(10, 9, dt_dif),
            vacf: Vacf::new(s.vacf_lags, s.vacf_stride, dt_dif),
            kinetics: Kinetics::new(s.r_in, s.bond_cutoffs[s.primary], s.r_out),
            intermittent: Intermittent::new(s.intermittent_lags, cfg.dt * s.bonds_every as f64),
            structure: Structure::new(cfg.n, box_l, (box_l / 2.0).min(cfg.model.r_c), 0.005),
            current_samples: 0,
            sums: [0.0; 10],
            production_steps: 0,
            integral: vec![0.0; CHANNELS],
            previous: None,
        }
    }
}

/// The status file content.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Status {
    /// running | incomplete | completed | failed
    pub state: String,
    /// A message.
    pub message: String,
    /// Simulated time reached.
    pub time: f64,
    /// Steps done.
    pub step: u64,
    /// Stage index.
    pub stage: usize,
    /// Wall seconds of all segments.
    pub wall_seconds: f64,
}

fn write_status(dir: &Path, state: &str, message: &str, s: &State, stage: usize, wall: f64) {
    let st = Status {
        state: state.into(),
        message: message.into(),
        time: s.time,
        step: s.step,
        stage,
        wall_seconds: wall,
    };
    if let Err(e) = write_json_atomic(&dir.join("status.json"), &st) {
        eprintln!("cannot write status.json: {e}");
    }
}

/// Place `n` monomers at random sites of a simple cubic lattice with random orientations.
pub fn lattice_state(cfg: &RunConfig, rng: &mut Xoshiro256PlusPlus) -> State {
    let box_l = (cfg.n as f64 / cfg.density).cbrt();
    let mut s = State::new(box_l, cfg.mechanics);
    let m = (cfg.n as f64).cbrt().ceil() as usize;
    let a = box_l / m as f64;
    let mut sites: Vec<usize> = (0..m * m * m).collect();
    // partial Fisher-Yates
    for i in 0..cfg.n {
        let j = i + ((uniform(rng) * (sites.len() - i) as f64) as usize).min(sites.len() - i - 1);
        sites.swap(i, j);
    }
    for &site in sites.iter().take(cfg.n) {
        let (x, y, z) = (site / (m * m), (site / m) % m, site % m);
        let pos = [
            (x as f64 + 0.5) * a,
            (y as f64 + 0.5) * a,
            (z as f64 + 0.5) * a,
        ];
        s.push(pos, random_unit(rng));
    }
    s
}

/// A uniformly random unit vector.
pub fn random_unit<R: rand::Rng + ?Sized>(rng: &mut R) -> [f64; 3] {
    loop {
        let v = [
            2.0 * uniform(rng) - 1.0,
            2.0 * uniform(rng) - 1.0,
            2.0 * uniform(rng) - 1.0,
        ];
        let r2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        if r2 > 1e-4 && r2 <= 1.0 {
            let r = r2.sqrt();
            return v.map(|x| x / r);
        }
    }
}

/// The initial state of a fresh run.
///
/// # Errors
///
/// A state file that cannot be read or does not match the configuration.
pub fn initial_state(
    cfg: &RunConfig,
    rng: &mut Xoshiro256PlusPlus,
    base: &Path,
) -> Result<State, String> {
    let mut s = match &cfg.init {
        Init::Lattice => lattice_state(cfg, rng),
        Init::State {
            path,
            keep_velocities,
        } => {
            let p = base.join(path);
            let mut s: State = read_json(&p).map_err(|e| format!("{}: {e}", p.display()))?;
            if s.len() != cfg.n {
                return Err(format!(
                    "{} holds {} monomers, the run {}",
                    p.display(),
                    s.len(),
                    cfg.n
                ));
            }
            let want = (cfg.n as f64 / cfg.density).cbrt();
            if (s.box_l - want).abs() > 1e-9 * want {
                return Err(format!(
                    "{}: box {} differs from {want}",
                    p.display(),
                    s.box_l
                ));
            }
            s.mech = cfg.mechanics;
            s.time = 0.0;
            s.step = 0;
            if *keep_velocities {
                return Ok(s);
            }
            s
        }
    };
    init_velocities(&mut s, cfg.temperature, rng);
    Ok(s)
}

/// Run (or continue) the MD of `cfg` in `dir`. Returns the process exit code:
/// 0 completed, 2 stopped cleanly before the end (restartable), 3 failed.
///
/// # Errors
///
/// Configuration and I/O errors.
#[allow(clippy::too_many_lines)]
pub fn run_md(cfg: &RunConfig, dir: &Path, stop: &Stop) -> Result<i32, String> {
    let model = Model::new(cfg.model)?;
    validate(cfg)?;
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let ckpt_path = dir.join("checkpoint.json");
    let mut ck: Checkpoint = if ckpt_path.exists() {
        let mut c: Checkpoint =
            read_json(&ckpt_path).map_err(|e| format!("{}: {e}", ckpt_path.display()))?;
        if c.config != *cfg {
            if !is_extension(&c.config, cfg) {
                return Err("the checkpoint was written with a different configuration".into());
            }
            let last = c.config.stages.len() - 1;
            if c.stage > last {
                // a completed run: continue its last stage where it ended
                if !c.extendable {
                    return Err(
                        "the checkpoint of this completed run holds censored kinetics: it cannot be extended"
                            .into(),
                    );
                }
                c.stage = last;
                c.stage_step = (c.config.stages[last].time / c.config.dt).round() as u64;
            }
            eprintln!(
                "extension: last stage {} -> {}",
                c.config.stages[last].time, cfg.stages[last].time
            );
            c.config = cfg.clone();
        }
        c.segments += 1;
        eprintln!("restart from step {} (t = {})", c.state.step, c.state.time);
        c
    } else {
        let mut rng = Xoshiro256PlusPlus::seed_from_u64(cfg.seed);
        let base = std::env::current_dir().map_err(|e| e.to_string())?;
        let state = initial_state(cfg, &mut rng, &base)?;
        let acc = Accumulators::new(cfg, state.box_l);
        Checkpoint {
            config: cfg.clone(),
            state,
            rng,
            stage: 0,
            stage_step: 0,
            rows: [0; 4],
            acc,
            wall_seconds: 0.0,
            segments: 1,
            extendable: true,
        }
    };
    write_json_atomic(&dir.join("config.json"), &cfg).map_err(|e| e.to_string())?;
    let io = |e: std::io::Error| e.to_string();
    let thermo_cols: Vec<String> = [
        "t",
        "stage",
        "E_pot",
        "K_trans",
        "K_rot",
        "E_tot",
        "T",
        "T_trans",
        "T_rot",
        "P_mol",
        "P_site",
        "N_bonds",
        "constraint_pos",
        "constraint_vel",
        "max_lambda",
        "max_edge_energy",
        "p_x",
        "p_y",
        "p_z",
    ]
    .iter()
    .map(|s| (*s).to_string())
    .collect();
    let mut cur_cols: Vec<String> = vec!["t".into()];
    for form in ["mol", "site"] {
        for a in ["x", "y", "z"] {
            for b in ["x", "y", "z"] {
                cur_cols.push(format!("PV{form}_{a}{b}"));
            }
        }
    }
    for part in ["J", "Jkin", "Jpot", "Jvir", "JA"] {
        for a in ["x", "y", "z"] {
            cur_cols.push(format!("{part}_{a}"));
        }
    }
    cur_cols.push("N_bonds".into());
    cur_cols.push("E_tot".into());
    for name in CHANNEL_NAMES {
        cur_cols.push(format!("G_{name}"));
    }
    let mut bond_cols: Vec<String> = vec!["t".into()];
    for c in &cfg.sampling.bond_cutoffs {
        bond_cols.push(format!("pairs_r<{c}"));
    }
    for k in 1..=MAX_CLUSTER {
        bond_cols.push(format!("clusters_{k}"));
    }
    bond_cols.push("multi_bonded".into());
    bond_cols.push("committed_bound".into());
    let mut thermo =
        Series::open(dir, "thermo", &str_refs(&thermo_cols), ck.rows[0]).map_err(io)?;
    let mut cur = Series::open(dir, "currents", &str_refs(&cur_cols), ck.rows[1]).map_err(io)?;
    let mut bseries = Series::open(dir, "bonds", &str_refs(&bond_cols), ck.rows[2]).map_err(io)?;
    let mut events = Series::open(
        dir,
        "events",
        &[
            "t",
            "i",
            "j",
            "kind",
            "lifetime",
            "left_censored",
            "recrossings",
        ],
        ck.rows[3],
    )
    .map_err(io)?;

    let mut list = NeighborList::new(model.params.r_c, cfg.skin);
    list.build(&ck.state);
    let mut forces = Forces::new(ck.state.len());
    compute(&ck.state, &model, &list, &mut forces, true);
    let started = Instant::now();
    let wall0 = ck.wall_seconds;
    let mut last_ckpt = Instant::now();
    write_status(dir, "running", "", &ck.state, ck.stage, wall0);
    let smp = cfg.sampling.clone();
    let mut exit = 0;
    let mut message = String::new();
    'stages: while ck.stage < cfg.stages.len() {
        let stage = cfg.stages[ck.stage].clone();
        let nsteps = (stage.time / cfg.dt).round() as u64;
        let thermostat = stage.thermostat(cfg.temperature);
        if ck.stage_step == 0 && matches!(stage.kind, StageKind::Nve) && !stage.rescale_at_start {
            // NVE conserves the total momentum, so a residual left by a
            // thermostatted stage would persist as a drift of the centre of
            // mass (a constant energy current, a ballistic MSD): remove it.
            remove_momentum(&mut ck.state);
        }
        if ck.stage_step == 0 && stage.rescale_at_start {
            remove_momentum(&mut ck.state);
            let t = temperature(&ck.state, true);
            if t > 0.0 {
                scale_velocities(&mut ck.state, (cfg.temperature / t).sqrt());
            }
        }
        let momentum_removed = matches!(stage.kind, StageKind::Nve);
        while ck.stage_step < nsteps {
            let next = ck.state.step + 1;
            let do_cur = stage.sample && next.is_multiple_of(smp.currents_every);
            let do_thermo = next.is_multiple_of(smp.thermo_every);
            let detail = do_cur || do_thermo;
            let info = match step(
                &mut ck.state,
                &mut forces,
                &model,
                &mut list,
                cfg.dt,
                thermostat,
                &mut ck.rng,
                detail,
            ) {
                Ok(i) => i,
                Err(e) => {
                    message = format!("step {next}: {e}");
                    exit = 3;
                    break 'stages;
                }
            };
            ck.stage_step += 1;
            let s = &ck.state;
            let need_bonds = do_thermo
                || (stage.sample
                    && (next.is_multiple_of(smp.bonds_every)
                        || (smp.structure_every > 0 && next.is_multiple_of(smp.structure_every))
                        || (smp.diffusion_every > 0 && next.is_multiple_of(smp.diffusion_every))
                        || do_cur));
            let snap = if need_bonds {
                Some(bonds(s, &list, &smp.bond_cutoffs, smp.primary))
            } else {
                None
            };
            let c: Option<Currents> = if detail {
                Some(currents(s, &forces))
            } else {
                None
            };
            if do_thermo {
                let (kt, kr) = s.kinetic_energies();
                let c = c.as_ref().expect("detail");
                let (ep, ev) = s.constraint_errors();
                let n = s.len() as f64;
                let p = s.momentum();
                let nb = f64::from(snap.as_ref().expect("bonds").pairs[smp.primary]);
                thermo
                    .push(&[
                        s.time,
                        ck.stage as f64,
                        forces.energy,
                        kt,
                        kr,
                        forces.energy + kt + kr,
                        temperature(s, momentum_removed),
                        2.0 * kt / (3.0 * n - if momentum_removed { 3.0 } else { 0.0 }),
                        kr / n,
                        pressure(&c.pv_mol, s.volume()),
                        pressure(&c.pv_site, s.volume()),
                        nb,
                        ep,
                        ev,
                        info.max_lambda,
                        forces.max_edge_energy,
                        p[0],
                        p[1],
                        p[2],
                    ])
                    .map_err(io)?;
            }
            if stage.sample {
                let acc = &mut ck.acc;
                acc.production_steps += 1;
                let snap = snap.as_ref();
                if smp.kinetics_every > 0 && next.is_multiple_of(smp.kinetics_every) {
                    acc.kinetics.check(s, &list);
                    for row in acc.kinetics.pending.drain(..) {
                        events.push(&row).map_err(io)?;
                    }
                }
                if next.is_multiple_of(smp.bonds_every) {
                    let sn = snap.expect("bonds");
                    let mut row = vec![s.time];
                    row.extend(sn.pairs.iter().map(|&x| f64::from(x)));
                    row.extend(sn.clusters.iter().map(|&x| f64::from(x)));
                    row.push(f64::from(sn.multi_bonded));
                    row.push(acc.kinetics.bound() as f64);
                    bseries.push(&row).map_err(io)?;
                    acc.intermittent.add(&sn.bonded, s.len());
                }
                if smp.structure_every > 0 && next.is_multiple_of(smp.structure_every) {
                    acc.structure.add(s, &list, &snap.expect("bonds").bonded);
                }
                if smp.diffusion_every > 0 && next.is_multiple_of(smp.diffusion_every) {
                    let x: Vec<[f64; 3]> = (0..s.len()).map(|i| s.com_unwrapped(i)).collect();
                    acc.msd.add(&x);
                    let v: Vec<[f64; 3]> = (0..s.len()).map(|i| s.com_velocity(i)).collect();
                    let mut b = vec![false; s.len()];
                    for &(i, j) in &snap.expect("bonds").bonded {
                        b[i as usize] = true;
                        b[j as usize] = true;
                    }
                    acc.vacf.add(&v, &b);
                }
                if do_cur {
                    let c = c.as_ref().expect("detail");
                    let nb = f64::from(snap.expect("bonds").pairs[smp.primary]);
                    let (kt, kr) = s.kinetic_energies();
                    let etot = forces.energy + kt + kr;
                    let refs = *acc.refs.get_or_insert([
                        c.pv_mol[0] + c.pv_mol[4] + c.pv_mol[8],
                        c.pv_site[0] + c.pv_site[4] + c.pv_site[8],
                        nb,
                    ]);
                    let mut x = [0.0; CHANNELS];
                    x[0..6].copy_from_slice(&traceless(&c.pv_mol));
                    x[6..12].copy_from_slice(&traceless(&c.pv_site));
                    x[12] = (c.pv_mol[0] + c.pv_mol[4] + c.pv_mol[8] - refs[0]) / 3.0;
                    x[13] = (c.pv_site[0] + c.pv_site[4] + c.pv_site[8] - refs[1]) / 3.0;
                    x[14..17].copy_from_slice(&c.j);
                    x[17..20].copy_from_slice(&c.j_kin);
                    x[20..23].copy_from_slice(&c.j_pot);
                    x[23..26].copy_from_slice(&c.j_vir);
                    x[26..29].copy_from_slice(&c.j_a);
                    x[29] = nb - refs[2];
                    acc.multitau.add(&x);
                    acc.current_samples += 1;
                    if acc.integral.len() != CHANNELS {
                        acc.integral = vec![0.0; CHANNELS];
                    }
                    if let Some(prev) = &acc.previous {
                        let h = 0.5 * cfg.dt * smp.currents_every as f64;
                        for k in 0..CHANNELS {
                            acc.integral[k] += h * (prev[k] + x[k]);
                        }
                    }
                    acc.previous = Some(x.to_vec());
                    let v = s.volume();
                    let pm = pressure(&c.pv_mol, v);
                    let ps = pressure(&c.pv_site, v);
                    for (k, val) in [
                        1.0,
                        forces.energy,
                        kt,
                        kr,
                        pm,
                        ps,
                        nb,
                        nb * nb,
                        etot,
                        etot * etot,
                    ]
                    .into_iter()
                    .enumerate()
                    {
                        acc.sums[k] += val;
                    }
                    if smp.series_every > 0 && acc.current_samples.is_multiple_of(smp.series_every)
                    {
                        let mut row = Vec::with_capacity(cur_cols.len());
                        row.push(s.time);
                        row.extend_from_slice(&c.pv_mol);
                        row.extend_from_slice(&c.pv_site);
                        for part in [c.j, c.j_kin, c.j_pot, c.j_vir, c.j_a] {
                            row.extend_from_slice(&part);
                        }
                        row.push(nb);
                        row.push(etot);
                        row.extend_from_slice(&acc.integral);
                        cur.push(&row).map_err(io)?;
                    }
                }
            }
            let at_end = ck.stage_step == nsteps;
            let periodic = s.step.is_multiple_of(cfg.checkpoint.every_steps)
                || (cfg.checkpoint.every_seconds > 0.0
                    && s.step.is_multiple_of(1000)
                    && last_ckpt.elapsed().as_secs_f64() > cfg.checkpoint.every_seconds);
            if s.step.is_multiple_of(1000) {
                if let Some(reason) = stop.requested() {
                    message = format!("stopped by {reason}");
                    exit = 2;
                    break 'stages;
                }
                if cfg.checkpoint.max_wall_seconds > 0.0
                    && started.elapsed().as_secs_f64() > cfg.checkpoint.max_wall_seconds
                {
                    message = "wall-time limit of the segment reached".into();
                    exit = 2;
                    break 'stages;
                }
            }
            if periodic && !at_end {
                ck.wall_seconds = wall0 + started.elapsed().as_secs_f64();
                save(
                    dir,
                    &mut ck,
                    [&mut thermo, &mut cur, &mut bseries, &mut events],
                    &list,
                )?;
                last_ckpt = Instant::now();
            }
        }
        ck.stage += 1;
        ck.stage_step = 0;
        ck.wall_seconds = wall0 + started.elapsed().as_secs_f64();
        save(
            dir,
            &mut ck,
            [&mut thermo, &mut cur, &mut bseries, &mut events],
            &list,
        )?;
    }
    ck.wall_seconds = wall0 + started.elapsed().as_secs_f64();
    match exit {
        0 => {
            // The checkpoint keeps the bond events still open (uncensored),
            // and the events series its row count before the censored rows:
            // a longer last stage then continues the run exactly as if it had
            // been planned (is_extension). The results and the events series
            // of the finished run carry the open events as right-censored.
            ck.extendable = true;
            save(
                dir,
                &mut ck,
                [&mut thermo, &mut cur, &mut bseries, &mut events],
                &list,
            )?;
            let mut fin = ck.clone();
            fin.acc
                .kinetics
                .censor_open(fin.state.time, fin.state.len());
            for row in fin.acc.kinetics.pending.drain(..) {
                events.push(&row).map_err(io)?;
            }
            events.flush().map_err(io)?;
            fin.rows[3] = events.rows();
            write_results(dir, &fin).map_err(io)?;
            write_json_atomic(&dir.join("state.json"), &ck.state).map_err(io)?;
            write_status(dir, "completed", "", &ck.state, ck.stage, ck.wall_seconds);
        }
        2 => {
            save(
                dir,
                &mut ck,
                [&mut thermo, &mut cur, &mut bseries, &mut events],
                &list,
            )?;
            write_status(
                dir,
                "incomplete",
                &message,
                &ck.state,
                ck.stage,
                ck.wall_seconds,
            );
            eprintln!("{message}: checkpoint written at t = {}", ck.state.time);
        }
        _ => {
            write_status(
                dir,
                "failed",
                &message,
                &ck.state,
                ck.stage,
                ck.wall_seconds,
            );
            eprintln!("FAILED: {message}");
        }
    }
    Ok(exit)
}

/// `new` lengthens the last stage of `old` and changes nothing else.
fn is_extension(old: &RunConfig, new: &RunConfig) -> bool {
    let (Some(a), Some(b)) = (old.stages.last(), new.stages.last()) else {
        return false;
    };
    if old.stages.len() != new.stages.len() || b.time < a.time {
        return false;
    }
    let mut same = old.clone();
    if let Some(s) = same.stages.last_mut() {
        s.time = b.time;
    }
    same == *new
}

fn str_refs(v: &[String]) -> Vec<&str> {
    v.iter().map(String::as_str).collect()
}

fn validate(cfg: &RunConfig) -> Result<(), String> {
    let s = &cfg.sampling;
    if cfg.n < 2 || cfg.density <= 0.0 {
        return Err("need n >= 2 and density > 0".into());
    }
    if cfg.mechanics.m_a <= 0.0 || cfg.mechanics.m_b < 0.0 || cfg.mechanics.l <= 0.0 {
        return Err("need m_a > 0, m_b >= 0 and l > 0".into());
    }
    if cfg.mechanics.point() && !cfg.model.nonreactive {
        return Err(
            "point particles (m_b = 0) need a nonreactive model: B would carry forces".into(),
        );
    }
    if !cfg.stages.is_empty() && cfg.dt <= 0.0 {
        return Err("need dt > 0".into());
    }
    if s.primary >= s.bond_cutoffs.len() {
        return Err("sampling.primary out of range".into());
    }
    if s.currents_every == 0 || s.thermo_every == 0 || s.bonds_every == 0 {
        return Err("thermo_every, currents_every and bonds_every must be positive".into());
    }
    let box_l = (cfg.n as f64 / cfg.density).cbrt();
    if box_l < 2.0 * (cfg.model.r_c + cfg.skin) {
        return Err(format!(
            "the box ({box_l:.3}) is smaller than twice the list radius: increase n or lower the density"
        ));
    }
    if s.r_out >= cfg.model.r_c || s.r_in >= s.bond_cutoffs[s.primary] {
        return Err("need r_in < r_bond and r_out < r_c".into());
    }
    Ok(())
}

/// Write the checkpoint and the results.
fn save(
    dir: &Path,
    ck: &mut Checkpoint,
    series: [&mut Series; 4],
    _list: &NeighborList,
) -> Result<(), String> {
    for (k, s) in series.into_iter().enumerate() {
        s.flush().map_err(|e| e.to_string())?;
        ck.rows[k] = s.rows();
    }
    write_results(dir, ck).map_err(|e| e.to_string())?;
    write_json_atomic(&dir.join("checkpoint.json"), ck).map_err(|e| e.to_string())
}

/// The results file: everything the analysis reads besides the series.
fn write_results(dir: &Path, ck: &Checkpoint) -> std::io::Result<()> {
    let a = &ck.acc;
    let (lags, vals) = a.multitau.result();
    let pairs = channel_pairs();
    let names: Vec<String> = pairs
        .iter()
        .map(|&(x, y)| format!("{}*{}", CHANNEL_NAMES[x], CHANNEL_NAMES[y]))
        .collect();
    let means: Vec<f64> = a
        .multitau
        .mean_sum
        .iter()
        .map(|s| s / a.multitau.samples.max(1) as f64)
        .collect();
    let msd = a.msd.result();
    let st = &a.structure;
    let k = &a.kinetics;
    let res = serde_json::json!({
        "id": ck.config.id,
        "model_id": ck.config.model_id,
        "n": ck.state.len(),
        "box_l": ck.state.box_l,
        "volume": ck.state.volume(),
        "density": ck.state.density(),
        "temperature_target": ck.config.temperature,
        "dt": ck.config.dt,
        "time": ck.state.time,
        "steps": ck.state.step,
        "production_steps": a.production_steps,
        "production_time": a.production_steps as f64 * ck.config.dt,
        "wall_seconds": ck.wall_seconds,
        "segments": ck.segments,
        "seconds_per_step": if ck.state.step > 0 { ck.wall_seconds / ck.state.step as f64 } else { 0.0 },
        "sums": {"columns": ["samples", "E_pot", "K_trans", "K_rot", "P_mol", "P_site", "N_bonds", "N_bonds2", "E_tot", "E_tot2"], "values": a.sums},
        "multitau": {"lags": lags, "pairs": names, "values": vals, "channel_means": means,
                     "channels": CHANNEL_NAMES, "refs": a.refs, "samples": a.multitau.samples,
                     "dt": a.multitau.dt},
        "msd": {"lag": msd.iter().map(|x| x.0).collect::<Vec<_>>(), "msd": msd.iter().map(|x| x.1).collect::<Vec<_>>(),
                "msd_axes": msd.iter().map(|x| x.2).collect::<Vec<_>>(), "count": msd.iter().map(|x| x.3).collect::<Vec<_>>()},
        "vacf": {"dt": a.vacf.dt, "all": a.vacf.all, "all_count": a.vacf.all_count,
                 "free": a.vacf.by_state[0], "free_count": a.vacf.by_state_count[0],
                 "bonded": a.vacf.by_state[1], "bonded_count": a.vacf.by_state_count[1],
                 "free_persistent": a.vacf.persistent[0], "free_persistent_count": a.vacf.persistent_count[0],
                 "bonded_persistent": a.vacf.persistent[1], "bonded_persistent_count": a.vacf.persistent_count[1]},
        "kinetics": {"r_in": k.r_in, "r_t": k.r_t, "r_out": k.r_out, "crossings_in": k.crossings_in,
                     "crossings_out": k.crossings_out, "formations": k.formations, "dissociations": k.dissociations,
                     "tracked_time": k.tracked_time, "open": k.bound()},
        "intermittent": {"spacing": a.intermittent.spacing, "overlap": a.intermittent.overlap,
                         "origins": a.intermittent.origins, "norm": a.intermittent.norm},
        "structure": st,
    });
    write_json_atomic(&dir.join("results.json"), &res)
}

/// The run directory of a configuration file: `--out` or the file's folder.
pub fn run_dir(config: &Path, out: Option<PathBuf>) -> PathBuf {
    out.unwrap_or_else(|| {
        config
            .parent()
            .map_or_else(|| PathBuf::from("."), Path::to_path_buf)
    })
}

/// Seconds per MD step of the configuration: a short Langevin preparation
/// from the lattice, then `steps` NVE steps without and with the detailed
/// force pass (the sampling cost). Prints a JSON line.
///
/// # Errors
///
/// A bad model or a blown-up step.
pub fn bench(cfg: &mut RunConfig, steps: u64) -> Result<i32, String> {
    let model = Model::new(cfg.model)?;
    cfg.init = Init::Lattice;
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(cfg.seed);
    let mut s = lattice_state(cfg, &mut rng);
    init_velocities(&mut s, cfg.temperature, &mut rng);
    let mut list = NeighborList::new(model.params.r_c, cfg.skin);
    list.build(&s);
    let mut f = Forces::new(s.len());
    compute(&s, &model, &list, &mut f, false);
    let lang = super::integrator::Thermostat::Langevin {
        gamma: 1.0,
        temperature: cfg.temperature,
    };
    for _ in 0..(steps / 4).max(100) {
        step(
            &mut s, &mut f, &model, &mut list, cfg.dt, lang, &mut rng, false,
        )
        .map_err(|e| e.to_string())?;
    }
    let mut timed = |detail: bool, s: &mut State| -> Result<(f64, f64), String> {
        let b0 = list.builds;
        let t0 = Instant::now();
        let mut pairs = 0usize;
        for _ in 0..steps {
            step(
                s,
                &mut f,
                &model,
                &mut list,
                cfg.dt,
                super::integrator::Thermostat::None,
                &mut rng,
                detail,
            )
            .map_err(|e| e.to_string())?;
            if detail {
                let _ = currents(s, &f);
            }
            pairs += f.interacting;
        }
        let _ = b0;
        Ok((
            t0.elapsed().as_secs_f64() / steps as f64,
            pairs as f64 / steps as f64,
        ))
    };
    let (plain, pairs) = timed(false, &mut s)?;
    let (detail, _) = timed(true, &mut s)?;
    let v = serde_json::json!({"n": cfg.n, "density": cfg.density, "dt": cfg.dt, "steps": steps,
        "seconds_per_step": plain, "seconds_per_step_detailed": detail, "interacting_pairs": pairs,
        "list_builds": list.builds, "list_pairs": list.pairs.len()});
    println!("{v}");
    Ok(0)
}
