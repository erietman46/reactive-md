//! NVT Monte Carlo of the same model and kernel as the MD (the equilibrium
//! reference of Stage 1, and the equilibrated starting states of MD).
//!
//! Moves (one cycle = `n` trial moves, chosen by the configured probabilities):
//!
//! * translation of a monomer (both sites rigidly) by a uniform step in a cube;
//! * rotation: `n' = (n + a u)/|n + a u|`, `u` uniform on the sphere (symmetric);
//! * reorientation: `n'` uniform on the sphere;
//! * AVBMC (Chen and Siepmann, J. Phys. Chem. B 104, 8725 (2000)), with
//!   probability 1/2 each: *in* moves a monomer `j` from outside the bonding
//!   region of a random target `i` (the sphere `R_AA < r_avb` about site A of
//!   `i`, volume `V_in`) to a uniform point inside it with a uniform new
//!   orientation, accepted with `min(1, V_in (N - 1 - N_in) / (V_out (N_in + 1)) e^{-dU/T})`;
//!   *out* moves a monomer from inside to a uniform point outside,
//!   accepted with `min(1, V_out N_in / (V_in (N - N_in)) e^{-dU/T})`
//!   (`N_in` the monomers inside before the move, `V_out = V - V_in`).
//!   These moves satisfy detailed balance and make and break bonds
//!   directly, so high barriers do not slow the equilibration of the
//!   composition. MC steps are not a physical time.
//!
//! The step sizes adapt during equilibration only (to 40 % acceptance).

use std::path::Path;
use std::time::Instant;

use rand::SeedableRng;
use rand_xoshiro::Xoshiro256PlusPlus;
use serde::{Deserialize, Serialize};

use super::analysis::{MAX_CLUSTER, Structure, bonds};
use super::config::{McConfig, RunConfig};
use super::forces::{Forces, compute};
use super::neighbors::NeighborList;
use super::output::{Series, read_json, write_json_atomic};
use super::potential::Model;
use super::run::{lattice_state, random_unit};
use super::state::{State, dot, sub};
use crate::random::uniform;
use crate::simulation::status::Stop;

/// A cell grid for single-particle energies.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct Cells {
    nc: usize,
    width: f64,
    members: Vec<Vec<u32>>,
    cell_of: Vec<usize>,
}

impl Cells {
    fn new(s: &State, rc: f64) -> Cells {
        let nc = (s.box_l / rc).floor() as usize;
        let nc = if nc < 3 { 1 } else { nc };
        let mut c = Cells {
            nc,
            width: s.box_l / nc as f64,
            members: vec![Vec::new(); nc * nc * nc],
            cell_of: vec![0; s.len()],
        };
        for i in 0..s.len() {
            let id = c.index(s.pos_a[i]);
            c.members[id].push(i as u32);
            c.cell_of[i] = id;
        }
        c
    }

    fn index(&self, x: [f64; 3]) -> usize {
        let k: [usize; 3] =
            std::array::from_fn(|q| ((x[q] / self.width) as usize).min(self.nc - 1));
        (k[0] * self.nc + k[1]) * self.nc + k[2]
    }

    fn moved(&mut self, i: usize, x: [f64; 3]) {
        let new = self.index(x);
        let old = self.cell_of[i];
        if new != old {
            let m = &mut self.members[old];
            let pos = m.iter().position(|&v| v as usize == i).expect("member");
            m.swap_remove(pos);
            self.members[new].push(i as u32);
            self.cell_of[i] = new;
        }
    }

    /// Calls `f(j)` for every molecule in the 27 cells around `x` (all if one cell).
    fn around(&self, x: [f64; 3], mut f: impl FnMut(usize)) {
        if self.nc == 1 {
            for &j in &self.members[0] {
                f(j as usize);
            }
            return;
        }
        let nc = self.nc;
        let k: [usize; 3] = std::array::from_fn(|q| ((x[q] / self.width) as usize).min(nc - 1));
        for dx in [nc - 1, 0, 1] {
            for dy in [nc - 1, 0, 1] {
                for dz in [nc - 1, 0, 1] {
                    let id = (((k[0] + dx) % nc) * nc + (k[1] + dy) % nc) * nc + (k[2] + dz) % nc;
                    for &j in &self.members[id] {
                        f(j as usize);
                    }
                }
            }
        }
    }
}

/// Energy of monomer `i` with site A at `a` (wrapped) and bond `d` against all others.
fn energy_of(s: &State, cells: &Cells, model: &Model, i: usize, a: [f64; 3], d: [f64; 3]) -> f64 {
    let mut e = 0.0;
    cells.around(a, |j| {
        if j != i {
            let r = s.min_image(sub(s.pos_a[j], a));
            e += model.energy(r, d, s.bond[j]);
        }
    });
    e
}

/// The monomers with site A within `r` of `a` (excluding `i`).
fn inside(s: &State, cells: &Cells, i: usize, a: [f64; 3], r: f64) -> Vec<usize> {
    let mut v = Vec::new();
    let r2 = r * r;
    cells.around(a, |j| {
        if j != i {
            let x = s.min_image(sub(s.pos_a[j], a));
            if dot(x, x) < r2 {
                v.push(j);
            }
        }
    });
    v
}

/// Move statistics: [attempted, accepted] for translation, rotation,
/// reorientation, AVBMC in, AVBMC out.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct MoveStats {
    /// Attempts.
    pub attempted: [u64; 5],
    /// Acceptances.
    pub accepted: [u64; 5],
}

/// The MC restart state.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct McCheckpoint {
    config: RunConfig,
    state: State,
    rng: Xoshiro256PlusPlus,
    cycle: u64,
    max_displacement: f64,
    max_rotation: f64,
    stats: MoveStats,
    window: MoveStats,
    rows: u64,
    structure: Structure,
    wall_seconds: f64,
    energy: f64,
}

fn status(dir: &Path, state: &str, msg: &str, cycle: u64, wall: f64) {
    let v =
        serde_json::json!({"state": state, "message": msg, "cycle": cycle, "wall_seconds": wall});
    if let Err(e) = write_json_atomic(&dir.join("status.json"), &v) {
        eprintln!("cannot write status.json: {e}");
    }
}

/// Run (or continue) the Monte Carlo of `cfg` in `dir`. Exit codes as `run_md`.
///
/// # Errors
///
/// Configuration and I/O errors.
#[allow(clippy::too_many_lines)]
pub fn run_mc(cfg: &RunConfig, dir: &Path, stop: &Stop) -> Result<i32, String> {
    let model = Model::new(cfg.model)?;
    let mc: McConfig = cfg
        .mc
        .clone()
        .ok_or("the configuration has no \"mc\" block")?;
    if cfg.mechanics.point() {
        return Err("the MC sampler is for two-site monomers (m_b > 0)".into());
    }
    if mc.primary >= mc.bond_cutoffs.len() {
        return Err("mc.primary out of range".into());
    }
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let path = dir.join("mc_checkpoint.json");
    let mut ck: McCheckpoint = if path.exists() {
        let mut c: McCheckpoint = read_json(&path).map_err(|e| e.to_string())?;
        if c.config != *cfg {
            if !is_extension(&c.config, cfg) {
                return Err("the MC checkpoint was written with a different configuration".into());
            }
            // a longer production of the same run: continue the chain where it stopped
            eprintln!(
                "extending the production from {} to {} cycles",
                c.config.mc.as_ref().map_or(0, |m| m.production_cycles),
                mc.production_cycles
            );
            c.config = cfg.clone();
        }
        c
    } else {
        let mut rng = Xoshiro256PlusPlus::seed_from_u64(cfg.seed);
        let base = std::env::current_dir().map_err(|e| e.to_string())?;
        let state = match &cfg.init {
            super::config::Init::Lattice => lattice_state(cfg, &mut rng),
            super::config::Init::State { .. } => super::run::initial_state(cfg, &mut rng, &base)?,
        };
        let box_l = state.box_l;
        McCheckpoint {
            config: cfg.clone(),
            state,
            rng,
            cycle: 0,
            max_displacement: mc.max_displacement,
            max_rotation: mc.max_rotation,
            stats: MoveStats::default(),
            window: MoveStats::default(),
            rows: 0,
            structure: Structure::new(cfg.n, box_l, (box_l / 2.0).min(cfg.model.r_c), 0.005),
            wall_seconds: 0.0,
            energy: 0.0,
        }
    };
    write_json_atomic(&dir.join("config.json"), &cfg).map_err(|e| e.to_string())?;
    let mut cols: Vec<String> = vec!["cycle".into(), "E_pot".into(), "P".into()];
    for c in &mc.bond_cutoffs {
        cols.push(format!("pairs_r<{c}"));
    }
    for k in 1..=MAX_CLUSTER {
        cols.push(format!("clusters_{k}"));
    }
    cols.push("multi_bonded".into());
    let colr: Vec<&str> = cols.iter().map(String::as_str).collect();
    let mut samples = Series::open(dir, "mc_samples", &colr, ck.rows).map_err(|e| e.to_string())?;
    let n = ck.state.len();
    let volume = ck.state.volume();
    let v_in = 4.0 / 3.0 * std::f64::consts::PI * mc.r_avb.powi(3);
    let v_out = volume - v_in;
    let mut cells = Cells::new(&ck.state, model.params.r_c);
    let t = cfg.temperature;
    let total_cycles = mc.equilibration_cycles + mc.production_cycles;
    let cum: Vec<f64> = mc
        .probabilities
        .iter()
        .scan(0.0, |a, p| {
            *a += p;
            Some(*a)
        })
        .collect();
    let ptot = *cum.last().expect("4");
    let start = Instant::now();
    let wall0 = ck.wall_seconds;
    let mut last = Instant::now();
    status(dir, "running", "", ck.cycle, wall0);
    let mut list = NeighborList::new(model.params.r_c, 0.0);
    let mut forces = Forces::new(n);
    let mut exit = 0;
    let mut msg = String::new();
    while ck.cycle < total_cycles {
        let rng = &mut ck.rng;
        let s = &mut ck.state;
        for _ in 0..n {
            let x = uniform(rng) * ptot;
            let kind = cum.iter().position(|&c| x < c).unwrap_or(3);
            let i = ((uniform(rng) * n as f64) as usize).min(n - 1);
            if let 0..=2 = kind {
                let (a0, d0) = (s.pos_a[i], s.bond[i]);
                let (a1, d1) = match kind {
                    0 => {
                        let dx: [f64; 3] = std::array::from_fn(|_| {
                            (2.0 * uniform(rng) - 1.0) * ck.max_displacement
                        });
                        let mut a = [a0[0] + dx[0], a0[1] + dx[1], a0[2] + dx[2]];
                        for v in &mut a {
                            *v -= s.box_l * (*v / s.box_l).floor();
                            if *v >= s.box_l {
                                *v -= s.box_l;
                            }
                        }
                        (a, d0)
                    }
                    1 => {
                        let u = random_unit(rng);
                        let l = s.mech.l;
                        let w = [
                            d0[0] / l + ck.max_rotation * u[0],
                            d0[1] / l + ck.max_rotation * u[1],
                            d0[2] / l + ck.max_rotation * u[2],
                        ];
                        let nw = dot(w, w).sqrt();
                        (a0, w.map(|x| l * x / nw))
                    }
                    _ => (a0, random_unit(rng).map(|x| s.mech.l * x)),
                };
                let e0 = energy_of(s, &cells, &model, i, a0, d0);
                let e1 = energy_of(s, &cells, &model, i, a1, d1);
                ck.stats.attempted[kind] += 1;
                ck.window.attempted[kind] += 1;
                if uniform(rng) < (-(e1 - e0) / t).exp() {
                    ck.stats.accepted[kind] += 1;
                    ck.window.accepted[kind] += 1;
                    if kind == 0 {
                        let img = s.image[i];
                        let delta = s.min_image(sub(a1, a0));
                        s.move_a(i, delta);
                        let _ = img;
                        cells.moved(i, s.pos_a[i]);
                    } else {
                        s.bond[i] = d1;
                    }
                }
            } else {
                let ai = s.pos_a[i];
                let inn = inside(s, &cells, i, ai, mc.r_avb);
                let n_in = inn.len();
                let move_in = uniform(rng) < 0.5;
                let slot = if move_in { 3 } else { 4 };
                ck.stats.attempted[slot] += 1;
                ck.window.attempted[slot] += 1;
                let j = if move_in {
                    if n_in + 1 >= n {
                        continue;
                    }
                    // uniform among the monomers outside (rejection sampling)
                    loop {
                        let j = ((uniform(rng) * n as f64) as usize).min(n - 1);
                        if j != i && !inn.contains(&j) {
                            break j;
                        }
                    }
                } else {
                    if n_in == 0 {
                        continue;
                    }
                    inn[((uniform(rng) * n_in as f64) as usize).min(n_in - 1)]
                };
                // new position of j
                let anew = if move_in {
                    loop {
                        let u: [f64; 3] = std::array::from_fn(|_| 2.0 * uniform(rng) - 1.0);
                        if dot(u, u) < 1.0 {
                            break std::array::from_fn(|q| ai[q] + mc.r_avb * u[q]);
                        }
                    }
                } else {
                    loop {
                        let p: [f64; 3] = std::array::from_fn(|_| uniform(rng) * s.box_l);
                        let r = s.min_image(sub(p, ai));
                        if dot(r, r) >= mc.r_avb * mc.r_avb {
                            break p;
                        }
                    }
                };
                let mut anew_w = anew;
                for v in &mut anew_w {
                    *v -= s.box_l * (*v / s.box_l).floor();
                    if *v >= s.box_l {
                        *v -= s.box_l;
                    }
                }
                let dnew = random_unit(rng).map(|x| s.mech.l * x);
                let e0 = energy_of(s, &cells, &model, j, s.pos_a[j], s.bond[j]);
                let e1 = energy_of(s, &cells, &model, j, anew_w, dnew);
                let bias = if move_in {
                    v_in * (n - 1 - n_in) as f64 / (v_out * (n_in + 1) as f64)
                } else {
                    v_out * n_in as f64 / (v_in * (n - n_in) as f64)
                };
                if uniform(rng) < bias * (-(e1 - e0) / t).exp() {
                    ck.stats.accepted[slot] += 1;
                    ck.window.accepted[slot] += 1;
                    let delta = s.min_image(sub(anew_w, s.pos_a[j]));
                    s.move_a(j, delta);
                    s.bond[j] = dnew;
                    cells.moved(j, s.pos_a[j]);
                }
            }
        }
        ck.cycle += 1;
        let equil = ck.cycle <= mc.equilibration_cycles;
        if equil && ck.cycle.is_multiple_of(10) {
            for (k, v) in [
                (0usize, &mut ck.max_displacement),
                (1, &mut ck.max_rotation),
            ] {
                let (a, b) = (ck.window.accepted[k], ck.window.attempted[k]);
                if b > 0 {
                    let r = a as f64 / b as f64;
                    *v *= if r > 0.4 { 1.1 } else { 0.9 };
                    *v = v.clamp(1e-3, if k == 0 { s_half(&ck.state) } else { 2.0 });
                }
            }
            ck.window = MoveStats::default();
        }
        if !equil && (ck.cycle - mc.equilibration_cycles).is_multiple_of(mc.sample_every) {
            list.build(&ck.state);
            compute(&ck.state, &model, &list, &mut forces, true);
            let snap = bonds(&ck.state, &list, &mc.bond_cutoffs, mc.primary);
            let w = forces.virial_mol;
            let p = (n as f64 * t + (w[0][0] + w[1][1] + w[2][2]) / 3.0) / volume;
            ck.energy = forces.energy;
            let mut row = vec![ck.cycle as f64, forces.energy, p];
            row.extend(snap.pairs.iter().map(|&x| f64::from(x)));
            row.extend(snap.clusters.iter().map(|&x| f64::from(x)));
            row.push(f64::from(snap.multi_bonded));
            samples.push(&row).map_err(|e| e.to_string())?;
            if mc.structure_every > 0
                && (ck.cycle - mc.equilibration_cycles).is_multiple_of(mc.structure_every)
            {
                ck.structure.add(&ck.state, &list, &snap.bonded);
            }
        }
        if ck.cycle.is_multiple_of(10) {
            if let Some(r) = stop.requested() {
                msg = format!("stopped by {r}");
                exit = 2;
                break;
            }
            if cfg.checkpoint.max_wall_seconds > 0.0
                && start.elapsed().as_secs_f64() > cfg.checkpoint.max_wall_seconds
            {
                msg = "wall-time limit of the segment reached".into();
                exit = 2;
                break;
            }
            if cfg.checkpoint.every_seconds > 0.0
                && last.elapsed().as_secs_f64() > cfg.checkpoint.every_seconds
            {
                ck.wall_seconds = wall0 + start.elapsed().as_secs_f64();
                save_mc(dir, &mut ck, &mut samples)?;
                last = Instant::now();
            }
        }
    }
    ck.wall_seconds = wall0 + start.elapsed().as_secs_f64();
    save_mc(dir, &mut ck, &mut samples)?;
    if exit == 0 {
        write_json_atomic(&dir.join("state.json"), &ck.state).map_err(|e| e.to_string())?;
        status(dir, "completed", "", ck.cycle, ck.wall_seconds);
    } else {
        status(dir, "incomplete", &msg, ck.cycle, ck.wall_seconds);
    }
    Ok(exit)
}

/// `new` differs from `old` only by a production at least as long: the same
/// Markov chain continued (equilibration, step sizes, sampling and every
/// other setting unchanged), so the extended run equals a run started with
/// the longer production.
fn is_extension(old: &RunConfig, new: &RunConfig) -> bool {
    let (Some(a), Some(b)) = (old.mc.as_ref(), new.mc.as_ref()) else {
        return false;
    };
    if b.production_cycles < a.production_cycles {
        return false;
    }
    let mut same = old.clone();
    if let Some(m) = same.mc.as_mut() {
        m.production_cycles = b.production_cycles;
    }
    same == *new
}

fn s_half(s: &State) -> f64 {
    0.5 * s.box_l
}

fn save_mc(dir: &Path, ck: &mut McCheckpoint, samples: &mut Series) -> Result<(), String> {
    samples.flush().map_err(|e| e.to_string())?;
    ck.rows = samples.rows();
    let res = serde_json::json!({
        "id": ck.config.id, "model_id": ck.config.model_id, "n": ck.state.len(), "volume": ck.state.volume(),
        "box_l": ck.state.box_l, "density": ck.state.density(), "temperature": ck.config.temperature,
        "cycles": ck.cycle, "moves": ["translation", "rotation", "reorientation", "avbmc_in", "avbmc_out"],
        "attempted": ck.stats.attempted, "accepted": ck.stats.accepted,
        "max_displacement": ck.max_displacement, "max_rotation": ck.max_rotation,
        "structure": ck.structure, "wall_seconds": ck.wall_seconds,
    });
    write_json_atomic(&dir.join("mc_results.json"), &res).map_err(|e| e.to_string())?;
    write_json_atomic(&dir.join("mc_checkpoint.json"), ck).map_err(|e| e.to_string())
}
