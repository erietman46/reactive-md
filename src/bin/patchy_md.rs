//! `patchy_md`: the reduced-unit RATTLE MD and Monte Carlo of the
//! single-bond patchy LJ monomers (`mc::rattle`).
//!
//! ```text
//! patchy_md md CONFIG.json [--out DIR]          MD (continues from DIR/checkpoint.json if present)
//! patchy_md mc CONFIG.json [--out DIR]          Monte Carlo (continues from DIR/mc_checkpoint.json)
//! patchy_md timestep SCAN.json [--out FILE]     the time-step validation scan
//! patchy_md pair PAIRS.json                     energies and site forces of given pairs (tests)
//! patchy_md bench CONFIG.json [--steps N]       seconds per MD step of the configuration
//! ```
//!
//! Exit codes: 0 completed, 2 stopped cleanly before the end (restartable:
//! run the same command again), 3 the run failed, 1 usage or input errors.

use std::path::PathBuf;
use std::process::ExitCode;

use mc::rattle::config::RunConfig;
use mc::rattle::output::{read_json, write_json_atomic};
use mc::rattle::potential::{Model, ModelParams};
use mc::rattle::timestep::{ScanConfig, scan};
use mc::simulation::status::Stop;

fn usage() -> ExitCode {
    eprintln!(
        "usage: patchy_md md|mc CONFIG.json [--out DIR] | timestep SCAN.json [--out FILE] | pair PAIRS.json | bench CONFIG.json [--steps N]"
    );
    ExitCode::from(1)
}

fn flag(args: &[String], name: &str) -> Option<String> {
    args.iter()
        .position(|a| a == name)
        .and_then(|k| args.get(k + 1).cloned())
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        return usage();
    }
    let cmd = args[1].as_str();
    let file = PathBuf::from(&args[2]);
    let result: Result<i32, String> = match cmd {
        "md" | "mc" => (|| {
            let cfg: RunConfig =
                read_json(&file).map_err(|e| format!("{}: {e}", file.display()))?;
            let dir = mc::rattle::run::run_dir(&file, flag(&args, "--out").map(PathBuf::from));
            let stop = Stop::on_signals().map_err(|e| e.to_string())?;
            if cmd == "md" {
                mc::rattle::run::run_md(&cfg, &dir, &stop)
            } else {
                mc::rattle::mc::run_mc(&cfg, &dir, &stop)
            }
        })(),
        "timestep" => (|| {
            let cfg: ScanConfig =
                read_json(&file).map_err(|e| format!("{}: {e}", file.display()))?;
            let base = file
                .parent()
                .map_or_else(|| PathBuf::from("."), PathBuf::from);
            let out = flag(&args, "--out")
                .map_or_else(|| base.join("timestep_results.json"), PathBuf::from);
            // finished sub-runs, so that a scan killed at the time limit resumes
            let partial = out.with_extension("partial.jsonl");
            let runs = scan(&cfg, &base, Some(&partial))?;
            let v = serde_json::json!({"config": cfg, "runs": runs});
            write_json_atomic(&out, &v).map_err(|e| e.to_string())?;
            let _ = std::fs::remove_file(&partial);
            Ok(0)
        })(),
        "pair" => (|| {
            #[derive(serde::Deserialize)]
            struct Pairs {
                params: ModelParams,
                configs: Vec<[[f64; 3]; 4]>,
            }
            let p: Pairs = read_json(&file).map_err(|e| e.to_string())?;
            let model = Model::new(p.params)?;
            let out: Vec<serde_json::Value> = p
                .configs
                .iter()
                .map(|c| {
                    let r = [c[2][0] - c[0][0], c[2][1] - c[0][1], c[2][2] - c[0][2]];
                    let d1 = [c[1][0] - c[0][0], c[1][1] - c[0][1], c[1][2] - c[0][2]];
                    let d2 = [c[3][0] - c[2][0], c[3][1] - c[2][1], c[3][2] - c[2][2]];
                    let f = model.pair(r, d1, d2);
                    serde_json::json!({"u": f.u, "f": [f.f1a, f.f1b, f.f2a, f.f2b]})
                })
                .collect();
            println!(
                "{}",
                serde_json::to_string(&out).map_err(|e| e.to_string())?
            );
            Ok(0)
        })(),
        "bench" => (|| {
            let mut cfg: RunConfig =
                read_json(&file).map_err(|e| format!("{}: {e}", file.display()))?;
            let steps: u64 = flag(&args, "--steps")
                .and_then(|s| s.parse().ok())
                .unwrap_or(20_000);
            mc::rattle::run::bench(&mut cfg, steps)
        })(),
        _ => return usage(),
    };
    match result {
        Ok(code) => ExitCode::from(u8::try_from(code).unwrap_or(3)),
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(1)
        }
    }
}
