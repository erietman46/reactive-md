//! How a run ends: a termination signal, an interrupt in the
//! equilibration and a completed run.

use super::*;

/// Start `input` in a fresh directory `name`, send `signals` (`kill
/// -<signal>` each, back to back) once `until` holds for a stdout line,
/// and wait for the end: the run and its exit code.
#[cfg(unix)]
fn run_signalled(
    name: &str,
    input: &Value,
    mut until: impl FnMut(&str) -> bool,
    signals: &[&str],
) -> (Run, Option<i32>) {
    use std::io::{BufRead, BufReader, Read};
    let dir = workdir(name);
    std::fs::write(
        dir.join("input.json"),
        serde_json::to_string_pretty(input).unwrap(),
    )
    .unwrap();
    let mut child = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::null())
        .spawn()
        .unwrap();
    let mut reader = BufReader::new(child.stdout.take().unwrap());
    let mut stdout = String::new();
    let mut line = String::new();
    while reader.read_line(&mut line).unwrap() > 0 {
        stdout.push_str(&line);
        let found = until(&line);
        line.clear();
        if found {
            break;
        }
    }
    let pid = child.id();
    let kills: Vec<String> = signals.iter().map(|s| format!("kill -{s} {pid}")).collect();
    Command::new("sh")
        .arg("-c")
        .arg(kills.join("; "))
        .status()
        .unwrap();
    reader.read_to_string(&mut stdout).unwrap();
    let code = child.wait().unwrap().code();
    (Run { dir, stdout }, code)
}

/// A stop condition of [`run_signalled`]: the block line of production
/// cycle `cycle` is printed.
#[cfg(unix)]
fn production_cycle(cycle: u64) -> impl FnMut(&str) -> bool {
    let mut production = false;
    let cycle = cycle.to_string();
    move |line| {
        production |= line.contains(" Production ");
        production && line.split_whitespace().next() == Some(cycle.as_str())
    }
}

#[cfg(unix)]
#[test]
fn a_terminated_run_closes_cleanly_and_restarts_from_its_final_state() {
    // A run far longer than the test, ended by SIGTERM (a batch
    // scheduler at its time limit) in its production, once 20
    // production cycles (two blocks) ran.
    let long = json!({ "NumberOfCycles": 100_000_000, "NumberOfEquilibrationCycles": 50,
        "Output": { "PrintFrequency": 10 } });
    let (r, code) = run_signalled(
        "sigterm",
        &input(BASE, &long),
        production_cycle(20),
        &["TERM"],
    );
    assert_eq!(code, Some(2), "{}", r.stdout);
    assert_eq!(status_line(&r, "status"), "interrupted");
    assert_eq!(status_line(&r, "message"), "signal SIGTERM");
    assert_eq!(status_line(&r, "equilibration_cycles"), "50 of 50");
    let production: u64 = status_line(&r, "production_cycles")
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert!((20..100_000_000).contains(&production));
    // output.h5 carries the same status; the tables of the completed
    // cycles are complete and the energy is exact.
    let attrs = r.h5().root().attrs().unwrap();
    assert_eq!(attr_string(&attrs, "status"), "interrupted");
    assert_eq!(attr_string(&attrs, "status_message"), "signal SIGTERM");
    assert_eq!(attr_u64(&attrs, "equilibration_cycles_completed"), 50);
    assert_eq!(attr_u64(&attrs, "production_cycles_completed"), production);
    // An interrupt stops between cycles: the final state is the last one.
    assert_eq!(attr_u64(&attrs, "final_state_cycle"), 50 + production);
    assert_eq!(
        r.csv("samples.production.csv").1.len() as u64,
        production + 1,
        "a row per completed cycle and cycle 0"
    );
    // The completed production cycles in blocks: a mean and a finite
    // standard error.
    let (header, rows) = r.csv("averages.production.csv");
    assert_eq!(
        header[..3],
        ["statistic", "box", "potential_energy_per_particle_K"]
    );
    assert_eq!(rows.len(), 2);
    assert!(rows[1][2].is_finite() && rows[1][2] > 0.0, "{rows:?}");
    assert!(r.report_row("potential_energy_diff_percent")[0] < 1e-6);

    // The final state is a restart point: the next run starts from it
    // and completes.
    let dir = workdir("sigterm_restart");
    std::fs::copy(r.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let again = run_in(dir, &input(BASE, &json!({ "RestartFile": "old.h5" })));
    assert_eq!(status_line(&again, "status"), "completed");
    let x = |run: &Run, state: &str| {
        run.h5()
            .dataset(&format!("{state}/box1/x_A"))
            .unwrap()
            .read_f64()
            .unwrap()
    };
    assert_eq!(x(&again, "initial_state"), x(&r, "final_state"));
    assert_eq!(
        attr_string(&again.h5().root().attrs().unwrap(), "status"),
        "completed"
    );
}

#[cfg(unix)]
#[test]
fn an_interrupt_in_the_equilibration_writes_no_production_tables() {
    // SIGUSR1 (a scheduler's early warning) as soon as the run started
    // (the handlers are in place before the Input section).
    let long = json!({ "NumberOfCycles": 100_000_000, "NumberOfEquilibrationCycles": 50_000_000 });
    let (r, code) = run_signalled(
        "sigusr1",
        &input(BASE, &long),
        |l| l.contains(" Input "),
        &["USR1"],
    );
    assert_eq!(code, Some(2), "{}", r.stdout);
    assert_eq!(status_line(&r, "message"), "signal SIGUSR1");
    assert!(status_line(&r, "production_cycles").starts_with("0 of"));
    assert!(!r.dir.join("averages.production.csv").exists());
    let h5 = r.h5();
    let attrs = h5.root().attrs().unwrap();
    assert_eq!(attr_u64(&attrs, "production_cycles_completed"), 0);
    assert_eq!(
        h5.dataset("final_state/box1/x_A")
            .unwrap()
            .read_f64()
            .unwrap()
            .len(),
        108
    );
}

#[cfg(unix)]
#[test]
fn a_hangup_closes_the_run_like_a_termination() {
    // SIGHUP (the terminal or the ssh session closed) once the run started:
    // the run closes with its final state instead of dying at once.
    let long = json!({ "NumberOfCycles": 100_000_000, "NumberOfEquilibrationCycles": 50_000_000 });
    let (r, code) = run_signalled(
        "sighup",
        &input(BASE, &long),
        |l| l.contains(" Input "),
        &["HUP"],
    );
    assert_eq!(code, Some(2), "{}", r.stdout);
    assert_eq!(status_line(&r, "message"), "signal SIGHUP");
    let attrs = r.h5().root().attrs().unwrap();
    assert_eq!(attr_string(&attrs, "status"), "interrupted");
    assert!(r.h5().dataset("final_state/box1/x_A").is_ok());
}

#[cfg(unix)]
#[test]
fn a_closed_stdout_still_leaves_the_final_state() {
    // The reader of stdout goes away in the production (a closed
    // terminal, `mc input.json | head`): the next print fails the cycle,
    // and the run still writes its final state before its reports fail.
    use std::io::{BufRead, BufReader};
    let dir = workdir("closed_stdout");
    let long = json!({ "NumberOfCycles": 100_000_000, "NumberOfEquilibrationCycles": 20,
        "Output": { "PrintFrequency": 10 } });
    std::fs::write(
        dir.join("input.json"),
        serde_json::to_string_pretty(&input(BASE, &long)).unwrap(),
    )
    .unwrap();
    let mut child = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::null())
        .spawn()
        .unwrap();
    let mut reader = BufReader::new(child.stdout.take().unwrap());
    let mut until = production_cycle(20);
    let mut line = String::new();
    while reader.read_line(&mut line).unwrap() > 0 && !until(&line) {
        line.clear();
    }
    drop(reader);
    child.wait().unwrap();
    let h5 = hdf5_pure::File::open(dir.join("output.h5")).unwrap();
    let attrs = h5.root().attrs().unwrap();
    assert_eq!(attr_string(&attrs, "status"), "failed");
    assert!(h5.dataset("final_state/box1/x_A").is_ok());
}

#[cfg(unix)]
#[test]
fn a_second_signal_exits_at_once_and_output_h5_names_its_input() {
    // Two signals back to back: the second exits at once with 128 plus
    // its number, without closing output.h5. The file already holds the
    // input record and the status written at its creation.
    let long = json!({ "NumberOfCycles": 100_000_000, "NumberOfEquilibrationCycles": 50 });
    let (r, code) = run_signalled(
        "second_signal",
        &input(BASE, &long),
        |l| l.contains(" Production "),
        &["TERM", "INT"],
    );
    assert!(matches!(code, Some(130 | 143)), "exit code {code:?}");
    let h5 = r.h5();
    assert_eq!(
        attr_string(&h5.root().attrs().unwrap(), "status"),
        "running"
    );
    assert_eq!(r.recorded_input()["RandomSeed"], 42);
}

#[test]
fn a_completed_run_says_so() {
    let r = run("completed", &input(BASE, &json!({})));
    assert_eq!(status_line(&r, "status"), "completed");
    assert_eq!(status_line(&r, "production_cycles"), "100 of 100");
    let attrs = r.h5().root().attrs().unwrap();
    assert_eq!(attr_string(&attrs, "status"), "completed");
    assert_eq!(attr_string(&attrs, "status_message"), "");
    assert_eq!(attr_u64(&attrs, "equilibration_cycles_completed"), 20);
}
