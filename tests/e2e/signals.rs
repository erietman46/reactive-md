//! How a run ends: a termination signal, an interrupt in the
//! equilibration and a completed run.

use super::*;

/// Start `input` in a fresh directory `name`, send `signal` (`kill
/// -<signal>`) once a stdout line contains `until`, and wait for the end:
/// the run and its exit code.
#[cfg(unix)]
fn run_signalled(name: &str, input: &Value, until: &str, signal: &str) -> (Run, Option<i32>) {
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
        let found = line.contains(until);
        line.clear();
        if found {
            break;
        }
    }
    Command::new("kill")
        .arg(format!("-{signal}"))
        .arg(child.id().to_string())
        .status()
        .unwrap();
    reader.read_to_string(&mut stdout).unwrap();
    let code = child.wait().unwrap().code();
    (Run { dir, stdout }, code)
}

#[cfg(unix)]
#[test]
fn a_terminated_run_closes_cleanly_and_restarts_from_its_final_state() {
    // A run far longer than the test, ended by SIGTERM (a batch
    // scheduler at its time limit) in its production.
    let long = json!({ "NumberOfCycles": 100_000_000, "NumberOfEquilibrationCycles": 50 });
    let (r, code) = run_signalled("sigterm", &input(BASE, &long), " Production ", "TERM");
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
    assert!((1..100_000_000).contains(&production));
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
    assert_eq!(header[..3], ["statistic", "box", "energy_K"]);
    assert_eq!(rows.len(), 2);
    assert!(rows[1][2].is_finite() && rows[1][2] > 0.0, "{rows:?}");
    assert!(r.report_row("energy_diff_percent")[0] < 1e-6);

    // The final state is a restart point: the next run starts from it
    // and completes.
    let dir = workdir("sigterm_restart");
    std::fs::copy(r.dir.join("output.h5"), dir.join("old.h5")).unwrap();
    let again = run_in(
        dir,
        &input(
            BASE,
            &json!({ "InitializeFromScratch": false, "RestartFile": "old.h5" }),
        ),
    );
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
    let (r, code) = run_signalled("sigusr1", &input(BASE, &long), " Input ", "USR1");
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
