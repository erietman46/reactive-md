//! End-to-end tests: run the `mc` binary on small inputs for each ensemble
//! (NVT, NpT, muVT, Gibbs) and check that it completes and produces the
//! expected output files.

use std::process::Command;

fn run_case(name: &str, input: &str, expected_files: &[&str]) {
    let dir = std::env::temp_dir().join(format!("mc_e2e_{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("Input"), input).unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .output()
        .unwrap();

    assert!(
        out.status.success(),
        "{name} failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );

    for f in expected_files {
        let path = dir.join(f);
        assert!(path.exists(), "{name}: missing output file {f}");
        assert!(path.metadata().unwrap().len() > 0, "{name}: {f} is empty");
    }

    // Coordnew must be readable back: box lengths, particle count and one
    // coordinate line per particle.
    let coordnew = std::fs::read_to_string(dir.join("Coordnew")).unwrap();
    let mut lines = coordnew.lines();
    let boxes: Vec<f64> = lines.next().unwrap().split_whitespace().map(|t| t.parse().unwrap()).collect();
    assert_eq!(boxes.len(), 2);
    assert!(boxes[0] > 0.0 && boxes[1] > 0.0);
    let npart: usize = lines.next().unwrap().trim().parse().unwrap();
    let ncoords = lines.count();
    assert_eq!(ncoords, npart, "{name}: Coordnew particle count mismatch");

    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("The Simulation Is Running....."));
    // The final energy check reports the difference between the incremental
    // and the recomputed energy; with a correct port they are small.
    let diffs: Vec<f64> = stdout
        .lines()
        .filter(|l| l.starts_with("Diff"))
        .filter_map(|l| l.split(':').nth(1))
        .filter_map(|t| t.trim().parse().ok())
        .collect();
    assert!(!diffs.is_empty(), "{name}: no Diff lines in output");
    for d in diffs {
        assert!(d < 1e-6, "{name}: energy drift {d}");
    }
    println!("{name}: ok");
}

#[test]
fn nvt_ensemble() {
    run_case(
        "nvt",
        "Ncycle   Ninit   Npart   Linit   Temp   Iensemble\n\
         100     10      8      .true.   0.7    1\n\
         Pdisp    Pswap   Pvol\n\
         1        1       0.03\n\
         Deltax   Deltav  Press/Fuga\n\
         0.5      40       0\n\
         Box(1)   Box(2)\n\
         8        8\n",
        &["Traject.xyz", "Results", "Coordnew", "Radial"],
    );
}

#[test]
fn npt_ensemble() {
    run_case(
        "npt",
        "Ncycle   Ninit   Npart   Linit   Temp   Iensemble\n\
         100     10      32     .true.   0.7    2\n\
         Pdisp    Pswap   Pvol\n\
         1        1       0.1\n\
         Deltax   Deltav  Press/Fuga\n\
         0.5      5       0.05\n\
         Box(1)   Box(2)\n\
         8        8\n",
        &["Traject.xyz", "Results", "Coordnew", "Rho"],
    );
}

#[test]
fn muvt_ensemble() {
    run_case(
        "muvt",
        "Ncycle   Ninit   Npart   Linit   Temp   Iensemble\n\
         100     10      0      .true.   0.7    3\n\
         Pdisp    Pswap   Pvol\n\
         1        1       0.03\n\
         Deltax   Deltav  Press/Fuga\n\
         0.5      40       0.1\n\
         Box(1)   Box(2)\n\
         8        8\n",
        &["Traject.xyz", "Results", "Coordnew"],
    );
}

#[test]
fn gibbs_ensemble() {
    run_case(
        "gibbs",
        "Ncycle   Ninit   Npart   Linit   Temp   Iensemble\n\
         100     10      64     .true.   0.7    4\n\
         Pdisp    Pswap   Pvol\n\
         1        1       0.1\n\
         Deltax   Deltav  Press/Fuga\n\
         0.5      10       0\n\
         Box(1)   Box(2)\n\
         8        8\n",
        &["Traject.xyz", "Results", "Coordnew", "Rho"],
    );
}

#[test]
fn restart_from_coordold() {
    // Run a short NVT simulation, then restart from its Coordnew.
    let dir = std::env::temp_dir().join("mc_e2e_restart");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let input_linit = "Ncycle   Ninit   Npart   Linit   Temp   Iensemble\n\
                       100     10      8      .true.   0.7    1\n\
                       Pdisp    Pswap   Pvol\n\
                       1        1       0.03\n\
                       Deltax   Deltav  Press/Fuga\n\
                       0.5      40       0\n\
                       Box(1)   Box(2)\n\
                       8        8\n";
    std::fs::write(dir.join("Input"), input_linit).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(out.status.success(), "first run failed");

    std::fs::copy(dir.join("Coordnew"), dir.join("Coordold")).unwrap();
    let input_restart = input_linit.replace(".true.", ".false.");
    std::fs::write(dir.join("Input"), input_restart).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mc"))
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "restart failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("Read Coordinates From Disk"));
    assert!(stdout.contains("Npbox 1              : 8"));
}
