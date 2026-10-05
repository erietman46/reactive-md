//! Port of `FORTRAN/Source/mc.f` (Program Mc): Monte Carlo in the NpT, NVT,
//! muVT, and Gibbs ensembles.
//!
//! Input is a JSON file (RASPA3 style, see `src/input.rs`): `input.json` in
//! the working directory, or a path given as command line argument. The
//! coordinate files are read and written through molio in the extended XYZ
//! or the PDB format, chosen per phase from the file names in the input
//! (`RestartFile`, `TrajectoryFile`, `FinalCoordinateFile`; their
//! extensions select the format): the restart file `coordold.xyz` (or
//! `coordold_1.xyz`/`coordold_2.xyz` in the Gibbs ensemble), the movie
//! trajectory `traject.xyz`/`traject.pdb`, and the final state
//! `coordnew.xyz` (per box like the restart file). The numeric output
//! tables `results`, `rho` and `radial` are written to the working
//! directory as `results.csv`/`rho.csv`/`radial.csv` (one named column per
//! quantity, units in the names) and/or as groups of `output.h5`, as the
//! input's `OutputFormat` selects (default both).
//!
//! Units are the RASPA3 unit system (see `src/units.rs`): lengths in
//! Angstrom, temperature in Kelvin, pressure in Pascal, energies in
//! Kelvin.
//!
//! One deliberate difference with `mc.f`: the observables are sampled
//! once per cycle of `Max(20, Npart)` trial moves (the RASPA
//! convention), where `mc.f` samples after every single trial move.

use mc::sample::Sampler;
use mc::sample_radial::RadialSampler;
use mc::system::Ensemble;
use mc::table::Table;
use mc::units;
use std::fs::File;
use std::io::{BufWriter, Write};

use mc::coords;
use mc::input::{EnsembleKind, Settings, SimulationInput};

/// Load and validate the JSON input file. Without a command line argument
/// the file `input.json` in the working directory is read.
fn load_input() -> Settings {
    let path = std::env::args().nth(1).unwrap_or_else(|| "input.json".to_string());
    let text = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}"));
    let input: SimulationInput = serde_json::from_str(&text)
        .unwrap_or_else(|e| panic!("Error Reading {path} !!! {e}"));
    input
        .into_settings()
        .unwrap_or_else(|e| panic!("{e}"))
}

/// Seed the MT19937 from the wall clock, like `Call System_Clock(T1)` in
/// randomnumber.f / ran_uniform.f.
fn time_seed() -> u32 {
    let d = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default();
    (d.as_secs() as u32) ^ d.subsec_nanos()
}

/// The relative difference `|sim - exact| / |exact|` in percent: 0 when
/// both agree exactly (also for an empty box, where both are 0).
fn diff_percent(sim: f64, exact: f64) -> f64 {
    let diff = (sim - exact).abs();
    if diff == 0.0 { 0.0 } else { 100.0 * diff / exact.abs() }
}

/// With the `profiling` feature the driver runs under the pprof sampling
/// profiler (`cargo run --features profiling`) and writes a flamegraph of
/// the compute time to `flamegraph.svg` when the run ends.
#[cfg(feature = "profiling")]
fn main() {
    let guard = pprof::ProfilerGuard::new(997).expect("cannot start the profiler !!!");

    run(load_input());

    if let Ok(report) = guard.report().build() {
        let mut file = File::create("flamegraph.svg").expect("cannot create flamegraph.svg !!!");
        report
            .flamegraph(&mut file)
            .expect("cannot write the flamegraph !!!");
        println!("Flamegraph            : flamegraph.svg");
    } else {
        panic!("the profiler produced no report !!!");
    }
}

#[cfg(not(feature = "profiling"))]
fn main() {
    run(load_input());
}

/// The Program Mc driver: everything after the input file is read.
fn run(input: Settings) {
    let mut pdisp = input.pdisp;
    let mut pswap = input.pswap;
    let mut pvol = input.pvol;
    let mut press = input.press;
    // The pressure of the moves in the internal unit Kelvin/Angstrom^3,
    // so that P * V is an energy in Kelvin.
    let mut press_internal = units::pressure_pa_to_kelvin_per_a3(press);
    // muVT disabled: the muVT fugacities (only the muVT moves used them).
    // // The fugacity of each component (muVT) in the internal unit
    // // Kelvin/Angstrom^3.
    // let fugacities_internal: Vec<f64> = input
    //     .fugacities
    //     .iter()
    //     .map(|&f| units::pressure_pa_to_kelvin_per_a3(f))
    //     .collect();

    // One simulation box (system) per entry of `box_lengths`: 2 for the
    // Gibbs ensemble, 1 for the others.
    let box_lengths: Vec<f64>;

    match input.ensemble {
        EnsembleKind::Nvt => {
            pswap = 0.0;
            pvol = 0.0;
            box_lengths = vec![input.box1];
            println!();
            println!("Nvt Ensemble");
            println!();
        }
        EnsembleKind::Npt => {
            pswap = 0.0;
            if press <= 0.0 {
                press = 0.0;
                press_internal = 0.0;
            }
            box_lengths = vec![input.box1];
            println!();
            println!("Npt Ensemble");
            println!();
            println!("Pressure             : {press} Pa");
            println!();
        }
        // muVT disabled: the grand-canonical ensemble (the MuVT input value is rejected, see src/input.rs).
        // EnsembleKind::Muvt => {
        //     pvol = 0.0;
        //     let beta = 1.0 / input.temp;
        //     if input.components.len() == 1 {
        //         if press < 1.0e-100 {
        //             panic!("Fugacity Too Low In Muvt Ensemble !!!");
        //         }
        //         box_lengths = vec![input.box1];
        //         println!();
        //         println!("Muvt Ensemble");
        //         println!();
        //         println!("Mu                   : {} K", (beta * press_internal).ln() / beta);
        //         println!("Fugacity             : {press} Pa");
        //     } else {
        //         box_lengths = vec![input.box1];
        //         println!();
        //         println!("Muvt Ensemble ({} components)", input.components.len());
        //         println!();
        //         for (s, comp) in input.components.iter().enumerate() {
        //             println!(
        //                 "Mu [{:<15}] : {} K",
        //                 comp.name,
        //                 (beta * fugacities_internal[s]).ln() / beta
        //             );
        //             println!("Fugacity [{:<12}] : {} Pa", comp.name, input.fugacities[s]);
        //         }
        //     }
        // }
        EnsembleKind::Gibbs => {
            box_lengths = vec![input.box1, input.box2];
            println!();
            println!("Gibbs Ensemble");
            println!();
        }
    }

    let nbox = box_lengths.len();

    let dummy = pdisp + pswap + pvol;
    pdisp /= dummy;
    pswap /= dummy;
    pvol /= dummy;

    println!("Ncycle               : {}", input.ncycle);
    println!("Ninit                : {}", input.ninit);
    println!("Linit                : {}", input.initialize_from_scratch);
    println!("Temp                 : {} K", input.temp);
    println!("Iens                 : {}", input.ensemble.name());
    for comp in &input.components {
        println!("Component            : {}", comp.name);
    }
    println!("Deltax               : {} A", input.deltax);
    println!("Deltav               : {} A^3", input.deltav);
    println!("Pdisp                : {pdisp}");
    println!("Pswap                : {pswap}");
    println!("Pvol                 : {pvol}");
    println!(
        "Restart File         : {} ({})",
        input.restart.path,
        input.restart.format.name()
    );
    println!(
        "Trajectory File      : {} ({})",
        input.trajectory.path,
        input.trajectory.format.name()
    );
    println!(
        "Output Format        : {}",
        input.output_format.name()
    );
    println!(
        "Final Coord. File    : {} ({})",
        input.final_coordinates.path,
        input.final_coordinates.format.name()
    );
    if input.final_coordinates.format == mc::coords::FileFormat::Pdb {
        println!(
            "Warning !!! The final coordinates are written as PDB: coordinates are truncated to three decimals, so restarting from {} loses precision !!! Use a .xyz file for exact restarts",
            input.final_coordinates.path
        );
    }

    // The swap probability is cumulative with the volume probability.
    pswap += pvol;

    // The RNG seed: from the input when given (reproducible runs),
    // otherwise from the wall clock, like `Call System_Clock(T1)` in
    // randomnumber.f / ran_uniform.f.
    let seed = input.random_seed.unwrap_or_else(time_seed);

    let mut ens = Ensemble::new(&box_lengths, input.temp, seed, &input.components);

    // The Verlet-list skin policy of the probes that do not displace
    // themselves (swap insertions/removals, the Widom insertions) is
    // derived from the maximum displacement of the trial moves.
    ens.max_displacement = input.deltax;

    // Like ran_uniform.f: print ten random numbers when the RNG starts.
    println!();
    for _ in 0..10 {
        println!("{}", ens.random());
    }
    println!();

    // The largest cut-off of the components (all boxes must exceed twice
    // this radius).
    let max_cutoff = input
        .components
        .iter()
        .map(|c| c.force_field.cutoff())
        .fold(0.0, f64::max);

    if input.initialize_from_scratch {
        println!();
        println!("Generate Initial Coordinates");
        println!();

        // The box must be at least twice the cut-off radius.
        if input.box1.min(input.box2) < 2.0 * max_cutoff {
            panic!("Boxes Too Small !!!");
        }

        ens.init(&input.nparts);
    } else {
        println!();
        println!("Read Coordinates From Disk");
        println!();

        // One coordinate file per box: coordold.xyz for a single box,
        // coordold_1.xyz / coordold_2.xyz for the Gibbs ensemble (the
        // extension follows the RestartFile given in the input). The atom
        // names in the file select the species of each particle.
        for b in 0..nbox {
            let path = coords::coord_file(&input.restart.path, b, nbox);
            let (box_len, names, positions) =
                coords::read_box_named(&path, input.restart.format)
                    .unwrap_or_else(|e| panic!("{e}"));
            ens.systems[b].box_.set_length(box_len);
            for (name, &pos) in names.iter().zip(positions.iter()) {
                let species = ens
                    .components
                    .iter()
                    .position(|c| &c.name == name)
                    .unwrap_or_else(|| {
                        panic!("Error Name !!! Atom '{name}' in {path} matches no component")
                    });
                let particle = ens.components[species].make_particle(pos, species);
                ens.systems[b].add_particle(particle);
            }
        }

        let min_len = ens
            .systems
            .iter()
            .map(|sys| sys.box_.length())
            .fold(f64::INFINITY, f64::min);
        // The box must be at least twice the cut-off radius.
        if min_len < 2.0 * max_cutoff {
            panic!("Boxes Too Small !!!");
        }
    }

    println!("Box 1                : {} A", ens.systems[0].box_.length());
    if nbox == 2 {
        println!("Box 2                : {} A", ens.systems[1].box_.length());
    }
    println!("Npart                : {}", ens.npart());
    println!("Npbox 1              : {}", ens.systems[0].npart());
    if nbox == 2 {
        println!("Npbox 2              : {}", ens.systems[1].npart());
    }
    println!("<Rho1>               : {} A^-3", ens.systems[0].density());
    if nbox == 2 {
        println!("<Rho2>               : {} A^-3", ens.systems[1].density());
    }

    if input.deltax > 0.25 * input.box1.min(input.box2) {
        panic!("Deltax Too Large !!!");
    }

    for sys in &mut ens.systems {
        let (v, e) = sys.etot();
        sys.vtotal = v;
        sys.etotal = e;
    }

    println!();
    println!("Initial Energy Box 1 : {} K", ens.systems[0].etotal);
    if nbox == 2 {
        println!("Initial Energy Box 2 : {} K", ens.systems[1].etotal);
    }
    println!("Initial Virial Box 1 : {} K", ens.systems[0].vtotal);
    if nbox == 2 {
        println!("Initial Virial Box 2 : {} K", ens.systems[1].vtotal);
    }
    println!();

    // Start of the simulation.
    println!();
    println!();
    println!("The Simulation Is Running.....");
    println!();
    println!();

    let mut radial = RadialSampler::new();
    let mut sampler = Sampler::new(input.components.len());
    if input.ensemble == EnsembleKind::Nvt {
        radial.reset(&ens);
    }
    sampler.reset();

    let mut traject = coords::TrajectoryFile::create(&input.trajectory.path, input.trajectory.format)
        .unwrap_or_else(|e| panic!("{e}"));
    // results.csv only with a CSV OutputFormat.
    let mut results = input
        .output_format
        .csv()
        .then(|| BufWriter::new(File::create("results.csv").unwrap()));

    let mut avd = [0.0; 2]; // displacement (accepted, attempted)
    let mut avs = [0.0; 2]; // swap
    let mut avv = [0.0; 2]; // volume

    // The per-cycle table: one named column (with its unit) per quantity
    // and box. results.csv is streamed row by row (watchable during a
    // run); the table also keeps the rows for the HDF5 output.
    let names: Vec<String> = if nbox == 2 {
        [
            "rho_box1[A^-3]", "rho_box2[A^-3]",
            "energy_per_particle_box1[K]", "energy_per_particle_box2[K]",
            "pressure_box1[Pa]", "pressure_box2[Pa]",
        ]
        .iter()
        .map(|n| n.to_string())
        .collect()
    } else {
        ["rho[A^-3]", "energy_per_particle[K]", "pressure[Pa]"]
            .iter()
            .map(|n| n.to_string())
            .collect()
    };
    let mut results_table = Table::new(&[&["cycle".to_string()], names.as_slice()].concat());
    if let Some(f) = results.as_mut() {
        writeln!(f, "{}", results_table.csv_header()).unwrap();
    }

    for icycle in 1..=input.ncycle {
        let nmove = 20.max(ens.npart());

        for _ in 0..nmove {
            // Select trial move at random.
            let rm = ens.random();

            if rm < pvol && matches!(input.ensemble, EnsembleKind::Npt | EnsembleKind::Gibbs) {
                // Volume change.
                if input.ensemble == EnsembleKind::Npt {
                    ens.volume_npt(&mut avv, input.deltav, press_internal);
                } else {
                    ens.volume_gibbs(&mut avv, input.deltav);
                }
            } else if rm < pswap && input.ensemble == EnsembleKind::Gibbs {
                // Particle swap (Gibbs).
                ens.swap_gibbs(&mut avs);
                // muVT disabled: the original branch, with the grand-canonical
                // insertion/removal moves:
                // } else if rm < pswap && matches!(input.ensemble, EnsembleKind::Muvt | EnsembleKind::Gibbs) {
                // // Particle swap.
                // if input.ensemble == EnsembleKind::Gibbs {
                //     ens.swap_gibbs(&mut avs);
                // } else if ens.random() < 0.5 {
                //     ens.swap_add(&mut avs, &fugacities_internal);
                // } else {
                //     ens.swap_rem(&mut avs, &fugacities_internal);
                // }
            } else {
                // Particle displacement.
                ens.move_particle(&mut avd, input.deltax);
            }
        }

        // Sample the observables once per cycle - the natural ratio
        // between cycling and sampling, as in RASPA. (mc.f calls
        // Sample(2) after every trial move; that over-counts rejected
        // configurations. Sampling draws no random numbers, so the
        // sampled configurations themselves are unchanged.) With
        // SampleFrequency N, only every N-th cycle is sampled - a
        // statistics-vs-time trade-off (consecutive configurations are
        // correlated anyway).
        if icycle > input.ninit && (icycle - input.ninit) % input.sample_frequency == 0 {
            sampler.sample(&ens, input.ensemble.id());

            if input.ensemble == EnsembleKind::Nvt {
                radial.sample(&ens);
            }
            sampler.sample_mu(&mut ens, input.ensemble.id());
        }

        // Write instantaneous values: density, energy per particle and
        // pressure of every box.
        let mut row = vec![icycle as f64];
        row.extend(ens.systems.iter().map(|s| s.density()));
        row.extend(ens.systems.iter().map(|s| s.etotal / 0.5f64.max(s.npart() as f64)));
        row.extend(ens.systems.iter().map(|s| {
            units::kelvin_per_a3_to_pressure_pa(
                s.npart() as f64 / (ens.beta * s.box_.volume())
                    + s.vtotal / (3.0 * s.box_.volume()),
            )
        }));
        if let Some(f) = results.as_mut() {
            writeln!(f, "{}", Table::csv_row(&row)).unwrap();
        }
        results_table.push_row(&row);

        // Trajectory frame every Ncycle/100 cycles. Like the FORTRAN movie
        // file the coordinates are scaled by 4 and the particles of box 2
        // are shifted along x, so both Gibbs boxes are visible side by side.
        if icycle % (input.ncycle / 100) == 0 {
            let mut positions: Vec<[f64; 3]> = Vec::new();
            let mut names: Vec<String> = Vec::new();
            for sys in &ens.systems {
                let dummy = if sys.id == 1 {
                    4.0 * (ens.systems[0].box_.length() + 2.0)
                } else {
                    0.0
                };
                for p in &sys.particles {
                    positions.push([
                        4.0 * p.position[0] + dummy,
                        4.0 * p.position[1],
                        4.0 * p.position[2],
                    ]);
                    names.push(p.name.clone());
                }
            }
            let lengths = if nbox == 2 {
                let b0 = ens.systems[0].box_.length();
                let b1 = ens.systems[1].box_.length();
                let max = b0.max(b1);
                [4.0 * (b0 + 2.0 + b1), 4.0 * max, 4.0 * max]
            } else {
                [4.0 * ens.systems[0].box_.length(); 3]
            };
            traject
                .write_frame(lengths, &positions, &names)
                .unwrap_or_else(|e| panic!("{e}"));
        }
    }

    if let Some(f) = results.as_mut() {
        f.flush().unwrap();
    }
    drop(traject);
    drop(results);

    sampler.write(&ens, input.ensemble.id(), &mut std::io::stdout());

    // The end-of-run tables: g(r) (NVT) and the density histogram (NpT
    // and Gibbs) as CSV, and - for an HDF5 OutputFormat - all tables
    // with the per-cycle results in output.h5, one group per table.
    let mut tables = vec![("results", results_table)];
    if input.ensemble == EnsembleKind::Nvt {
        tables.push(("radial", radial.table(&ens)));
    }
    if matches!(input.ensemble, EnsembleKind::Npt | EnsembleKind::Gibbs) {
        tables.push(("rho", sampler.rho_table(&ens)));
    }
    if input.output_format.csv() {
        // results.csv was streamed during the run.
        for (name, table) in &tables[1..] {
            let mut f = BufWriter::new(File::create(format!("{name}.csv")).unwrap());
            table.write_csv(&mut f).unwrap();
        }
    }
    if input.output_format.hdf5() {
        let mut h5 = hdf5_pure::FileBuilder::new();
        for (name, table) in &tables {
            table.add_to_hdf5(&mut h5, name);
        }
        h5.write("output.h5")
            .unwrap_or_else(|e| panic!("Error Writing output.h5 !!! {e}"));
    }

    println!("Frac. Acc. Displ.    : {}", avd[0] / 0.5f64.max(avd[1]));
    println!("Frac. Acc. Swap      : {}", avs[0] / 0.5f64.max(avs[1]));
    println!("Frac. Acc. Volume    : {}", avv[0] / 0.5f64.max(avv[1]));

    // Write final coordinates: one file per box, in the format of the
    // FinalCoordinateFile given in the input.
    for sys in &ens.systems {
        let positions: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.position).collect();
        let names: Vec<String> = sys.particles.iter().map(|p| p.name.clone()).collect();
        let path = coords::coord_file(&input.final_coordinates.path, sys.id, nbox);
        coords::write_box_named(
            &path,
            input.final_coordinates.format,
            &names,
            sys.box_.length(),
            &positions,
        )
        .unwrap_or_else(|e| panic!("{e}"));
    }

    // Check energy calculation.
    for sys in &ens.systems {
        let (v, e) = sys.etot();

        println!();
        println!("Box                  : {}", sys.id + 1);
        println!("Particles            : {}", sys.npart());
        println!("Box                  : {} A", sys.box_.length());
        println!("Volume               : {} A^3", sys.box_.volume());
        println!("Rho                  : {} A^-3", sys.density());
        println!("Energy               : {e:.6e} K");
        println!("Energy Sim.          : {:.6e} K", sys.etotal);
        println!("Energy Diff (%)      : {:.6e} %", diff_percent(sys.etotal, e));
        println!("Virial               : {v:.6e} K");
        println!("Virial Sim.          : {:.6e} K", sys.vtotal);
        println!("Virial Diff (%)      : {:.6e} %", diff_percent(sys.vtotal, v));
        println!();
    }
}
