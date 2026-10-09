//! The driver of a simulation run: port of `FORTRAN_SMIT_VLUGT/Source/mc.f`
//! (Program Mc) after the input is read - the setup, the cycle loop of
//! trial moves and sampling, and the output (`report.rs`). The initial
//! configuration is generated in `init.rs` (FORTRAN `init.f`).
//!
//! the working directory, or a path given as command line argument. The
//! coordinate files are read and written through molio in the extended XYZ
//! or the PDB format, chosen per phase from the file names in the input
//! (`RestartFile`, `TrajectoryFile`, `FinalCoordinateFile`; their
//! extensions select the format): the restart file `coordold.xyz` (or
//! `coordold_1.xyz`/`coordold_2.xyz` in the Gibbs ensemble), the movie
//! trajectory `traject.xyz`/`traject.pdb` (one frame every
//! `TrajectoryFrequency` cycles; `TrajectoryFile: null` writes no movie
//! file), and the final state `coordnew.xyz` (per box like the restart
//! file). The numeric output tables `results`, `rho` and `radial` (plus
//! the optional `radial_long`; both radial tables are opt-in via
//! `WriteRadial` / `WriteRadialLong`, the long one only for the
//! fixed-box ensembles) are written to the working directory as
//! `results.csv`/`rho.csv`/`radial.csv` (one named column per quantity,
//! units in the names; the values rounded for reading) and/or as groups
//! of `output.h5`, as the input's `OutputFormat` selects (default both).
//! `output.h5` is the full-precision output: besides the exact tables it
//! holds the `input` group (the reproduction record of the run) and the
//! `trajectory` group - the timesteps of the movie at full precision,
//! also when no movie file is written.
//!
//! Units are the RASPA3 unit system (see `crate::units`): lengths in
//! Angstrom, temperature in Kelvin, pressure in Pascal, energies in
//! Kelvin.
//!
//! One deliberate difference with `mc.f`: the observables are sampled
//! once per cycle of `Max(20, Npart)` trial moves (the RASPA
//! convention), where `mc.f` samples after every single trial move.

pub mod init;
pub mod report;

use crate::input::{EnsembleKind, Settings};
use crate::io::coords;
use crate::io::table::Table;
use crate::neighbors::WalkMode;
use crate::sampling::{RadialLongSampler, RadialSampler, Sampler};
use crate::system::Ensemble;
use crate::units;
use std::fs::File;
use std::io::{BufWriter, Write};

/// Seed the MT19937 from the wall clock, like `Call System_Clock(T1)` in
/// randomnumber.f / ran_uniform.f.
fn time_seed() -> u32 {
    let d = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default();
    (d.as_secs() as u32) ^ d.subsec_nanos()
}

/// Run the simulation of `input`: the setup, the cycle loop, the report
/// (the FORTRAN main program). Reads the restart files when asked to,
/// writes the outputs selected in the input.
///
/// # Panics
///
/// On the I/O errors of the input and output files (the restart
/// coordinates, `results.csv`, the final coordinates), and on an atom
/// name in a restart file that matches no component.
// The run driver: the cycle loop reads top to bottom, one phase after
// the other, like the FORTRAN main program.
#[allow(clippy::too_many_lines)]
pub fn run(input: &Settings) {
    let mut pdisp = input.pdisp;
    let mut pswap = input.pswap;
    let mut pvol = input.pvol;
    let mut press = input.press;
    // The pressure of the moves in the internal unit Kelvin/Angstrom^3,
    // so that P * V is an energy in Kelvin.
    let mut press_internal = units::pressure_pa_to_kelvin_per_a3(press);
    // The fugacity of each component (muVT) in the internal unit
    // Kelvin/Angstrom^3.
    #[cfg(feature = "muvt")]
    let fugacities_internal: Vec<f64> = input
        .fugacities
        .iter()
        .map(|&f| units::pressure_pa_to_kelvin_per_a3(f))
        .collect();

    // One simulation box (system) per entry of `box_lengths`: 2 for the
    // Gibbs ensemble, 1 for the others.
    let box_lengths: Vec<f64>;

    // The optional description of the input (the goal or material of
    // the run): printed once at the top of the report and recorded in
    // output.h5 - never interpreted.
    if let Some(description) = &input.description {
        println!("Description          : {description}");
    }

    // The report is sectioned (the headers); the ensemble section holds
    // the settings of the ensemble itself.
    report::header(&format!("{} Ensemble", input.ensemble.name()));

    match input.ensemble {
        EnsembleKind::Nvt => {
            pswap = 0.0;
            pvol = 0.0;
            box_lengths = vec![input.box1];
        }
        EnsembleKind::Npt => {
            pswap = 0.0;
            if press <= 0.0 {
                press = 0.0;
                press_internal = 0.0;
            }
            box_lengths = vec![input.box1];
            println!("Pressure             : {press} Pa");
        }
        // The grand-canonical ensemble (cargo feature `muvt`).
        #[cfg(feature = "muvt")]
        EnsembleKind::Muvt => {
            pvol = 0.0;
            let beta = 1.0 / input.temp;
            if input.components.len() == 1 {
                assert!(press >= 1.0e-100, "Fugacity Too Low In Muvt Ensemble !!!");
                box_lengths = vec![input.box1];
                println!(
                    "Mu                   : {} K",
                    (beta * press_internal).ln() / beta
                );
                println!("Fugacity             : {press} Pa");
            } else {
                box_lengths = vec![input.box1];
                println!("{} components", input.components.len());
                for (s, comp) in input.components.iter().enumerate() {
                    println!(
                        "Mu [{:<15}] : {} K",
                        comp.name,
                        (beta * fugacities_internal[s]).ln() / beta
                    );
                    println!("Fugacity [{:<12}] : {} Pa", comp.name, input.fugacities[s]);
                }
            }
        }
        EnsembleKind::Gibbs => {
            box_lengths = vec![input.box1, input.box2];
        }
    }

    let nbox = box_lengths.len();

    let dummy = pdisp + pswap + pvol;
    pdisp /= dummy;
    pswap /= dummy;
    pvol /= dummy;

    // The RNG seed: from the input when given (reproducible runs),
    // otherwise from the wall clock, like `Call System_Clock(T1)` in
    // randomnumber.f / ran_uniform.f. Whatever the source, the seed is
    // printed and recorded in `output.h5`: with it the run is exactly
    // reproducible (the seed drives the whole run - the moves, the
    // acceptances, the initial configuration).
    let seed = input.random_seed.unwrap_or_else(time_seed);

    // The input section: the complete summary of the input file.
    report::header("Input");
    report::print_settings(input, seed, pdisp, pswap, pvol);

    // Both radial outputs on at once is legal but redundant: the long
    // histogram already contains the cut-off range of the default
    // one. Warn, then continue - the user asked for both.
    if input.write_radial && input.write_radial_long {
        println!();
        println!(
            "Warning !!! WriteRadial and WriteRadialLong are both enabled: the RadialLong histogram already covers the Radial range up to the cut-off, so the extra statistics rarely pay for the double sampling cost. Continuing with both."
        );
    }

    // The swap probability is cumulative with the volume probability.
    pswap += pvol;

    let mut ens = Ensemble::new(&box_lengths, input.temp, seed, &input.components);

    // The start steps of every box: the maximum displacement of every
    // species (also the Verlet-list skin policy of all probes of the
    // box) and the maximum volume change; with AdjustMoveSizes they are
    // tuned during the initialization cycles.
    ens.set_max_displacement(input.deltax);
    for sys in &mut ens.systems {
        sys.delta_volume = input.deltav;
    }

    // The accelerator cap (`MaxWalkLevel`): the fastest level the
    // dynamic walk selection may pick, on every box. `FullScan` also
    // stops the list building (ensure_neighbor_list is a no-op).
    for sys in &mut ens.systems {
        sys.max_walk_level = input.max_walk_level.walk_level();
    }

    // Like ran_uniform.f, which draws (and prints) ten random numbers
    // when the RNG starts: the port draws them too - silently - so the
    // draw order of everything after matches the FORTRAN stream and the
    // same seed reproduces the FORTRAN trajectory.
    for _ in 0..10 {
        let _ = ens.random();
    }

    // The largest cut-off of the components (all boxes must exceed twice
    // this radius).
    let max_cutoff = input
        .components
        .iter()
        .map(|c| c.force_field.cutoff())
        .fold(0.0, f64::max);

    report::header("Initial Configuration");
    if input.initialize_from_scratch {
        println!("Generate Initial Coordinates");

        // The box must be at least twice the cut-off radius.
        assert!(
            input.box1.min(input.box2) >= 2.0 * max_cutoff,
            "Boxes Too Small !!!"
        );

        ens.initial_dimer_fraction = input.initial_dimer_fraction;
        ens.init(&input.nparts);
    } else {
        println!("Read Coordinates From Disk");

        // One coordinate file per box: coordold.xyz for a single box,
        // coordold_1.xyz / coordold_2.xyz for the Gibbs ensemble (the
        // extension follows the RestartFile given in the input). The atom
        // names in the file select the species of each particle.
        for b in 0..nbox {
            let path = coords::coord_file(&input.restart.path, b, nbox);
            let (box_len, names, positions) = coords::read_box_named(&path, input.restart.format)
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
            ens.systems[b].wrap_positions();
        }

        let min_len = ens
            .systems
            .iter()
            .map(|sys| sys.box_.length())
            .fold(f64::INFINITY, f64::min);
        // The box must be at least twice the cut-off radius.
        assert!(min_len >= 2.0 * max_cutoff, "Boxes Too Small !!!");
    }

    assert!(
        input.deltax <= 0.25 * input.box1.min(input.box2),
        "Deltax Too Large !!!"
    );

    // The start values: a full scan of the energy and, for a Kick
    // potential, of the coordination numbers (whose penalty energy E_c is
    // part of the running energy).
    let coordination = ens.systems[0].coordination.is_some();
    for sys in &mut ens.systems {
        sys.reset_energy();
    }

    // The initial state, the boxes side by side: geometry, particle
    // counts, density and the start values of the running bookkeeping.
    report::header("Initial State");
    report::print_initial_state(&ens);

    // The input state the cycle loop starts from: the configuration
    // above (after the initial placement and the overlap removal, or
    // the restart file) is snapshotted here and recorded in
    // `output.h5` - together with the printed settings and the seed it
    // is the complete reproduction record of the run.
    let initial_state: Vec<report::InitialBox> =
        ens.systems.iter().map(report::InitialBox::of).collect();

    // Start of the simulation.
    println!();
    println!();
    println!("The Simulation Is Running.....");
    println!();
    println!();

    // The wall clock of the cycle loop: the throughput report (atom
    // moves/s, cycles/hour) is measured over exactly this stretch.
    let clock = std::time::Instant::now();

    // The radial distribution function, both opt-in outputs:
    // WriteRadial histograms the pairs of box 1 inside the largest
    // pair cut-off - valid in every ensemble (the cut-off does not
    // depend on the box, a too small box is rejected at input anyway)
    // and served by the Verlet list / cell grid; WriteRadialLong adds
    // the full-range (half the box, all pairs) histogram of the
    // FORTRAN code, restricted by the input validation to the
    // fixed-box ensembles (NVT, MuVT).
    let mut radial = input.write_radial.then(RadialSampler::new);
    let mut radial_long = input.write_radial_long.then(RadialLongSampler::new);
    let mut sampler = Sampler::new(input.components.len());
    if let Some(r) = radial.as_mut() {
        r.reset(&ens);
    }
    if let Some(r) = radial_long.as_mut() {
        r.reset(&ens);
    }
    sampler.reset();

    // The movie trajectory: created only when the input names a file.
    // `TrajectoryFile: null` runs without one; the timesteps still go
    // to output.h5 (collected below).
    let mut traject = input
        .trajectory
        .as_ref()
        .map(|t| coords::TrajectoryFile::create(&t.path, t.format))
        .transpose()
        .unwrap_or_else(|e| panic!("{e}"));
    // results.csv only with a CSV OutputFormat.
    let mut results = input
        .output_format
        .csv()
        .then(|| BufWriter::new(File::create("results.csv").unwrap()));

    let mut avd = [0.0; 2]; // translation (accepted, attempted)
    let mut avs = [0.0; 2]; // swap
    let mut avv = [0.0; 2]; // volume

    // The per-cycle table: one named column (with its unit) per quantity
    // and box. results.csv is streamed row by row (watchable during a
    // run); the table also keeps the rows for the HDF5 output.
    // A Kick potential adds the mean coordination number per box.
    // Each quantity for every box (`_box1`/`_box2` for Gibbs).
    let suffix = |b: usize| {
        if nbox == 2 {
            format!("_box{}", b + 1)
        } else {
            String::new()
        }
    };
    let mut quantities = vec![
        ("rho", "[A^-3]"),
        ("energy_per_particle", "[K]"),
        ("pressure", "[Pa]"),
    ];
    if coordination {
        quantities.push(("coordination", ""));
    }
    let names: Vec<String> = quantities
        .iter()
        .flat_map(|(q, unit)| (0..nbox).map(move |b| (q, unit, b)))
        .map(|(q, unit, b)| format!("{q}{}{unit}", suffix(b)))
        .collect();
    let mut results_table = Table::new(&[&["cycle".to_string()], names.as_slice()].concat());
    // The cycle index is a whole number: an integer column in the CSV
    // and an i64 dataset in output.h5, not a float.
    results_table.set_integer("cycle");
    if let Some(f) = results.as_mut() {
        writeln!(f, "{}", results_table.csv_header()).unwrap();
    }

    // The trajectory timesteps collected for the `trajectory` group of
    // output.h5 (see the frame condition in the cycle loop): one entry
    // per saved cycle, per box the raw box edge and every particle's
    // position and species. Only collected while output.h5 is written.
    let mut h5_frames: Vec<report::TrajectoryFrame> = Vec::new();

    for icycle in 1..=input.ncycle {
        let nmove = 20.max(ens.npart());

        for _ in 0..nmove {
            // Select trial move at random.
            let rm = ens.random();

            if rm < pvol && matches!(input.ensemble, EnsembleKind::Npt | EnsembleKind::Gibbs) {
                // Volume change.
                if input.ensemble == EnsembleKind::Npt {
                    ens.volume_npt(&mut avv, ens.systems[0].delta_volume, press_internal);
                } else {
                    // Box 1's step drives the joint move (as in Brick).
                    ens.volume_gibbs(&mut avv, ens.systems[0].delta_volume);
                }
            } else if rm < pswap && input.ensemble == EnsembleKind::Gibbs {
                // Particle swap (Gibbs).
                ens.swap_gibbs(&mut avs);
            } else if rm < pswap && input.ensemble.is_muvt() {
                // Particle insertion or removal (muVT; never reached without
                // the `muvt` feature, where no ensemble is muVT).
                #[cfg(feature = "muvt")]
                if ens.random() < 0.5 {
                    ens.swap_add(&mut avs, &fugacities_internal);
                } else {
                    ens.swap_rem(&mut avs, &fugacities_internal);
                }
            } else {
                // Particle translation.
                ens.translation_adaptive(&mut avd);
            }
        }

        // The step sizes towards 50% acceptance, once per cycle of the
        // initialization phase only (Brick `Update_Deltas`): production
        // runs with the final steps, fixed - detailed balance.
        if input.adjust_move_sizes && icycle <= input.ninit {
            for sys in &mut ens.systems {
                sys.update_deltas();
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
        // The coordination virial of the pressure, refreshed once per
        // cycle (Kick potentials; 0 otherwise).
        if coordination {
            for sys in &mut ens.systems {
                sys.vcoord = sys.coordination_virial();
            }
        }

        if icycle > input.ninit && (icycle - input.ninit).is_multiple_of(input.sample_frequency) {
            sampler.sample(&ens, input.ensemble.id());

            // The radial histograms (opt-in; any ensemble - the
            // cut-off range does not depend on the box).
            if let Some(r) = radial.as_mut() {
                // The accelerated histogram reads the Verlet list /
                // the cell grid: the moves kept them fresh, so this
                // is the same O(1) check the probes do.
                let delta = ens.systems[0].max_displacement();
                ens.systems[0].ensure_neighbor_list(delta);
                r.sample(&ens, WalkMode::Auto);
            }
            if let Some(r) = radial_long.as_mut() {
                r.sample(&ens);
            }
            sampler.sample_mu(&mut ens, input.ensemble.id());
        }

        // Write instantaneous values: density, energy per particle and
        // pressure of every box.
        let mut row = vec![icycle as f64];
        row.extend(ens.systems.iter().map(super::system::System::density));
        row.extend(
            ens.systems
                .iter()
                .map(|s| s.etotal / 0.5f64.max(s.npart() as f64)),
        );
        row.extend(ens.systems.iter().map(|s| {
            units::kelvin_per_a3_to_pressure_pa(
                s.npart() as f64 / (ens.beta * s.box_.volume())
                    + (s.vtotal + s.vcoord) / (3.0 * s.box_.volume()),
            )
        }));
        if coordination {
            row.extend(
                ens.systems
                    .iter()
                    .map(super::system::System::mean_coordination),
            );
        }
        if let Some(f) = results.as_mut() {
            writeln!(f, "{}", results_table.csv_row(&row)).unwrap();
        }
        results_table.push_row(&row);

        // A trajectory frame every TrajectoryFrequency cycles: to the
        // movie file (when the input names one) and - at full
        // precision, with the raw positions and box edges - to the
        // `trajectory` group of output.h5. The frames are only
        // collected while output.h5 is written at all; a movie file
        // alone does not keep them in memory.
        if icycle.is_multiple_of(input.trajectory_frequency) {
            if let Some(traject) = traject.as_mut() {
                report::write_trajectory_frame(traject, &ens, input.unwrapped_trajectory);
            }
            if input.output_format.hdf5() {
                h5_frames.push(report::TrajectoryFrame {
                    cycle: icycle as u64,
                    boxes: ens.systems.iter().map(report::TrajectoryBox::of).collect(),
                });
            }
        }
    }

    if let Some(f) = results.as_mut() {
        f.flush().unwrap();
    }
    drop(traject);
    drop(results);

    report::header("Averages");
    sampler.write(&ens, input.ensemble.id(), &mut std::io::stdout());

    // The end-of-run tables: g(r) (NVT) and the density histogram (NpT
    // and Gibbs) as CSV, and - for an HDF5 OutputFormat - all tables
    // with the per-cycle results in output.h5, one group per table,
    // next to the `input` group (the reproduction record of the run:
    // the settings, the seed and the initial configuration).
    let mut tables = vec![("results", results_table)];
    if let Some(r) = &radial {
        tables.push(("radial", r.table(&ens)));
    }
    if let Some(r) = &radial_long {
        tables.push(("radial_long", r.table(&ens)));
    }
    if matches!(input.ensemble, EnsembleKind::Npt | EnsembleKind::Gibbs) {
        tables.push(("rho", sampler.rho_table(&ens)));
    }
    let input_group = report::input_group(input, &initial_state, seed);
    let trajectory_group = report::trajectory_group(&h5_frames);
    report::write_tables(&tables, input_group, trajectory_group, input.output_format);

    let elapsed = clock.elapsed();
    report::header("Run Statistics");
    report::print_run_statistics(&ens, input.ncycle, elapsed, &avd, &avs, &avv);

    // Write final coordinates: one file per box, in the format of the
    // FinalCoordinateFile given in the input.
    report::write_final_coordinates(&ens, &input.final_coordinates);

    // Check energy calculation.
    report::header("Final State");
    report::energy_check(&ens);
}
