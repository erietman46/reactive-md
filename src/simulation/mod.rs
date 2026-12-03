//! A run (FORTRAN `mc.f`): build the ensemble from the settings and the
//! initial configuration (`init.rs`, or the restart file), run the
//! cycles, write the outputs (`crate::io::output`) and the report
//! (`report.rs`).
//!
//! A cycle is max(20, number of particles) trial moves, each drawn with
//! the normalized move probabilities; a molecular dynamics run steps
//! the velocity-Verlet integrator (`crate::md`; NVT adds the SVR
//! thermostat) once per cycle instead. Then, once per cycle: during
//! the equilibration cycles the step adjustment (`AdjustMoveSizes`)
//! and a `samples` row (every `EquilibrationSamples.Frequency`-th);
//! during the production cycles a `samples` row (every
//! `ProductionSamples.Frequency`-th); in
//! both the sampling (each sampler every `Frequency`-th of its `Sampling` block) and a
//! trajectory frame (every `Trajectory.Frequency`-th), each stage
//! counting its cycles from 0. Both stages print the block averages of
//! density, energy and pressure (molecular dynamics: and temperature;
//! Gibbs: and the particles per box) every `PrintFrequency` cycles.
//! `mc.f` samples after every trial move; the cycle convention is
//! RASPA's.
//!
//! Rigid molecules (`Sites`) run the same cycles on their own paths,
//! [`molecular`] (molecular dynamics) and [`molecular_mc`] (Monte Carlo);
//! all share the cycle loop with its stop requests and
//! its roll-back of a failed cycle (`run_cycles`).

pub mod init;
pub mod molecular;
pub mod molecular_mc;
pub mod report;
pub mod status;

use crate::input::{MolecularDynamicsInput, Settings, SimulationInput};
use crate::io::coords;
use crate::io::output::{Output, OutputSpec, check_final_coordinates, write_final_coordinates};
use crate::io::table::Table;
use crate::moves::TrialMove;
use crate::moves::hybrid_mc::TrajectoryLength;
use crate::neighbors::MD_SKIN;
use crate::random::Generator;
use crate::sampling::Samplers;
use crate::sampling::nemd::Nemd;
use crate::system::{Configuration, Ensemble, System};
use crate::units;
use status::{RunEnd, RunStatus, Stop, panic_message};

/// A seed from the wall clock (`System_Clock` of `ran_uniform.f`).
fn time_seed() -> u32 {
    let d = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default();
    (d.as_secs() as u32) ^ d.subsec_nanos()
}

/// The ensemble of the settings: the boxes, the components of point
/// particles, the moves (rigid molecules run on their own path,
/// [`molecular`]).
pub fn build_ensemble(settings: &Settings, seed: u32) -> Ensemble {
    let input = &settings.input;
    let lengths: Vec<[f64; 3]> = input.systems.iter().map(|s| s.box_lengths).collect();
    let temperature = input.external_temperature;
    let mut ens = Ensemble::new(&lengths, temperature, seed, &settings.components);
    ens.rng = Generator::new(input.random_generator, seed);
    for (sys, s) in ens.systems.iter_mut().zip(&input.systems) {
        sys.max_walk_level = input.neighbor_list.max_walk_level;
        sys.neighbor_skin = input.neighbor_list.skin;
        sys.external_pressure = units::pressure_pa_to_kelvin_per_a3(s.external_pressure);
        sys.translation = TrialMove::new(
            s.translation.map_or(0.0, |t| t.probability),
            s.translation.map_or(0.0, |t| t.maximum_displacement),
        );
        sys.regrow = TrialMove::new(s.regrow.map_or(0.0, |r| r.probability), 0.0);
        sys.hybrid_mc = TrialMove::new(
            s.hybrid_mc.map_or(0.0, |h| h.probability),
            s.hybrid_mc.map_or(0.0, |h| h.time_step),
        );
        sys.hybrid_mc_length = s.hybrid_mc.map_or(TrajectoryLength::NONE, |h| h.length());
        sys.volume_change = TrialMove::new(
            s.volume_change.map_or(0.0, |v| v.probability),
            s.volume_change.map_or(0.0, |v| v.maximum_change),
        );
    }
    ens.gibbs_volume_change = TrialMove::new(
        input.gibbs_volume_change.map_or(0.0, |v| v.probability),
        input.gibbs_volume_change.map_or(0.0, |v| v.maximum_change),
    );
    ens.gibbs_swap = TrialMove::new(input.gibbs_swap.map_or(0.0, |g| g.probability), 0.0);
    // ran_uniform.f draws ten numbers when it starts; so does the port,
    // which keeps the FORTRAN random stream.
    for _ in 0..10 {
        let _ = ens.random();
    }
    ens
}

/// Continue the random stream of the run that wrote the restart file
/// `file`: an `output.h5` carries the generator state of its final
/// state. A coordinate file carries none, and the stream starts from the
/// seed; so does it, with a warning, from an `output.h5` without a state
/// (written before it was saved) or with the state of another generator.
///
/// # Panics
///
/// On an unreadable `output.h5`.
fn resume_random_stream(rng: &mut Generator, input: &SimulationInput, file: &str) {
    if coords::FileFormat::from_path(file) != Some(coords::FileFormat::Hdf5) {
        return;
    }
    let state = crate::io::h5::read_random_state(file).unwrap_or_else(|e| panic!("{e}"));
    match state.map(|s| Generator::resume(input.random_generator, &s)) {
        Some(Ok(resumed)) => {
            *rng = resumed;
            println!("The random stream continues from {file}");
        }
        Some(Err(reason)) => println!(
            "Warning RestartFile !!! {file} holds {reason}: the random stream starts from the seed"
        ),
        None => println!(
            "Warning RestartFile !!! {file} holds no random state: the random stream starts from the seed and repeats the numbers of the run that wrote it"
        ),
    }
}

/// Continue the adjusted move steps and the thermostat energy of the run
/// that wrote the restart file `file` (an `output.h5`): the step of a
/// move the run makes replaces the input's, and the energy the
/// thermostat removed keeps the conserved energy continuous. A file
/// written before they were saved leaves both as they are, with a
/// warning.
///
/// # Panics
///
/// On an unreadable `output.h5`.
fn resume_steps(ens: &mut Ensemble, file: &str) {
    use crate::io::output::{
        GIBBS_VOLUME_STEP, HYBRID_MC_STEP, THERMOSTAT_REMOVED, TRANSLATION_STEP, VOLUME_STEP,
    };
    if coords::FileFormat::from_path(file) != Some(coords::FileFormat::Hdf5) {
        return;
    }
    let read = |group: &str, key: &str| {
        crate::io::h5::read_f64_attr(file, group, key).unwrap_or_else(|e| panic!("{e}"))
    };
    // A stored step of 0 is a move the earlier run did not make.
    let resume = |m: &mut crate::moves::TrialMove, step: Option<f64>| {
        if let Some(step) = step.filter(|&s| m.weight > 0.0 && s > 0.0) {
            m.max_step = step;
        }
    };
    if read("final_state/box1", THERMOSTAT_REMOVED).is_none() {
        println!(
            "Warning RestartFile !!! {file} holds no move steps or thermostat energy: the steps start from the input and the conserved energy from the total energy"
        );
        return;
    }
    for (b, sys) in ens.systems.iter_mut().enumerate() {
        let group = format!("final_state/box{}", b + 1);
        resume(&mut sys.translation, read(&group, TRANSLATION_STEP));
        resume(&mut sys.volume_change, read(&group, VOLUME_STEP));
        resume(&mut sys.hybrid_mc, read(&group, HYBRID_MC_STEP));
        sys.thermostat_removed = read(&group, THERMOSTAT_REMOVED).unwrap_or(0.0);
    }
    resume(
        &mut ens.gibbs_volume_change,
        read("final_state", GIBBS_VOLUME_STEP),
    );
    println!("The move steps and the thermostat energy continue from {file}");
}

/// Read the initial configuration of every box from the restart file.
/// Returns, per box, whether the file carried velocities (assigned to
/// the particles; the boxes without them are the caller's to draw).
///
/// # Panics
///
/// On an unreadable file, a file without a particle, an atom name that
/// matches no component, a box smaller than twice the cut-off, or a
/// volume move whose maximum change exceeds 40% of the volume it
/// changes.
fn read_restart(ens: &mut Ensemble, file: &str) -> Vec<bool> {
    let nbox = ens.nbox();
    // One `output.h5` holds every box of the run that wrote it; the
    // coordinate formats need one file per box.
    let hdf5 = coords::FileFormat::from_path(file) == Some(coords::FileFormat::Hdf5);
    let boxes: Vec<coords::CoordinateBox> = if hdf5 {
        // A run may take fewer boxes than the file holds (the liquid box
        // of a Gibbs run, say), but says so.
        let held = crate::io::h5::final_state_boxes(file).unwrap_or_else(|e| panic!("{e}"));
        if held > nbox {
            println!(
                "Warning RestartFile !!! {file} holds {held} boxes: the run reads {nbox} of them and leaves the rest"
            );
        }
        crate::io::h5::read_final_state(file, nbox).unwrap_or_else(|e| panic!("{e}"))
    } else {
        (0..nbox)
            .map(|b| {
                let path = coords::coord_file(file, b, nbox);
                coords::read_box(&path).unwrap_or_else(|e| panic!("{e}"))
            })
            .collect()
    };
    assert!(
        boxes.iter().any(|b| !b.names.is_empty()),
        "Error RestartFile !!! {file} holds no particle: every box needs at least 2"
    );
    let mut with_velocities = vec![false; nbox];
    for (b, read) in boxes.iter().enumerate() {
        assert!(
            read.names.len() > 1,
            "Error RestartFile !!! Box {} of {file} holds {} particle(s): every box needs at least 2",
            b + 1,
            read.names.len()
        );
        ens.systems[b].set_box_length(read.length);
        for (i, (name, &position)) in read.names.iter().zip(&read.positions).enumerate() {
            let species = ens
                .components
                .iter()
                .position(|c| c.name == *name)
                .unwrap_or_else(|| {
                    panic!("Error RestartFile !!! Atom '{name}' in {file} matches no component")
                });
            let mut particle = ens.components[species].make_particle(position, species);
            if let Some(velocities) = &read.velocities {
                particle.velocity = velocities[i];
            }
            if let Some(images) = &read.images {
                particle.image = images[i];
            }
            ens.systems[b].add_particle(particle);
        }
        let max_cutoff = ens.systems[b].max_cutoff();
        let shortest = ens.systems[b].box_.min_length();
        assert!(
            shortest >= 2.0 * max_cutoff,
            "Error RestartFile !!! The shortest box edge {shortest} A of {file} is smaller than twice the cut-off {max_cutoff} A"
        );
        with_velocities[b] = read.velocities.is_some();
        let volume = ens.systems[b].box_.volume();
        assert!(
            ens.systems[b].volume_change.max_step <= 0.4 * volume,
            "Error VolumeChange.MaximumChange !!! At most 40% of the box volume {volume} A^3 of {file}"
        );
    }
    let smallest = ens
        .systems
        .iter()
        .map(|s| s.box_.volume())
        .fold(f64::INFINITY, f64::min);
    assert!(
        ens.gibbs_volume_change.max_step <= 0.4 * smallest,
        "Error GibbsVolumeChange.MaximumChange !!! At most 40% of the smaller box volume {smallest} A^3 of {file}"
    );
    with_velocities
}

/// The `samples` table of each stage: the cycle and
/// [`report::samples_columns`].
fn samples_table(ens: &Ensemble) -> Table {
    let mut names = vec!["cycle".to_string()];
    names.extend(report::box_names(ens, &report::samples_columns(ens)));
    Table::new(&names, &["cycle"])
}

/// The `samples` row of the current state.
fn samples_row(ens: &Ensemble, cycle: usize) -> Vec<f64> {
    let mut row = vec![cycle as f64];
    row.extend(report::box_values(ens, &report::samples_columns(ens)));
    row
}

/// The share of the kinetic energy of the velocities of `sys` (read from
/// a restart file) above which their centre-of-mass drift is warned
/// about: far above the rounding of a written and read drift-free state,
/// far below a drift that moves the temperature.
const DRIFT_SHARE: f64 = 1e-8;

/// The warning about the centre-of-mass drift of the velocities of `sys`
/// when it carries more than [`DRIFT_SHARE`] of their kinetic energy:
/// the run keeps it, but the temperature and the SVR thermostat count
/// `3 N - 3` degrees of freedom, which assumes none.
fn drift_warning(sys: &System) -> Option<String> {
    let mut momentum = [0.0; 3];
    let mut mass = 0.0;
    for p in sys.particles.iter() {
        mass += p.mass();
        for (m, v) in momentum.iter_mut().zip(p.velocity()) {
            *m += p.mass() * v;
        }
    }
    let vcm = momentum.map(|m| m / mass);
    let share = units::kinetic_kelvin(mass, vcm) / sys.kinetic_energy();
    (share > DRIFT_SHARE).then(|| {
        format!(
            "Warning RestartFile !!! The velocities of box {} drift with the centre of mass at {vcm:?} A/fs ({share:.2e} of their kinetic energy); the run keeps the drift, but the temperature and the thermostat count 3N - 3 degrees of freedom, which assumes none",
            sys.id + 1
        )
    })
}

/// The ensemble of `settings` with its initial configuration (built or
/// read from the restart file) and its running energies.
///
/// # Panics
///
/// On a restart file that does not fit the input (see [`read_restart`]),
/// and with the Widom sampler on a component without a particle in the
/// run (it would have no test insertions).
fn initial_ensemble(settings: &Settings, seed: u32) -> Ensemble {
    let input = &settings.input;
    let mut ens = build_ensemble(settings, seed);
    ens.md = input.is_md();
    if let Some(file) = &input.restart_file {
        let from_file = read_restart(&mut ens, file);
        resume_random_stream(&mut ens.rng, input, file);
        resume_steps(&mut ens, file);
        if input.is_md() {
            for (b, &has_velocities) in from_file.iter().enumerate() {
                if !has_velocities {
                    ens.init_velocity_box(b);
                } else if let Some(warning) = drift_warning(&ens.systems[b]) {
                    println!("{warning}");
                }
            }
        }
    } else {
        let counts: Vec<usize> = input
            .components
            .iter()
            .map(|c| c.create_number_of_molecules)
            .collect();
        ens.init(
            &counts,
            input.components[0].initial_dimer_fraction,
            input.initial_box1_fraction,
        );
        if input.is_md() {
            ens.init_velocities();
        }
    }
    if input.sampling.widom.is_some() {
        for (s, c) in ens.components.iter().enumerate() {
            assert!(
                ens.systems.iter().any(|sys| sys.npart_of_species(s) > 0),
                "Error Widom !!! Component '{}' has no particle in the run: Widom inserts as many test particles of a component as the run holds of it, so it would have none; give it particles or switch Widom off",
                c.name
            );
        }
    }
    for sys in &mut ens.systems {
        sys.reset_energy();
    }
    ens
}

/// The files the run writes as it goes, as `input` switches them on.
fn create_output(input: &SimulationInput, ens: &Ensemble, input_json: String) -> Output {
    check_final_coordinates(ens, &input.output.final_coordinate_file);
    Output::create(
        &OutputSpec {
            csv: input.output.format.csv(),
            hdf5: input.output.format.hdf5(),
            tables: [
                (
                    "equilibration/samples",
                    input.output.equilibration_samples.is_some(),
                ),
                (
                    "production/samples",
                    input.output.production_samples.is_some(),
                ),
            ]
            .into_iter()
            .filter(|&(_, on)| on)
            .map(|(name, _)| (name, samples_table(ens)))
            .collect(),
            trajectory: input
                .output
                .trajectory
                .as_ref()
                .map(|t| (t.file.as_str(), t.unwrapped)),
            input_json,
        },
        ens,
    )
}

/// One molecular dynamics cycle: a time step of `dt` fs in every box,
/// with `thermostat` (the SVR time constant in fs) the thermostat at
/// `ExternalTemperature` after it, the energy it removed added to the
/// box's [`System::thermostat_removed`]. Without a thermostat the step
/// computes no kinetic energy.
fn md_step(
    ens: &mut Ensemble,
    dt: f64,
    thermostat: Option<f64>,
    mut mid: Option<&mut dyn FnMut(&mut System)>,
) {
    let kt = 1.0 / ens.beta;
    let Ensemble { systems, rng, .. } = ens;
    for sys in systems.iter_mut() {
        match mid.take() {
            Some(mid) => sys.nve_verlet_step_split(dt, mid),
            None => sys.nve_verlet_step(dt),
        }
        if let Some(tau) = thermostat {
            sys.thermostat_removed += sys.svr_step(kt, tau, dt, rng);
        }
    }
}

/// The state of a molecular dynamics run beyond the boxes: the time
/// steps, the SVR time constant of the equilibration and of the
/// production (NVT: both; `EquilibrationThermostat`: the
/// equilibration only), the conserved energies of the start the
/// blow-up check holds the boxes to, and the NEMD: the running one, and
/// the equilibration's once it ended.
struct Dynamics {
    dt_equilibration: f64,
    dt_production: f64,
    thermostat_equilibration: Option<f64>,
    thermostat_production: Option<f64>,
    conserved: Vec<f64>,
    nemd: Option<Nemd>,
    nemd_equilibration: Option<Nemd>,
}

impl Dynamics {
    /// Compute the forces of the initial state (the integrator starts
    /// from them) and take its conserved energies as the reference.
    ///
    /// # Panics
    ///
    /// On NEMD in a box not elongated along `Nemd.GradientAxis` (see
    /// [`crate::sampling::nemd::check_box`]): the box of the input or of the
    /// restart file; on eHEX with too few particles in its source or sink
    /// slab (see [`Nemd::check_slabs`]); on an input without its
    /// `MolecularDynamics` block (validation rejects it).
    fn new(input: &SimulationInput, ens: &mut Ensemble) -> Dynamics {
        let md = input.md();
        // Molecular dynamics runs one box.
        let nemd = input.systems[0].nemd.as_ref().map(|n| {
            Nemd::new(
                n.drive(),
                n.number_of_slabs,
                n.profile_frequency,
                n.gradient_axis.index(),
            )
        });
        if let Some(nemd) = &nemd {
            crate::sampling::nemd::check_box(ens.systems[0].box_.length(), nemd.axis());
            nemd.check_slabs(&ens.systems[0]);
        }
        for sys in &mut ens.systems {
            sys.md_skin = Some(input.neighbor_list.skin.unwrap_or(MD_SKIN));
            sys.compute_forces();
        }
        Dynamics {
            // The equilibration cycles may run their own time step.
            dt_equilibration: md.equilibration_dt(),
            dt_production: md.time_step,
            thermostat_equilibration: input.equilibration_thermostat(),
            thermostat_production: input.production_thermostat(),
            conserved: ens.systems.iter().map(System::conserved_energy).collect(),
            nemd,
            nemd_equilibration: None,
        }
    }

    /// The time step and the thermostat of the stage of cycle `cycle`.
    fn stage_settings(&self, input: &SimulationInput, cycle: usize) -> (f64, Option<f64>) {
        if stage(input, cycle).0 == Stage::Equilibration {
            (self.dt_equilibration, self.thermostat_equilibration)
        } else {
            (self.dt_production, self.thermostat_production)
        }
    }

    /// One cycle: a time step with the thermostat of its stage, then
    /// the NEMD (building the steady state in the equilibration,
    /// measured in the production; the last equilibration cycle sets
    /// the equilibration's sample aside).
    fn cycle(&mut self, ens: &mut Ensemble, input: &SimulationInput, cycle: usize) {
        let (dt, thermostat) = self.stage_settings(input, cycle);
        // eHEX (the paper's version) adds half its heat before the
        // integration; the other methods act after it only.
        if let Some(nemd) = &self.nemd {
            nemd.start_step(&mut ens.systems[0], dt);
        }
        // A Müller-Plathe swap placed in the middle of the drift acts
        // inside the time step.
        match self.nemd.as_mut().filter(|n| n.swaps_in_middle(cycle)) {
            Some(nemd) => {
                let mut swap = |sys: &mut System| nemd.swap_in_middle(sys, dt);
                md_step(ens, dt, thermostat, Some(&mut swap));
            }
            None => md_step(ens, dt, thermostat, None),
        }
        if let Some(nemd) = &mut self.nemd {
            nemd.step(&mut ens.systems[0], dt, cycle);
            if cycle == input.number_of_equilibration_cycles {
                self.nemd_equilibration = Some(std::mem::replace(nemd, nemd.restarted()));
            }
        }
    }

    /// The blow-up check after cycle `cycle`, at the cycles whose state
    /// the run uses: a conserved energy ([`System::conserved_energy`])
    /// that drifted from its start by more than kT per particle means the
    /// integration blew up (far too large a time step, or overlapping
    /// particles). A stable run drifts by a tiny fraction of that; a
    /// blown-up one runs away by many orders of magnitude, or to a
    /// non-finite value. The uncorrected Müller-Plathe swaps drift the
    /// energy by their logged shadow-energy change
    /// ([`Nemd::swap_drift`]), which the check takes off first: a long
    /// run of them is no blow-up.
    ///
    /// # Panics
    ///
    /// When the drift of a box exceeds `npart kT`.
    fn check(&self, ens: &Ensemble, input: &SimulationInput, cycle: usize) {
        let kt = 1.0 / ens.beta;
        let (dt, _) = self.stage_settings(input, cycle);
        let swaps: f64 = [&self.nemd_equilibration, &self.nemd]
            .into_iter()
            .flatten()
            .map(Nemd::swap_drift)
            .sum();
        for (sys, &h0) in ens.systems.iter().zip(&self.conserved) {
            // The NEMD acts on box 1 only.
            let expected = if sys.id == 0 { swaps } else { 0.0 };
            let h = sys.conserved_energy();
            let limit = sys.npart().max(1) as f64 * kt;
            assert!(
                (h - h0 - expected).abs() <= limit,
                "Error TimeStep !!! The conserved energy of box {} drifted from {h0} K to {h} K by cycle {cycle} (more than kT per particle beyond the {expected} K of the swaps): the integration blew up; lower the time step ({dt} fs)",
                sys.id + 1
            );
        }
    }
}

/// After cycle `cycle` (0: the start of the run): at the end of the
/// equilibration its final state, and - each stage counting its cycles
/// from 0 - the cycle-0 row of the stage that starts there, the state it
/// starts from.
fn stage_boundary(output: &mut Output, input: &SimulationInput, ens: &Ensemble, cycle: usize) {
    let equilibration_cycles = input.number_of_equilibration_cycles;
    if cycle == equilibration_cycles && equilibration_cycles > 0 {
        output.equilibration_end(ens);
    }
    if cycle == 0 && equilibration_cycles > 0 && input.output.equilibration_samples.is_some() {
        output.row("equilibration/samples", &samples_row(ens, 0));
    }
    if cycle == equilibration_cycles && input.output.production_samples.is_some() {
        output.row("production/samples", &samples_row(ens, 0));
    }
}

/// The end-of-stage tables by path `<stage>/<name>`: those of the
/// samplers and of the NEMD, each only when it sampled.
/// `production_cycles` are the production cycles the run completed.
fn end_tables(
    ens: &Ensemble,
    samplers: [&Samplers; 2],
    dynamics: Option<&Dynamics>,
    production_cycles: usize,
) -> Vec<(String, Table)> {
    let mut tables: Vec<(String, Table)> = samplers.iter().flat_map(|s| s.tables(ens)).collect();
    if let Some(dynamics) = dynamics
        && let Some(nemd) = &dynamics.nemd
    {
        // A run stopped inside the equilibration ends with the running
        // NEMD still the equilibration's.
        let (equilibration, production) = match &dynamics.nemd_equilibration {
            Some(equilibration) => (Some(equilibration), Some(nemd)),
            None if production_cycles == 0 => (Some(nemd), None),
            None => (None, Some(nemd)),
        };
        let stages = [
            (Stage::Equilibration, equilibration),
            (Stage::Production, production),
        ];
        for (stage, nemd) in stages {
            let Some(nemd) = nemd.filter(|n| n.measured()) else {
                continue;
            };
            tables.extend(
                nemd.tables(&ens.systems[0])
                    .into_iter()
                    .map(|(name, table)| (stage.path(name), table)),
            );
        }
    }
    tables.extend(
        report::coordination_table(ens).map(|t| ("production/coordination".to_string(), t)),
    );
    tables
}

/// Print the NEMD result and the averages of the production from the
/// end-of-stage `tables` (see [`end_tables`]).
fn print_end_tables(ens: &Ensemble, tables: &[(String, Table)]) {
    if let Some((_, result)) = tables.iter().find(|(name, _)| name == "production/nemd") {
        report::header("NEMD");
        report::print_row_table(result);
    }
    report::header("Averages");
    let mut averages = report::BoxTable::new(ens.nbox());
    for (name, table) in tables {
        if matches!(name.as_str(), "production/averages" | "production/widom") {
            averages.columns_of(table);
        }
    }
    averages.print();
}

/// The restart point of a failed run, kept in memory: the boxes (edges
/// and particles) at the end of the last trajectory cycle (every
/// `Trajectory.Frequency`-th cycle of each stage; every observed cycle
/// without a trajectory), the start of the run before the first. A failed
/// cycle rolls the boxes back to it, losing the cycles since.
struct Checkpoint {
    /// The cycle of the boxes (0: the start of the run).
    cycle: usize,
    configuration: Configuration,
    /// Per box the energy the thermostat removed.
    removed: Vec<f64>,
}

impl Checkpoint {
    fn of(ens: &Ensemble) -> Checkpoint {
        Checkpoint {
            cycle: 0,
            configuration: ens.configuration(),
            removed: ens.systems.iter().map(|s| s.thermostat_removed).collect(),
        }
    }

    /// Take the state of `ens` after cycle `cycle` (reusing the particle
    /// buffers).
    fn update(&mut self, ens: &Ensemble, cycle: usize) {
        self.cycle = cycle;
        self.configuration.update(ens);
        for (removed, sys) in self.removed.iter_mut().zip(&ens.systems) {
            *removed = sys.thermostat_removed;
        }
    }

    /// Put the state back into `ens`, with fresh energies, coordination
    /// numbers and virials, and lists to rebuild.
    fn restore(&self, ens: &mut Ensemble) {
        let boxes = self.configuration.boxes.iter().zip(&self.removed);
        for (((length, particles), removed), sys) in boxes.zip(&mut ens.systems) {
            sys.set_box_length(*length);
            sys.particles.clone_from(particles);
            sys.thermostat_removed = *removed;
            sys.invalidate_neighbor_list();
            sys.reset_energy();
        }
    }
}

/// The illegal states a cycle can leave unnoticed by its own checks.
///
/// # Panics
///
/// When the running energy or virial of a box is not finite.
fn check_state(ens: &Ensemble, cycle: usize) {
    for sys in &ens.systems {
        assert!(
            sys.npart() > 1,
            "Error State !!! Box {} holds {} particle(s) after cycle {cycle}: every box needs at least 2",
            sys.id + 1,
            sys.npart()
        );
        assert!(
            sys.etotal.is_finite() && sys.vtotal.is_finite(),
            "Error State !!! The running energy {} K or virial {} K of box {} is not finite after cycle {cycle}",
            sys.etotal,
            sys.vtotal,
            sys.id + 1
        );
    }
}

/// The two stages of a run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stage {
    /// The first `NumberOfEquilibrationCycles` cycles.
    Equilibration,
    /// The `NumberOfCycles` cycles after them.
    Production,
}

impl Stage {
    /// `equilibration` or `production`: the stage in file and group
    /// names.
    pub fn name(self) -> &'static str {
        match self {
            Stage::Equilibration => "equilibration",
            Stage::Production => "production",
        }
    }

    /// `<stage>/<name>`: the path of the table `name` of this stage (a
    /// group of `output.h5`, the `<name>.<stage>.csv` file).
    pub fn path(self, name: &str) -> String {
        format!("{}/{name}", self.name())
    }

    /// The time step in fs of the stage's cycles in the molecular
    /// dynamics `md`.
    pub fn time_step(self, md: &MolecularDynamicsInput) -> f64 {
        match self {
            Stage::Equilibration => md.equilibration_dt(),
            Stage::Production => md.time_step,
        }
    }
}

/// The stage of run cycle `cycle` (counted over the whole run) and its
/// number within that stage: the first `NumberOfEquilibrationCycles`
/// cycles (and cycle 0) are the equilibration.
fn stage(input: &SimulationInput, cycle: usize) -> (Stage, usize) {
    let equilibration_cycles = input.number_of_equilibration_cycles;
    if cycle <= equilibration_cycles {
        (Stage::Equilibration, cycle)
    } else {
        (Stage::Production, cycle - equilibration_cycles)
    }
}

/// The state of a run between its setup and its end: the boxes, the
/// integrator, the files, the samplers of both stages, the block
/// averages and the clock of the stage in progress.
struct Cycles<'a> {
    input: &'a SimulationInput,
    ens: Ensemble,
    dynamics: Option<Dynamics>,
    output: Output,
    equilibration_samplers: Samplers,
    samplers: Samplers,
    block: report::BlockAverages,
    clock: std::time::Instant,
    checkpoint: Checkpoint,
}

impl Cycles<'_> {
    /// Run cycle `cycle`: the moves (MD: a time step), the illegal-state
    /// check, the sampling, the rows and the trajectory frame of its
    /// stage, and the end of the equilibration. The state is used - its
    /// virial and energies computed, its MD blow-up check run, its block
    /// average taken - only at an observed cycle: a samples row, a
    /// sampler, a stdout line, a trajectory frame or the end of a stage.
    /// Returns whether the cycle is a restart point: a trajectory cycle
    /// (every `Trajectory.Frequency`-th of its stage), or without a
    /// trajectory an observed cycle.
    fn advance(&mut self, cycle: usize) -> bool {
        let input = self.input;
        let ens = &mut self.ens;
        let equilibration_cycles = input.number_of_equilibration_cycles;
        let (stage, stage_cycle) = stage(input, cycle);
        let equilibration = stage == Stage::Equilibration;
        // A molecular dynamics cycle is one time step.
        if let Some(dynamics) = &mut self.dynamics {
            dynamics.cycle(ens, input, cycle);
        } else {
            for _ in 0..20.max(ens.npart()) {
                if let Some(mv) = ens.select_move() {
                    ens.attempt(mv);
                }
            }
            if equilibration && input.adjust_move_sizes() {
                ens.adjust_steps();
            }
        }
        check_state(ens, cycle);
        let (stage_samplers, samples_output, samples_path) = if equilibration {
            (
                &mut self.equilibration_samplers,
                input.output.equilibration_samples.as_ref(),
                "equilibration/samples",
            )
        } else {
            (
                &mut self.samplers,
                input.output.production_samples.as_ref(),
                "production/samples",
            )
        };
        let samples_due = samples_output.is_some_and(|e| stage_cycle.is_multiple_of(e.frequency));
        let trajectory = input.output.trajectory.as_ref();
        let trajectory_cycle = trajectory.is_some_and(|t| stage_cycle.is_multiple_of(t.frequency));
        let stage_end = cycle == equilibration_cycles || cycle == input.total_cycles();
        let observed = samples_due
            || stage_samplers.due(stage_cycle)
            || self.block.due(stage_cycle)
            || trajectory_cycle
            || stage_end;
        if observed {
            if let Some(dynamics) = &self.dynamics {
                if let Some(nemd) = &dynamics.nemd {
                    nemd.observe(&mut ens.systems[0]);
                }
                dynamics.check(ens, input, cycle);
            }
            ens.refresh_coordination_virials();
            self.block.add(ens);
        }
        stage_samplers.sample(ens, stage_cycle);
        if samples_due {
            self.output
                .row(samples_path, &samples_row(ens, stage_cycle));
        }
        if self.block.due(stage_cycle) {
            println!("{}", self.block.close(stage_cycle));
        }
        if trajectory_cycle {
            self.output.trajectory_frame(ens, stage, stage_cycle);
        }
        stage_boundary(&mut self.output, input, ens, cycle);
        if cycle == equilibration_cycles {
            if let Some(line) = self.block.finish(equilibration_cycles) {
                println!("{line}");
            }
            let seconds = self.clock.elapsed().as_secs_f64();
            report::print_stage_moves(
                ens,
                "Equilibration",
                seconds,
                equilibration_cycles,
                input.adjust_move_sizes(),
            );
            if !ens.md {
                ens.reset_move_counts();
            }
            // The production reports its own list rebuilds.
            for sys in &mut ens.systems {
                sys.verlet.rebuilds = 0;
            }
            self.start_stage("Production");
            self.clock = std::time::Instant::now();
        }
        if trajectory.is_some() {
            trajectory_cycle
        } else {
            observed
        }
    }

    /// Open the stdout section `title` of a stage: the header of its
    /// running block averages and the line of its cycle 0, the state
    /// the stage starts from.
    fn start_stage(&self, title: &str) {
        report::header(title);
        println!("{}", self.block.header());
        println!("{}", self.block.state_line(&self.ens));
    }

    /// Close the run that ended as `end` after cycle `completed`: the
    /// reports of the stage it stopped in, the end-of-stage tables, the
    /// files and the closing reports.
    fn close(mut self, end: &RunEnd, completed: usize) {
        let input = self.input;
        let equilibration_cycles = input.number_of_equilibration_cycles;
        let seconds = self.clock.elapsed().as_secs_f64();
        let (_, stage_cycle) = stage(input, completed);

        // The last cycle may not have been observed (an interrupt between
        // the Averages cycles): its coordination virial is the one the
        // final state reports.
        self.ens.refresh_coordination_virials();
        // The eHEX correction of the last step needs one more force pass.
        if let Some(nemd) = self.dynamics.as_ref().and_then(|d| d.nemd.as_ref()) {
            nemd.finish(&mut self.ens.systems[0]);
        }
        let tables = end_tables(
            &self.ens,
            [&self.equilibration_samplers, &self.samplers],
            self.dynamics.as_ref(),
            end.production_cycles,
        );
        // The files before the reports: a print to a closed stdout (a
        // closed terminal, `mc input.json | head`) panics, and must not
        // cost the final state.
        let ens = &self.ens;
        self.output.finish(ens, &tables, end);
        write_final_coordinates(ens, &input.output.final_coordinate_file);
        // The production's: the equilibration need not be stationary.
        for warning in self.samplers.warnings() {
            eprintln!("{warning}");
        }

        if let Some(line) = self.block.finish(stage_cycle) {
            println!("{line}");
        }
        if end.status != RunStatus::Completed {
            report::header("Stopped");
            println!(
                "The run stopped after cycle {completed} ({}: {}); it closes with the cycles it completed and the state of cycle {}",
                end.status.name(),
                end.status.message(),
                end.final_state_cycle
            );
        }
        // A run stopped inside the equilibration reports its moves here.
        if completed < equilibration_cycles {
            report::print_stage_moves(
                ens,
                "Equilibration",
                seconds,
                completed,
                input.adjust_move_sizes(),
            );
        }
        print_end_tables(ens, &tables);
        if end.production_cycles > 0 {
            report::print_stage_moves(ens, "", seconds, end.production_cycles, false);
        }
        report::header("Final State");
        report::print_state(ens);
        report::header("Energy Check");
        report::print_energy_check(ens);
        report::header("Status");
        report::print_status(end, equilibration_cycles, input.number_of_cycles);
    }
}

impl CycleRun for Cycles<'_> {
    fn cycle(&mut self, cycle: usize) -> bool {
        self.advance(cycle)
    }

    fn keep(&mut self, cycle: usize) {
        self.checkpoint.update(&self.ens, cycle);
    }

    fn roll_back(&mut self) -> usize {
        self.checkpoint.restore(&mut self.ens);
        self.checkpoint.cycle
    }
}

/// A run between its setup and its close as [`run_cycles`] drives it:
/// the point particles of an [`Ensemble`] or the rigid molecules of
/// [`molecular`].
trait CycleRun {
    /// Run cycle `cycle` (counted over the whole run); returns whether
    /// it is a restart point.
    fn cycle(&mut self, cycle: usize) -> bool;

    /// Keep the state after cycle `cycle` as the restart point.
    fn keep(&mut self, cycle: usize);

    /// Put the state of the restart point back after a failed cycle;
    /// returns the cycle of that state.
    fn roll_back(&mut self) -> usize;
}

/// Run the cycles of `run` from 1 until the last of `input`, a stop
/// request of `stop` (checked before every cycle) or a failed cycle (a
/// panic), which rolls the state back to the last restart point. Returns
/// how the run ended and the last cycle it completed.
fn run_cycles(run: &mut impl CycleRun, input: &SimulationInput, stop: &Stop) -> (RunEnd, usize) {
    let equilibration_cycles = input.number_of_equilibration_cycles;
    let mut completed = 0;
    let mut status = RunStatus::Completed;
    let mut rolled_back = None;
    for cycle in 1..=input.total_cycles() {
        if let Some(reason) = stop.requested() {
            status = RunStatus::Interrupted(reason);
            break;
        }
        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run.cycle(cycle))) {
            Ok(restart_point) => {
                if restart_point {
                    run.keep(cycle);
                }
                completed = cycle;
            }
            Err(payload) => {
                status = RunStatus::Failed(panic_message(&*payload));
                rolled_back = Some(run.roll_back());
                break;
            }
        }
    }
    let end = RunEnd {
        status,
        equilibration_cycles: completed.min(equilibration_cycles),
        production_cycles: completed.saturating_sub(equilibration_cycles),
        // A failed run ends in its rolled-back restart point.
        final_state_cycle: rolled_back.unwrap_or(completed),
    };
    (end, completed)
}

/// Run the simulation of `settings` until its last cycle, a stop
/// request of `stop` or an illegal state, and close it: the averages,
/// the end-of-stage tables, the final state and the reports of the
/// cycles it completed (see [`status`]).
///
/// # Panics
///
/// On the I/O errors of the input and output files and on a restart file
/// that does not fit the input.
pub fn run(settings: &Settings, stop: &Stop) -> RunEnd {
    let input = &settings.input;
    let seed = input.random_seed.unwrap_or_else(time_seed);
    let json = input.record(seed);
    report::header("Input");
    println!("{json}");
    if let Some(molecules) = &settings.molecules {
        return if input.is_md() {
            molecular::run(input, molecules, seed, json, stop)
        } else {
            molecular_mc::run(input, molecules, seed, json, stop)
        };
    }

    let mut ens = initial_ensemble(settings, seed);
    let dynamics = input.is_md().then(|| Dynamics::new(input, &mut ens));
    report::header("Initial State");
    println!("instruction_set      : {}", report::instruction_set());
    report::print_state(&ens);

    let mut output = create_output(input, &ens, json);
    let equilibration_cycles = input.number_of_equilibration_cycles;
    let production_cycles = input.number_of_cycles;
    stage_boundary(&mut output, input, &ens, 0);
    let mut run = Cycles {
        input,
        equilibration_samplers: Samplers::new(
            input,
            &ens,
            Stage::Equilibration,
            equilibration_cycles,
        ),
        samplers: Samplers::new(input, &ens, Stage::Production, production_cycles),
        block: report::BlockAverages::new(&ens, input.output.print_frequency),
        dynamics,
        output,
        clock: std::time::Instant::now(),
        checkpoint: Checkpoint::of(&ens),
        ens,
    };
    if equilibration_cycles > 0 {
        run.start_stage("Equilibration");
    } else {
        run.start_stage("Production");
    }
    let (end, completed) = run_cycles(&mut run, input, stop);
    run.close(&end, completed);
    end
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::lj;

    #[test]
    fn a_failed_cycle_rolls_back_to_the_checkpoint_with_exact_energies() {
        use crate::system::testing::{check_running_state, ensemble, kick_morse};
        let mut ens = ensemble(&[kick_morse(300.0)], &[&[30]], 14.0, 300.0, 3);
        let checkpoint = Checkpoint::of(&ens);
        let before = ens.systems[0].particles.clone();
        // A half-done move: a particle shifted, the box changed, the
        // running energy and a trial count left inconsistent.
        let sys = &mut ens.systems[0];
        sys.particles.get_mut(4).set_position([1.0, 2.0, 3.0]);
        sys.particles.get_mut(7).set_cn_new(5.0);
        sys.set_box_length([15.0; 3]);
        sys.etotal = f64::NAN;
        sys.thermostat_removed = 1.0e6;
        checkpoint.restore(&mut ens);
        assert_eq!(ens.systems[0].particles, before);
        assert_eq!(ens.systems[0].box_.length(), [14.0; 3]);
        assert_eq!(ens.systems[0].thermostat_removed, 0.0);
        check_running_state(&ens, 1e-9, "restored");
        // The checkpoint follows the cycles it is updated after.
        let mut later = Checkpoint::of(&ens);
        ens.systems[0].particles.get_mut(0).set_position([5.0; 3]);
        later.update(&ens, 40);
        assert_eq!(later.cycle, 40);
        assert_eq!(later.configuration.boxes[0].1.get(0).position(), [5.0; 3]);
    }

    #[test]
    fn a_state_with_a_non_finite_energy_is_illegal() {
        use crate::system::testing::ensemble;
        let mut ens = ensemble(&[lj()], &[&[4]], 8.0, 1.0, 1);
        check_state(&ens, 1);
        ens.systems[0].vtotal = f64::INFINITY;
        let result = std::panic::catch_unwind(|| check_state(&ens, 7));
        let message = status::panic_message(&*result.unwrap_err());
        assert!(
            message.starts_with("Error State !!!")
                && message.contains("box 1")
                && message.contains("cycle 7"),
            "{message}"
        );
    }

    /// A restart file written by hand: `with_velocities` adds a
    /// `velocities:R:3` column.
    fn restart_file(name: &str, with_velocities: bool) -> crate::system::testing::TempPath {
        let path = crate::system::testing::TempPath::new(&format!("restart_{name}.extxyz"));
        let properties = if with_velocities {
            "Properties=species:S:1:pos:R:3:velocities:R:3"
        } else {
            "Properties=species:S:1:pos:R:3"
        };
        let line = |name: &str, x: f64, v: f64| {
            if with_velocities {
                format!("{name} {x} 0.5 0.5 {v} 0.0 0.0\n")
            } else {
                format!("{name} {x} 0.5 0.5\n")
            }
        };
        let text = format!(
            "2\nLattice=\"8.0 0.0 0.0 0.0 8.0 0.0 0.0 0.0 8.0\" {properties}\n{}{}",
            line("LJ", 1.5, 1.0e-3),
            line("LJ", 3.0, -2.0e-3),
        );
        std::fs::write(&path, text).unwrap();
        path
    }

    #[test]
    fn the_restart_file_carries_velocities_or_not() {
        for (with, velocities) in [
            (true, [[1.0e-3, 0.0, 0.0], [-2.0e-3, 0.0, 0.0]]),
            (false, [[0.0; 3]; 2]),
        ] {
            let mut ens = Ensemble::new(&[[8.0; 3]], 1.0, 1, &[lj()]);
            let from_file = read_restart(&mut ens, &restart_file("velocities", with));
            assert_eq!(from_file, vec![with]);
            let sys = &ens.systems[0];
            assert_eq!(sys.npart(), 2);
            let read: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.velocity()).collect();
            assert_eq!(read, velocities);
            // The two velocities of the file do not cancel: a drift.
            assert_eq!(drift_warning(sys).is_some(), with, "{with}");
        }
        // Without the drift, no warning.
        let mut ens = Ensemble::new(&[[8.0; 3]], 1.0, 1, &[lj()]);
        read_restart(&mut ens, &restart_file("velocities", true));
        ens.init_velocity_box(0);
        assert!(drift_warning(&ens.systems[0]).is_none());
        // A name that matches no component is an error.
        let path = restart_file("mismatch", false);
        let text = std::fs::read_to_string(&path)
            .unwrap()
            .replace("LJ 1.5", "Xe 1.5");
        std::fs::write(&path, text).unwrap();
        let mut ens = Ensemble::new(&[[8.0; 3]], 1.0, 1, &[lj()]);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            read_restart(&mut ens, &path);
        }));
        assert!(result.is_err());
    }

    #[test]
    fn a_restart_file_without_enough_particles_stops_before_the_run() {
        for (names, positions, needle) in [
            (&[][..], &[][..], "no particle"),
            (
                &["LJ".to_string()][..],
                &[[1.0, 1.0, 1.0]][..],
                "at least 2",
            ),
        ] {
            let path = crate::system::testing::TempPath::new("restart_empty.xyz");
            crate::io::coords::write_box(&path, names, [8.0; 3], positions, None).unwrap();
            let mut ens = Ensemble::new(&[[8.0; 3]], 1.0, 1, &[lj()]);
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                read_restart(&mut ens, &path);
            }));
            let message = panic_message(&*result.unwrap_err());
            assert!(
                message.starts_with("Error RestartFile !!!") && message.contains(needle),
                "{message}"
            );
        }
    }

    #[test]
    fn widom_on_a_component_without_a_particle_stops_before_the_run() {
        let text = r#"{ "SimulationType": "MonteCarlo", "Ensemble": "NVT",
            "ExternalTemperature": 100.0, "NumberOfCycles": 100, "NumberOfEquilibrationCycles": 0,
            "Systems": [ { "BoxLengths": [20.0, 20.0, 20.0], "Translation": { "MaximumDisplacement": 0.5 } } ],
            "Sampling": { "Widom": { "Frequency": 10 } },
            "Components": [
                { "Name": "Ar", "CreateNumberOfMolecules": 8 },
                { "Name": "Xe", "CreateNumberOfMolecules": 0 } ] }"#;
        let settings = serde_json::from_str::<SimulationInput>(text)
            .unwrap()
            .into_settings()
            .unwrap();
        let result = std::panic::catch_unwind(|| {
            initial_ensemble(&settings, 1);
        });
        let message = panic_message(&*result.unwrap_err());
        assert!(
            message.starts_with("Error Widom !!! Component 'Xe'"),
            "{message}"
        );
    }

    #[test]
    fn the_volume_caps_hold_for_the_boxes_read() {
        // The 8 A box of the file holds 512 A^3: a maximum change of 40%
        // of it reads, a larger one is an error.
        let path = restart_file("volume_cap", false);
        for (change, ok) in [(204.8, true), (204.9, false)] {
            let mut ens = Ensemble::new(&[[30.0; 3]], 1.0, 1, &[lj()]);
            ens.systems[0].volume_change.max_step = change;
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                read_restart(&mut ens, &path);
            }));
            assert_eq!(result.is_ok(), ok, "{change}");
        }
    }
}
