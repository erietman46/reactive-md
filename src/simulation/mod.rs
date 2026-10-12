//! A run (FORTRAN `mc.f`): build the ensemble from the settings and the
//! initial configuration (`init.rs`, or the restart file), run the
//! cycles, write the outputs (`crate::io::output`) and the report
//! (`report.rs`).
//!
//! A cycle is max(20, number of particles) trial moves, each drawn with
//! the normalized move probabilities; a molecular dynamics run steps
//! the NVE integrator (`crate::md`) once per cycle instead. Then, once
//! per cycle: during the
//! equilibration cycles the step adjustment
//! (`AdjustMoveSizes`) and a `samples` row (every
//! `EquilibrationFrequency`-th); during the production cycles a
//! `samples` row (every `ResultsFrequency`-th); in both the sampling
//! (each sampler every `<Name>Frequency`-th) and a trajectory frame
//! (every `TrajectoryFrequency`-th), each stage counting its cycles
//! from 0. The production prints the block averages
//! of density, energy and virial (every `PrintFrequency` cycles). `mc.f` samples after every trial move; the
//! cycle convention is RASPA's.

pub mod init;
pub mod report;

use crate::input::{Settings, SimulationInput, SimulationType};
use crate::io::coords;
use crate::io::output::{Output, OutputSpec, write_final_coordinates};
use crate::io::table::Table;
use crate::moves::TrialMove;
use crate::sampling::Samplers;
use crate::sampling::nemd::Nemd;
use crate::system::Ensemble;
use crate::units;

/// A seed from the wall clock (`System_Clock` of `ran_uniform.f`).
fn time_seed() -> u32 {
    let d = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default();
    (d.as_secs() as u32) ^ d.subsec_nanos()
}

/// The ensemble of the settings: the boxes, the components, the moves.
pub fn build_ensemble(settings: &Settings, seed: u32) -> Ensemble {
    let input = &settings.input;
    let lengths: Vec<[f64; 3]> = input.systems.iter().map(|s| s.box_lengths).collect();
    let temperature = input.external_temperature;
    let mut ens = Ensemble::new(&lengths, temperature, seed, &settings.components);
    for (sys, s) in ens.systems.iter_mut().zip(&input.systems) {
        sys.max_walk_level = input.max_walk_level;
        sys.pressure = units::pressure_pa_to_kelvin_per_a3(s.external_pressure);
        sys.translation = TrialMove::new(
            s.translation_probability,
            s.maximum_displacement.unwrap_or(0.0),
        );
        sys.regrow = TrialMove::new(s.regrow_probability, 0.0);
        sys.hybrid_mc = TrialMove::new(
            s.hybrid_mc_probability,
            s.hybrid_mc_time_step.unwrap_or(0.0),
        );
        sys.hybrid_mc_steps = s.hybrid_mc_maximum_steps.unwrap_or(0);
        sys.volume_change = TrialMove::new(s.volume_change_probability, s.maximum_volume_change);
    }
    ens.gibbs_volume_change = TrialMove::new(
        input.gibbs_volume_change_probability,
        input.gibbs_maximum_volume_change,
    );
    ens.gibbs_swap = TrialMove::new(input.gibbs_swap_probability, 0.0);
    // ran_uniform.f draws ten numbers when it starts; so does the port,
    // which keeps the FORTRAN random stream.
    for _ in 0..10 {
        let _ = ens.random();
    }
    ens
}

/// Read the initial configuration of every box from the restart file.
/// Returns, per box, whether the file carried velocities (assigned to
/// the particles; the boxes without them are the caller's to draw).
///
/// # Panics
///
/// On an unreadable file, an atom name that matches no component, or a
/// box smaller than twice the cut-off.
fn read_restart(ens: &mut Ensemble, file: &str) -> Vec<bool> {
    let nbox = ens.nbox();
    // One `output.h5` holds every box of the run that wrote it; the
    // coordinate formats need one file per box.
    let boxes: Vec<coords::CoordinateBox> =
        if coords::FileFormat::from_path(file) == Some(coords::FileFormat::Hdf5) {
            crate::io::h5::read_final_state(file, nbox).unwrap_or_else(|e| panic!("{e}"))
        } else {
            (0..nbox)
                .map(|b| {
                    let path = coords::coord_file(file, b, nbox);
                    coords::read_box(&path).unwrap_or_else(|e| panic!("{e}"))
                })
                .collect()
        };
    let mut with_velocities = vec![false; nbox];
    for (b, read) in boxes.iter().enumerate() {
        ens.systems[b].box_.set_length(read.length);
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
        ens.systems[b].wrap_positions();
        let max_cutoff = ens.systems[b].max_cutoff();
        let shortest = ens.systems[b].box_.min_length();
        assert!(
            shortest >= 2.0 * max_cutoff,
            "Error RestartFile !!! The shortest box edge {shortest} A of {file} is smaller than twice the cut-off {max_cutoff} A"
        );
        with_velocities[b] = read.velocities.is_some();
    }
    with_velocities
}

/// The columns of the `samples` table of each stage: per box the
/// density, the energy per particle, the virial, the pressure and (Kick
/// potentials) the mean coordination number; a molecular dynamics run
/// adds the kinetic energy and the instantaneous temperature.
fn samples_table(ens: &Ensemble) -> Table {
    let mut names = vec!["cycle".to_string()];
    let mut quantities = vec![
        "density_box{}_per_A3",
        "energy_per_particle_box{}_K",
        "virial_box{}_K",
        "pressure_box{}_Pa",
    ];
    if ens.md {
        quantities.extend(["kinetic_energy_box{}_K", "temperature_box{}_K"]);
    }
    if ens.systems[0].coordination.is_some() {
        quantities.push("coordination_box{}");
    }
    for q in quantities {
        names.extend((1..=ens.nbox()).map(|b| q.replace("{}", &b.to_string())));
    }
    Table::new(&names, &["cycle"])
}

/// The `samples` row of the current state.
fn samples_row(ens: &Ensemble, cycle: usize) -> Vec<f64> {
    let mut row = vec![cycle as f64];
    row.extend(ens.systems.iter().map(crate::system::System::density));
    row.extend(
        ens.systems
            .iter()
            .map(|s| s.etotal / 0.5f64.max(s.npart() as f64)),
    );
    row.extend(ens.systems.iter().map(crate::system::System::virial));
    row.extend(ens.systems.iter().map(|s| {
        let pressure = if ens.md {
            s.md_pressure()
        } else {
            s.pressure(ens.beta)
        };
        units::kelvin_per_a3_to_pressure_pa(pressure)
    }));
    if ens.md {
        row.extend(ens.systems.iter().map(crate::system::System::ekin));
        row.extend(ens.systems.iter().map(crate::system::System::temperature));
    }
    if ens.systems[0].coordination.is_some() {
        row.extend(
            ens.systems
                .iter()
                .map(crate::system::System::mean_coordination),
        );
    }
    row
}

/// The ensemble of `settings` with its initial configuration (built or
/// read from the restart file) and its running energies.
fn initial_ensemble(settings: &Settings, seed: u32) -> Ensemble {
    let input = &settings.input;
    let mut ens = build_ensemble(settings, seed);
    ens.md = input.simulation_type == SimulationType::MolecularDynamics;
    if input.initialize_from_scratch {
        let counts: Vec<usize> = input
            .components
            .iter()
            .map(|c| c.create_number_of_molecules)
            .collect();
        ens.init(&counts, input.components[0].initial_dimer_fraction);
        if input.simulation_type == SimulationType::MolecularDynamics {
            ens.init_velocities();
        }
    } else {
        let from_file = read_restart(&mut ens, &input.restart_file);
        if input.simulation_type == SimulationType::MolecularDynamics {
            for (b, &has_velocities) in from_file.iter().enumerate() {
                if !has_velocities {
                    ens.init_velocity_box(b);
                }
            }
        }
    }
    for sys in &mut ens.systems {
        sys.reset_energy();
    }
    ens
}

/// The files the run writes as it goes, as `input` switches them on.
fn create_output(input: &SimulationInput, ens: &Ensemble, input_json: String) -> Output {
    Output::create(
        &OutputSpec {
            csv: input.output_format.csv(),
            hdf5: input.output_format.hdf5(),
            tables: [
                ("equilibration/samples", input.write_equilibration),
                ("production/samples", input.write_results),
            ]
            .into_iter()
            .filter(|&(_, on)| on)
            .map(|(name, _)| (name, samples_table(ens)))
            .collect(),
            trajectory: input
                .write_trajectory
                .then_some((input.trajectory_file.as_str(), input.unwrapped_trajectory)),
            input_json,
        },
        ens,
    )
}

/// One molecular dynamics cycle: a time step of `dt` fs in every box,
/// then the blow-up check - a total energy that drifted from its start
/// `conserved` by more than kT per particle means the integration blew
/// up (far too large a time step, or overlapping particles). A stable
/// NVE run drifts by a tiny fraction of that; a blown-up one runs away
/// by many orders of magnitude, or to a non-finite value.
///
/// # Panics
///
/// When the drift of a box exceeds `npart kT`.
fn md_step(ens: &mut Ensemble, dt: f64, conserved: &[f64], cycle: usize) {
    let kt = 1.0 / ens.beta;
    for (sys, &h0) in ens.systems.iter_mut().zip(conserved) {
        sys.verlet_step(dt);
        let h = sys.etotal + sys.ekin();
        let limit = sys.npart().max(1) as f64 * kt;
        assert!(
            (h - h0).abs() <= limit,
            "Error TimeStep !!! The total energy of box {} drifted from {h0} K to {h} K by cycle {cycle} (more than kT per particle): the integration blew up; lower the time step ({dt} fs)",
            sys.id + 1
        );
    }
}

/// The state of a molecular dynamics run beyond the boxes: the time
/// steps, the total energies the blow-up check holds the boxes to, and
/// the NEMD: the running one, and the equilibration's once it ended.
struct Dynamics {
    dt_equil: f64,
    dt_prod: f64,
    conserved: Vec<f64>,
    nemd: Option<Nemd>,
    nemd_equilibration: Option<Nemd>,
}

impl Dynamics {
    /// Compute the forces of the initial state (the integrator starts
    /// from them) and take its total energies as the reference.
    ///
    /// # Panics
    ///
    /// On NEMD in a box not elongated along z (see
    /// [`crate::sampling::nemd::check_box`]): the box of the input or of the
    /// restart file.
    fn new(input: &SimulationInput, ens: &mut Ensemble) -> Dynamics {
        // Molecular dynamics runs one box.
        let nemd = input.systems[0].nemd.as_ref();
        if nemd.is_some() {
            crate::sampling::nemd::check_box(ens.systems[0].box_.length());
        }
        for sys in &mut ens.systems {
            sys.compute_forces();
        }
        let dt_prod = input.time_step.unwrap_or_default();
        Dynamics {
            // The equilibration cycles may run their own time step.
            dt_equil: input.equilibration_time_step.unwrap_or(dt_prod),
            dt_prod,
            conserved: ens.systems.iter().map(|s| s.etotal + s.ekin()).collect(),
            nemd: nemd.map(|n| {
                Nemd::new(
                    n.method,
                    n.number_of_slabs,
                    n.exchange_frequency.unwrap_or(0),
                    n.heat_rate.unwrap_or(0.0),
                )
            }),
            nemd_equilibration: None,
        }
    }

    /// One cycle: a time step, the NEMD (building the steady state in
    /// the equilibration, measured in the production; the last
    /// equilibration cycle sets the equilibration's sample aside), then
    /// in the equilibration the velocity rescaling (every
    /// `RescaleFrequency`-th; the blow-up check restarts from the new
    /// total energy).
    fn cycle(&mut self, ens: &mut Ensemble, input: &SimulationInput, cycle: usize) {
        let ninit = input.number_of_equilibration_cycles;
        let equilibration = cycle <= ninit;
        let dt = if equilibration {
            self.dt_equil
        } else {
            self.dt_prod
        };
        md_step(ens, dt, &self.conserved, cycle);
        if let Some(nemd) = &mut self.nemd {
            nemd.step(&mut ens.systems[0], dt, cycle);
            if cycle == ninit {
                self.nemd_equilibration = Some(std::mem::replace(nemd, nemd.restarted()));
            }
        }
        if equilibration
            && input.rescale_velocities
            && cycle.is_multiple_of(input.rescale_frequency)
        {
            let temperature = input.external_temperature;
            for (sys, h0) in ens.systems.iter_mut().zip(&mut self.conserved) {
                sys.rescale_velocities(temperature);
                *h0 = sys.etotal + sys.ekin();
            }
        }
    }
}

/// After cycle `cycle` (0: the start of the run): at the end of the
/// equilibration its final state, and - each stage counting its cycles
/// from 0 - the cycle-0 row of the stage that starts there, the state it
/// starts from.
fn stage_boundary(output: &mut Output, input: &SimulationInput, ens: &Ensemble, cycle: usize) {
    let ninit = input.number_of_equilibration_cycles;
    if cycle == ninit && ninit > 0 {
        output.equilibration_end(ens);
    }
    if cycle == 0 && ninit > 0 && input.write_equilibration {
        output.row("equilibration/samples", &samples_row(ens, 0));
    }
    if cycle == ninit && input.number_of_cycles > ninit && input.write_results {
        output.row("production/samples", &samples_row(ens, 0));
    }
}

/// The end-of-stage tables by path `<stage>/<name>`: those of the
/// samplers and of the NEMD. Prints the NEMD result and the averages of
/// the production.
fn end_tables(
    ens: &mut Ensemble,
    samplers: [&Samplers; 2],
    dynamics: Option<&Dynamics>,
) -> Vec<(String, Table)> {
    let mut tables: Vec<(String, Table)> = samplers.iter().flat_map(|s| s.tables(ens)).collect();
    if let Some(dynamics) = dynamics
        && let Some(nemd) = &dynamics.nemd
    {
        nemd.finish(&mut ens.systems[0]);
        let stages = [
            ("equilibration", dynamics.nemd_equilibration.as_ref()),
            ("production", Some(nemd)),
        ];
        for (stage, nemd) in stages {
            let Some(nemd) = nemd else { continue };
            let nemd_tables = nemd.tables(&ens.systems[0]);
            if stage == "production" {
                report::header("NEMD");
                report::print_row_table(&nemd_tables[1].1);
            }
            tables.extend(
                nemd_tables
                    .into_iter()
                    .map(|(name, table)| (format!("{stage}/{name}"), table)),
            );
        }
    }
    tables.extend(
        report::coordination_table(ens).map(|t| ("production/coordination".to_string(), t)),
    );
    report::header("Averages");
    let mut averages = report::BoxTable::new(ens.nbox());
    for (name, table) in &tables {
        if matches!(name.as_str(), "production/averages" | "production/widom") {
            averages.columns_of(table);
        }
    }
    averages.print();
    tables
}

/// Run the simulation of `settings`.
///
/// # Panics
///
/// On the I/O errors of the input and output files and on a restart file
/// that does not fit the input.
pub fn run(settings: &Settings) {
    let input = &settings.input;
    let md = input.simulation_type == SimulationType::MolecularDynamics;
    let seed = input.random_seed.unwrap_or_else(time_seed);
    let json = input.record(seed);
    report::header("Input");
    println!("{json}");

    let mut ens = initial_ensemble(settings, seed);
    let mut dynamics = md.then(|| Dynamics::new(input, &mut ens));
    report::header("Initial State");
    report::print_state(&ens);

    let mut output = create_output(input, &ens, json);
    let ninit = input.number_of_equilibration_cycles;
    let nprod = input.number_of_cycles - ninit;
    let mut equilibration_samplers = Samplers::new(input, &ens, "equilibration", ninit);
    let mut samplers = Samplers::new(input, &ens, "production", nprod);
    let mut block = report::BlockAverages::new(&ens, input.print_frequency);

    for sys in &mut ens.systems {
        sys.vcoord = sys.coordination_virial();
    }
    stage_boundary(&mut output, input, &ens, 0);
    let mut clock = std::time::Instant::now();
    for cycle in 1..=input.number_of_cycles {
        let equilibration = cycle <= ninit;
        // A molecular dynamics cycle is one time step.
        if let Some(dynamics) = &mut dynamics {
            dynamics.cycle(&mut ens, input, cycle);
        } else {
            for _ in 0..20.max(ens.npart()) {
                if let Some(mv) = ens.select_move() {
                    ens.attempt(mv);
                }
            }
            if equilibration && input.adjust_move_sizes {
                ens.adjust_steps();
            }
        }
        for sys in &mut ens.systems {
            sys.vcoord = sys.coordination_virial();
        }
        if equilibration {
            equilibration_samplers.sample(&mut ens, cycle);
            if input.write_equilibration && cycle.is_multiple_of(input.equilibration_frequency) {
                output.row("equilibration/samples", &samples_row(&ens, cycle));
            }
        } else {
            let production = cycle - ninit;
            if production == 1 {
                report::header("Production");
                println!("{}", block.header());
            }
            if let Some(line) = block.add(&ens, cycle) {
                println!("{line}");
            }
            samplers.sample(&mut ens, production);
            if input.write_results && production.is_multiple_of(input.results_frequency) {
                output.row("production/samples", &samples_row(&ens, production));
            }
        }
        let (stage, stage_cycle) = if equilibration {
            ("equilibration", cycle)
        } else {
            ("production", cycle - ninit)
        };
        if input.write_trajectory && stage_cycle.is_multiple_of(input.trajectory_frequency) {
            output.trajectory_frame(&ens, stage, stage_cycle);
        }
        stage_boundary(&mut output, input, &ens, cycle);
        if cycle == ninit {
            report::header("Equilibration");
            let seconds = clock.elapsed().as_secs_f64();
            if md {
                report::print_timesteps(seconds, ninit);
            } else {
                report::print_moves(&ens, seconds, ninit, input.adjust_move_sizes);
                ens.reset_move_counts();
            }
            clock = std::time::Instant::now();
        }
    }
    let seconds = clock.elapsed().as_secs_f64();
    if let Some(line) = block.finish(input.number_of_cycles) {
        println!("{line}");
    }

    let tables = end_tables(
        &mut ens,
        [&equilibration_samplers, &samplers],
        dynamics.as_ref(),
    );
    output.finish(&ens, &tables, input.output_format.csv());
    write_final_coordinates(&ens, &input.final_coordinate_file);

    report::header(if md { "Timesteps" } else { "Moves" });
    if md {
        report::print_timesteps(seconds, input.number_of_cycles - ninit);
    } else {
        report::print_moves(&ens, seconds, input.number_of_cycles - ninit, false);
    }
    report::header("Final State");
    report::print_state(&ens);
    report::header("Energy Check");
    report::print_energy_check(&ens);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::lj;

    /// A restart file written by hand: `with_velocities` adds a
    /// `velocities:R:3` column.
    fn restart_file(name: &str, with_velocities: bool) -> String {
        let path =
            std::env::temp_dir().join(format!("mc_restart_{}_{name}.extxyz", std::process::id()));
        let path = path.to_string_lossy().into_owned();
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
            let read: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.velocity).collect();
            assert_eq!(read, velocities);
        }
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
}
