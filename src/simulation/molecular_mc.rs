//! The Monte Carlo run of rigid molecules: one component with `Sites`
//! and the `Anchor` potential (`Settings::molecules`) in the NVT
//! ensemble. The moves are those of [`MoleculeMc`]: the translation
//! (`Translation`), the axis rotation (`Rotation`), the reorientation
//! (`Reorientation`), the AVBMC in- and out-moves (`AVBMC`) and the
//! hybrid Monte Carlo/molecular dynamics move of the whole box
//! (`HybridMC`: RATTLE trajectories, `FixedSteps` or `MaximumSteps` long),
//! with the weights and first steps of their blocks (a move without its
//! block does not run). A cycle is N trial moves, N the number of
//! molecules; a hybrid trial costs about as many force passes as it has
//! time steps, so its weight is usually far below the others. In the
//! equilibration the maximum displacement and angle adjust towards 50%
//! acceptance and the hybrid time step towards 65% after every cycle
//! (`AdjustMoveSizes`); the production starts with fresh move counts and
//! frozen steps.
//!
//! The run follows that of the molecular dynamics (`super::molecular`):
//! the equilibration and production stages, the `samples` rows, the
//! block averages on stdout, the trajectory frames, the `averages` table
//! of each stage, the final state, the stop requests and the roll-back
//! of a failed cycle to the last restart point; the stdout report adds
//! the acceptance of every move, as the runs of point particles do. The
//! quantities ([`QUANTITIES`]) are per molecule: the potential energy
//! (the running energy of the moves), the molecular virial, the pressure
//! `P = N k T / V + tr W_mol / 3V` (the ideal term of the NVT ensemble,
//! `W_mol` the virial of the molecular pressure, `crate::md::pressure`)
//! and the dimer fraction: the fraction of the molecules with another
//! core within the bonded radius of AVBMC. They are taken only at an
//! observed cycle (a samples row, the averages, a stdout line, a
//! trajectory frame or the end of a stage): the virial costs a force
//! pass with a fresh neighbor list and the dimer fraction a pass over
//! the cell list of the moves, together about the cost of one cycle.
//!
//! `Sampling.Clusters` samples the cores as in the molecular dynamics
//! (`super::molecular`): the cluster sizes, the bond lengths and, with
//! `PatchContacts`, the patch contacts of the bonds, at its cycles; a
//! clusters cycle is an observed one, so the bonds are searched in the
//! list of the fresh force pass. The time correlations have no meaning
//! here and validation refuses them.
//!
//! **The start.** A fresh run places the molecules as the molecular
//! dynamics does. A restart reads the cores with their images and the
//! bonds of the `final_state` of the `output.h5` of a run of rigid
//! molecules (Monte Carlo or molecular dynamics, whose velocities it
//! ignores), the random stream and, from a Monte Carlo file, the
//! adjusted steps. The `final_state` of this run holds no velocities: a
//! molecular dynamics run restarting from it draws them at
//! `ExternalTemperature`, so molecular dynamics can follow a Monte Carlo
//! equilibration.

use super::molecular::{
    MIN_CORE_DISTANCE, PATCH_NAME, box1, boxless, cluster_tables, read_restart_molecules,
    stage_clusters, stage_index, wrap, write_cluster_snapshots,
};
use super::report::{self, BoxTable};
use super::status::{RunEnd, RunStatus, Stop};
use super::{CycleRun, Stage, resume_random_stream, run_cycles, stage};
use crate::input::{Molecules, SimulationInput, SystemInput};
use crate::io::output::{
    BONDS, BoxSites, HYBRID_MC_STEP, Output, OutputSpec, ROTATION_STEP, RunState, TRANSLATION_STEP,
    check_final_coordinates, write_final_coordinates, write_particles, write_triples,
};
use crate::io::table::Table;
use crate::md::anchor_forces::trace;
use crate::md::{AnchorForces, MoleculeStore};
use crate::moves::TrialMove;
use crate::moves::molecule_mc::{BONDED_RADIUS_SIGMA, MoleculeMc, MoleculeMcSettings};
use crate::moves::molecule_mc::{CONCENTRATION, TARGET_ACCEPTANCE};
use crate::neighbors::MD_SKIN;
use crate::random::Generator;
use crate::sampling::blocks::{Blocks, box_statistics_table};
use crate::sampling::clusters::sites::MoleculeCores;
use crate::sampling::{Clusters, Every};
use crate::units;
use hdf5_pure::AttrValue;

/// The quantities of a state, one column per box (`{}` the box, as in
/// `report::BoxColumn`), in the order of [`MolecularMc::observe`].
pub const QUANTITIES: [&str; 5] = [
    "density_box{}_kg_per_m3",
    "potential_energy_per_particle_box{}_K",
    "virial_per_particle_box{}_K",
    "pressure_box{}_Pa",
    "dimer_fraction_box{}",
];

/// The quantities of the stdout block averages, as positions in
/// [`QUANTITIES`]: the density, the energy and the pressure, as for the
/// point particles, and the dimer fraction.
const BLOCK_QUANTITIES: [usize; 4] = [0, 1, 3, 4];

/// The positions in [`QUANTITIES`] of the potential energy and the
/// virial (the energy check).
const POTENTIAL_ENERGY: usize = 1;
const VIRIAL: usize = 2;

/// The rigid molecules of a Monte Carlo run with their moves, the force
/// pass of the pressure and the random stream.
pub struct MolecularMc {
    /// The component name: the name of the cores.
    name: String,
    store: MoleculeStore,
    moves: MoleculeMc,
    /// The force pass of the virial.
    forces: AnchorForces,
    rng: Generator,
    /// `ExternalTemperature` in Kelvin.
    temperature: f64,
}

/// The settings of the moves of `input` for the rigid molecules with the
/// anchor potential of `molecules`: the defaults of [`MoleculeMc`] for an
/// absent `AVBMC` block (whose bonded radius is also the bond criterion
/// of the dimer fraction).
fn move_settings(input: &SimulationInput, molecules: &Molecules) -> MoleculeMcSettings {
    let avbmc = input.systems[0].avbmc;
    MoleculeMcSettings {
        temperature: input.external_temperature,
        bonded_radius: avbmc.map_or(BONDED_RADIUS_SIGMA * molecules.potential.sigma(), |a| {
            a.bonded_radius(&molecules.potential)
        }),
        concentration: avbmc.map_or(CONCENTRATION, |a| a.concentration()),
        target_acceptance: TARGET_ACCEPTANCE,
    }
}

/// Set the weights and first steps of the moves of `moves` from the move
/// blocks of `system`; a move without its block gets the weight 0.
fn set_moves(moves: &mut MoleculeMc, system: &SystemInput) {
    let weight = |w: Option<f64>| w.unwrap_or(0.0);
    let translation = system.translation;
    moves.translation = TrialMove::new(
        weight(translation.map(|t| t.probability)),
        translation.map_or(0.0, |t| t.maximum_displacement),
    );
    let rotation = system.rotation;
    moves.rotation = TrialMove::new(
        weight(rotation.map(|r| r.probability)),
        rotation.map_or(0.0, |r| r.maximum_angle),
    );
    moves.reorientation = TrialMove::new(weight(system.reorientation.map(|r| r.probability)), 0.0);
    moves.avbmc_in = TrialMove::new(weight(system.avbmc.map(|a| a.in_probability)), 0.0);
    moves.avbmc_out = TrialMove::new(weight(system.avbmc.map(|a| a.out_probability)), 0.0);
    if let Some(h) = system.hybrid_mc {
        moves.hybrid = TrialMove::new(h.probability, h.time_step);
        moves.hybrid_length = h.length();
    } else {
        moves.hybrid.weight = 0.0;
    }
}

/// Continue the adjusted steps of the Monte Carlo run that wrote the
/// restart file `file`; the steps of a molecular dynamics file (none)
/// and of a move the earlier run did not make (0) stay the input's.
///
/// # Panics
///
/// On an unreadable `output.h5`.
fn resume_steps(moves: &mut MoleculeMc, file: &str) {
    let read = |key: &str| {
        crate::io::h5::read_f64_attr(file, "final_state/box1", key)
            .unwrap_or_else(|e| panic!("{e}"))
    };
    let mut resumed = false;
    for (m, key) in [
        (&mut moves.translation, TRANSLATION_STEP),
        (&mut moves.rotation, ROTATION_STEP),
        (&mut moves.hybrid, HYBRID_MC_STEP),
    ] {
        if let Some(step) = read(key).filter(|&s| m.weight > 0.0 && s > 0.0) {
            m.max_step = step;
            resumed = true;
        }
    }
    if resumed {
        println!("The move steps continue from {file}");
    }
}

impl MolecularMc {
    /// The molecules of `input` (seeded with `seed`) at the start of the
    /// run, with their moves.
    ///
    /// # Panics
    ///
    /// When the box has no room for the molecules (see
    /// [`MoleculeStore::insert_random_apart`]), on a restart file that
    /// does not fit the input (see `read_restart_molecules`) and on
    /// settings [`MoleculeMc::new`] refuses (a bonded radius beyond half
    /// the box).
    pub fn new(input: &SimulationInput, molecules: &Molecules, seed: u32) -> MolecularMc {
        let potential = molecules.potential;
        let mut rng = Generator::new(input.random_generator, seed);
        let store = if let Some(file) = &input.restart_file {
            let (store, _velocities) =
                read_restart_molecules(file, molecules).unwrap_or_else(|e| panic!("{e}"));
            println!("The molecules continue from {file}");
            resume_random_stream(&mut rng, input, file);
            store
        } else {
            let mut store = MoleculeStore::new(input.systems[0].box_lengths, vec![molecules.sites]);
            let count = input.components[0].create_number_of_molecules;
            let closest = MIN_CORE_DISTANCE * potential.sigma();
            store
                .insert_random_apart(count, 0, closest, &mut rng)
                .unwrap_or_else(|e| panic!("{e}"));
            store
        };
        let mut moves = MoleculeMc::new(potential, move_settings(input, molecules), &store)
            .unwrap_or_else(|e| panic!("{e}"));
        set_moves(&mut moves, &input.systems[0]);
        if let Some(file) = &input.restart_file {
            resume_steps(&mut moves, file);
        }
        MolecularMc {
            name: molecules.name.clone(),
            store,
            moves,
            forces: AnchorForces::new(potential, MD_SKIN),
            rng,
            temperature: input.external_temperature,
        }
    }

    /// One cycle: N trial moves.
    fn cycle(&mut self) {
        for _ in 0..self.store.len() {
            self.moves.step(&mut self.store, &mut self.rng);
        }
    }

    /// The values of [`QUANTITIES`] of the current state, with a force
    /// pass for the virial.
    fn observe(&mut self) -> [f64; QUANTITIES.len()] {
        // The moves do not track the drift of the cores the freshness of
        // the list needs: a fresh list for every pass.
        self.forces.invalidate();
        let store = &mut self.store;
        store.compute_site_forces(&mut self.forces.force_field());
        let virial = trace(&self.forces.virials(store).molecular);
        let n = store.len().max(1) as f64;
        let volume: f64 = store.length().iter().product();
        let pressure = (n * self.temperature + virial / 3.0) / volume;
        [
            store.density(),
            self.moves.energy() / n,
            virial / n,
            units::kelvin_per_a3_to_pressure_pa(pressure),
            self.moves.bonded_fraction(store),
        ]
    }

    /// The molecules as the clusters sampler reads them: by their cores,
    /// through the list of the last force pass (that of
    /// [`MolecularMc::observe`]).
    fn cluster_sites(&self) -> MoleculeCores<'_> {
        MoleculeCores::new(&self.store, &self.forces)
    }

    /// The box, the molecules and [`QUANTITIES`] of the current state.
    fn print_state(&mut self) {
        let mut t = BoxTable::new(1);
        for (k, axis) in ["x", "y", "z"].into_iter().enumerate() {
            t.row(&format!("box_{axis}_A"), &[self.store.length()[k]]);
        }
        t.row("particles", &[self.store.len() as f64]);
        for (name, value) in QUANTITIES.iter().zip(self.observe()) {
            t.row(&boxless(name), &[value]);
        }
        t.print();
    }

    /// The energy check: the running energy of the moves against the
    /// sum over all pairs, and the virial of the list pass against a
    /// pass over all pairs, per molecule.
    fn print_energy_check(&mut self) {
        let n = self.store.len().max(1) as f64;
        let running = self.observe();
        let (_, virials) = self.forces.full_scan(&self.store);
        let full_energy = self.moves.total_energy(&self.store);
        let mut t = BoxTable::new(1);
        for (name, full, k) in [
            ("potential_energy", full_energy / n, POTENTIAL_ENERGY),
            ("virial", trace(&virials.molecular) / n, VIRIAL),
        ] {
            t.row(&format!("{name}_per_particle_K"), &[full]);
            t.row(&format!("{name}_per_particle_running_K"), &[running[k]]);
            t.row(
                &format!("{name}_diff_percent"),
                &[report::diff_percent(running[k], full)],
            );
        }
        t.print();
    }

    /// The moves of a stage of `cycles` cycles that took `seconds`
    /// (`stage` empty for the production), `adjusted` with the step
    /// adjustments.
    fn print_moves(&self, stage: &str, seconds: f64, cycles: usize, adjusted: bool) {
        report::header(format!("{stage} Moves").trim_start());
        let m = &self.moves;
        let moves: Vec<(String, String, &TrialMove)> = [
            ("translation", &m.translation),
            ("rotation", &m.rotation),
            ("reorientation", &m.reorientation),
            ("avbmc_in", &m.avbmc_in),
            ("avbmc_out", &m.avbmc_out),
            ("hybrid_mc", &m.hybrid),
        ]
        .into_iter()
        .map(|(name, m)| (name.to_string(), "1".to_string(), m))
        .collect();
        report::print_move_table(&moves, seconds, cycles, adjusted);
    }

    /// The cores as the particles of a state: positions and images.
    fn cores(&self) -> BoxSites {
        let store = &self.store;
        let n = store.len();
        BoxSites {
            length: store.length(),
            names: vec![self.name.clone(); n],
            positions: (0..n).map(|i| store.core_position(i)).collect(),
            images: (0..n).map(|i| store.core_image(i)).collect(),
            species: vec![0; n],
            velocities: None,
        }
    }
}

impl RunState for MolecularMc {
    fn nbox(&self) -> usize {
        1
    }

    /// The cores, then the patches, each wrapped into the box with its
    /// own image.
    fn sites(&self, _b: usize) -> BoxSites {
        let store = &self.store;
        let mut sites = self.cores();
        for i in 0..store.len() {
            let (position, image) = wrap(store.patch_unwrapped(i), store.length());
            sites.names.push(PATCH_NAME.to_string());
            sites.positions.push(position);
            sites.images.push(image);
            sites.species.push(0);
        }
        sites
    }

    /// The cores as the particles of `box1`, with the bond vectors
    /// beside them; no velocities.
    fn write_state(&self, root: &hdf5_pure::Group, group: &str) -> Result<(), hdf5_pure::Error> {
        root.create_group(group)?;
        let path = format!("{group}/box1");
        write_particles(root, &path, &self.cores())?;
        write_triples(root, &path, BONDS, self.store.bonds())
    }

    /// The random state on `final_state`, the steps of the translation,
    /// the rotation and the hybrid move on its box.
    fn write_restart_attributes(&self, root: &hdf5_pure::Group) -> Result<(), hdf5_pure::Error> {
        root.group("final_state")?
            .set_attr("random_state", AttrValue::String(self.rng.state()))?;
        let group = root.group("final_state/box1")?;
        group.set_attr(
            TRANSLATION_STEP,
            AttrValue::F64(self.moves.translation.max_step),
        )?;
        group.set_attr(ROTATION_STEP, AttrValue::F64(self.moves.rotation.max_step))?;
        group.set_attr(HYBRID_MC_STEP, AttrValue::F64(self.moves.hybrid.max_step))
    }
}

/// The `averages` table of a stage: the block averages of
/// [`QUANTITIES`], taken every `Sampling.Averages.Frequency`-th cycle of
/// the stage (none when the stage is shorter than that).
struct StageAverages {
    frequency: Option<usize>,
    blocks: Blocks,
    samples: usize,
}

impl StageAverages {
    fn new(frequency: usize, cycles: usize) -> StageAverages {
        StageAverages {
            frequency: (frequency <= cycles).then_some(frequency),
            blocks: Blocks::new(QUANTITIES.len()),
            samples: 0,
        }
    }

    /// Whether the averages sample at cycle `cycle` of the stage.
    fn due(&self, cycle: usize) -> bool {
        self.frequency.is_some_and(|f| cycle.is_multiple_of(f))
    }

    fn add(&mut self, values: &[f64]) {
        self.blocks.add(values);
        self.samples += 1;
    }

    /// The table, a `mean` and a `std` row, once the stage sampled.
    fn table(&self) -> Option<Table> {
        let mut names = vec!["box".to_string()];
        names.extend(QUANTITIES.iter().map(|name| boxless(name)));
        (self.samples > 0).then(|| {
            box_statistics_table(&names, std::slice::from_ref(&self.blocks), |n, sums| {
                sums.iter().map(|s| s / n).collect()
            })
        })
    }
}

/// The restart point of a failed run: the molecules and their moves
/// after the last trajectory cycle (every observed cycle without a
/// trajectory), the start before the first.
struct Checkpoint {
    cycle: usize,
    store: MoleculeStore,
    moves: MoleculeMc,
}

/// A Monte Carlo run of rigid molecules between its setup and its close
/// (the counterpart of `super::molecular::MolecularRun`).
struct MolecularMcRun<'a> {
    input: &'a SimulationInput,
    state: MolecularMc,
    output: Output,
    averages: [StageAverages; 2],
    /// The clusters sampler of each stage (`Sampling.Clusters`).
    clusters: [Option<Every<Clusters>>; 2],
    block: report::BlockAverages,
    clock: std::time::Instant,
    checkpoint: Checkpoint,
}

/// The `samples` table of each stage: the cycle and [`QUANTITIES`].
fn samples_table() -> Table {
    let mut names = vec!["cycle".to_string()];
    names.extend(QUANTITIES.iter().map(|name| box1(name)));
    Table::new(&names, &["cycle"])
}

/// The `samples` row of cycle `cycle` of its stage with the values
/// `values` of [`QUANTITIES`].
fn samples_row(cycle: usize, values: &[f64]) -> Vec<f64> {
    let mut row = vec![cycle as f64];
    row.extend_from_slice(values);
    row
}

impl MolecularMcRun<'_> {
    /// Run cycle `cycle`: the moves, the step adjustment of the
    /// equilibration and at an observed cycle (a samples row, the
    /// averages, a clusters sample, a stdout line, a trajectory frame or
    /// the end of a stage) the quantities, then the clusters sample; then
    /// the end of the equilibration. Returns whether the cycle is a restart
    /// point (as `super::Cycles`).
    fn advance(&mut self, cycle: usize) -> bool {
        let input = self.input;
        let equilibration_cycles = input.number_of_equilibration_cycles;
        let (stage, stage_cycle) = stage(input, cycle);
        self.state.cycle();
        if stage == Stage::Equilibration && input.adjust_move_sizes() {
            self.state.moves.adjust_steps();
        }
        let (samples_output, samples_path) = match stage {
            Stage::Equilibration => (
                input.output.equilibration_samples.as_ref(),
                "equilibration/samples",
            ),
            Stage::Production => (
                input.output.production_samples.as_ref(),
                "production/samples",
            ),
        };
        let samples_due = samples_output.is_some_and(|s| stage_cycle.is_multiple_of(s.frequency));
        let averages_due = self.averages[stage_index(stage)].due(stage_cycle);
        let clusters_due = self.clusters[stage_index(stage)]
            .as_ref()
            .is_some_and(|c| c.is_due(stage_cycle));
        let trajectory = input.output.trajectory.as_ref();
        let trajectory_cycle = trajectory.is_some_and(|t| stage_cycle.is_multiple_of(t.frequency));
        let stage_end = cycle == equilibration_cycles || cycle == input.total_cycles();
        let observed = samples_due
            || averages_due
            || clusters_due
            || self.block.due(stage_cycle)
            || trajectory_cycle
            || stage_end;
        if observed {
            let values = self.state.observe();
            self.block.add_values(&BLOCK_QUANTITIES.map(|k| values[k]));
            if averages_due {
                self.averages[stage_index(stage)].add(&values);
            }
            if samples_due {
                self.output
                    .row(samples_path, &samples_row(stage_cycle, &values));
            }
        }
        let clusters = self.clusters[stage_index(stage)].as_mut();
        if let Some(clusters) = clusters.and_then(|c| c.due(stage_cycle)) {
            clusters.sample_box(0, &mut self.state.cluster_sites());
        }
        if self.block.due(stage_cycle) {
            println!("{}", self.block.close(stage_cycle));
        }
        if trajectory_cycle {
            self.output
                .trajectory_frame(&self.state, stage, stage_cycle);
        }
        self.stage_boundary(cycle);
        if cycle == equilibration_cycles {
            if let Some(line) = self.block.finish(equilibration_cycles) {
                println!("{line}");
            }
            self.state.print_moves(
                "Equilibration",
                self.clock.elapsed().as_secs_f64(),
                equilibration_cycles,
                input.adjust_move_sizes(),
            );
            self.state.moves.reset_move_counts();
            self.start_stage("Production");
            self.clock = std::time::Instant::now();
        }
        if trajectory.is_some() {
            trajectory_cycle
        } else {
            observed
        }
    }

    /// After cycle `cycle` (0: the start of the run): the final state of
    /// the equilibration at its end, and the cycle-0 row of the stage
    /// that starts there (as `super::stage_boundary`).
    fn stage_boundary(&mut self, cycle: usize) {
        let input = self.input;
        let equilibration_cycles = input.number_of_equilibration_cycles;
        if cycle == equilibration_cycles && equilibration_cycles > 0 {
            self.output.equilibration_end(&self.state);
        }
        let starts = [
            (
                cycle == 0 && equilibration_cycles > 0,
                input.output.equilibration_samples.is_some(),
                "equilibration/samples",
            ),
            (
                cycle == equilibration_cycles,
                input.output.production_samples.is_some(),
                "production/samples",
            ),
        ];
        for (starts_here, written, path) in starts {
            if starts_here && written {
                let row = samples_row(0, &self.state.observe());
                self.output.row(path, &row);
            }
        }
    }

    /// Open the stdout section `title` of a stage: the header of its
    /// block averages and the line of its cycle 0.
    fn start_stage(&mut self, title: &str) {
        report::header(title);
        println!("{}", self.block.header());
        let values = self.state.observe();
        println!(
            "{}",
            self.block.line(0, &BLOCK_QUANTITIES.map(|k| values[k]))
        );
    }

    /// Close the run that ended as `end` after cycle `completed`, as
    /// `super::Cycles::close`: the files first, then the reports.
    fn close(mut self, end: &RunEnd, completed: usize) {
        let input = self.input;
        let equilibration_cycles = input.number_of_equilibration_cycles;
        let (_, stage_cycle) = stage(input, completed);
        let seconds = self.clock.elapsed().as_secs_f64();
        let mut tables: Vec<(String, Table)> = [Stage::Equilibration, Stage::Production]
            .into_iter()
            .filter_map(|s| {
                let table = self.averages[stage_index(s)].table()?;
                Some((s.path("averages"), table))
            })
            .collect();
        tables.extend(cluster_tables(&self.clusters));
        self.output.finish(&self.state, &tables, end);
        write_cluster_snapshots(&self.clusters);
        write_final_coordinates(&self.state, &input.output.final_coordinate_file);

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
        let state = &mut self.state;
        if completed < equilibration_cycles {
            state.print_moves(
                "Equilibration",
                seconds,
                completed,
                input.adjust_move_sizes(),
            );
        }
        report::header("Averages");
        let mut averages = BoxTable::new(1);
        if let Some((_, table)) = tables
            .iter()
            .find(|(name, _)| name == "production/averages")
        {
            averages.columns_of(table);
        }
        averages.print();
        if end.production_cycles > 0 {
            state.print_moves("", seconds, end.production_cycles, false);
        }
        report::header("Final State");
        state.print_state();
        report::header("Energy Check");
        state.print_energy_check();
        report::header("Status");
        report::print_status(end, equilibration_cycles, input.number_of_cycles);
    }
}

impl CycleRun for MolecularMcRun<'_> {
    fn cycle(&mut self, cycle: usize) -> bool {
        self.advance(cycle)
    }

    fn keep(&mut self, cycle: usize) {
        self.checkpoint.cycle = cycle;
        self.checkpoint.store.clone_from(&self.state.store);
        self.checkpoint.moves.clone_from(&self.state.moves);
    }

    fn roll_back(&mut self) -> usize {
        self.state.store.clone_from(&self.checkpoint.store);
        self.state.moves.clone_from(&self.checkpoint.moves);
        self.checkpoint.cycle
    }
}

/// Run the Monte Carlo of the rigid molecules of `molecules` as `input`
/// says (`seed` the seed of the run, `json` its input record) until the
/// last cycle, a stop request of `stop` or an illegal state, and close
/// the run (see `super::run`).
///
/// # Panics
///
/// On the I/O errors of the output files, a box without room for the
/// molecules and a restart file that does not fit the input.
pub fn run(
    input: &SimulationInput,
    molecules: &Molecules,
    seed: u32,
    json: String,
    stop: &Stop,
) -> RunEnd {
    let mut state = MolecularMc::new(input, molecules, seed);
    report::header("Initial State");
    println!("instruction_set      : {}", report::instruction_set());
    state.print_state();

    check_final_coordinates(&state, &input.output.final_coordinate_file);
    let tables = [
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
    .map(|(name, _)| (name, samples_table()))
    .collect();
    let output = Output::create(
        &OutputSpec {
            csv: input.output.format.csv(),
            hdf5: input.output.format.hdf5(),
            tables,
            trajectory: input
                .output
                .trajectory
                .as_ref()
                .map(|t| (t.file.as_str(), t.unwrapped)),
            input_json: json,
        },
        &state,
    );
    let frequency = input.sampling.averages.frequency;
    let equilibration_cycles = input.number_of_equilibration_cycles;
    let mut run = MolecularMcRun {
        input,
        output,
        averages: [
            StageAverages::new(frequency, equilibration_cycles),
            StageAverages::new(frequency, input.number_of_cycles),
        ],
        clusters: [Stage::Equilibration, Stage::Production]
            .map(|s| stage_clusters(input, s, state.store.len(), &molecules.potential)),
        block: report::BlockAverages::of_names(
            BLOCK_QUANTITIES
                .iter()
                .map(|&k| box1(QUANTITIES[k]))
                .collect(),
            input.output.print_frequency,
        ),
        clock: std::time::Instant::now(),
        checkpoint: Checkpoint {
            cycle: 0,
            store: state.store.clone(),
            moves: state.moves.clone(),
        },
        state,
    };
    run.stage_boundary(0);
    run.start_stage(if equilibration_cycles > 0 {
        "Equilibration"
    } else {
        "Production"
    });
    let (end, completed) = run_cycles(&mut run, input, stop);
    run.close(&end, completed);
    end
}
