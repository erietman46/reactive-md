//! What a run prints and writes besides the cycle loop: the settings
//! header, the trajectory frames, the output tables (CSV / HDF5), the
//! final coordinates, and the end-of-run energy check.
//!
//! The stdout report is sectioned ([`header`]) and its per-box outputs
//! are tables ([`BoxTable`]): a header row (`Quantity`, `Unit`, one
//! `Box n` column per system, `Description`), then one aligned row per
//! quantity. A single-box run has only the `Box 1` column and nothing
//! about box 2.

use crate::input::{FileSpec, OutputFormat, Settings};
use crate::io::coords;
use crate::io::table::Table;
use crate::neighbors::WalkMode;
use crate::system::{Acceptance, Ensemble, System};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Duration;

/// Print a section header of the stdout report: the title centered in
/// a 60-character `=` rule, set off by a blank line before it.
pub fn header(title: &str) {
    println!();
    println!("{:=^60}", format!(" {title} "));
}

/// One value of a table column ([`BoxTable`]): integral counts plain,
/// everything else with six decimals, and the very small and very
/// large numbers in scientific notation (the energy-check differences
/// live around 1e-13); NaN prints as `n/a` (an undefined relative
/// difference, see [`diff_percent`]). The values are rounded for
/// reading ([`rounded`](crate::io::table::rounded)); the exact numbers
/// are in `output.h5` - the stdout table and the CSV files are for the
/// eye.
fn table_value(x: f64) -> String {
    if x.is_nan() {
        "n/a".to_string()
    } else if (x - x.trunc()).abs() < f64::EPSILON && x.abs() < 1.0e10 {
        format!("{x:.0}")
    } else {
        crate::io::table::rounded(x)
    }
}

/// The per-box table of one section of the stdout report: a header row
/// (`Quantity`, `Unit`, one `Box n` column per system, `Description`)
/// and one row per quantity, every column vertically aligned - the
/// values right-aligned in one fixed width per table. A single-box run
/// has only the `Box 1` column and nothing about box 2.
pub struct BoxTable {
    /// The header over the value columns: `Box 1`, `Box 2`.
    box_headers: Vec<String>,
    /// The rows: (quantity, unit, one value per box, description); a
    /// unit may be empty (a dimensionless quantity).
    rows: Vec<(String, String, Vec<f64>, String)>,
}

impl BoxTable {
    /// An empty table with one value column per box.
    pub fn new(nbox: usize) -> BoxTable {
        BoxTable {
            box_headers: (0..nbox).map(|b| format!("Box {}", b + 1)).collect(),
            rows: Vec::new(),
        }
    }

    /// Append one row: the `quantity` in its `unit` (empty for a
    /// dimensionless one), one `value` per box, and a short
    /// `description`.
    pub fn row(&mut self, quantity: &str, unit: &str, values: &[f64], description: &str) {
        self.rows.push((
            quantity.to_string(),
            unit.to_string(),
            values.to_vec(),
            description.to_string(),
        ));
    }

    /// Write the table to `out`: the header row, a rule of the table's
    /// own width, then one aligned row per quantity. The column widths
    /// follow the widest cell of each column.
    pub fn write(&self, out: &mut dyn Write) {
        // The values, formatted once, and the column widths: quantity
        // and unit left-aligned, the box columns right-aligned.
        let values: Vec<Vec<String>> = self
            .rows
            .iter()
            .map(|(_, _, v, _)| v.iter().map(|&x| table_value(x)).collect())
            .collect();
        let pad = 2;
        let q_width = self
            .rows
            .iter()
            .map(|r| r.0.len())
            .max()
            .unwrap_or(0)
            .max("Quantity".len())
            + pad;
        let u_width = self
            .rows
            .iter()
            .map(|r| r.1.len())
            .max()
            .unwrap_or(0)
            .max("Unit".len())
            + pad;
        let b_width = self
            .box_headers
            .iter()
            .map(String::len)
            .chain(values.iter().flatten().map(String::len))
            .max()
            .unwrap_or(0)
            + pad;

        // The header row, then a rule of the table's own width.
        let mut header = format!("{:<q_width$}{:<u_width$}", "Quantity", "Unit");
        for h in &self.box_headers {
            let _ = write!(header, "{h:>b_width$}");
        }
        header += &" ".repeat(pad);
        header += "Description";
        writeln!(out, "{header}").unwrap();
        writeln!(out, "{}", "-".repeat(header.len())).unwrap();

        // The rows.
        for (row, values) in self.rows.iter().zip(&values) {
            let (quantity, unit, _, description) = row;
            let mut line = format!("{quantity:<q_width$}{unit:<u_width$}");
            for v in values {
                let _ = write!(line, "{v:>b_width$}");
            }
            line += &" ".repeat(pad);
            line += description;
            writeln!(out, "{line}").unwrap();
        }
    }
}

/// The values of `get` for every box of the ensemble, one per box: the
/// row of a side-by-side table ([`BoxTable::row`]).
pub fn per_box<F: Fn(&System) -> f64>(ens: &Ensemble, get: F) -> Vec<f64> {
    ens.systems.iter().map(get).collect()
}

/// The relative difference `|sim - exact| / |exact|` in percent: 0 when
/// both agree exactly, NaN when the exact value is 0 (an empty box, or
/// no pair inside the cut-off) and a percentage is undefined - the
/// running total then holds only round-off from adding and removing
/// particles. The table rows print NaN as `n/a`.
pub fn diff_percent(sim: f64, exact: f64) -> f64 {
    let diff = (sim - exact).abs();
    if exact == 0.0 {
        if diff == 0.0 { 0.0 } else { f64::NAN }
    } else {
        100.0 * diff / exact.abs()
    }
}

/// Print the run settings (after the ensemble header), with the move
/// probabilities normalized. The summary is complete: every setting of
/// the input file - the components with their full force fields, the
/// files and their formats, the seed the RNG actually runs with - so
/// the stdout alone characterizes the run (the exact numbers, and the
/// initial configuration itself, are in `output.h5`).
pub fn print_settings(input: &Settings, seed: u32, pdisp: f64, pswap: f64, pvol: f64) {
    println!("Ncycle               : {}", input.ncycle);
    println!("Ninit                : {}", input.ninit);
    println!("Linit                : {}", input.initialize_from_scratch);
    println!("Sample Frequency     : {}", input.sample_frequency);
    println!("Trajectory Frequency : {}", input.trajectory_frequency);
    println!("Random Seed          : {seed}");
    println!("Temp                 : {} K", input.temp);
    println!("Iens                 : {}", input.ensemble.name());
    println!("External Pressure    : {} Pa", input.press);
    println!("Box 1 (input)        : {} A", input.box1);
    if input.ensemble.is_gibbs() {
        println!("Box 2 (input)        : {} A", input.box2);
    }
    for ((comp, &npart), &fugacity) in input
        .components
        .iter()
        .zip(&input.nparts)
        .zip(&input.fugacities)
    {
        println!("Component            : {}", comp.name);
        println!("  Npart              : {npart}");
        println!("  Mass               : {} amu", comp.mass);
        println!("  Fugacity           : {fugacity} Pa");
        let (potential, params) = comp.force_field.describe();
        println!("  Potential          : {potential}");
        for (name, value, unit) in params {
            println!("  {name:<19}: {value} {unit}");
        }
    }
    println!("Deltax               : {} A", input.deltax);
    println!("Deltav               : {} A^3", input.deltav);
    println!("AdjustMoveSizes      : {}", input.adjust_move_sizes);
    println!("Pdisp (raw)          : {}", input.pdisp);
    println!("Pswap (raw)          : {}", input.pswap);
    println!("Pvol (raw)           : {}", input.pvol);
    println!("Pdisp (normalized)   : {pdisp}");
    println!("Pswap (normalized)   : {pswap}");
    println!("Pvol (normalized)    : {pvol}");
    println!(
        "Restart File         : {} ({})",
        input.restart.path,
        input.restart.format.name()
    );
    match &input.trajectory {
        Some(t) => println!("Trajectory File      : {} ({})", t.path, t.format.name()),
        None => println!("Trajectory File      : none (the timesteps still go to output.h5)"),
    }
    println!("Output Format        : {}", input.output_format.name());
    println!("Max Walk Level       : {}", input.max_walk_level.name());
    println!("Write Radial         : {}", input.write_radial);
    println!("Write Radial Long    : {}", input.write_radial_long);
    println!(
        "Final Coord. File    : {} ({})",
        input.final_coordinates.path,
        input.final_coordinates.format.name()
    );
    if input.final_coordinates.format == coords::FileFormat::Pdb {
        println!(
            "Warning !!! The final coordinates are written as PDB: coordinates are truncated to three decimals, so restarting from {} loses precision !!! Use a .xyz file for exact restarts",
            input.final_coordinates.path
        );
    }
}

/// Print the initial state of the run, the boxes side by side (see
/// [`BoxTable::row`]): the geometry, the particle counts (total, per box
/// and per species), the density, and the start values of the running
/// energy bookkeeping - the full scans of `System::reset_energy` (for
/// a Kick potential together with the mean coordination). Call this
/// after the initial configuration is built or read and the running
/// bookkeeping is set.
pub fn print_initial_state(ens: &Ensemble) {
    // The particle total spans the boxes, so it is not a table row.
    if ens.nbox() == 2 {
        println!(
            "Npart                : {}  (particles over all boxes)",
            ens.npart()
        );
    }
    let mut table = BoxTable::new(ens.nbox());
    table.row(
        "Box",
        "A",
        &per_box(ens, |sys| sys.box_.length()),
        "edge of the cubic box",
    );
    table.row(
        "Npbox",
        "",
        &per_box(ens, |sys| sys.npart() as f64),
        "particles per box",
    );
    for (s, comp) in ens.components.iter().enumerate() {
        table.row(
            &format!("Npbox [{}]", comp.name),
            "",
            &per_box(ens, |sys| sys.npart_of_species(s) as f64),
            "particles per box, per species",
        );
    }
    table.row(
        "Rho",
        "A^-3",
        &per_box(ens, System::density),
        "number density",
    );
    table.row(
        "Energy",
        "K",
        &per_box(ens, |sys| sys.etotal),
        "initial total energy (the full start scan)",
    );
    table.row(
        "Virial",
        "K",
        &per_box(ens, |sys| sys.vtotal),
        "initial total virial (the full start scan)",
    );
    if ens.systems.iter().any(|sys| sys.coordination.is_some()) {
        table.row(
            "Coord.",
            "",
            &per_box(ens, System::mean_coordination),
            "initial mean coordination number (the full start count)",
        );
    }
    table.write(&mut std::io::stdout());
}

/// Write one trajectory frame in Angstrom. Like the FORTRAN movie file
/// the particles of box 2 are shifted along x (by box 1's edge plus a
/// 10 A gap), so both Gibbs boxes are visible side by side. `unwrapped`
/// writes the unwrapped positions (see [`crate::system::Particle::unwrapped`]).
///
/// # Panics
///
/// If writing the frame fails.
pub fn write_trajectory_frame(
    traject: &mut coords::TrajectoryFile,
    ens: &Ensemble,
    unwrapped: bool,
) {
    let nbox = ens.nbox();
    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    for sys in &ens.systems {
        let dummy = if sys.id == 1 {
            ens.systems[0].box_.length() + 10.0
        } else {
            0.0
        };
        let bl = sys.box_.length();
        for p in &sys.particles {
            let at = if unwrapped {
                p.unwrapped(bl)
            } else {
                p.position
            };
            positions.push([at[0] + dummy, at[1], at[2]]);
            names.push(ens.components[p.species].name.clone());
        }
    }
    let lengths = if nbox == 2 {
        let b0 = ens.systems[0].box_.length();
        let b1 = ens.systems[1].box_.length();
        let max = b0.max(b1);
        [b0 + 10.0 + b1, max, max]
    } else {
        [ens.systems[0].box_.length(); 3]
    };
    traject
        .write_frame(lengths, &positions, &names)
        .unwrap_or_else(|e| panic!("{e}"));
}

/// Write the end-of-run tables as CSV (all but `results`, which was
/// streamed during the run) and/or as the groups of `output.h5`, as
/// `format` selects. `output.h5` also holds the `input` group (see
/// [`input_group`]) - the record the run can be exactly reproduced
/// from - and the `trajectory` group (see [`trajectory_group`]), the
/// timesteps collected during the run.
///
/// # Panics
///
/// If a CSV file or `output.h5` cannot be created or written.
pub fn write_tables(
    tables: &[(&str, Table)],
    input: hdf5_pure::GroupBuilder,
    trajectory: hdf5_pure::GroupBuilder,
    format: OutputFormat,
) {
    if format.csv() {
        // results.csv was streamed during the run.
        for (name, table) in &tables[1..] {
            let mut f = BufWriter::new(File::create(format!("{name}.csv")).unwrap());
            table.write_csv(&mut f).unwrap();
        }
    }
    if format.hdf5() {
        let mut h5 = hdf5_pure::FileBuilder::new();
        h5.add_group(input.finish());
        h5.add_group(trajectory.finish());
        for (name, table) in tables {
            table.add_to_hdf5(&mut h5, name);
        }
        h5.write("output.h5")
            .unwrap_or_else(|e| panic!("Error Writing output.h5 !!! {e}"));
    }
}

/// The initial state of one box, snapshotted by the driver right before
/// the cycle loop starts (after the initial configuration is built or
/// read and the running energy bookkeeping is set): everything a
/// reproduction needs besides the settings - the box geometry and every
/// particle's position and species.
#[derive(Debug, Clone)]
pub struct InitialBox {
    /// The box edge in Angstrom.
    pub box_length: f64,
    /// The particle positions in Angstrom, flat `x, y, z` per particle.
    pub positions: Vec<f64>,
    /// The species index of every particle (the index of the component
    /// in the input, whose name is the atom name in the coordinate
    /// files).
    pub species: Vec<u32>,
}

impl InitialBox {
    /// Snapshot the current state of `sys`.
    pub fn of(sys: &crate::system::System) -> InitialBox {
        InitialBox {
            box_length: sys.box_.length(),
            positions: sys
                .particles
                .iter()
                .flat_map(|p| p.position.iter().copied())
                .collect(),
            species: sys.particles.iter().map(|p| p.species as u32).collect(),
        }
    }
}

/// One recorded trajectory timestep: the cycle it was taken at and the
/// state of every box. This is the full-truth record that goes to the
/// `trajectory` group of `output.h5`: unlike the movie file (whose
/// box 2 is shifted alongside box 1 for viewing) the positions are the raw ones and the box edge
/// is the simulated one.
#[derive(Debug, Clone)]
pub struct TrajectoryFrame {
    /// The cycle the frame was taken at (1-based).
    pub cycle: u64,
    /// One entry per box, in box order.
    pub boxes: Vec<TrajectoryBox>,
}

/// The state of one box at one trajectory timestep.
#[derive(Debug, Clone)]
pub struct TrajectoryBox {
    /// The box edge in Angstrom (the cubic cell of the extxyz
    /// `Lattice` entry / the PDB `CRYST1` record).
    pub box_length: f64,
    /// The positions in Angstrom, flat `x, y, z` per particle.
    pub positions: Vec<f64>,
    /// The species index of every particle (the component index, whose
    /// name is the atom name of the coordinate files).
    pub species: Vec<u32>,
}

impl TrajectoryBox {
    /// Snapshot the current state of `sys`.
    pub fn of(sys: &crate::system::System) -> TrajectoryBox {
        TrajectoryBox {
            box_length: sys.box_.length(),
            positions: sys
                .particles
                .iter()
                .flat_map(|p| p.position.iter().copied())
                .collect(),
            species: sys.particles.iter().map(|p| p.species as u32).collect(),
        }
    }
}

/// The `trajectory` group of `output.h5`: the movie trajectory as the
/// HDF5 counterpart of the extxyz/PDB file - per box one subgroup per
/// saved timestep, named `cycle_NNNNNN`, holding the box geometry and
/// the particles of that timestep:
///
/// - the attributes `cycle`, `npart` and `box_length_A` - the box size
///   and (for the cubic boxes of this code) the complete extxyz box
///   properties, the `Lattice` entry of a movie frame;
/// - the `positions_A` dataset: the flat `x, y, z` list of the `npart`
///   particles (3*Npart values, unscaled);
/// - the `species` dataset: the component index of every particle, so
///   a mixture reads back unambiguously.
///
/// The group is written even when the input writes no movie file
/// (`TrajectoryFile: null`) - the timesteps are collected at the same
/// `TrajectoryFrequency` either way; it is the record at full
/// precision, the frames of the movie file and these subgroups are
/// the same configurations.
pub fn trajectory_group(frames: &[TrajectoryFrame]) -> hdf5_pure::GroupBuilder {
    use hdf5_pure::AttrValue;
    let mut g = hdf5_pure::FileBuilder::new().create_group("trajectory");
    let nbox = frames.first().map_or(0, |f| f.boxes.len());
    for b in 0..nbox {
        let mut bgroup = g.create_group(&format!("box_{}", b + 1));
        for frame in frames {
            let f = &frame.boxes[b];
            let mut t = bgroup.create_group(&format!("cycle_{:06}", frame.cycle));
            t.set_attr("cycle", AttrValue::U64(frame.cycle));
            t.set_attr("npart", AttrValue::U64(f.species.len() as u64));
            t.set_attr("box_length_A", AttrValue::F64(f.box_length));
            t.create_dataset("positions_A").with_f64_data(&f.positions);
            t.create_dataset("species").with_u32_data(&f.species);
            bgroup.add_group(t.finish());
        }
        g.add_group(bgroup.finish());
    }
    g
}

/// The `input` group of `output.h5`: the complete record of the input
/// state of the run, enough to reproduce it exactly. It holds
///
/// - the attributes of the group: every scalar setting of the input -
///   the ensemble, the temperature, pressure, box lengths, the cycle
///   counts, the move settings (raw, as given), the output options, the
///   coordinate files - plus the RNG seed the run actually used (a
///   wall-clock seed is recorded like an input `RandomSeed`, so the
///   record reproduces the run bit for bit) and the code version;
/// - one subgroup per component: its name, mass, creation count and
///   fugacity, and its full force field - the potential and every
///   parameter under its input name, with the unit in the attribute
///   name (`Epsilon_K`);
/// - the `initial_state` subgroup: one subgroup per box with the box
///   length, the `positions_A` dataset (flat `x, y, z` per particle)
///   and the `species` dataset (the component index of every
///   particle) - the configuration the cycle loop started from,
///   captured before the first trial move.
///
/// Together with the same code version, these reproduce the run exactly:
/// rebuild the input JSON from the attributes, restart from
/// `initial_state` (or, from scratch, the recorded seed regenerates the
/// same initial configuration), and the trajectory repeats.
#[allow(clippy::too_many_lines)]
pub fn input_group(input: &Settings, initial: &[InitialBox], seed: u32) -> hdf5_pure::GroupBuilder {
    use hdf5_pure::AttrValue;
    let mut g = hdf5_pure::FileBuilder::new().create_group("input");
    if let Some(description) = &input.description {
        g.set_attr("description", AttrValue::String(description.clone()));
    }
    g.set_attr(
        "ensemble",
        AttrValue::String(input.ensemble.name().to_string()),
    );
    g.set_attr("temperature_K", AttrValue::F64(input.temp));
    g.set_attr("external_pressure_Pa", AttrValue::F64(input.press));
    g.set_attr("box_1_A", AttrValue::F64(input.box1));
    g.set_attr("box_2_A", AttrValue::F64(input.box2));
    g.set_attr("number_of_cycles", AttrValue::U64(input.ncycle as u64));
    g.set_attr(
        "number_of_initialization_cycles",
        AttrValue::U64(input.ninit as u64),
    );
    g.set_attr(
        "sample_frequency",
        AttrValue::U64(input.sample_frequency as u64),
    );
    g.set_attr(
        "trajectory_frequency",
        AttrValue::U64(input.trajectory_frequency as u64),
    );
    g.set_attr("random_seed", AttrValue::U32(seed));
    g.set_attr(
        "initialize_from_scratch",
        AttrValue::U8(u8::from(input.initialize_from_scratch)),
    );
    g.set_attr(
        "output_format",
        AttrValue::String(input.output_format.name().to_string()),
    );
    g.set_attr(
        "max_walk_level",
        AttrValue::String(input.max_walk_level.name().to_string()),
    );
    g.set_attr("write_radial", AttrValue::U8(u8::from(input.write_radial)));
    g.set_attr(
        "write_radial_long",
        AttrValue::U8(u8::from(input.write_radial_long)),
    );
    g.set_attr("translation_probability", AttrValue::F64(input.pdisp));
    g.set_attr("swap_probability", AttrValue::F64(input.pswap));
    g.set_attr("volume_change_probability", AttrValue::F64(input.pvol));
    g.set_attr("maximum_displacement_A", AttrValue::F64(input.deltax));
    g.set_attr("maximum_volume_change_A^3", AttrValue::F64(input.deltav));
    g.set_attr(
        "adjust_move_sizes",
        AttrValue::U8(u8::from(input.adjust_move_sizes)),
    );
    g.set_attr(
        "restart_file",
        AttrValue::String(input.restart.path.clone()),
    );
    g.set_attr(
        "trajectory_file",
        AttrValue::String(
            input
                .trajectory
                .as_ref()
                .map_or_else(|| "none".to_string(), |t| t.path.clone()),
        ),
    );
    g.set_attr(
        "final_coordinate_file",
        AttrValue::String(input.final_coordinates.path.clone()),
    );
    g.set_attr(
        "code_version",
        AttrValue::String(env!("CARGO_PKG_VERSION").to_string()),
    );

    // One subgroup per component: the template of a particle species.
    let components = input
        .components
        .iter()
        .zip(&input.nparts)
        .zip(&input.fugacities);
    for (i, ((comp, &npart), &fugacity)) in components.enumerate() {
        let mut c = g.create_group(&format!("component_{}", i + 1));
        c.set_attr("name", AttrValue::String(comp.name.clone()));
        c.set_attr("mass_amu", AttrValue::F64(comp.mass));
        c.set_attr("create_number_of_molecules", AttrValue::U64(npart as u64));
        c.set_attr("fugacity_Pa", AttrValue::F64(fugacity));
        let (potential, params) = comp.force_field.describe();
        c.set_attr("potential", AttrValue::String(potential.to_string()));
        for (name, value, unit) in params {
            c.set_attr(&format!("{name}_{unit}"), AttrValue::F64(value));
        }
        g.add_group(c.finish());
    }

    // The initial state: the configuration the cycle loop started from.
    let mut state = g.create_group("initial_state");
    for (b, box_init) in initial.iter().enumerate() {
        let mut bgroup = state.create_group(&format!("box_{}", b + 1));
        bgroup.set_attr("box_length_A", AttrValue::F64(box_init.box_length));
        bgroup.set_attr("npart", AttrValue::U64(box_init.species.len() as u64));
        bgroup
            .create_dataset("positions_A")
            .with_f64_data(&box_init.positions);
        bgroup
            .create_dataset("species")
            .with_u32_data(&box_init.species);
        state.add_group(bgroup.finish());
    }
    g.add_group(state.finish());
    g
}

/// Print the acceptance statistics and the throughput of the finished
/// run. The success rates are one table row per move type, the boxes
/// side by side - and only for the moves the ensemble actually runs
/// (a move type with no attempted trial is not reported). The muVT
/// swaps are reported as their insertion and removal moves; the Gibbs
/// swaps count in the donor box and the joint Gibbs volume exchange in
/// both boxes. The throughput lines cover the whole cycle loop:
/// the attempted and accepted trial moves per box, the wall time, the
/// attempted moves per second (atom moves/s, Matom moves/s) and the
/// cycles per hour.
#[allow(clippy::too_many_lines)]
pub fn print_run_statistics(
    ens: &Ensemble,
    ncycle: usize,
    elapsed: Duration,
    avd: &[f64; 2],
    avs: &[f64; 2],
    avv: &[f64; 2],
) {
    // The success rate of one move type, per box, in percent.
    let success = |count: &[f64; 2]| 100.0 * Acceptance::rate(count);
    let mut table = BoxTable::new(ens.nbox());
    if avd[1] > 0.0 {
        table.row(
            "translation success",
            "%",
            &per_box(ens, |sys| success(&sys.stats.translation)),
            "particle translation moves",
        );
    }
    // The Gibbs particle swap (muVT insertions/removals report below).
    if avs[1] > 0.0 && ens.nbox() == 2 {
        table.row(
            "swap success",
            "%",
            &per_box(ens, |sys| success(&sys.stats.swap)),
            "Gibbs particle swaps (counted in the donor box)",
        );
    }
    // The muVT insertion and removal moves (a single box).
    for (name, count, description) in [
        (
            "insertion",
            &ens.systems[0].stats.insertion,
            "muVT insertion moves",
        ),
        (
            "removal",
            &ens.systems[0].stats.removal,
            "muVT removal moves",
        ),
    ] {
        if count[1] > 0.0 {
            table.row(
                &format!("{name} success"),
                "%",
                &[success(count)],
                description,
            );
        }
    }
    if avv[1] > 0.0 {
        table.row(
            "volume success",
            "%",
            &per_box(ens, |sys| success(&sys.stats.volume)),
            if ens.nbox() == 2 {
                "volume moves (the joint Gibbs exchange counts in both boxes)"
            } else {
                "volume moves"
            },
        );
    }
    // The steps the production ran with: the input values, or the ones
    // AdjustMoveSizes tuned during the initialization cycles.
    let single = ens.components.len() == 1;
    for (s, comp) in ens.components.iter().enumerate() {
        let tag = if single {
            String::new()
        } else {
            format!("[{}]", comp.name)
        };
        table.row(
            &format!("max displacement{tag}"),
            "A",
            &per_box(ens, |sys| sys.delta_translation[s]),
            "maximum displacement of the translation moves",
        );
    }
    if avv[1] > 0.0 {
        table.row(
            "max volume change",
            "A^3",
            &per_box(ens, |sys| sys.delta_volume),
            if ens.nbox() == 2 {
                "maximum volume change (box 1's drives the Gibbs move)"
            } else {
                "maximum volume change of the volume moves"
            },
        );
    }
    table.row(
        "Attempted Moves",
        "",
        &per_box(ens, |sys| {
            sys.stats.translation[1]
                + sys.stats.swap[1]
                + sys.stats.insertion[1]
                + sys.stats.removal[1]
                + sys.stats.volume[1]
        }),
        "trial moves attempted per box",
    );
    table.row(
        "Accepted Moves",
        "",
        &per_box(ens, |sys| {
            sys.stats.translation[0]
                + sys.stats.swap[0]
                + sys.stats.insertion[0]
                + sys.stats.removal[0]
                + sys.stats.volume[0]
        }),
        "trial moves accepted per box",
    );
    table.write(&mut std::io::stdout());

    // The throughput of the cycle loop (run totals, not per box).
    let seconds = elapsed.as_secs_f64();
    let attempted = avd[1] + avs[1] + avv[1];
    println!("Atom Moves/s         : {}", attempted / seconds);
    println!("Matom Moves/s        : {}", attempted / 1.0e6 / seconds);
    println!(
        "Cycles/hour          : {}",
        ncycle as f64 * 3600.0 / seconds
    );
    println!("Wall Time            : {seconds} s");
}

/// Write the final coordinates: one file per box, in the format of the
/// FinalCoordinateFile given in the input.
///
/// # Panics
///
/// If writing a coordinate file fails.
pub fn write_final_coordinates(ens: &Ensemble, file: &FileSpec) {
    let nbox = ens.nbox();
    for sys in &ens.systems {
        let positions: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.position).collect();
        let names: Vec<String> = sys
            .particles
            .iter()
            .map(|p| ens.components[p.species].name.clone())
            .collect();
        let path = coords::coord_file(&file.path, sys.id, nbox);
        coords::write_box_named(&path, file.format, &names, sys.box_.length(), &positions)
            .unwrap_or_else(|e| panic!("{e}"));
    }
}

/// The end-of-run check of the energy calculation: the running
/// (incrementally updated) energy and virial of every box against a full
/// recomputation, the boxes side by side (see [`BoxTable::row`]). For a Kick
/// potential the energy includes the coordination penalty, and the
/// running coordination numbers of the final state are checked against
/// a full count.
#[allow(clippy::too_many_lines)]
pub fn energy_check(ens: &Ensemble) {
    // The full recomputation per box: the plain O(N^2) scan (never a
    // list variant), plus the coordination penalty energy of a Kick
    // potential.
    let full: Vec<(f64, f64)> = ens
        .systems
        .iter()
        .map(|sys| {
            let (v, e) = sys.etot(1.0, WalkMode::FullScan);
            let counts = sys.coordination_counts();
            (e + sys.coordination_energy(&counts), v)
        })
        .collect();

    let mut table = BoxTable::new(ens.nbox());
    table.row(
        "Particles",
        "",
        &per_box(ens, |sys| sys.npart() as f64),
        "particles of the final state",
    );
    table.row(
        "Box",
        "A",
        &per_box(ens, |sys| sys.box_.length()),
        "edge of the cubic box",
    );
    table.row(
        "Volume",
        "A^3",
        &per_box(ens, |sys| sys.box_.volume()),
        "volume of the box",
    );
    table.row(
        "Rho",
        "A^-3",
        &per_box(ens, System::density),
        "number density",
    );
    table.row(
        "Energy",
        "K",
        &full.iter().map(|&(e, _)| e).collect::<Vec<_>>(),
        "full recomputation (the plain O(N^2) scan)",
    );
    table.row(
        "Energy Sim.",
        "K",
        &per_box(ens, |sys| sys.etotal),
        "the running bookkeeping of the moves",
    );
    table.row(
        "Energy Diff",
        "%",
        &ens.systems
            .iter()
            .zip(&full)
            .map(|(sys, &(e, _))| diff_percent(sys.etotal, e))
            .collect::<Vec<_>>(),
        "relative difference of the two (n/a: the full value is 0)",
    );
    table.row(
        "Virial",
        "K",
        &full.iter().map(|&(_, v)| v).collect::<Vec<_>>(),
        "full recomputation (the plain O(N^2) scan)",
    );
    table.row(
        "Virial Sim.",
        "K",
        &per_box(ens, |sys| sys.vtotal),
        "the running bookkeeping of the moves",
    );
    table.row(
        "Virial Diff",
        "%",
        &ens.systems
            .iter()
            .zip(&full)
            .map(|(sys, &(_, v))| diff_percent(sys.vtotal, v))
            .collect::<Vec<_>>(),
        "relative difference of the two (n/a: the full value is 0)",
    );
    if ens.systems.iter().any(|sys| sys.coordination.is_some()) {
        // The full coordination count of the final state, against the
        // running numbers of the particles.
        let counts: Vec<Vec<f64>> = ens
            .systems
            .iter()
            .map(System::coordination_counts)
            .collect();
        let full_mean =
            |counts: &[f64]| counts.iter().sum::<f64>() / 1.0f64.max(counts.len() as f64);
        table.row(
            "Coordination",
            "",
            &counts.iter().map(|c| full_mean(c)).collect::<Vec<_>>(),
            "full count of the final state",
        );
        table.row(
            "Coordination Sim.",
            "",
            &per_box(ens, System::mean_coordination),
            "the running bookkeeping of the moves",
        );
        table.row(
            "Coordination Diff",
            "%",
            &counts
                .iter()
                .zip(&ens.systems)
                .map(|(c, sys)| diff_percent(sys.mean_coordination(), full_mean(c)))
                .collect::<Vec<_>>(),
            "relative difference of the two (n/a: the full value is 0)",
        );
        table.row(
            "Coord. Max Diff",
            "",
            &counts
                .iter()
                .zip(&ens.systems)
                .map(|(c, sys)| {
                    sys.particles
                        .iter()
                        .zip(c)
                        .map(|(p, n)| (p.cn_old - n).abs())
                        .fold(0.0, f64::max)
                })
                .collect::<Vec<_>>(),
            "largest |running - full| of one particle",
        );
    }
    table.write(&mut std::io::stdout());
}

#[cfg(test)]
mod tests {
    use super::{InitialBox, diff_percent, input_group};
    use crate::input::SimulationInput;
    use crate::system::Ensemble;
    use hdf5_pure::AttrValue;

    #[test]
    fn diff_is_a_percentage_unless_the_exact_value_is_zero() {
        assert_eq!(diff_percent(2.0, 2.0), 0.0);
        assert_eq!(diff_percent(101.0, 100.0), 1.0);
        // An exact value of 0 has no percentage.
        assert!(diff_percent(1e-14, 0.0).is_nan());
        assert_eq!(diff_percent(0.0, 0.0), 0.0);
    }

    /// An NVT argon input with a fixed seed (the shape of the e2e cases).
    const NVT: &str = r#"{
        "SimulationType": "MonteCarlo",
        "Ensemble": "NVT",
        "RandomSeed": 42,
        "NumberOfCycles": 1000,
        "NumberOfInitializationCycles": 100,
        "InitializeFromScratch": true,
        "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [23.4, 23.4, 23.4],
                "ExternalTemperature": 87.3,
                "ExternalPressure": 100000.0
            }
        ],
        "Components": [
            {
                "Name": "Ar",
                "Mass": 39.948,
                "CreateNumberOfMolecules": 256,
                "MaximumDisplacement": 0.5,
                "ForceField": {
                    "Potential": "LennardJones",
                    "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5 }
                }
            }
        ]
    }"#;

    #[test]
    fn input_group_holds_the_settings_the_seed_and_the_initial_state() {
        let input: SimulationInput = serde_json::from_str(NVT).expect("valid JSON");
        let settings = input.into_settings().expect("valid input");
        let mut ens = Ensemble::new(&[settings.box1], settings.temp, 42, &settings.components);
        ens.init(&settings.nparts);
        let initial: Vec<InitialBox> = ens.systems.iter().map(InitialBox::of).collect();

        let group = input_group(&settings, &initial, 42);
        let mut h5 = hdf5_pure::FileBuilder::new();
        h5.add_group(group.finish());
        let file = hdf5_pure::File::from_bytes(h5.finish().unwrap()).unwrap();

        // The scalar settings, under their input names with the unit.
        let attrs = file.group("input").unwrap().attrs().unwrap();
        assert_eq!(attrs["ensemble"], AttrValue::String("NVT".into()));
        assert_eq!(attrs["temperature_K"], AttrValue::F64(87.3));
        assert_eq!(attrs["random_seed"], AttrValue::U32(42));
        assert_eq!(attrs["number_of_cycles"], AttrValue::U64(1000));
        assert_eq!(attrs["sample_frequency"], AttrValue::U64(1));
        assert_eq!(attrs["maximum_displacement_A"], AttrValue::F64(0.5));
        assert_eq!(attrs["initialize_from_scratch"], AttrValue::U8(1));

        // The component with its full force field.
        let comp = file.group("input/component_1").unwrap();
        let attrs = comp.attrs().unwrap();
        assert_eq!(attrs["name"], AttrValue::String("Ar".into()));
        assert_eq!(attrs["mass_amu"], AttrValue::F64(39.948));
        assert_eq!(attrs["create_number_of_molecules"], AttrValue::U64(256));
        assert_eq!(attrs["potential"], AttrValue::String("LennardJones".into()));
        assert_eq!(attrs["Epsilon_K"], AttrValue::F64(119.8));
        assert_eq!(attrs["Sigma_A"], AttrValue::F64(3.405));
        assert_eq!(attrs["Cutoff_A"], AttrValue::F64(8.5));

        // The initial state: the box geometry, the positions and the
        // species of every particle, exactly as the cycle loop starts.
        let b1 = file.group("input/initial_state/box_1").unwrap();
        assert_eq!(b1.attrs().unwrap()["npart"], AttrValue::U64(256));
        assert_eq!(b1.attrs().unwrap()["box_length_A"], AttrValue::F64(23.4));
        let positions = file
            .dataset("input/initial_state/box_1/positions_A")
            .unwrap()
            .read_f64()
            .unwrap();
        let expected: Vec<f64> = ens.systems[0]
            .particles
            .iter()
            .flat_map(|p| p.position.iter().copied())
            .collect();
        assert_eq!(positions.len(), 3 * 256);
        assert_eq!(positions, expected);
        let species = file
            .dataset("input/initial_state/box_1/species")
            .unwrap()
            .read_u32()
            .unwrap();
        assert_eq!(species, vec![0; 256]);
    }
}
