//! The stdout report: section headers and tables. The per-box tables
//! name their rows like the columns of the output files
//! (`potential_energy_per_particle_K`, `density_kg_per_m3`) and hold one
//! column per box. Every energy is per particle: the potential energy in
//! MonteCarlo; in molecular dynamics also the kinetic, the total and the
//! conserved energy ([`energy_columns`]).

use crate::io::table::{Table, rounded};
use crate::moves::TrialMove;
use crate::neighbors::WalkMode;
use crate::simulation::status::RunEnd;
use crate::system::{Ensemble, System};
use crate::units;
use std::fmt::Write as _;

/// Print a section header: the title centered in a 60-character rule.
pub fn header(title: &str) {
    println!();
    println!("{:=^60}", format!(" {title} "));
}

/// The instruction set this binary was built for (its target features at
/// compile time): the x86-64 level of the portable build
/// (`scripts/build-portable.sh`) or of `target-cpu=native`, else the
/// architecture.
pub fn instruction_set() -> &'static str {
    if !cfg!(target_arch = "x86_64") {
        std::env::consts::ARCH
    } else if cfg!(all(
        target_feature = "avx512f",
        target_feature = "avx512bw",
        target_feature = "avx512cd",
        target_feature = "avx512dq",
        target_feature = "avx512vl",
        target_feature = "avx2",
        target_feature = "fma"
    )) {
        "x86-64-v4"
    } else if cfg!(all(
        target_feature = "avx2",
        target_feature = "fma",
        target_feature = "bmi2"
    )) {
        "x86-64-v3"
    } else {
        "x86-64"
    }
}

/// One value of a report table: whole numbers plain, the rest
/// [`rounded`]; NaN (an undefined difference) as `n/a`.
// A whole number is exactly its truncation.
#[allow(clippy::float_cmp)]
fn cell(x: f64) -> String {
    if x.is_nan() {
        "n/a".to_string()
    } else if x == x.trunc() && x.abs() < 1.0e10 {
        format!("{x:.0}")
    } else {
        rounded(x)
    }
}

/// Write aligned rows: the first column left-aligned, the rest right-
/// aligned, every column as wide as its widest cell; a rule under the
/// header row.
fn aligned(rows: &[Vec<String>]) -> String {
    let columns = rows.iter().map(Vec::len).max().unwrap_or(0);
    let width: Vec<usize> = (0..columns)
        .map(|c| {
            rows.iter()
                .filter_map(|r| r.get(c))
                .map(String::len)
                .max()
                .unwrap_or(0)
                + 2
        })
        .collect();
    let mut out = String::new();
    for (i, row) in rows.iter().enumerate() {
        let mut line = String::new();
        for (c, text) in row.iter().enumerate() {
            let w = width[c];
            if c == 0 {
                let _ = write!(line, "{text:<w$}");
            } else {
                let _ = write!(line, "{text:>w$}");
            }
        }
        let line = line.trim_end().to_string();
        let _ = writeln!(out, "{line}");
        if i == 0 {
            let _ = writeln!(out, "{}", "-".repeat(line.len()));
        }
    }
    out
}

/// A per-box table: one row per quantity, one column per box.
pub struct BoxTable {
    rows: Vec<Vec<String>>,
}

impl BoxTable {
    /// An empty table of `nbox` boxes.
    pub fn new(nbox: usize) -> BoxTable {
        let mut head = vec!["quantity".to_string()];
        head.extend((1..=nbox).map(|b| format!("box{b}")));
        BoxTable { rows: vec![head] }
    }

    /// Add the row `name` with one value per box.
    pub fn row(&mut self, name: &str, values: &[f64]) {
        let mut row = vec![name.to_string()];
        row.extend(values.iter().map(|&x| cell(x)));
        self.rows.push(row);
    }

    /// Add the row `name` with `get` of every box.
    pub fn of(&mut self, name: &str, ens: &Ensemble, get: impl Fn(&System) -> f64) {
        let values: Vec<f64> = ens.systems.iter().map(get).collect();
        self.row(name, &values);
    }

    /// Add every column of `table` (its `box` column skipped) as a row:
    /// one value per box, or of a block-averages table (a `mean` and a
    /// `std` row per box) `mean +/- std` per box.
    pub fn columns_of(&mut self, table: &Table) {
        for (name, column) in table.names.iter().zip(&table.columns) {
            if name == "box" {
                continue;
            }
            if table.labels.is_some() {
                let mut row = vec![name.clone()];
                row.extend(
                    column
                        .chunks(2)
                        .map(|m| format!("{} +/- {}", cell(m[0]), cell(m[1]))),
                );
                self.rows.push(row);
            } else {
                self.row(name, column);
            }
        }
    }

    /// Print the aligned table.
    pub fn print(&self) {
        print!("{}", aligned(&self.rows));
    }
}

/// The relative difference `|sim - exact| / |exact|` in percent: 0 when
/// both agree, NaN when only the exact value is 0.
pub fn diff_percent(sim: f64, exact: f64) -> f64 {
    let diff = (sim - exact).abs();
    if exact == 0.0 {
        if diff == 0.0 { 0.0 } else { f64::NAN }
    } else {
        100.0 * diff / exact.abs()
    }
}

/// The state of the boxes: geometry, particles, density, running energy.
pub fn print_state(ens: &Ensemble) {
    let mut t = BoxTable::new(ens.nbox());
    for (k, axis) in ["x", "y", "z"].into_iter().enumerate() {
        t.of(&format!("box_{axis}_A"), ens, |s| s.box_.length()[k]);
    }
    t.of("particles", ens, |s| s.npart() as f64);
    if ens.components.len() > 1 {
        for (species, c) in ens.components.iter().enumerate() {
            t.of(&format!("particles_{}", c.name), ens, |s| {
                s.npart_of_species(species) as f64
            });
        }
    }
    rows_of(&mut t, ens, &samples_columns(ens));
    t.print();
}

/// The report of a stage of `cycles` cycles that took `seconds`, under
/// the header `<stage> Timesteps` (`print_timesteps`, molecular
/// dynamics) or `<stage> Moves` (`print_moves`); `stage` is empty for the
/// production.
pub fn print_stage_moves(ens: &Ensemble, stage: &str, seconds: f64, cycles: usize, adjusted: bool) {
    let kind = if ens.md { "Timesteps" } else { "Moves" };
    header(format!("{stage} {kind}").trim_start());
    if ens.md {
        print_timesteps(seconds, cycles);
    } else {
        print_moves(ens, seconds, cycles, adjusted);
    }
    print_list_rebuilds(ens.systems.iter().map(|sys| sys.verlet.rebuilds));
}

/// The rebuilds of the pair list of every box in a stage (LAMMPS:
/// "Neighbor list builds"), box by box.
pub fn print_list_rebuilds(rebuilds: impl IntoIterator<Item = usize>) {
    for (b, count) in rebuilds.into_iter().enumerate() {
        let name = format!("list_rebuilds_box{}", b + 1);
        println!("{name:<20} : {count}");
    }
}

/// The trial moves of the ensemble in a stage of `cycles` cycles that
/// took `seconds` (see [`print_move_table`]).
fn print_moves(ens: &Ensemble, seconds: f64, cycles: usize, adjusted: bool) {
    // Every move of the run with its name and place.
    let mut moves: Vec<(String, String, &TrialMove)> = Vec::new();
    for sys in &ens.systems {
        let b = (sys.id + 1).to_string();
        moves.push(("translation".into(), b.clone(), &sys.translation));
        moves.push(("regrow".into(), b.clone(), &sys.regrow));
        moves.push(("hybrid_mc".into(), b.clone(), &sys.hybrid_mc));
        moves.push(("volume_change".into(), b, &sys.volume_change));
    }
    moves.push((
        "gibbs_volume_change".into(),
        "all".into(),
        &ens.gibbs_volume_change,
    ));
    moves.push(("gibbs_swap".into(), "all".into(), &ens.gibbs_swap));
    print_move_table(&moves, seconds, cycles, adjusted);
}

/// The trial moves `moves` (name, box and move) of a stage of `cycles`
/// cycles that took `seconds`: one row per move with trials, then the
/// rates. `adjusted` (the equilibration with `AdjustMoveSizes`) adds the
/// column `adjustments`: how often the move's maximum step was updated
/// (`-`: a move without a step).
pub fn print_move_table(
    moves: &[(String, String, &TrialMove)],
    seconds: f64,
    cycles: usize,
    adjusted: bool,
) {
    let mut head = vec![
        "move",
        "box",
        "attempted",
        "accepted",
        "acceptance_percent",
        "max_step",
    ];
    if adjusted {
        head.push("adjustments");
    }
    let mut rows = vec![head.into_iter().map(String::from).collect::<Vec<_>>()];
    for (name, place, m) in moves.iter().filter(|(_, _, m)| m.attempted > 0) {
        let has_step = m.max_step > 0.0;
        let mut row = vec![
            name.clone(),
            place.clone(),
            m.attempted.to_string(),
            m.accepted.to_string(),
            cell(100.0 * m.acceptance()),
            if has_step {
                cell(m.max_step)
            } else {
                "-".to_string()
            },
        ];
        if adjusted {
            row.push(if has_step {
                m.adjustments.to_string()
            } else {
                "-".to_string()
            });
        }
        rows.push(row);
    }
    print!("{}", aligned(&rows));

    let attempted: u64 = moves.iter().map(|(_, _, m)| m.attempted).sum();
    println!();
    println!(
        "moves_per_second     : {}",
        cell(attempted as f64 / seconds)
    );
    print_rates(seconds, cycles);
}

/// The timing summary of a molecular dynamics stage of `cycles` time
/// steps that took `seconds`.
pub fn print_timesteps(seconds: f64, cycles: usize) {
    println!();
    println!("timesteps_per_second : {}", cell(cycles as f64 / seconds));
    print_rates(seconds, cycles);
}

/// The cycles per hour and the wall time of a stage of `cycles` cycles
/// that took `seconds`.
fn print_rates(seconds: f64, cycles: usize) {
    println!(
        "cycles_per_hour      : {}",
        cell(cycles as f64 * 3600.0 / seconds)
    );
    println!("wall_time_s          : {}", cell(seconds));
}

/// The first row of `table`, one `name : value` line per column.
pub fn print_row_table(table: &Table) {
    let width = table.names.iter().map(String::len).max().unwrap_or(0);
    println!();
    for (name, column) in table.names.iter().zip(&table.columns) {
        println!(
            "{name:<width$} : {}",
            cell(column.first().copied().unwrap_or(f64::NAN))
        );
    }
}

/// The running block averages of a stage, printed as a table with one
/// line per block of `every` cycles of the stage: the cycle (counted from
/// 0 per stage), then per box the mean density, energy per particle
/// (MonteCarlo: the potential energy; molecular dynamics: the total and
/// the conserved energy, and the temperature) and pressure (Gibbs: and
/// the number of particles) of the block's observed cycles - those whose
/// state the run uses (see `Cycles::cycle`; the last cycle of a block is
/// one). Fixed column widths (the cycle up to 12 digits, the values in
/// scientific notation) keep the lines aligned as they stream.
pub struct BlockAverages {
    every: usize,
    columns: Vec<BoxColumn>,
    names: Vec<String>,
    sums: Vec<f64>,
    count: usize,
}

/// A quantity with one column per box: the name, `{}` standing for the
/// 1-based box number, and its value of a box.
pub type BoxColumn = (&'static str, fn(&Ensemble, &System) -> f64);

/// The pressure of a box in Pascal.
pub fn pressure_pa(ens: &Ensemble, sys: &System) -> f64 {
    units::kelvin_per_a3_to_pressure_pa(ens.pressure(sys))
}

/// The column names of `columns`, each quantity over all boxes.
pub fn box_names(ens: &Ensemble, columns: &[BoxColumn]) -> Vec<String> {
    columns
        .iter()
        .flat_map(|(name, _)| (1..=ens.nbox()).map(move |b| name.replace("{}", &b.to_string())))
        .collect()
}

/// The values of `columns` in the order of [`box_names`].
pub fn box_values<'a>(
    ens: &'a Ensemble,
    columns: &'a [BoxColumn],
) -> impl Iterator<Item = f64> + 'a {
    columns
        .iter()
        .flat_map(move |(_, value)| ens.systems.iter().map(move |s| value(ens, s)))
}

/// The width of the cycle column and of every value column.
const CYCLE_WIDTH: usize = 12;
const VALUE_WIDTH: usize = 16;

impl BlockAverages {
    /// The running averages of `ens` over blocks of `every` cycles.
    pub fn new(ens: &Ensemble, every: usize) -> BlockAverages {
        let mut columns: Vec<BoxColumn> = vec![("density_box{}_kg_per_m3", |_, s| s.density())];
        let energies = energy_columns(ens);
        if ens.md {
            columns.extend_from_slice(&energies[2..]);
        } else {
            columns.extend_from_slice(&energies);
        }
        columns.push(("pressure_box{}_Pa", pressure_pa));
        if ens.md {
            columns.push(("temperature_box{}_K", |_, s| s.temperature()));
        }
        if ens.nbox() > 1 {
            columns.push(("particles_box{}", |_, s| s.npart() as f64));
        }
        let names = box_names(ens, &columns);
        BlockAverages {
            columns,
            ..BlockAverages::of_names(names, every)
        }
    }

    /// The running averages of the columns `names` over blocks of
    /// `every` cycles, their values handed in by
    /// [`BlockAverages::add_values`] (the rigid molecules, which have no
    /// [`Ensemble`]).
    pub fn of_names(names: Vec<String>, every: usize) -> BlockAverages {
        BlockAverages {
            every,
            columns: Vec::new(),
            sums: vec![0.0; names.len()],
            names,
            count: 0,
        }
    }

    /// The header and its rule.
    pub fn header(&self) -> String {
        let mut line = format!("{:>CYCLE_WIDTH$}", "cycle");
        for name in &self.names {
            let w = VALUE_WIDTH.max(name.len() + 2);
            let _ = write!(line, "{name:>w$}");
        }
        format!("{line}\n{}", "-".repeat(line.len()))
    }

    /// The line of cycle 0: the current state, outside every block.
    pub fn state_line(&self, ens: &Ensemble) -> String {
        self.line(0, &box_values(ens, &self.columns).collect::<Vec<_>>())
    }

    /// One table line: `cycle` and the block means (the values of a
    /// state for the line of cycle 0).
    pub fn line(&self, cycle: usize, means: &[f64]) -> String {
        let mut line = format!("{cycle:>CYCLE_WIDTH$}");
        for (name, x) in self.names.iter().zip(means) {
            let w = VALUE_WIDTH.max(name.len() + 2);
            let _ = write!(line, "{:>w$}", format!("{x:.6e}"));
        }
        line
    }

    /// Add the current state to the block.
    pub fn add(&mut self, ens: &Ensemble) {
        for (sum, x) in self.sums.iter_mut().zip(box_values(ens, &self.columns)) {
            *sum += x;
        }
        self.count += 1;
    }

    /// Add a state of the columns of [`BlockAverages::of_names`]: one
    /// value per name.
    pub fn add_values(&mut self, values: &[f64]) {
        debug_assert_eq!(values.len(), self.names.len());
        for (sum, x) in self.sums.iter_mut().zip(values) {
            *sum += x;
        }
        self.count += 1;
    }

    /// Whether cycle `cycle` of the stage ends a block.
    pub fn due(&self, cycle: usize) -> bool {
        cycle.is_multiple_of(self.every)
    }

    /// The line of the partial block at the end of the run, if any.
    pub fn finish(&mut self, cycle: usize) -> Option<String> {
        (self.count > 0).then(|| self.close(cycle))
    }

    /// The line of the block ending at cycle `cycle`, which starts the
    /// next one.
    pub fn close(&mut self, cycle: usize) -> String {
        let means: Vec<f64> = self.sums.iter().map(|s| s / self.count as f64).collect();
        self.sums.fill(0.0);
        self.count = 0;
        self.line(cycle, &means)
    }
}

/// The end of the run: the status, its reason or error, the cycles
/// completed of the `equilibration` and `production` cycles of the input
/// and the cycle of the final state.
pub fn print_status(end: &RunEnd, equilibration: usize, production: usize) {
    println!("status               : {}", end.status.name());
    if !end.status.message().is_empty() {
        println!("message              : {}", end.status.message());
    }
    println!(
        "equilibration_cycles : {} of {equilibration}",
        end.equilibration_cycles
    );
    println!(
        "production_cycles    : {} of {production}",
        end.production_cycles
    );
    println!("final_state_cycle    : {}", end.final_state_cycle);
}

/// The end-of-run check: the running potential energy, pair virial and
/// coordination of every box against full recomputations, per particle;
/// in molecular dynamics then the kinetic, total and conserved energy.
pub fn print_energy_check(ens: &Ensemble) {
    // Per box `[energy, virial]` per particle: of full scans and the
    // running ones.
    let full: Vec<[f64; 2]> = ens
        .systems
        .iter()
        .map(|s| {
            let (v, e) = s.energy_full_scan();
            [s.per_particle(e), s.per_particle(v)]
        })
        .collect();
    let running = |s: &System| [s.per_particle(s.etotal), s.per_particle(s.vtotal)];
    let mut t = BoxTable::new(ens.nbox());
    for (k, name) in ["potential_energy", "virial"].into_iter().enumerate() {
        t.row(
            &format!("{name}_per_particle_K"),
            &full.iter().map(|f| f[k]).collect::<Vec<_>>(),
        );
        t.of(&format!("{name}_per_particle_running_K"), ens, |s| {
            running(s)[k]
        });
        t.row(
            &format!("{name}_diff_percent"),
            &ens.systems
                .iter()
                .zip(&full)
                .map(|(s, f)| diff_percent(running(s)[k], f[k]))
                .collect::<Vec<_>>(),
        );
    }
    if ens.systems[0].coordination.is_some() {
        let max_diff: Vec<f64> = ens
            .systems
            .iter()
            .map(|s| {
                let (running, full) = s.coordination_check();
                running
                    .iter()
                    .zip(&full)
                    .map(|(r, f)| (r - f).abs())
                    .fold(0.0, f64::max)
            })
            .collect();
        t.row("coordination_max_diff", &max_diff);
    }
    if ens.md {
        rows_of(&mut t, ens, &energy_columns(ens)[1..]);
        t.of("temperature_K", ens, System::temperature);
    }
    t.print();
}

/// The per-box quantities of the `samples` table of each stage: the
/// density, the energies per particle ([`energy_columns`]: the
/// potential energy; molecular dynamics also the kinetic, total and
/// conserved energy), the virial per particle, the pressure, then
/// (molecular dynamics) the instantaneous temperature and (Kick
/// potentials) the mean coordination number.
pub fn samples_columns(ens: &Ensemble) -> Vec<BoxColumn> {
    let mut columns: Vec<BoxColumn> = vec![("density_box{}_kg_per_m3", |_, s| s.density())];
    columns.extend(energy_columns(ens));
    columns.push(("virial_per_particle_box{}_K", |_, s| {
        s.per_particle(s.virial())
    }));
    columns.push(("pressure_box{}_Pa", pressure_pa));
    if ens.md {
        columns.push(("temperature_box{}_K", |_, s| s.temperature()));
    }
    if ens.systems[0].coordination.is_some() {
        columns.push(("coordination_box{}", |_, s| s.mean_coordination()));
    }
    columns
}

/// The energies per particle of the outputs, as per-box columns: the
/// potential energy; in molecular dynamics also the kinetic energy, the
/// total energy and the conserved energy (the total plus what the
/// thermostat removed, [`System::conserved_energy`]; the total in NVE).
pub fn energy_columns(ens: &Ensemble) -> Vec<BoxColumn> {
    let mut columns: Vec<BoxColumn> = vec![("potential_energy_per_particle_box{}_K", |_, s| {
        s.per_particle(s.etotal)
    })];
    if ens.md {
        columns.extend::<[BoxColumn; 3]>([
            ("kinetic_energy_per_particle_box{}_K", |_, s| {
                s.per_particle(s.kinetic_energy())
            }),
            ("total_energy_per_particle_box{}_K", |_, s| {
                s.per_particle(s.total_energy())
            }),
            ("conserved_energy_per_particle_box{}_K", |_, s| {
                s.per_particle(s.conserved_energy())
            }),
        ]);
    }
    columns
}

/// Add every column of `columns` to `t` as a row, named without the box
/// (`potential_energy_per_particle_K`).
fn rows_of(t: &mut BoxTable, ens: &Ensemble, columns: &[BoxColumn]) {
    for &(name, value) in columns {
        t.of(&name.replace("_box{}", ""), ens, |s| value(ens, s));
    }
}

/// The `coordination` table of a Kick run (`None` without a Kick
/// potential): one row per particle of every box with its running
/// coordination number, a full recount and `running - full`. `particle`
/// is the 1-based position of the particle in its box.
pub fn coordination_table(ens: &Ensemble) -> Option<Table> {
    ens.systems[0].coordination?;
    let mut table = Table::new(
        &[
            "box",
            "particle",
            "coordination_running",
            "coordination_full",
            "coordination_diff",
        ],
        &["box", "particle"],
    );
    for (b, sys) in ens.systems.iter().enumerate() {
        let counts = sys.coordination_counts(WalkMode::FullScan, 1.0);
        for (i, (p, &n)) in sys.particles.iter().zip(&counts).enumerate() {
            table.push_row(&[
                (b + 1) as f64,
                (i + 1) as f64,
                p.cn_old(),
                n,
                p.cn_old() - n,
            ]);
        }
    }
    Some(table)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{ensemble, lj};

    #[test]
    fn the_instruction_set_is_one_this_cpu_runs() {
        // The binary runs here, so the CPU has every feature of the level
        // it reports.
        let isa = instruction_set();
        #[cfg(target_arch = "x86_64")]
        {
            use std::arch::is_x86_feature_detected as has;
            match isa {
                "x86-64-v4" => assert!(has!("avx512f") && has!("avx512vl") && has!("avx2")),
                "x86-64-v3" => assert!(has!("avx2") && has!("fma") && has!("bmi2")),
                other => assert_eq!(other, "x86-64"),
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        assert_eq!(isa, std::env::consts::ARCH);
    }

    #[test]
    fn the_coordination_table_compares_every_particle() {
        use crate::system::testing::kick_morse;
        assert!(coordination_table(&ensemble(&[lj()], &[&[4]], 8.0, 2.0, 1)).is_none());
        let mut ens = ensemble(&[kick_morse(300.0)], &[&[20], &[10]], 18.0, 300.0, 3);
        for sys in &mut ens.systems {
            sys.coordination_reset();
        }
        let mut p = ens.systems[1].particles.get_mut(4);
        let cn = p.cn_old() + 0.5;
        p.set_cn_old(cn);
        let table = coordination_table(&ens).unwrap();
        assert_eq!(table.columns[0].len(), 30);
        assert_eq!(table.columns[0][20], 2.0, "box of the first box-2 row");
        assert_eq!(table.columns[1][24], 5.0, "particle numbers are 1-based");
        for (k, &diff) in table.columns[4].iter().enumerate() {
            assert_eq!(diff, if k == 24 { 0.5 } else { 0.0 }, "row {k}");
            assert_eq!(table.columns[2][k] - table.columns[3][k], diff);
        }
    }

    #[test]
    fn diff_is_a_percentage_unless_the_exact_value_is_zero() {
        assert_eq!(diff_percent(2.0, 2.0), 0.0);
        assert_eq!(diff_percent(101.0, 100.0), 1.0);
        assert!(diff_percent(1e-14, 0.0).is_nan());
        assert_eq!(diff_percent(0.0, 0.0), 0.0);
    }

    #[test]
    fn block_lines_average_their_cycles_and_stay_aligned() {
        let mut ens = ensemble(&[lj()], &[&[4], &[2]], 8.0, 2.0, 1);
        let mut block = BlockAverages::new(&ens, 2);
        let header = block.header();
        let width = header.lines().next().unwrap().len();
        assert!(header.starts_with("       cycle  density_box1_kg_per_m3  density_box2_kg_per_m3  potential_energy_per_particle_box1_K"));
        ens.systems[0].etotal = 4.0;
        block.add(&ens);
        assert!(!block.due(99_999_999));
        ens.systems[0].etotal = 12.0;
        block.add(&ens);
        assert!(block.due(100_000_000));
        let line = block.close(100_000_000);
        assert_eq!(line.len(), width);
        let fields: Vec<f64> = line
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(fields[0], 1.0e8);
        // Seven significant digits of the mass density.
        let density = crate::units::amu_per_a3_to_kg_per_m3(4.0 / 512.0);
        assert!((fields[1] / density - 1.0).abs() < 1e-6);
        assert_eq!(fields[3], 2.0, "the mean energy per particle of box 1");
        // A partial block at the end; none after it.
        block.add(&ens);
        assert!(!block.due(100_000_001));
        assert_eq!(block.finish(100_000_001).unwrap().len(), width);
        assert_eq!(block.finish(100_000_001), None);
    }

    #[test]
    fn tables_are_aligned_with_a_rule_under_the_header() {
        let text = aligned(&[
            vec!["quantity".into(), "box1".into()],
            vec!["energy".into(), cell(-1234.5)],
            vec!["npart".into(), cell(256.0)],
        ]);
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "quantity            box1");
        assert_eq!(lines[1], "-".repeat(lines[0].len()));
        assert_eq!(lines[2], "energy      -1234.500000");
        assert_eq!(lines[3], "npart                256");
    }
}
