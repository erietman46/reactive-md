//! The stdout report: section headers and tables. The per-box tables
//! name their rows like the columns of the output files (`energy_K`,
//! `density_per_A3`) and hold one column per box.

use crate::io::table::{Table, rounded};
use crate::moves::TrialMove;
use crate::neighbors::WalkMode;
use crate::system::{Ensemble, System};
use std::fmt::Write as _;

/// Print a section header: the title centered in a 60-character rule.
pub fn header(title: &str) {
    println!();
    println!("{:=^60}", format!(" {title} "));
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

    /// Add every column of `table` (one row per box, its `box` column
    /// skipped) as a row.
    pub fn columns_of(&mut self, table: &Table) {
        for (name, column) in table.names.iter().zip(&table.columns) {
            if name != "box" {
                self.row(name, column);
            }
        }
    }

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
    t.of("box_length_A", ens, |s| s.box_.length());
    t.of("npart", ens, |s| s.npart() as f64);
    if ens.components.len() > 1 {
        for (species, c) in ens.components.iter().enumerate() {
            t.of(&format!("npart_{}", c.name), ens, |s| {
                s.npart_of_species(species) as f64
            });
        }
    }
    t.of("density_per_A3", ens, System::density);
    t.of("energy_K", ens, |s| s.etotal);
    t.of("virial_K", ens, |s| s.vtotal);
    if ens.systems[0].coordination.is_some() {
        t.of("coordination", ens, System::mean_coordination);
    }
    t.print();
}

/// The trial moves of a phase of `cycles` cycles that took `seconds`:
/// one row per move and box with trials. `adjusted` (the equilibration
/// with `AdjustMoveSizes`) adds the column `adjusted`: whether the
/// move's maximum step was updated.
pub fn print_moves(ens: &Ensemble, seconds: f64, cycles: usize, adjusted: bool) {
    let mut head = vec![
        "move",
        "box",
        "attempted",
        "accepted",
        "acceptance_percent",
        "max_step",
    ];
    if adjusted {
        head.push("adjusted");
    }
    let mut rows = vec![head.into_iter().map(String::from).collect::<Vec<_>>()];
    let mut push = |name: &str, place: String, m: &TrialMove| {
        if m.attempted > 0 {
            let has_step = m.max_step > 0.0;
            let mut row = vec![
                name.to_string(),
                place,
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
                row.push(if has_step { "yes" } else { "no" }.to_string());
            }
            rows.push(row);
        }
    };
    for sys in &ens.systems {
        let b = (sys.id + 1).to_string();
        push("translation", b.clone(), &sys.translation);
        push("volume_change", b, &sys.volume_change);
    }
    push(
        "gibbs_volume_change",
        "all".to_string(),
        &ens.gibbs_volume_change,
    );
    push("gibbs_swap", "all".to_string(), &ens.gibbs_swap);
    print!("{}", aligned(&rows));

    let attempted: u64 = ens
        .systems
        .iter()
        .flat_map(|s| [s.translation, s.volume_change])
        .chain([ens.gibbs_volume_change, ens.gibbs_swap])
        .map(|m| m.attempted)
        .sum();
    println!();
    println!(
        "moves_per_second     : {}",
        cell(attempted as f64 / seconds)
    );
    println!(
        "cycles_per_hour      : {}",
        cell(cycles as f64 * 3600.0 / seconds)
    );
    println!("wall_time_s          : {}", cell(seconds));
}

/// The end-of-run check: the running energy, virial and coordination of
/// every box against full recomputations.
pub fn print_energy_check(ens: &Ensemble) {
    let full: Vec<(f64, f64)> = ens.systems.iter().map(System::energy_full_scan).collect();
    let mut t = BoxTable::new(ens.nbox());
    t.row("energy_K", &full.iter().map(|f| f.1).collect::<Vec<_>>());
    t.of("energy_running_K", ens, |s| s.etotal);
    t.row(
        "energy_diff_percent",
        &ens.systems
            .iter()
            .zip(&full)
            .map(|(s, f)| diff_percent(s.etotal, f.1))
            .collect::<Vec<_>>(),
    );
    t.row("virial_K", &full.iter().map(|f| f.0).collect::<Vec<_>>());
    t.of("virial_running_K", ens, |s| s.vtotal);
    t.row(
        "virial_diff_percent",
        &ens.systems
            .iter()
            .zip(&full)
            .map(|(s, f)| diff_percent(s.vtotal, f.0))
            .collect::<Vec<_>>(),
    );
    if ens.systems[0].coordination.is_some() {
        let max_diff: Vec<f64> = ens
            .systems
            .iter()
            .map(|s| {
                let counts = s.coordination_counts(WalkMode::FullScan, 1.0);
                s.particles
                    .iter()
                    .zip(&counts)
                    .map(|(p, n)| (p.cn_old - n).abs())
                    .fold(0.0, f64::max)
            })
            .collect();
        t.row("coordination_max_diff", &max_diff);
    }
    t.print();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diff_is_a_percentage_unless_the_exact_value_is_zero() {
        assert_eq!(diff_percent(2.0, 2.0), 0.0);
        assert_eq!(diff_percent(101.0, 100.0), 1.0);
        assert!(diff_percent(1e-14, 0.0).is_nan());
        assert_eq!(diff_percent(0.0, 0.0), 0.0);
    }

    #[test]
    fn tables_are_aligned_with_a_rule_under_the_header() {
        let text = aligned(&[
            vec!["quantity".into(), "box1".into()],
            vec!["energy_K".into(), cell(-1234.5)],
            vec!["npart".into(), cell(256.0)],
        ]);
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "quantity            box1");
        assert_eq!(lines[1], "-".repeat(lines[0].len()));
        assert_eq!(lines[2], "energy_K    -1234.500000");
        assert_eq!(lines[3], "npart                256");
    }
}
