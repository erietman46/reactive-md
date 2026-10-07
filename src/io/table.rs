//! A table of named `f64` columns: the shared form of the tabular
//! outputs (`results`, `rho`, `radial`). It is written as CSV (one header
//! row, one name per column) and/or as one HDF5 group holding one 1-D
//! dataset per column - the input's `OutputFormat`. Both use the same
//! column names with the unit as a suffix: a column declared here as
//! `pressure[Pa]` is written as `pressure_Pa` (see [`written_name`]);
//! the HDF5 dataset also carries the unit as its `unit` attribute.
//! The two formats differ in precision: the CSV values are rounded for
//! reading ([`rounded`]), the HDF5 datasets hold the full `f64`s - the
//! exact numbers live in `output.h5`. Columns marked with
//! [`Table::set_integer`] (the `cycle` index) hold whole numbers: plain
//! integers in the CSV, an `i64` dataset in the HDF5 file.

use std::io::{self, Write};

/// Named columns of equal length.
#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    /// Column names with their units in brackets (e.g. `rho[A^-3]`); the
    /// files get them as `rho_A^-3` (see [`written_name`]).
    pub names: Vec<String>,
    /// The column data, `columns[k]` belongs to `names[k]`.
    pub columns: Vec<Vec<f64>>,
    /// Which columns hold whole numbers (`integers[k]` belongs to
    /// `names[k]`): plain integers in the CSV, an `i64` dataset in the
    /// HDF5 file.
    integers: Vec<bool>,
}

impl Table {
    /// An empty table with the given column names.
    pub fn new<S: AsRef<str>>(names: &[S]) -> Table {
        Table {
            names: names.iter().map(|n| n.as_ref().to_string()).collect(),
            columns: vec![Vec::new(); names.len()],
            integers: vec![false; names.len()],
        }
    }

    /// Mark the column `name` as a column of whole numbers: written
    /// without a decimal separator in the CSV and as an `i64` dataset
    /// in the HDF5 file.
    ///
    /// # Panics
    ///
    /// If the table has no column with that name.
    pub fn set_integer(&mut self, name: &str) {
        let i = self
            .names
            .iter()
            .position(|n| n == name)
            .unwrap_or_else(|| panic!("no column named {name}"));
        self.integers[i] = true;
    }

    /// Append one row (one value per column).
    ///
    /// # Panics
    ///
    /// If the row does not have one value per column.
    pub fn push_row(&mut self, row: &[f64]) {
        assert_eq!(
            row.len(),
            self.columns.len(),
            "row length != number of columns"
        );
        for (column, &x) in self.columns.iter_mut().zip(row) {
            column.push(x);
        }
    }

    /// Number of rows.
    pub fn len(&self) -> usize {
        self.columns.first().map_or(0, Vec::len)
    }

    /// Whether the table has no rows.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The CSV header row (no newline): the written column names, the
    /// same names as the HDF5 datasets.
    pub fn csv_header(&self) -> String {
        self.names
            .iter()
            .map(|n| written_name(n))
            .collect::<Vec<_>>()
            .join(",")
    }

    /// One CSV data row (no newline). The values are rounded for
    /// reading ([`rounded`]); the exact numbers live in the HDF5
    /// output ([`Table::add_to_hdf5`]). Integer columns
    /// ([`set_integer`](Table::set_integer)) are written as plain
    /// integers.
    pub fn csv_row(&self, row: &[f64]) -> String {
        row.iter()
            .zip(&self.integers)
            .map(|(&x, &integer)| {
                if integer {
                    format!("{x:.0}")
                } else {
                    rounded(x)
                }
            })
            .collect::<Vec<_>>()
            .join(",")
    }

    /// Write the whole table as CSV.
    ///
    /// # Errors
    ///
    /// The I/O errors of `out`.
    pub fn write_csv(&self, out: &mut dyn Write) -> io::Result<()> {
        writeln!(out, "{}", self.csv_header())?;
        let mut row = vec![0.0; self.columns.len()];
        for i in 0..self.len() {
            for (x, column) in row.iter_mut().zip(&self.columns) {
                *x = column[i];
            }
            writeln!(out, "{}", self.csv_row(&row))?;
        }
        Ok(())
    }

    /// Add the table as the group `group` of the HDF5 file being built:
    /// one 1-D dataset per column - `f64`, or `i64` for the integer
    /// columns ([`set_integer`](Table::set_integer)) - named like the
    /// CSV header (`pressure_Pa` - no `[...]`, which tools like
    /// `h5dump -d` read as a subset selection), with the unit also as
    /// the attribute `unit = "Pa"`.
    pub fn add_to_hdf5(&self, file: &mut hdf5_pure::FileBuilder, group: &str) {
        let mut g = file.create_group(group);
        for ((name, column), &integer) in self.names.iter().zip(&self.columns).zip(&self.integers) {
            let (_, unit) = split_unit(name);
            let dataset = if integer {
                let values: Vec<i64> = column.iter().map(|&x| x as i64).collect();
                g.create_dataset(&written_name(name)).with_i64_data(&values)
            } else {
                g.create_dataset(&written_name(name)).with_f64_data(column)
            };
            if let Some(unit) = unit {
                dataset.set_attr("unit", hdf5_pure::AttrValue::String(unit.to_string()));
            }
        }
        file.add_group(g.finish());
    }
}

/// The name a column is written under in both formats: `name[unit]`
/// becomes `name_unit`, a name without a unit stays as it is.
pub fn written_name(name: &str) -> String {
    match split_unit(name) {
        (base, Some(unit)) => format!("{base}_{unit}"),
        (base, None) => base.to_string(),
    }
}

/// One value rounded for reading: six decimals in the plain range of
/// the tables (`1.0e-4 <= |x| < 1.0e10`), a six-decimal scientific
/// form for the very small and very large magnitudes. The CSV tables
/// and the stdout report print this form; the HDF5 output keeps the
/// exact `f64`.
pub fn rounded(x: f64) -> String {
    if x != 0.0 && (x.abs() < 1.0e-4 || x.abs() >= 1.0e10) {
        format!("{x:.6e}")
    } else {
        format!("{x:.6}")
    }
}

/// Split a column name `name[unit]` into `("name", Some("unit"))`; a name
/// without a trailing `[...]` has no unit.
pub fn split_unit(name: &str) -> (&str, Option<&str>) {
    match name.strip_suffix(']').and_then(|n| n.split_once('[')) {
        Some((base, unit)) => (base, Some(unit)),
        None => (name, None),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Table {
        let mut t = Table::new(&["r[A]", "g(r)"]);
        t.push_row(&[0.5, 0.0]);
        t.push_row(&[1.5, 2.25]);
        t
    }

    #[test]
    fn csv_is_rounded_and_hdf5_keeps_the_full_value() {
        let mut out = Vec::new();
        sample().write_csv(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("r_A,g(r)"));
        // The CSV values are rounded to six decimals for reading.
        assert_eq!(lines.next(), Some("0.500000,0.000000"));
        assert_eq!(lines.next(), Some("1.500000,2.250000"));

        // The HDF5 datasets hold the exact f64s: a value the six
        // decimals cannot express survives there.
        let x = 1.0 + 1.0e-12;
        assert_ne!(x, 1.000_000);
        let mut t = Table::new(&["x"]);
        t.push_row(&[x]);
        let mut out = Vec::new();
        t.write_csv(&mut out).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap().lines().nth(1),
            Some("1.000000")
        );
        let mut builder = hdf5_pure::FileBuilder::new();
        t.add_to_hdf5(&mut builder, "results");
        let file = hdf5_pure::File::from_bytes(builder.finish().unwrap()).unwrap();
        assert_eq!(
            file.dataset("results/x").unwrap().read_f64().unwrap(),
            vec![x]
        );
    }

    #[test]
    fn integer_columns_are_whole_numbers_in_both_formats() {
        let mut t = Table::new(&["cycle", "rho[A^-3]"]);
        t.set_integer("cycle");
        t.push_row(&[1.0, 0.8]);
        t.push_row(&[2.0, 0.9]);

        let mut out = Vec::new();
        t.write_csv(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("cycle,rho_A^-3"));
        assert_eq!(lines.next(), Some("1,0.800000"));
        assert_eq!(lines.next(), Some("2,0.900000"));

        let mut builder = hdf5_pure::FileBuilder::new();
        t.add_to_hdf5(&mut builder, "results");
        let file = hdf5_pure::File::from_bytes(builder.finish().unwrap()).unwrap();
        let cycle = file.dataset("results/cycle").unwrap();
        assert_eq!(cycle.dtype().unwrap(), hdf5_pure::DType::I64);
        assert_eq!(cycle.read_i64().unwrap(), vec![1, 2]);
        let rho = file.dataset("results/rho_A^-3").unwrap();
        assert_eq!(rho.dtype().unwrap(), hdf5_pure::DType::F64);
        assert_eq!(rho.read_f64().unwrap(), vec![0.8, 0.9]);
    }

    #[test]
    #[should_panic(expected = "no column named")]
    fn integer_columns_are_marked_by_name() {
        let mut t = sample();
        t.set_integer("cycle");
    }

    #[test]
    #[should_panic(expected = "row length")]
    fn rows_must_fill_every_column() {
        sample().push_row(&[1.0]);
    }

    #[test]
    fn units_move_from_the_name_into_an_attribute() {
        assert_eq!(
            split_unit("pressure_box1[Pa]"),
            ("pressure_box1", Some("Pa"))
        );
        assert_eq!(split_unit("rho[A^-3]"), ("rho", Some("A^-3")));
        assert_eq!(split_unit("g(r)"), ("g(r)", None));
        assert_eq!(split_unit("cycle"), ("cycle", None));
        assert_eq!(written_name("pressure_box1[Pa]"), "pressure_box1_Pa");
        assert_eq!(written_name("rho[A^-3]"), "rho_A^-3");
        assert_eq!(written_name("g(r)"), "g(r)");
    }

    #[test]
    fn hdf5_group_holds_one_dataset_per_column() {
        let mut builder = hdf5_pure::FileBuilder::new();
        sample().add_to_hdf5(&mut builder, "radial");
        let file = hdf5_pure::File::from_bytes(builder.finish().unwrap()).unwrap();
        let mut names = file.group("radial").unwrap().datasets().unwrap();
        names.sort();
        assert_eq!(names, vec!["g(r)", "r_A"]);
        let r = file.dataset("radial/r_A").unwrap();
        assert_eq!(r.read_f64().unwrap(), vec![0.5, 1.5]);
        assert_eq!(
            r.attrs().unwrap()["unit"],
            hdf5_pure::AttrValue::String("A".into())
        );
        let g = file.dataset("radial/g(r)").unwrap();
        assert_eq!(g.read_f64().unwrap(), vec![0.0, 2.25]);
        assert!(!g.attrs().unwrap().contains_key("unit"));
    }
}
