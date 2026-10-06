//! A table of named `f64` columns: the shared form of the tabular
//! outputs (`results`, `rho`, `radial`). It is written as CSV (one header
//! row, one name per column) and/or as one HDF5 group holding one 1-D
//! dataset per column - the input's `OutputFormat`. Both use the same
//! column names with the unit as a suffix: a column declared here as
//! `pressure[Pa]` is written as `pressure_Pa` (see [`written_name`]);
//! the HDF5 dataset also carries the unit as its `unit` attribute.

use std::io::{self, Write};

/// Named columns of equal length.
#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    /// Column names with their units in brackets (e.g. `rho[A^-3]`); the
    /// files get them as `rho_A^-3` (see [`written_name`]).
    pub names: Vec<String>,
    /// The column data, `columns[k]` belongs to `names[k]`.
    pub columns: Vec<Vec<f64>>,
}

impl Table {
    /// An empty table with the given column names.
    pub fn new<S: AsRef<str>>(names: &[S]) -> Table {
        Table {
            names: names.iter().map(|n| n.as_ref().to_string()).collect(),
            columns: vec![Vec::new(); names.len()],
        }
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

    /// One CSV data row (no newline). `{:e}` is the shortest form that
    /// reads back to exactly the same `f64`.
    pub fn csv_row(row: &[f64]) -> String {
        row.iter()
            .map(|x| format!("{x:e}"))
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
            writeln!(out, "{}", Table::csv_row(&row))?;
        }
        Ok(())
    }

    /// Add the table as the group `group` of the HDF5 file being built:
    /// one 1-D `f64` dataset per column, named like the CSV header
    /// (`pressure_Pa` - no `[...]`, which tools like `h5dump -d` read as a
    /// subset selection), with the unit also as the attribute
    /// `unit = "Pa"`.
    pub fn add_to_hdf5(&self, file: &mut hdf5_pure::FileBuilder, group: &str) {
        let mut g = file.create_group(group);
        for (name, column) in self.names.iter().zip(&self.columns) {
            let (_, unit) = split_unit(name);
            let dataset = g.create_dataset(&written_name(name)).with_f64_data(column);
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
    fn csv_has_one_header_row_and_round_trips() {
        let mut out = Vec::new();
        sample().write_csv(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("r_A,g(r)"));
        let rows: Vec<Vec<f64>> = lines
            .map(|l| l.split(',').map(|t| t.parse().unwrap()).collect())
            .collect();
        assert_eq!(rows, vec![vec![0.5, 0.0], vec![1.5, 2.25]]);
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
