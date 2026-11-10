//! A table of named `f64` columns: the form of every tabular output. It
//! is written as a CSV file (values rounded for reading) and as an HDF5
//! group of 1-D datasets (full precision; see `crate::io::output`). The
//! column names are the CSV headers and the dataset names: lowercase
//! words joined by `_`, the unit as the last word (`pressure_box1_Pa`,
//! `density_kg_per_m3`). Integer columns (`cycle`, counts) hold whole
//! numbers.

use std::io::{self, Write};

/// Named columns of equal length.
#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    /// The column names.
    pub names: Vec<String>,
    /// The values, one vector per column.
    pub columns: Vec<Vec<f64>>,
    /// Which columns hold whole numbers.
    pub integers: Vec<bool>,
    /// A text column before the others (its name and one label per
    /// row), as in the `statistic` (`mean`, `std`) of the block averages.
    pub labels: Option<(String, Vec<String>)>,
}

impl Table {
    /// An empty table; `integer` names the columns of whole numbers.
    ///
    /// # Panics
    ///
    /// If a name holds anything but letters, digits, `_` and `-` (the
    /// names must be valid CSV headers and HDF5 dataset names).
    pub fn new<S: AsRef<str>>(names: &[S], integer: &[&str]) -> Table {
        let names: Vec<String> = names.iter().map(|n| n.as_ref().to_string()).collect();
        for name in &names {
            check_name(name);
        }
        Table {
            integers: names
                .iter()
                .map(|n| integer.contains(&n.as_str()))
                .collect(),
            columns: vec![Vec::new(); names.len()],
            names,
            labels: None,
        }
    }

    /// This table with the text column `name` before the others; its
    /// rows come from [`Table::push_labelled_row`].
    #[must_use]
    pub fn labelled(mut self, name: &str) -> Table {
        check_name(name);
        self.labels = Some((name.to_string(), Vec::new()));
        self
    }

    /// Append one row with its label.
    ///
    /// # Panics
    ///
    /// If the table has no text column, or the row does not have one
    /// value per column.
    pub fn push_labelled_row(&mut self, label: &str, row: &[f64]) {
        self.labels
            .as_mut()
            .expect("a labelled table")
            .1
            .push(label.to_string());
        self.push_row(row);
    }

    /// Append one row.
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

    /// The number of rows.
    pub fn rows(&self) -> usize {
        self.columns.first().map_or(0, Vec::len)
    }

    /// The CSV header (no newline).
    pub fn csv_header(&self) -> String {
        match &self.labels {
            Some((name, _)) => format!("{name},{}", self.names.join(",")),
            None => self.names.join(","),
        }
    }

    /// One CSV row (no newline): integers plain, the rest [`rounded`].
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
        for i in 0..self.rows() {
            let row: Vec<f64> = self.columns.iter().map(|c| c[i]).collect();
            match &self.labels {
                Some((_, labels)) => writeln!(out, "{},{}", labels[i], self.csv_row(&row))?,
                None => writeln!(out, "{}", self.csv_row(&row))?,
            }
        }
        Ok(())
    }
}

/// Whether `name` holds only letters, digits, `_` and `-`: a valid CSV and
/// HDF5 name. Component names go into column names, so the input checks them
/// with this too.
pub fn valid_name(name: &str) -> bool {
    name.chars()
        .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
}

fn check_name(name: &str) {
    assert!(
        valid_name(name),
        "Error Table !!! The column name '{name}' is not a valid CSV and HDF5 name"
    );
}

/// A value rounded for reading: six decimals, or six-decimal scientific
/// notation outside `1e-4 <= |x| < 1e10`.
pub fn rounded(x: f64) -> String {
    if x != 0.0 && (x.abs() < 1.0e-4 || x.abs() >= 1.0e10) {
        format!("{x:.6e}")
    } else {
        format!("{x:.6}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csv_is_rounded_and_integers_are_plain() {
        let mut t = Table::new(&["cycle", "density_per_A3"], &["cycle"]);
        t.push_row(&[1.0, 0.8]);
        t.push_row(&[2.0, 1.0 + 1.0e-12]);
        let mut out = Vec::new();
        t.write_csv(&mut out).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "cycle,density_per_A3\n1,0.800000\n2,1.000000\n"
        );
        assert_eq!(rounded(1.0e-13), "1.000000e-13");
    }

    #[test]
    fn the_labels_come_first() {
        let mut t = Table::new(&["box", "energy_K"], &["box"]).labelled("statistic");
        t.push_labelled_row("mean", &[1.0, -2.5]);
        t.push_labelled_row("std", &[1.0, 0.25]);
        let mut out = Vec::new();
        t.write_csv(&mut out).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "statistic,box,energy_K\nmean,1,-2.500000\nstd,1,0.250000\n"
        );
    }

    #[test]
    #[should_panic(expected = "not a valid CSV and HDF5 name")]
    fn names_must_be_valid_dataset_names() {
        let _ = Table::new(&["g(r)"], &[]);
    }

    #[test]
    #[should_panic(expected = "row length")]
    fn rows_must_fill_every_column() {
        Table::new(&["a", "b"], &[]).push_row(&[1.0]);
    }
}
