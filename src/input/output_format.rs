//! The `OutputFormat` of `input.json`: which files the tabular outputs
//! are written to.

use serde::Deserialize;

/// The file format(s) of the tabular outputs `results`, `rho` and
/// `radial` (`OutputFormat`): CSV files, one `output.h5` file, or both
/// (the default). Lowercase spellings are accepted too.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OutputFormat {
    /// `results.csv`, `rho.csv`, `radial.csv`.
    #[serde(rename = "CSV", alias = "csv")]
    Csv,
    /// `output.h5`, one group per table.
    #[serde(rename = "HDF5", alias = "hdf5")]
    Hdf5,
    /// Both the CSV files and `output.h5`.
    #[default]
    #[serde(rename = "Both", alias = "both")]
    Both,
}

impl OutputFormat {
    /// Whether the CSV files are written.
    pub fn csv(self) -> bool {
        self != OutputFormat::Hdf5
    }

    /// Whether `output.h5` is written.
    pub fn hdf5(self) -> bool {
        self != OutputFormat::Csv
    }

    /// The input value ("CSV" / "HDF5" / "Both").
    pub fn name(self) -> &'static str {
        match self {
            OutputFormat::Csv => "CSV",
            OutputFormat::Hdf5 => "HDF5",
            OutputFormat::Both => "Both",
        }
    }
}
