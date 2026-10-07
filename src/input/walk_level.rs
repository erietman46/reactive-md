//! The `MaxWalkLevel` of `input.json`: the fastest accelerator level
//! the walks of a run may use.

use crate::neighbors::WalkLevel;
use serde::Deserialize;

/// The fastest walk level the dynamic selection of the run may pick
/// (`MaxWalkLevel`) - the accelerator cap of
/// `crate::neighbors::walk`: `List` (the default, the full
/// acceleration), `Grid` (no list gather: the cell-grid stencil or
/// the full scan) or `FullScan` (no structure at all: the
/// pre-acceleration behavior, under which not even a list is built).
/// Lowercase spellings are accepted too. A forced walk of the tests
/// is explicit and not capped.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MaxWalkLevel {
    /// At most the Verlet-list gather: the un-capped default.
    #[default]
    #[serde(rename = "List", alias = "list")]
    List,
    /// At most the cell-grid stencil: the list is never walked.
    #[serde(rename = "Grid", alias = "grid")]
    Grid,
    /// The plain full scan everywhere - no list or grid is built.
    #[serde(rename = "FullScan", alias = "fullscan", alias = "full-scan")]
    FullScan,
}

impl MaxWalkLevel {
    /// The walk level of the shared engine (the cap of
    /// [`crate::system::System::max_walk_level`]).
    pub fn walk_level(self) -> WalkLevel {
        match self {
            MaxWalkLevel::List => WalkLevel::List,
            MaxWalkLevel::Grid => WalkLevel::Grid,
            MaxWalkLevel::FullScan => WalkLevel::FullScan,
        }
    }

    /// The input value ("List" / "Grid" / "FullScan").
    pub fn name(self) -> &'static str {
        match self {
            MaxWalkLevel::List => "List",
            MaxWalkLevel::Grid => "Grid",
            MaxWalkLevel::FullScan => "FullScan",
        }
    }

    /// The level of an input value, for the command line
    /// (`--max-walk-level=...`, case insensitive); `None` for an
    /// unknown value.
    pub fn from_input(value: &str) -> Option<MaxWalkLevel> {
        match value.to_ascii_lowercase().as_str() {
            "list" => Some(MaxWalkLevel::List),
            "grid" => Some(MaxWalkLevel::Grid),
            "fullscan" | "full-scan" => Some(MaxWalkLevel::FullScan),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_levels_parse_and_map() {
        for (value, expected) in [
            ("List", MaxWalkLevel::List),
            ("list", MaxWalkLevel::List),
            ("Grid", MaxWalkLevel::Grid),
            ("grid", MaxWalkLevel::Grid),
            ("FullScan", MaxWalkLevel::FullScan),
            ("fullscan", MaxWalkLevel::FullScan),
            ("full-scan", MaxWalkLevel::FullScan),
        ] {
            assert_eq!(
                serde_json::from_str::<MaxWalkLevel>(&format!("\"{value}\"")).unwrap(),
                expected,
                "{value}"
            );
            // The CLI spelling accepts the same values.
            assert_eq!(MaxWalkLevel::from_input(value), Some(expected), "{value}");
        }
        // Unknown values are rejected (the CLI returns None).
        assert!(serde_json::from_str::<MaxWalkLevel>("\"Cells\"").is_err());
        assert_eq!(MaxWalkLevel::from_input("Cells"), None);
    }
}
