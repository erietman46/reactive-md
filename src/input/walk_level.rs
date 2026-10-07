//! The `MaxWalkLevel` of `input.json`: the accelerator cap of the run.

use crate::neighbors::WalkLevel;
use serde::Deserialize;

/// The fastest walk level the dynamic selection of the run may pick
/// (`MaxWalkLevel`) - the accelerator cap of `crate::neighbors::walk`:
/// `Auto` (the default - the dynamic check picks the Verlet list, the
/// cell grid or the full scan, whichever is valid and worth its
/// overhead), `List` (the same selection, spelled as its cap: at most
/// the list gather), `Grid` (no list gather: the cell-grid stencil or
/// the full scan) or `FullScan` (no structure at all: the
/// pre-acceleration behavior, under which not even a list is built).
/// Lowercase spellings are accepted too. A forced walk of the tests is
/// explicit and not capped.
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MaxWalkLevel {
    /// The dynamic level selection (the default): the list, the grid
    /// or the full scan - whichever the checks find valid and worth
    /// its overhead. The list is the maximum level.
    #[default]
    #[serde(rename = "Auto", alias = "auto")]
    Auto,
    /// At most the Verlet-list gather - the same selection as `Auto`,
    /// spelled as the cap that allows the list.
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
    /// [`crate::system::System::max_walk_level`]): `Auto` and `List`
    /// both allow the list - the un-capped dynamic selection.
    pub fn walk_level(self) -> WalkLevel {
        match self {
            MaxWalkLevel::Auto | MaxWalkLevel::List => WalkLevel::List,
            MaxWalkLevel::Grid => WalkLevel::Grid,
            MaxWalkLevel::FullScan => WalkLevel::FullScan,
        }
    }

    /// The input value ("Auto" / "List" / "Grid" / "FullScan").
    pub fn name(self) -> &'static str {
        match self {
            MaxWalkLevel::Auto => "Auto",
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
            "auto" => Some(MaxWalkLevel::Auto),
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
            ("Auto", MaxWalkLevel::Auto),
            ("auto", MaxWalkLevel::Auto),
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
        // Auto and List are the same cap: the un-capped selection.
        assert_eq!(MaxWalkLevel::default(), MaxWalkLevel::Auto);
        assert_eq!(
            MaxWalkLevel::Auto.walk_level(),
            MaxWalkLevel::List.walk_level()
        );
        // Unknown values are rejected (the CLI returns None).
        assert!(serde_json::from_str::<MaxWalkLevel>("\"Cells\"").is_err());
        assert_eq!(MaxWalkLevel::from_input("Cells"), None);
    }
}
