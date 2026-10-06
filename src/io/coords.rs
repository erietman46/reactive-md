//! Coordinate file I/O through molio, in the extended XYZ or the PDB
//! format, replacing the homegrown `coordold`/`coordnew` text files.
//!
//! The FORTRAN code stores all particles (of both boxes) in a single text
//! file with a per-particle box index. Both supported formats describe a
//! single simulation box, so the Gibbs ensemble uses one file per box:
//! `coordold_1.xyz` / `coordold_2.xyz` and `coordnew_1.xyz` /
//! `coordnew_2.xyz`; a single-box simulation uses `coordold.xyz` /
//! `coordnew.xyz` (or the `.pdb` equivalents). The box length is stored in
//! the extended XYZ `Lattice` entry or the PDB `CRYST1` record.
//!
//! Which format is used for the three coordinate files of a run (restart
//! input, movie trajectory, final state) is decided in `crate::input` from
//! the file names given in the input file.

use std::path::Path;

use molio::atom::Atom;
use molio::format::FormatKind;
use molio::frame::Frame;
use molio::trajectory::{Trajectory, TrajectoryWriter};
use molio::unit_cell::{CellShape, UnitCell};
use serde::Deserialize;

/// A coordinate file format. The format of a file is normally recognized
/// from its extension; the input file can also state it explicitly (the
/// `RestartFormat`, `TrajectoryFormat` and `FinalCoordinateFormat` keys).
#[derive(Deserialize, schemars::JsonSchema, Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FileFormat {
    /// Extended XYZ: full-precision coordinates plus a `Lattice` entry.
    #[default]
    #[serde(rename = "XYZ")]
    Xyz,
    /// PDB: `CRYST1` box record, three decimals per coordinate.
    #[serde(rename = "PDB")]
    Pdb,
}

impl FileFormat {
    /// Short name used in messages and input values ("XYZ" / "PDB").
    pub fn name(self) -> &'static str {
        match self {
            FileFormat::Xyz => "XYZ",
            FileFormat::Pdb => "PDB",
        }
    }

    /// File extension of this format ("xyz" / "pdb").
    pub fn extension(self) -> &'static str {
        match self {
            FileFormat::Xyz => "xyz",
            FileFormat::Pdb => "pdb",
        }
    }

    /// Recognize the format from a file name extension (case
    /// insensitive); `None` when the extension is missing or unknown.
    pub fn from_path(path: &str) -> Option<Self> {
        let ext = Path::new(path).extension()?.to_str()?.to_ascii_lowercase();
        match ext.as_str() {
            "xyz" => Some(FileFormat::Xyz),
            "pdb" => Some(FileFormat::Pdb),
            _ => None,
        }
    }

    fn format_kind(self) -> FormatKind {
        match self {
            FileFormat::Xyz => FormatKind::XYZ,
            FileFormat::Pdb => FormatKind::PDB,
        }
    }
}

/// A box read from a coordinate file: its length, the atom names and the
/// atom positions.
pub type NamedBox = (f64, Vec<String>, Vec<[f64; 3]>);

/// Coordinate file name for box `ibox` (0-based) of an `nbox`-box
/// simulation: the given file as-is for one box, and the box number
/// inserted before the extension for the Gibbs ensemble
/// (`coordold.xyz` becomes `coordold_1.xyz` / `coordold_2.xyz`).
///
/// # Panics
///
/// If the directory part of the file name is not valid UTF-8.
pub fn coord_file(file: &str, ibox: usize, nbox: usize) -> String {
    if nbox == 1 {
        return file.to_string();
    }

    let path = Path::new(file);
    let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or(file);
    let name = match path.extension().and_then(|e| e.to_str()) {
        Some(ext) => format!("{stem}_{}.{ext}", ibox + 1),
        None => format!("{stem}_{}", ibox + 1),
    };
    match path.parent().filter(|p| !p.as_os_str().is_empty()) {
        Some(dir) => dir.join(name).to_str().unwrap().to_string(),
        None => name,
    }
}

/// Read a simulation box from a coordinate file. Returns the box length
/// (the cell must be cubic), the atom names and the atom positions; in a
/// mixture the atom names identify the species of every particle.
///
/// # Errors
///
/// `Error Opening/Reading {path} !!! ...`: an unreadable file, no frame,
/// no unit cell, or a non-cubic cell.
// The cubic-cell check is exact on purpose: the cell must be a cube, not
// close to one.
#[allow(clippy::float_cmp)]
pub fn read_box_named(path: &str, format: FileFormat) -> Result<NamedBox, String> {
    let mut trajectory = Trajectory::open_with_format(path, format.format_kind())
        .map_err(|e| format!("Error Opening {path} !!! {e}"))?;
    let frame = trajectory
        .read()
        .map_err(|e| format!("Error Reading {path} !!! {e}"))?
        .ok_or_else(|| format!("Error Reading {path} !!! No Frame Found"))?;

    if frame.cell().shape == CellShape::Infinite {
        return Err(format!(
            "Error Box !!! No unit cell found in {path} !!! The box length is stored in the Lattice entry (XYZ) or CRYST1 record (PDB)"
        ));
    }

    let lengths = frame.cell().lengths();
    if !(lengths[0] == lengths[1] && lengths[1] == lengths[2]) {
        return Err(format!(
            "Error Box !!! Only cubic boxes are supported in {path}"
        ));
    }

    // The extended-XYZ reader stores the label in `symbol` and leaves
    // `name` empty; the PDB reader fills `name`.
    let names: Vec<String> = frame
        .topology()
        .atoms
        .iter()
        .map(|atom| {
            if atom.name.is_empty() {
                atom.symbol.clone()
            } else {
                atom.name.clone()
            }
        })
        .collect();

    Ok((lengths[0], names, frame.positions().clone()))
}

/// Read a simulation box from a coordinate file. Returns the box length
/// (the cell must be cubic) and the atom positions.
///
/// # Errors
///
/// Propagated from [`read_box_named`].
pub fn read_box(path: &str, format: FileFormat) -> Result<(f64, Vec<[f64; 3]>), String> {
    let (box_len, _names, positions) = read_box_named(path, format)?;
    Ok((box_len, positions))
}

/// Write a simulation box (box length, atom names and positions) to a
/// coordinate file. In a mixture every particle carries the name of its
/// component.
///
/// # Errors
///
/// `Error Opening/Writing {path} !!! ...`: the file cannot be created
/// or the frame cannot be written.
pub fn write_box_named(
    path: &str,
    format: FileFormat,
    atom_names: &[String],
    box_len: f64,
    positions: &[[f64; 3]],
) -> Result<(), String> {
    // A one-frame trajectory.
    TrajectoryFile::create(path, format)?.write_frame([box_len; 3], positions, atom_names)
}

/// Write a simulation box (box length and atom positions) to a coordinate
/// file. `atom_name` is the name of the component the particles belong to
/// (the `Name` field of the component in the input file).
///
/// # Errors
///
/// Propagated from [`write_box_named`].
pub fn write_box(
    path: &str,
    format: FileFormat,
    atom_name: &str,
    box_len: f64,
    positions: &[[f64; 3]],
) -> Result<(), String> {
    let names = vec![atom_name.to_string(); positions.len()];
    write_box_named(path, format, &names, box_len, positions)
}

/// The movie trajectory (`traject.xyz` / `traject.pdb`): one frame per
/// sampled cycle. Every atom is written under the name of the component
/// it belongs to, so a mixture is visible in the movie.
pub struct TrajectoryFile {
    writer: TrajectoryWriter,
    /// The file path, for the error messages.
    path: String,
}

impl TrajectoryFile {
    /// Create a trajectory file at `path` in the given format.
    ///
    /// # Errors
    ///
    /// `Error Opening {path} !!! ...`: the file cannot be created.
    pub fn create(path: &str, format: FileFormat) -> Result<Self, String> {
        let writer = Trajectory::create_with_format(path, format.format_kind())
            .map_err(|e| format!("Error Opening {path} !!! {e}"))?;
        Ok(Self {
            writer,
            path: path.to_string(),
        })
    }

    /// Append one frame with the given cell lengths, positions and atom
    /// names.
    ///
    /// # Errors
    ///
    /// `Error Writing {path} !!! ...`: the frame cannot be written.
    pub fn write_frame(
        &mut self,
        lengths: [f64; 3],
        positions: &[[f64; 3]],
        atom_names: &[String],
    ) -> Result<(), String> {
        let mut frame = Frame::new();
        frame.set_unit_cell(UnitCell::new_from_lengths(lengths.into()));
        for (name, &pos) in atom_names.iter().zip(positions.iter()) {
            frame.add_atom(Atom::new(name), pos);
        }
        self.writer
            .write(&frame)
            .map_err(|e| format!("Error Writing {} !!! {e}", self.path))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn temp_path(name: &str) -> String {
        let path: PathBuf = [
            std::env::temp_dir(),
            PathBuf::from(format!(
                "mc_coords_test_{name}_{pid}",
                pid = std::process::id()
            )),
        ]
        .iter()
        .cloned()
        .collect();
        let _ = std::fs::remove_file(&path);
        path.to_str().unwrap().to_string()
    }

    #[test]
    fn formats_are_recognized_from_extensions() {
        assert_eq!(FileFormat::from_path("coordold.xyz"), Some(FileFormat::Xyz));
        assert_eq!(FileFormat::from_path("coordold.pdb"), Some(FileFormat::Pdb));
        assert_eq!(FileFormat::from_path("Movie.PDB"), Some(FileFormat::Pdb));
        assert_eq!(
            FileFormat::from_path("dir.d/coordold.XYZ"),
            Some(FileFormat::Xyz)
        );
        assert_eq!(FileFormat::from_path("coordold"), None);
        assert_eq!(FileFormat::from_path("coordold.dcd"), None);
    }

    #[test]
    fn file_names_follow_the_box_convention() {
        assert_eq!(coord_file("coordold.xyz", 0, 1), "coordold.xyz");
        assert_eq!(coord_file("coordnew.pdb", 0, 1), "coordnew.pdb");
        assert_eq!(coord_file("coordold.xyz", 0, 2), "coordold_1.xyz");
        assert_eq!(coord_file("coordold.xyz", 1, 2), "coordold_2.xyz");
        assert_eq!(coord_file("coordnew.pdb", 1, 2), "coordnew_2.pdb");
        assert_eq!(coord_file("run/coordold.xyz", 1, 2), "run/coordold_2.xyz");
    }

    #[test]
    fn round_trip_preserves_box_and_positions() {
        let path = temp_path("roundtrip");
        let positions = [[1.5, 2.5, 3.5], [4.0, 0.5, 7.25], [7.9, 7.9, 0.1]];
        write_box(&path, FileFormat::Xyz, "LJ", 8.0, &positions).expect("write failed");

        let (box_len, read_back) = read_box(&path, FileFormat::Xyz).expect("read failed");
        assert_eq!(box_len, 8.0);
        assert_eq!(read_back.len(), 3);
        for (got, want) in read_back.iter().zip(positions.iter()) {
            for g in got.iter().zip(want.iter()) {
                assert!((g.0 - g.1).abs() < 1e-6);
            }
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn pdb_round_trips_with_three_decimals() {
        let path = temp_path("roundtrip_pdb");
        let positions = [[1.5, 2.5, 3.5], [4.0, 0.5, 7.25]];
        write_box(&path, FileFormat::Pdb, "LJ", 8.0, &positions).expect("write failed");

        let (box_len, read_back) = read_box(&path, FileFormat::Pdb).expect("read failed");
        assert_eq!(box_len, 8.0);
        assert_eq!(read_back.len(), 2);
        for (got, want) in read_back.iter().zip(positions.iter()) {
            for g in got.iter().zip(want.iter()) {
                assert!((g.0 - g.1).abs() < 1e-3);
            }
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn empty_box_round_trips() {
        let path = temp_path("empty");
        write_box(&path, FileFormat::Xyz, "LJ", 6.5, &[]).expect("write failed");
        let (box_len, read_back) = read_box(&path, FileFormat::Xyz).expect("read failed");
        assert_eq!(box_len, 6.5);
        assert_eq!(read_back, [] as [[f64; 3]; 0]);
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn written_file_is_extended_xyz() {
        let path = temp_path("xyz");
        write_box(
            &path,
            FileFormat::Xyz,
            "LJ",
            8.0,
            &[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]],
        )
        .expect("write failed");
        let text = std::fs::read_to_string(&path).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("2"), "missing atom count");
        assert!(
            lines.next().unwrap().contains("Lattice="),
            "missing lattice entry"
        );
        assert!(
            text.lines().nth(2).unwrap().starts_with("LJ "),
            "atoms must carry the component name: {text}"
        );
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn pdb_file_has_cryst1_box_record() {
        let path = temp_path("box_pdb");
        write_box(&path, FileFormat::Pdb, "LJ", 8.0, &[[1.0, 2.0, 3.0]]).expect("write failed");
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("CRYST1"), "missing box record");
        assert!(
            text.contains("    8.000    8.000    8.000"),
            "missing cubic cell in CRYST1: {text}"
        );
        assert!(
            text.contains("LJ"),
            "atoms must carry the component name: {text}"
        );
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn file_without_unit_cell_is_a_clear_error() {
        let path = temp_path("nocell");
        write_box(&path, FileFormat::Pdb, "LJ", 8.0, &[[1.0, 2.0, 3.0]]).expect("write failed");
        // Strip the CRYST1 record to imitate a file written without a box.
        let text = std::fs::read_to_string(&path).unwrap();
        let without_cell = text
            .lines()
            .filter(|l| !l.starts_with("CRYST1"))
            .collect::<Vec<_>>()
            .join("\n");
        std::fs::write(&path, without_cell).unwrap();

        let err = read_box(&path, FileFormat::Pdb).expect_err("missing cell must be rejected");
        assert!(
            err.contains("No unit cell found"),
            "unexpected error: {err}"
        );
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn non_cubic_cell_is_rejected() {
        let path = temp_path("noncubic");
        let mut frame = Frame::new();
        frame.set_unit_cell(UnitCell::new_from_lengths([8.0, 9.0, 8.0].into()));
        frame.add_atom(Atom::new("LJ"), [1.0, 1.0, 1.0]);
        let mut trajectory = Trajectory::create_with_format(&path, FormatKind::XYZ).unwrap();
        trajectory.write(&frame).unwrap();
        drop(trajectory);

        let err = read_box(&path, FileFormat::Xyz).expect_err("non-cubic box must be rejected");
        assert!(err.contains("cubic"), "unexpected error: {err}");
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn missing_file_is_a_clear_error() {
        let path = temp_path("does_not_exist");
        let err = read_box(&path, FileFormat::Xyz).expect_err("missing file must be rejected");
        assert!(err.contains("Error Opening"), "unexpected error: {err}");
    }

    #[test]
    fn named_round_trip_preserves_the_atom_names() {
        let path = temp_path("names");
        let positions = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]];
        let names: Vec<String> = ["Ar", "Xe", "Ar"]
            .iter()
            .map(std::string::ToString::to_string)
            .collect();
        write_box_named(&path, FileFormat::Xyz, &names, 8.0, &positions).expect("write failed");

        let (box_len, read_names, read_back) =
            read_box_named(&path, FileFormat::Xyz).expect("read failed");
        assert_eq!(box_len, 8.0);
        assert_eq!(read_names, names);
        assert_eq!(read_back.len(), 3);
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn trajectory_file_writes_multiple_frames_in_xyz() {
        let path = temp_path("movie");
        let mut trajectory = TrajectoryFile::create(&path, FileFormat::Xyz).unwrap();
        trajectory
            .write_frame(
                [8.0, 8.0, 8.0],
                &[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]],
                &["LJ".to_string(), "LJ".to_string()],
            )
            .unwrap();
        trajectory
            .write_frame([8.5, 8.5, 8.5], &[[0.5, 0.5, 0.5]], &["LJ".to_string()])
            .unwrap();
        drop(trajectory);

        let mut reader = Trajectory::open_with_format(&path, FormatKind::XYZ).unwrap();
        let frame = reader.read().unwrap().expect("first frame");
        assert_eq!(frame.cell().lengths()[0], 8.0);
        assert_eq!(frame.positions().len(), 2);
        let frame = reader.read().unwrap().expect("second frame");
        assert_eq!(frame.cell().lengths()[0], 8.5);
        assert_eq!(frame.positions().len(), 1);
        assert!(reader.read().unwrap().is_none(), "only two frames");
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn trajectory_file_writes_pdb_with_box_record() {
        let path = temp_path("movie_pdb");
        let mut trajectory = TrajectoryFile::create(&path, FileFormat::Pdb).unwrap();
        trajectory
            .write_frame([8.0, 8.0, 8.0], &[[1.0, 2.0, 3.0]], &["LJ".to_string()])
            .unwrap();
        drop(trajectory);

        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("MODEL"), "missing model record");
        assert!(text.contains("CRYST1"), "missing box record");
        assert!(text.contains("ENDMDL"), "missing end record");
        let _ = std::fs::remove_file(&path);
    }
}
