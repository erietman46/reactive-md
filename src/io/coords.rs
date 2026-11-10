//! Coordinate files through molio: extended XYZ (`.xyz`, `.extxyz`) or
//! PDB (`.pdb`), the format from the extension; a restart also reads
//! the `final_state` group of the `output.h5` of a previous run
//! (`io::h5`). Every file holds one box (its edges in the XYZ `Lattice`
//! entry or the PDB `CRYST1` record); the Gibbs ensemble writes one
//! file per box (`coordnew_1.xyz`, `coordnew_2.xyz`; a restart reads
//! `coordold_1.xyz`, `coordold_2.xyz` alike). The atom names
//! are the component names.

use std::path::Path;

use molio::atom::Atom;
use molio::format::FormatKind;
use molio::frame::Frame;
use molio::property::Property;
use molio::trajectory::{Trajectory, TrajectoryWriter};
use molio::unit_cell::{CellShape, UnitCell};

/// A coordinate file format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FileFormat {
    /// Extended XYZ: full precision.
    Xyz,
    /// PDB: three decimals per coordinate.
    Pdb,
    /// The HDF5 output of a run (`output.h5`): the restart reads its
    /// `final_state` group; no output is written to it.
    Hdf5,
}

impl FileFormat {
    /// The format of a file name, from its extension (any case).
    pub fn from_path(path: &str) -> Option<FileFormat> {
        let ext = Path::new(path).extension()?.to_str()?.to_ascii_lowercase();
        match ext.as_str() {
            "xyz" | "extxyz" => Some(FileFormat::Xyz),
            "pdb" => Some(FileFormat::Pdb),
            "h5" => Some(FileFormat::Hdf5),
            _ => None,
        }
    }

    /// The format of the coordinate file `path`; `hdf5`: whether an
    /// HDF5 file is one (a restart file).
    ///
    /// # Errors
    ///
    /// An unknown extension, or an HDF5 file without `hdf5`: the reason,
    /// without the `Error <key> !!!` prefix.
    pub fn checked(path: &str, hdf5: bool) -> Result<FileFormat, String> {
        match FileFormat::from_path(path) {
            Some(FileFormat::Hdf5) if !hdf5 => Err(format!(
                "'{path}' is the HDF5 output of a run; only RestartFile reads one"
            )),
            Some(format) => Ok(format),
            None => Err(format!(
                "'{path}' needs the extension .xyz, .extxyz or .pdb"
            )),
        }
    }

    fn of(path: &str) -> Result<FormatKind, String> {
        match FileFormat::checked(path, false).map_err(|e| format!("Error Format !!! {e}"))? {
            FileFormat::Xyz => Ok(FormatKind::XYZ),
            FileFormat::Pdb => Ok(FormatKind::PDB),
            FileFormat::Hdf5 => unreachable!("an HDF5 file is no coordinate file"),
        }
    }
}

/// The file of box `ibox` (0-based) of an `nbox`-box run: `file` itself
/// for one box, `_1`/`_2` before the extension for two.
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
        Some(dir) => dir.join(name).to_string_lossy().into_owned(),
        None => name,
    }
}

/// One box of a coordinate file.
#[derive(Debug, PartialEq)]
pub struct CoordinateBox {
    /// The box edges along x, y and z in Angstrom.
    pub length: [f64; 3],
    /// The atom names: the component names.
    pub names: Vec<String>,
    /// The positions in Angstrom.
    pub positions: Vec<[f64; 3]>,
    /// The velocities in Angstrom/fs of an extended XYZ
    /// `velocities:R:3` column, when every atom carries one.
    pub velocities: Option<Vec<[f64; 3]>>,
    /// The box crossings of every particle (the `image` of a particle),
    /// carried by the `final_state` of `output.h5` (`None`: the file
    /// starts from the wrapped positions).
    pub images: Option<Vec<[isize; 3]>>,
}

/// Read one box (the cell must be rectangular).
///
/// # Errors
///
/// `Error ... !!!` for an unreadable file, no frame, no cell or a
/// triclinic cell.
pub fn read_box(path: &str) -> Result<CoordinateBox, String> {
    let mut trajectory = Trajectory::open_with_format(path, FileFormat::of(path)?)
        .map_err(|e| format!("Error Opening {path} !!! {e}"))?;
    let frame = trajectory
        .read()
        .map_err(|e| format!("Error Reading {path} !!! {e}"))?
        .ok_or_else(|| format!("Error Reading {path} !!! No frame found"))?;
    if frame.cell().shape == CellShape::Infinite {
        return Err(format!(
            "Error Box !!! No unit cell found in {path} (the XYZ Lattice entry or the PDB CRYST1 record)"
        ));
    }
    if frame.cell().shape == CellShape::Triclinic {
        return Err(format!(
            "Error Box !!! Only rectangular boxes (all angles 90 degrees) are supported in {path}"
        ));
    }
    let lengths = frame.cell().lengths();
    // The XYZ reader stores the label in `symbol`, the PDB reader in `name`.
    let names = frame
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
    // The `velocities:R:3` column of an extended XYZ: present on every
    // atom or none (the property list is the same for every line, but a
    // file is a file).
    let velocities = frame
        .topology()
        .atoms
        .iter()
        .map(|atom| match atom.properties.get("velocities") {
            Some(molio::property::Property::Vector3D(v)) => Some(*v),
            _ => None,
        })
        .collect();
    Ok(CoordinateBox {
        length: [lengths[0], lengths[1], lengths[2]],
        names,
        positions: frame.positions().clone(),
        velocities,
        images: None,
    })
}

/// Write one box (edge, atom names, positions and, given, the
/// velocities: the `velocities:R:3` column of an extended XYZ a restart
/// reads back; a PDB has no place for them).
///
/// # Errors
///
/// `Error ... !!!` when the file cannot be written.
pub fn write_box(
    path: &str,
    names: &[String],
    box_len: [f64; 3],
    positions: &[[f64; 3]],
    velocities: Option<&[[f64; 3]]>,
) -> Result<(), String> {
    TrajectoryFile::create(path)?.write_frame(box_len, positions, names, velocities)
}

/// A movie file: one frame after the other.
pub struct TrajectoryFile {
    writer: TrajectoryWriter,
    path: String,
    pdb: bool,
}

impl TrajectoryFile {
    /// # Errors
    ///
    /// `Error ... !!!` when the file cannot be created.
    pub fn create(path: &str) -> Result<TrajectoryFile, String> {
        let writer = Trajectory::create_with_format(path, FileFormat::of(path)?)
            .map_err(|e| format!("Error Opening {path} !!! {e}"))?;
        Ok(TrajectoryFile {
            writer,
            path: path.to_string(),
            pdb: FileFormat::from_path(path) == Some(FileFormat::Pdb),
        })
    }

    /// Append one frame with the cell edges, positions, atom names and,
    /// given, the velocities (see [`write_box`]). A PDB has fixed
    /// columns: the element symbol (2 columns) is left blank for a longer
    /// name, and a name longer than 4 or a coordinate outside
    /// -999.999..9999.999 A (the `%8.3f` field; an unwrapped trajectory
    /// that drifted that far) is refused rather than shifting the line.
    ///
    /// # Errors
    ///
    /// `Error Writing ... !!!` when the frame cannot be written, or does
    /// not fit a PDB.
    pub fn write_frame(
        &mut self,
        lengths: [f64; 3],
        positions: &[[f64; 3]],
        names: &[String],
        velocities: Option<&[[f64; 3]]>,
    ) -> Result<(), String> {
        let path = &self.path;
        if self.pdb {
            if let Some(name) = names.iter().find(|n| n.chars().count() > 4) {
                return Err(format!(
                    "Error Writing {path} !!! The atom name '{name}' has more than the 4 characters of a PDB atom name"
                ));
            }
            if let Some(x) = positions
                .iter()
                .flatten()
                .find(|&&x| !(-999.999..=9999.999).contains(&x))
            {
                return Err(format!(
                    "Error Writing {path} !!! The coordinate {x} A does not fit the 8 columns of a PDB (-999.999 to 9999.999 A): use .xyz, or Trajectory.Unwrapped false"
                ));
            }
        }
        let mut frame = Frame::new();
        frame.set_unit_cell(UnitCell::new_from_lengths(lengths.into()));
        for (i, (name, &position)) in names.iter().zip(positions).enumerate() {
            let mut atom = if self.pdb && name.chars().count() > 2 {
                Atom::with_symbol(name, "")
            } else {
                Atom::new(name)
            };
            if let Some(v) = velocities {
                atom.properties
                    .insert("velocities".to_string(), Property::Vector3D(v[i]));
            }
            frame.add_atom(atom, position);
        }
        self.writer
            .write(&frame)
            .map_err(|e| format!("Error Writing {} !!! {e}", self.path))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::TempPath;

    fn temp_path(name: &str) -> TempPath {
        TempPath::new(&format!("coords_{name}"))
    }

    fn names(n: &[&str]) -> Vec<String> {
        n.iter().copied().map(String::from).collect()
    }

    #[test]
    fn a_pdb_keeps_its_columns() {
        // A 3-letter name reads back, its element left blank (the 2
        // columns before the charge); a 5-letter name and a coordinate past
        // 9999.999 A are refused instead of shifting the line.
        let path = temp_path("columns.pdb");
        write_box(&path, &names(&["NO2"]), [30.0; 3], &[[1.0, 2.0, 3.0]], None).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let atom = text.lines().find(|l| l.starts_with("HETATM")).unwrap();
        assert_eq!(atom[76..].trim(), "", "{atom}");
        let read = read_box(&path).unwrap();
        assert_eq!(
            (read.names, read.positions),
            (names(&["NO2"]), vec![[1.0, 2.0, 3.0]])
        );
        let long = write_box(&path, &names(&["Argon"]), [30.0; 3], &[[1.0; 3]], None);
        assert!(long.unwrap_err().contains("more than the 4 characters"));
        let far = write_box(
            &path,
            &names(&["Ar"]),
            [30.0; 3],
            &[[12345.678, 0.0, 0.0]],
            None,
        );
        assert!(far.unwrap_err().contains("does not fit the 8 columns"));
        let low = write_box(
            &path,
            &names(&["Ar"]),
            [30.0; 3],
            &[[-1000.5, 0.0, 0.0]],
            None,
        );
        assert!(low.is_err());
    }

    #[test]
    fn formats_and_box_files_follow_the_names() {
        for (path, format) in [
            ("coordold.xyz", Some(FileFormat::Xyz)),
            ("a.extxyz", Some(FileFormat::Xyz)),
            ("dir.d/coordold.XYZ", Some(FileFormat::Xyz)),
            ("Movie.PDB", Some(FileFormat::Pdb)),
            ("output.h5", Some(FileFormat::Hdf5)),
            ("run/out.H5", Some(FileFormat::Hdf5)),
            ("coordold", None),
            ("coordold.dcd", None),
        ] {
            assert_eq!(FileFormat::from_path(path), format, "{path}");
        }
        assert_eq!(coord_file("coordold.xyz", 0, 1), "coordold.xyz");
        assert_eq!(coord_file("coordold.xyz", 1, 2), "coordold_2.xyz");
        assert_eq!(coord_file("run/coordnew.pdb", 0, 2), "run/coordnew_1.pdb");
    }

    #[test]
    fn boxes_round_trip_with_their_names() {
        for (ext, tol) in [("xyz", 1e-6), ("extxyz", 1e-6), ("pdb", 1e-3)] {
            let path = temp_path(&format!("roundtrip.{ext}"));
            let positions = [[1.5, 2.5, 3.5], [4.0, 0.5, 7.25], [7.9, 7.9, 0.1]];
            write_box(
                &path,
                &names(&["Ar", "Xe", "Ar"]),
                [8.0, 9.0, 10.0],
                &positions,
                None,
            )
            .unwrap();
            let read = read_box(&path).unwrap();
            assert_eq!(
                (read.length, read.names),
                ([8.0, 9.0, 10.0], names(&["Ar", "Xe", "Ar"]))
            );
            for (got, want) in read.positions.iter().zip(&positions) {
                for (g, w) in got.iter().zip(want) {
                    assert!((g - w).abs() < tol, "{ext}");
                }
            }
        }
        // An empty box.
        let path = temp_path("empty.xyz");
        write_box(&path, &[], [6.5; 3], &[], None).unwrap();
        let empty = read_box(&path).unwrap();
        assert_eq!((empty.length, empty.positions.len()), ([6.5; 3], 0));
    }

    #[test]
    fn bad_files_are_clear_errors() {
        // No cell.
        let path = temp_path("nocell.pdb");
        write_box(&path, &names(&["LJ"]), [8.0; 3], &[[1.0, 2.0, 3.0]], None).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let without: Vec<&str> = text.lines().filter(|l| !l.starts_with("CRYST1")).collect();
        std::fs::write(&path, without.join("\n")).unwrap();
        assert!(read_box(&path).unwrap_err().contains("No unit cell found"));
        // A triclinic cell.
        let path = temp_path("triclinic.xyz");
        let mut frame = Frame::new();
        frame.set_unit_cell(
            UnitCell::new_from_lengths_angles([8.0, 9.0, 8.0].into(), [90.0, 80.0, 90.0].into())
                .unwrap(),
        );
        frame.add_atom(Atom::new("LJ"), [1.0, 1.0, 1.0]);
        Trajectory::create_with_format(&path, FormatKind::XYZ)
            .unwrap()
            .write(&frame)
            .unwrap();
        assert!(read_box(&path).unwrap_err().contains("rectangular"));
        // A missing file and an unknown extension.
        assert!(
            read_box(&temp_path("missing.xyz"))
                .unwrap_err()
                .contains("Error Opening")
        );
        assert!(read_box("a.dcd").unwrap_err().contains("Error Format !!!"));
    }

    #[test]
    fn extended_xyz_velocities_are_read_when_present() {
        // A hand-written extended XYZ with a `velocities:R:3` column.
        let path = temp_path("velocities.extxyz");
        let text = "3\n\
            Lattice=\"8.0 0.0 0.0 0.0 8.0 0.0 0.0 0.0 8.0\" \
            Properties=species:S:1:pos:R:3:velocities:R:3\n\
            Ar 1.0 2.0 3.0 1.0e-3 -2.0e-3 3.0e-3\n\
            Ar 4.0 0.5 7.0 0.0 1.5e-3 0.0\n\
            Xe 7.9 7.9 0.1 -4.0e-4 0.0 1.0e-3\n";
        std::fs::write(&path, text).unwrap();
        let read = read_box(&path).unwrap();
        assert_eq!(
            read.velocities,
            Some(vec![
                [1.0e-3, -2.0e-3, 3.0e-3],
                [0.0, 1.5e-3, 0.0],
                [-4.0e-4, 0.0, 1.0e-3],
            ])
        );
        // Velocities written read back exactly; a plain XYZ (and a PDB)
        // carries none.
        let v = [[1.0e-3 / 3.0, -2.0e-3, 0.0]];
        for (ext, given, read) in [
            ("extxyz", Some(&v[..]), Some(v.to_vec())),
            ("xyz", None, None),
            ("pdb", Some(&v[..]), None),
        ] {
            let path = temp_path(&format!("written.{ext}"));
            write_box(&path, &names(&["Ar"]), [8.0; 3], &[[1.0; 3]], given).unwrap();
            assert_eq!(read_box(&path).unwrap().velocities, read, "{ext}");
        }
    }

    #[test]
    fn a_trajectory_holds_its_frames() {
        let path = temp_path("movie.xyz");
        let mut movie = TrajectoryFile::create(&path).unwrap();
        movie
            .write_frame(
                [8.0; 3],
                &[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]],
                &names(&["LJ", "LJ"]),
                None,
            )
            .unwrap();
        movie
            .write_frame([8.5; 3], &[[0.5; 3]], &names(&["LJ"]), None)
            .unwrap();
        drop(movie);
        let mut reader = Trajectory::open_with_format(&path, FormatKind::XYZ).unwrap();
        assert_eq!(reader.read().unwrap().unwrap().positions().len(), 2);
        assert_eq!(reader.read().unwrap().unwrap().cell().lengths()[0], 8.5);
        assert!(reader.read().unwrap().is_none());
    }
}
