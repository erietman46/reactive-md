//! Coordinate files through molio: extended XYZ (`.xyz`, `.extxyz`) or
//! PDB (`.pdb`), the format from the extension; a restart also reads
//! the `final_state` group of the `output.h5` of a previous run
//! (`io::h5`). Every file holds one box (its edges in the XYZ `Lattice`
//! entry or the PDB `CRYST1` record); the Gibbs ensemble writes one
//! file per box (`coordnew_1.xyz`, `coordnew_2.xyz`; a restart reads
//! `coordold_1.xyz`, `coordold_2.xyz` alike). The atom names
//! are the component names.

use std::collections::HashMap;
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
    /// The patch directions of an extended XYZ `orientation:R:3`
    /// column (patchy monomers), when every atom carries one.
    pub orientations: Option<Vec<[f64; 3]>>,
    /// The angular velocities in rad/fs of an extended XYZ
    /// `angular_velocity:R:3` column (patchy monomers), when every atom
    /// carries one.
    pub angular_velocities: Option<Vec<[f64; 3]>>,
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
    // The vector columns of an extended XYZ, read here by the order of
    // the `Properties` of the comment line: the reader of molio assigns
    // the columns in the alphabetical order of their names, whatever
    // order the line gives, which swaps the columns of a file whose
    // names are not sorted (e.g. `velocities` before
    // `angular_velocity`).
    let mut columns = match FileFormat::from_path(path) {
        Some(FileFormat::Xyz) => vector_columns(path, frame.positions().len())?,
        _ => HashMap::new(),
    };
    let mut column = |name: &str| columns.remove(name);
    Ok(CoordinateBox {
        length: [lengths[0], lengths[1], lengths[2]],
        names,
        positions: frame.positions().clone(),
        velocities: column(VELOCITIES),
        orientations: column(ORIENTATION),
        angular_velocities: column(ANGULAR_VELOCITY),
        images: None,
    })
}

/// The `R:3` columns of the first frame of the extended XYZ `path`
/// with `count` atoms, by name, in the order of the `Properties` of its
/// comment line (none without it: the plain `species:S:1:pos:R:3`).
///
/// # Errors
///
/// `Error Reading ... !!!` for an unreadable file, a malformed
/// `Properties` entry or an atom line without a value it lists.
fn vector_columns(path: &str, count: usize) -> Result<HashMap<String, Vec<[f64; 3]>>, String> {
    let text =
        std::fs::read_to_string(path).map_err(|e| format!("Error Reading {path} !!! {e}"))?;
    let mut lines = text.lines().skip(1);
    let comment = lines.next().unwrap_or_default();
    let Some(properties) = comment.split_whitespace().find_map(|word| {
        let (key, value) = word.split_once('=')?;
        key.eq_ignore_ascii_case("properties")
            .then(|| value.trim_matches(|c| c == '"' || c == '\''))
    }) else {
        return Ok(HashMap::new());
    };
    let fields: Vec<&str> = properties.split(':').collect();
    if !fields.len().is_multiple_of(3) {
        return Err(format!(
            "Error Reading {path} !!! The Properties entry '{properties}' is no list of name:type:count"
        ));
    }
    // The first value of each `R:3` column on an atom line (the species
    // name counted).
    let mut wanted = Vec::new();
    let mut at = 0;
    for field in fields.chunks(3) {
        let width: usize = field[2].parse().map_err(|_| {
            format!(
                "Error Reading {path} !!! The Properties entry '{properties}' has the count '{}'",
                field[2]
            )
        })?;
        if field[1].eq_ignore_ascii_case("R") && width == 3 && field[0] != "pos" {
            wanted.push((field[0].to_string(), at));
        }
        at += width;
    }
    let mut columns: HashMap<String, Vec<[f64; 3]>> = wanted
        .iter()
        .map(|(name, _)| (name.clone(), Vec::with_capacity(count)))
        .collect();
    for (i, line) in lines.take(count).enumerate() {
        let cells: Vec<&str> = line.split_whitespace().collect();
        for (name, start) in &wanted {
            let value = |k: usize| -> Result<f64, String> {
                cells
                    .get(start + k)
                    .and_then(|x| x.parse().ok())
                    .ok_or_else(|| {
                        format!(
                            "Error Reading {path} !!! Atom {} has no {name} value {}",
                            i + 1,
                            k + 1
                        )
                    })
            };
            let v = [value(0)?, value(1)?, value(2)?];
            columns.get_mut(name).expect("listed").push(v);
        }
    }
    Ok(columns)
}

/// The extended-XYZ column of the velocities in Angstrom/fs.
pub const VELOCITIES: &str = "velocities";
/// The extended-XYZ column of the patch directions of patchy monomers.
pub const ORIENTATION: &str = "orientation";
/// The extended-XYZ column of the angular velocities in rad/fs of patchy
/// monomers.
pub const ANGULAR_VELOCITY: &str = "angular_velocity";

/// A named vector column of an extended XYZ (`<name>:R:3`), one value
/// per atom.
pub type VectorColumn<'a> = (&'a str, &'a [[f64; 3]]);

/// Write one box (edge, atom names, positions and the vector `columns`,
/// e.g. the velocities: the `velocities:R:3` column of an extended XYZ a
/// restart reads back; a PDB has no place for them).
///
/// # Errors
///
/// `Error ... !!!` when the file cannot be written.
pub fn write_box(
    path: &str,
    names: &[String],
    box_len: [f64; 3],
    positions: &[[f64; 3]],
    columns: &[VectorColumn],
) -> Result<(), String> {
    TrajectoryFile::create(path)?.write_frame(box_len, positions, names, columns)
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

    /// Append one frame with the cell edges, positions, atom names and
    /// the vector `columns` (see [`write_box`]; none in a PDB). A PDB has fixed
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
        columns: &[VectorColumn],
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
            if !self.pdb {
                for (name, values) in columns {
                    atom.properties
                        .insert((*name).to_string(), Property::Vector3D(values[i]));
                }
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
        write_box(&path, &names(&["NO2"]), [30.0; 3], &[[1.0, 2.0, 3.0]], &[]).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let atom = text.lines().find(|l| l.starts_with("HETATM")).unwrap();
        assert_eq!(atom[76..].trim(), "", "{atom}");
        let read = read_box(&path).unwrap();
        assert_eq!(
            (read.names, read.positions),
            (names(&["NO2"]), vec![[1.0, 2.0, 3.0]])
        );
        let long = write_box(&path, &names(&["Argon"]), [30.0; 3], &[[1.0; 3]], &[]);
        assert!(long.unwrap_err().contains("more than the 4 characters"));
        let far = write_box(
            &path,
            &names(&["Ar"]),
            [30.0; 3],
            &[[12345.678, 0.0, 0.0]],
            &[],
        );
        assert!(far.unwrap_err().contains("does not fit the 8 columns"));
        let low = write_box(
            &path,
            &names(&["Ar"]),
            [30.0; 3],
            &[[-1000.5, 0.0, 0.0]],
            &[],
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
                &[],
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
        write_box(&path, &[], [6.5; 3], &[], &[]).unwrap();
        let empty = read_box(&path).unwrap();
        assert_eq!((empty.length, empty.positions.len()), ([6.5; 3], 0));
    }

    #[test]
    fn bad_files_are_clear_errors() {
        // No cell.
        let path = temp_path("nocell.pdb");
        write_box(&path, &names(&["LJ"]), [8.0; 3], &[[1.0, 2.0, 3.0]], &[]).unwrap();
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
            ("extxyz", &[(VELOCITIES, &v[..])][..], Some(v.to_vec())),
            ("xyz", &[][..], None),
            ("pdb", &[(VELOCITIES, &v[..])][..], None),
        ] {
            let path = temp_path(&format!("written.{ext}"));
            write_box(&path, &names(&["Ar"]), [8.0; 3], &[[1.0; 3]], given).unwrap();
            assert_eq!(read_box(&path).unwrap().velocities, read, "{ext}");
        }
    }

    #[test]
    fn the_orientations_and_angular_velocities_of_monomers_read_back() {
        let path = temp_path("monomers.extxyz");
        let v = [[1.0e-3, 0.0, -2.0e-3], [0.0, 4.0e-4, 0.0]];
        let n = [[0.6, 0.0, 0.8], [0.0, -1.0, 0.0]];
        let w = [[1.0e-3 / 7.0, 2.0e-4, 0.0], [0.0, 0.0, -3.0e-3]];
        write_box(
            &path,
            &names(&["NO2", "NO2"]),
            [9.0; 3],
            &[[1.0; 3], [2.0; 3]],
            &[(VELOCITIES, &v), (ORIENTATION, &n), (ANGULAR_VELOCITY, &w)],
        )
        .unwrap();
        let read = read_box(&path).unwrap();
        assert_eq!(read.velocities, Some(v.to_vec()));
        assert_eq!(read.orientations, Some(n.to_vec()));
        assert_eq!(read.angular_velocities, Some(w.to_vec()));
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("orientation:R:3"), "{text}");
    }

    #[test]
    fn extended_xyz_columns_follow_the_order_of_the_properties() {
        // Velocities before the angular velocities, as a script writes
        // them: not the alphabetical order.
        let path = temp_path("unsorted.xyz");
        std::fs::write(
            &path,
            "2\n\
            Properties=species:S:1:pos:R:3:velocities:R:3:orientation:R:3:angular_velocity:R:3 \
            Lattice=\"9.0 0.0 0.0 0.0 9.0 0.0 0.0 0.0 9.0\"\n\
            N 1 2 3 0.1 0.2 0.3 1 0 0 0 0.04 0.05\n\
            N 4 5 6 0.4 0.5 0.6 0 -1 0 0.07 0 0.09\n",
        )
        .unwrap();
        let read = read_box(&path).unwrap();
        assert_eq!(read.positions, [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]);
        assert_eq!(
            read.velocities,
            Some(vec![[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]])
        );
        assert_eq!(
            read.orientations,
            Some(vec![[1.0, 0.0, 0.0], [0.0, -1.0, 0.0]])
        );
        assert_eq!(
            read.angular_velocities,
            Some(vec![[0.0, 0.04, 0.05], [0.07, 0.0, 0.09]])
        );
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
                &[],
            )
            .unwrap();
        movie
            .write_frame([8.5; 3], &[[0.5; 3]], &names(&["LJ"]), &[])
            .unwrap();
        drop(movie);
        let mut reader = Trajectory::open_with_format(&path, FormatKind::XYZ).unwrap();
        assert_eq!(reader.read().unwrap().unwrap().positions().len(), 2);
        assert_eq!(reader.read().unwrap().unwrap().cell().lengths()[0], 8.5);
        assert!(reader.read().unwrap().is_none());
    }
}
