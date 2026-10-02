//! Coordinate file I/O through chemfiles in the LAMMPS Data format,
//! replacing the homegrown `Coordold`/`Coordnew` text files.
//!
//! The FORTRAN code stores all particles (of both boxes) in a single text
//! file with a per-particle box index. LAMMPS data files describe a single
//! simulation box, so the Gibbs ensemble uses one file per box:
//! `Coordold_1.data` / `Coordold_2.data` and `Coordnew_1.data` /
//! `Coordnew_2.data`; a single-box simulation uses `Coordold.data` /
//! `Coordnew.data`.

use chemfiles::{Atom, Frame, Trajectory, UnitCell};

/// Atom name written for the Lennard-Jones particles.
const ATOM_NAME: &str = "Ar";

/// The chemfiles format name of the LAMMPS data file format.
const LAMMPS_DATA: &str = "LAMMPS Data";

/// Coordinate file name for box `ibox` (0-based) of an `nbox`-box
/// simulation: `Coordold.data` / `Coordnew.data` for one box,
/// `Coordold_1.data`, `Coordold_2.data` for the Gibbs ensemble.
pub fn coord_file(base: &str, ibox: usize, nbox: usize) -> String {
    if nbox == 1 {
        format!("{base}.data")
    } else {
        format!("{base}_{}.data", ibox + 1)
    }
}

/// Read a simulation box from a LAMMPS data file. Returns the box length
/// (the cell must be cubic) and the atom positions.
pub fn read_box(path: &str) -> Result<(f64, Vec<[f64; 3]>), String> {
    let mut trajectory = Trajectory::open_with_format(path, 'r', LAMMPS_DATA)
        .map_err(|e| format!("Error Opening {path} !!! {e}"))?;
    let mut frame = Frame::new();
    trajectory
        .read(&mut frame)
        .map_err(|e| format!("Error Reading {path} !!! {e}"))?;

    let lengths = frame.cell().lengths();
    if !(lengths[0] == lengths[1] && lengths[1] == lengths[2]) {
        return Err(format!(
            "Error Box !!! Only cubic boxes are supported in {path}"
        ));
    }

    Ok((lengths[0], frame.positions().to_vec()))
}

/// Write a simulation box (box length and atom positions) to a LAMMPS
/// data file.
pub fn write_box(path: &str, box_len: f64, positions: &[[f64; 3]]) -> Result<(), String> {
    let mut frame = Frame::new();
    frame.set_cell(&UnitCell::new([box_len, box_len, box_len]));
    for &pos in positions {
        frame.add_atom(&Atom::new(ATOM_NAME), pos, None);
    }

    let mut trajectory = Trajectory::open_with_format(path, 'w', LAMMPS_DATA)
        .map_err(|e| format!("Error Opening {path} !!! {e}"))?;
    trajectory
        .write(&frame)
        .map_err(|e| format!("Error Writing {path} !!! {e}"))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn temp_path(name: &str) -> String {
        let path: PathBuf = [
            std::env::temp_dir(),
            PathBuf::from(format!("mc_coords_test_{name}_{pid}", pid = std::process::id())),
        ]
        .iter()
        .cloned()
        .collect();
        let _ = std::fs::remove_file(&path);
        path.to_str().unwrap().to_string()
    }

    #[test]
    fn file_names_follow_the_box_convention() {
        assert_eq!(coord_file("Coordold", 0, 1), "Coordold.data");
        assert_eq!(coord_file("Coordnew", 0, 1), "Coordnew.data");
        assert_eq!(coord_file("Coordold", 0, 2), "Coordold_1.data");
        assert_eq!(coord_file("Coordold", 1, 2), "Coordold_2.data");
        assert_eq!(coord_file("Coordnew", 1, 2), "Coordnew_2.data");
    }

    #[test]
    fn round_trip_preserves_box_and_positions() {
        let path = temp_path("roundtrip");
        let positions = [[1.5, 2.5, 3.5], [4.0, 0.5, 7.25], [7.9, 7.9, 0.1]];
        write_box(&path, 8.0, &positions).expect("write failed");

        let (box_len, read_back) = read_box(&path).expect("read failed");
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
    fn empty_box_round_trips() {
        let path = temp_path("empty");
        write_box(&path, 6.5, &[]).expect("write failed");
        let (box_len, read_back) = read_box(&path).expect("read failed");
        assert_eq!(box_len, 6.5);
        assert!(read_back.is_empty());
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn written_file_is_lammps_data() {
        let path = temp_path("lammps");
        write_box(&path, 8.0, &[[1.0, 2.0, 3.0]]).expect("write failed");
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("LAMMPS"), "missing LAMMPS header");
        assert!(text.contains("8.0 8.0 8.0"), "missing cubic cell");
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn non_cubic_cell_is_rejected() {
        let path = temp_path("noncubic");
        let mut frame = Frame::new();
        frame.set_cell(&UnitCell::new([8.0, 9.0, 8.0]));
        frame.add_atom(&Atom::new(ATOM_NAME), [1.0, 1.0, 1.0], None);
        let mut trajectory = Trajectory::open_with_format(&path, 'w', LAMMPS_DATA).unwrap();
        trajectory.write(&frame).unwrap();

        let err = read_box(&path).expect_err("non-cubic box must be rejected");
        assert!(err.contains("cubic"), "unexpected error: {err}");
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn missing_file_is_a_clear_error() {
        let path = temp_path("does_not_exist");
        let err = read_box(&path).expect_err("missing file must be rejected");
        assert!(err.contains("Error Opening"), "unexpected error: {err}");
    }
}
