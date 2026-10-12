//! Reading a restart from `output.h5`: the `final_state` group a
//! previous run wrote (see `crate::io::output`), one `box<k>` group
//! per box - the names, positions, images and (molecular dynamics)
//! velocities of its particles, and the box edge in the attributes.

use crate::io::coords::CoordinateBox;
use hdf5_pure::{AttrValue, File};

/// The per-particle datasets `<group>/<names>[0..3]` interleaved into
/// one value per particle; every dataset must hold one value per
/// particle.
fn triple(file: &File, group: &str, names: [&str; 3]) -> Result<Vec<[f64; 3]>, String> {
    let read = |name: &str| {
        file.dataset(&format!("{group}/{name}"))
            .and_then(|d| d.read_f64())
            .map_err(|e| format!("Error Reading {group}/{name} !!! {e}"))
    };
    let axes = [read(names[0])?, read(names[1])?, read(names[2])?];
    let npart = axes[0].len();
    if !axes.iter().all(|a| a.len() == npart) {
        return Err(format!(
            "Error RestartFile !!! The {group} datasets hold {} x {} x {} values",
            axes[0].len(),
            axes[1].len(),
            axes[2].len()
        ));
    }
    Ok((0..npart)
        .map(|i| [axes[0][i], axes[1][i], axes[2][i]])
        .collect())
}

/// The `final_state` of every box of the `output.h5` at `path` (one
/// `box<k>` group per box of the run that wrote it, `k` = 1..=`nbox`).
/// The images count the box crossings of that run; the velocities are
/// `None` in the file of a MonteCarlo run.
///
/// # Errors
///
/// `Error ... !!!` for an unreadable file, a missing `final_state`
/// group or box, and datasets of mismatched lengths.
pub fn read_final_state(path: &str, nbox: usize) -> Result<Vec<CoordinateBox>, String> {
    let file = File::open(path).map_err(|e| format!("Error Opening {path} !!! {e}"))?;
    let mut boxes = Vec::new();
    for b in 0..nbox {
        let group = format!("final_state/box{}", b + 1);
        let attrs = file
            .group(&group)
            .map_err(|_| format!("Error RestartFile !!! {path} has no {group} group"))?
            .attrs()
            .map_err(|e| format!("Error Reading {group} !!! {e}"))?;
        // A scalar edge: a cubic box written before the cuboid boxes.
        let length = match attrs.get("box_length_A") {
            Some(AttrValue::F64(x)) => [*x; 3],
            Some(AttrValue::F64Array(x)) if x.len() == 3 => [x[0], x[1], x[2]],
            _ => return Err(format!("Error RestartFile !!! {group} has no box_length_A")),
        };
        let names = file
            .dataset(&format!("{group}/name"))
            .and_then(|d| d.read_string())
            .map_err(|e| format!("Error Reading {group}/name !!! {e}"))?;
        let positions = triple(&file, &group, ["x_A", "y_A", "z_A"])?;
        if names.len() != positions.len() {
            return Err(format!(
                "Error RestartFile !!! {group} holds {} names and {} positions",
                names.len(),
                positions.len()
            ));
        }
        // The images count the box crossings of the run that wrote the
        // file; they keep the unwrapped trajectory continuous.
        let read_image = |name: &str| {
            file.dataset(&format!("{group}/{name}"))
                .and_then(|d| d.read_i64())
                .map_err(|e| format!("Error Reading {group}/{name} !!! {e}"))
        };
        let axes = [
            read_image("image_x")?,
            read_image("image_y")?,
            read_image("image_z")?,
        ];
        if !axes.iter().all(|a| a.len() == names.len()) {
            return Err(format!(
                "Error RestartFile !!! The {group} image datasets do not hold one value per particle"
            ));
        }
        let images: Vec<[i32; 3]> = (0..names.len())
            .map(|i| [axes[0][i] as i32, axes[1][i] as i32, axes[2][i] as i32])
            .collect();
        // The velocities of a molecular dynamics run.
        let velocities = match triple(&file, &group, ["vx_A_per_fs", "vy_A_per_fs", "vz_A_per_fs"])
        {
            Ok(v) if v.len() == names.len() => Some(v),
            _ => None,
        };
        boxes.push(CoordinateBox {
            length,
            names,
            positions,
            images: Some(images),
            velocities,
        });
    }
    Ok(boxes)
}
