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
/// group or box, and datasets of mismatched lengths (the velocities
/// included).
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
        // The velocities of a molecular dynamics run: absent in the file
        // of a MonteCarlo run, an error when present but unreadable or
        // not one per particle.
        let velocities = if file.dataset(&format!("{group}/vx_A_per_fs")).is_ok() {
            let v = triple(&file, &group, ["vx_A_per_fs", "vy_A_per_fs", "vz_A_per_fs"])?;
            if v.len() != names.len() {
                return Err(format!(
                    "Error RestartFile !!! {group} holds {} names and {} velocities",
                    names.len(),
                    v.len()
                ));
            }
            Some(v)
        } else {
            None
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

#[cfg(test)]
mod tests {
    use super::read_final_state;
    use hdf5_pure::{AttrValue, File, FileAccessProperties, FileBuilder, SyncPolicy};

    /// A `final_state` of one box with two particles at `path`, and
    /// `nv` values per velocity dataset (`None`: no velocities).
    fn write(path: &std::path::Path, nv: Option<usize>) {
        FileBuilder::new().write(path).unwrap();
        let file = File::open_rw_with_options(
            path,
            FileAccessProperties::new().with_sync_policy(SyncPolicy::OnClose),
        )
        .unwrap();
        let root = file.root();
        root.create_group("final_state").unwrap();
        let group = root.create_group("final_state/box1").unwrap();
        group
            .set_attr("box_length_A", AttrValue::F64Array(vec![10.0; 3]))
            .unwrap();
        drop(group);
        let box1 = "final_state/box1";
        root.create_dataset(&format!("{box1}/name"), |b| {
            b.with_vlen_strings(&["Ar", "Ar"]);
        })
        .unwrap();
        for name in ["x_A", "y_A", "z_A"] {
            root.create_dataset(&format!("{box1}/{name}"), |b| {
                b.with_f64_data(&[1.0, 2.0]);
            })
            .unwrap();
        }
        for name in ["image_x", "image_y", "image_z"] {
            root.create_dataset(&format!("{box1}/{name}"), |b| {
                b.with_i64_data(&[0, 1]);
            })
            .unwrap();
        }
        if let Some(nv) = nv {
            for name in ["vx_A_per_fs", "vy_A_per_fs", "vz_A_per_fs"] {
                root.create_dataset(&format!("{box1}/{name}"), |b| {
                    b.with_f64_data(&vec![0.1; nv]);
                })
                .unwrap();
            }
        }
        drop(root);
        file.close().unwrap();
    }

    #[test]
    fn velocities_are_absent_present_or_an_error() {
        let dir = std::env::temp_dir().join(format!("mc_h5_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("state.h5");
        let read = || read_final_state(path.to_str().unwrap(), 1);
        write(&path, None);
        assert_eq!(read().unwrap()[0].velocities, None);
        write(&path, Some(2));
        assert_eq!(read().unwrap()[0].velocities, Some(vec![[0.1; 3]; 2]));
        write(&path, Some(3));
        let err = read().unwrap_err();
        assert!(err.contains("2 names and 3 velocities"), "{err}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
