//! Reading a restart from `output.h5`: the `final_state` group a
//! previous run wrote (see `crate::io::output`), one `box<k>` group
//! per box - the names, positions, images and (molecular dynamics)
//! velocities of its particles, and the box edge in the attributes.

use crate::io::coords::CoordinateBox;
use crate::io::output::{IMAGES, POSITIONS, VELOCITIES};
use hdf5_pure::{AttrValue, Dataset, File};

/// The per-particle datasets `<group>/<names>[0..3]`, each read by
/// `read`, interleaved into one value per particle; every dataset must
/// hold one value per particle of the `npart` names (`what` names the
/// values in the error).
fn triple<T: Copy>(
    file: &File,
    group: &str,
    names: [&str; 3],
    npart: usize,
    what: &str,
    read: impl Fn(&Dataset) -> Result<Vec<T>, hdf5_pure::Error>,
) -> Result<Vec<[T; 3]>, String> {
    let mut axes = Vec::with_capacity(3);
    for name in names {
        let values = file
            .dataset(&format!("{group}/{name}"))
            .and_then(|d| read(&d))
            .map_err(|e| format!("Error Reading {group}/{name} !!! {e}"))?;
        if values.len() != npart {
            return Err(format!(
                "Error RestartFile !!! {group} holds {npart} names and {} {what}",
                values.len()
            ));
        }
        axes.push(values);
    }
    Ok((0..npart)
        .map(|i| [axes[0][i], axes[1][i], axes[2][i]])
        .collect())
}

/// The number of boxes in the `final_state` group of the `output.h5` at
/// `path` (`box1`, `box2`, ... up to the first one missing).
///
/// # Errors
///
/// `Error Opening ... !!!` for an unreadable file.
pub fn final_state_boxes(path: &str) -> Result<usize, String> {
    let file = File::open(path).map_err(|e| format!("Error Opening {path} !!! {e}"))?;
    let mut n = 0;
    while file.group(&format!("final_state/box{}", n + 1)).is_ok() {
        n += 1;
    }
    Ok(n)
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
        let length = match attrs.get("box_length_A") {
            Some(AttrValue::F64Array(x)) if x.len() == 3 => [x[0], x[1], x[2]],
            _ => return Err(format!("Error RestartFile !!! {group} has no box_length_A")),
        };
        let names = file
            .dataset(&format!("{group}/name"))
            .and_then(|d| d.read_string())
            .map_err(|e| format!("Error Reading {group}/name !!! {e}"))?;
        let npart = names.len();
        let positions = triple(
            &file,
            &group,
            POSITIONS,
            npart,
            "positions",
            Dataset::read_f64,
        )?;
        // The images count the box crossings of the run that wrote the
        // file; they keep the unwrapped trajectory continuous.
        let images = triple(&file, &group, IMAGES, npart, "images", Dataset::read_i64)?
            .into_iter()
            .map(|i| i.map(|k| k as isize))
            .collect();
        // The velocities of a molecular dynamics run: absent in the file
        // of a MonteCarlo run, an error when present but unreadable or
        // not one per particle.
        let velocities = if file.dataset(&format!("{group}/{}", VELOCITIES[0])).is_ok() {
            Some(triple(
                &file,
                &group,
                VELOCITIES,
                npart,
                "velocities",
                Dataset::read_f64,
            )?)
        } else {
            None
        };
        boxes.push(CoordinateBox {
            length,
            names,
            positions,
            images: Some(images),
            velocities,
            orientations: None,
            angular_velocities: None,
        });
    }
    Ok(boxes)
}

/// The per-particle vectors `names` (one dataset per axis) of box `b`
/// (1-based) of the `final_state` of the `output.h5` at `path`, one per
/// particle of the `npart` the box holds; `None` when the first dataset
/// is absent (a file of point particles, for the orientations of the
/// patchy monomers). `what` names the vectors in the errors.
///
/// # Errors
///
/// `Error ... !!!` for an unreadable file, unreadable datasets and
/// datasets of another length than `npart`.
pub fn read_box_vectors(
    path: &str,
    b: usize,
    names: [&str; 3],
    npart: usize,
    what: &str,
) -> Result<Option<Vec<[f64; 3]>>, String> {
    let file = File::open(path).map_err(|e| format!("Error Opening {path} !!! {e}"))?;
    let group = format!("final_state/box{b}");
    if file.dataset(&format!("{group}/{}", names[0])).is_err() {
        return Ok(None);
    }
    triple(&file, &group, names, npart, what, Dataset::read_f64).map(Some)
}

/// The generator state of the `final_state` of the `output.h5` at
/// `path` (its `random_state` attribute, see `Generator::state`); `None`
/// in a file written before the state was saved.
///
/// # Errors
///
/// `Error ... !!!` for an unreadable file or a missing `final_state`
/// group.
pub fn read_random_state(path: &str) -> Result<Option<String>, String> {
    let file = File::open(path).map_err(|e| format!("Error Opening {path} !!! {e}"))?;
    let attrs = file
        .group("final_state")
        .map_err(|_| format!("Error RestartFile !!! {path} has no final_state group"))?
        .attrs()
        .map_err(|e| format!("Error Reading final_state !!! {e}"))?;
    Ok(match attrs.get("random_state") {
        Some(AttrValue::String(state)) => Some(state.clone()),
        _ => None,
    })
}

/// The number attribute `key` of the group `group` of the `output.h5` at
/// `path`; `None` when absent (a file written before it was saved).
///
/// # Errors
///
/// `Error ... !!!` for an unreadable file or a missing group.
pub fn read_f64_attr(path: &str, group: &str, key: &str) -> Result<Option<f64>, String> {
    let file = File::open(path).map_err(|e| format!("Error Opening {path} !!! {e}"))?;
    let attrs = file
        .group(group)
        .map_err(|_| format!("Error RestartFile !!! {path} has no {group} group"))?
        .attrs()
        .map_err(|e| format!("Error Reading {group} !!! {e}"))?;
    Ok(match attrs.get(key) {
        Some(AttrValue::F64(x)) => Some(*x),
        _ => None,
    })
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
            .set_attr("box_length_A", AttrValue::F64Array(vec![10.0, 11.0, 12.0]))
            .unwrap();
        drop(group);
        let box1 = "final_state/box1";
        root.create_dataset(&format!("{box1}/name"), |b| {
            b.with_vlen_strings(&["Ar", "Ar"]);
        })
        .unwrap();
        // Every axis its own values, so a swap of axes shows.
        for (k, name) in ["x_A", "y_A", "z_A"].into_iter().enumerate() {
            let x = 2.0 * k as f64;
            root.create_dataset(&format!("{box1}/{name}"), |b| {
                b.with_f64_data(&[x + 1.0, x + 2.0]);
            })
            .unwrap();
        }
        for (k, name) in ["image_x", "image_y", "image_z"].into_iter().enumerate() {
            let n = 2 * k as i64;
            root.create_dataset(&format!("{box1}/{name}"), |b| {
                b.with_i64_data(&[n, n + 1]);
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
    fn the_state_reads_back_per_axis_with_or_without_velocities() {
        let dir = crate::system::testing::TempPath::new("h5");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("state.h5");
        let read = || read_final_state(path.to_str().unwrap(), 1);
        write(&path, None);
        let state = read().unwrap().remove(0);
        assert_eq!(state.velocities, None);
        assert_eq!(state.length, [10.0, 11.0, 12.0]);
        assert_eq!(state.positions, [[1.0, 3.0, 5.0], [2.0, 4.0, 6.0]]);
        assert_eq!(state.images, Some(vec![[0, 2, 4], [1, 3, 5]]));
        write(&path, Some(2));
        assert_eq!(read().unwrap()[0].velocities, Some(vec![[0.1; 3]; 2]));
        write(&path, Some(3));
        let err = read().unwrap_err();
        assert!(err.contains("2 names and 3 velocities"), "{err}");
    }
}
