//! The files of a run, written as it goes: the row tables
//! (`results.equilibration.csv` during the equilibration cycles,
//! `results.production.csv` during the production) and the movie file
//! (`OutputFormat` CSV or Both), and `output.h5` (HDF5 or Both).
//!
//! Every table belongs to a stage: its path is `<stage>/<name>`, written
//! as `<name>.<stage>.csv` and the `<stage>/<name>` group of `output.h5`.
//!
//! The files stay open for the whole run behind buffers, so a long run
//! costs no open/close per row and bounded memory:
//!
//! - the row tables and the movie file write through `BufWriter`s;
//! - `output.h5` is created at the start with the `input` group (the
//!   input as JSON - with the seed the run used - and the initial state)
//!   and empty unlimited datasets for the row tables and `trajectory`. Rows and
//!   frames are buffered and appended in batches of [`BATCH`] values; the
//!   file is synced once, when it closes. After a crash it holds every
//!   batch appended before.
//!
//! The end-of-stage tables (averages, Widom, radial, density histogram,
//! NEMD) go to `<name>.<stage>.csv` and the `<stage>/<name>` group of
//! `output.h5` by [`Output::finish`].
//!
//! `output.h5` layout:
//!
//! ```text
//! input            attrs: json, code_version
//!   initial_state/box<k>   attrs: box_length_A [x, y, z], npart; x_A y_A z_A
//!                          vx_A_per_fs vy_A_per_fs vz_A_per_fs species
//! equilibration/results   one 1-D dataset per column, one value per row
//! production/results      the same, the production rows
//! trajectory/box<k>  per frame: cycle, box_x_A box_y_A box_z_A, npart; per particle
//!                    of every frame: x_A y_A z_A image_x image_y image_z species
//! final_state/box<k>  attrs: box_length_A [x, y, z], npart; per particle: name
//!                    x_A y_A z_A image_x image_y image_z species
//!                    vx_A_per_fs vy_A_per_fs vz_A_per_fs
//! <stage>/<table>  one 1-D dataset per column (averages, widom, ...)
//! ```
//!
//! The final state is the state a restart reads back (`RestartFile`:
//! `output.h5`).

use crate::io::coords::{TrajectoryFile, coord_file};
use crate::io::table::Table;
use crate::system::Ensemble;
use hdf5_pure::{AttrValue, FileAccessProperties, MaxExtent, SyncPolicy};
use std::fs::File;
use std::io::{BufWriter, Write};

/// The buffered values of `output.h5` that trigger an append of all
/// buffers.
pub const BATCH: usize = 1 << 16;

/// The name of the HDF5 output.
pub const H5_FILE: &str = "output.h5";

/// The stages of a run, each a group of `output.h5`.
const STAGES: [&str; 2] = ["equilibration", "production"];

/// The CSV file of the table `path` (`<stage>/<name>`): `<name>.<stage>.csv`.
fn csv_path(path: &str) -> String {
    let (stage, name) = path
        .split_once('/')
        .unwrap_or_else(|| panic!("{path} is not <stage>/<name>"));
    format!("{name}.{stage}.csv")
}

/// The values waiting for the next append, per dataset path.
enum Pending {
    F64(Vec<f64>),
    I64(Vec<i64>),
}

/// The open `output.h5`: the appendable datasets (the columns of every
/// row table, then per box the trajectory datasets in [`TRAJECTORY`]
/// order) with their buffered values.
struct H5 {
    file: hdf5_pure::File,
    pending: Vec<(String, Pending)>,
    buffered: usize,
}

impl H5 {
    fn push(&mut self, dataset: usize, value: f64) {
        match &mut self.pending[dataset].1 {
            Pending::F64(v) => v.push(value),
            Pending::I64(v) => v.push(value as i64),
        }
        self.buffered += 1;
    }

    fn extend(&mut self, dataset: usize, values: impl Iterator<Item = f64>) {
        let pending = &mut self.pending[dataset].1;
        let before = pending.len();
        match pending {
            Pending::F64(v) => v.extend(values),
            Pending::I64(v) => v.extend(values.map(|x| x as i64)),
        }
        self.buffered += pending.len() - before;
    }

    /// Append every buffer to its dataset.
    fn flush(&mut self) -> Result<(), hdf5_pure::Error> {
        for (path, pending) in &mut self.pending {
            let mut dataset = self.file.dataset(path)?;
            match pending {
                Pending::F64(v) if !v.is_empty() => dataset.append(v)?,
                Pending::I64(v) if !v.is_empty() => dataset.append(v)?,
                _ => {}
            }
            match pending {
                Pending::F64(v) => v.clear(),
                Pending::I64(v) => v.clear(),
            }
        }
        self.buffered = 0;
        Ok(())
    }

    fn flush_if_full(&mut self) {
        if self.buffered >= BATCH {
            self.flush()
                .unwrap_or_else(|e| panic!("Error Writing {H5_FILE} !!! {e}"));
        }
    }
}

/// An empty, appendable 1-D dataset.
fn appendable(group: &mut hdf5_pure::GroupBuilder, name: &str, integer: bool) {
    let dataset = group.create_dataset(name);
    if integer {
        dataset.with_i64_data(&[]);
    } else {
        dataset.with_f64_data(&[]);
    }
    dataset
        .with_shape(&[0])
        .with_maxshape(&[MaxExtent::Unlimited])
        .with_chunks(&[4096]);
}

/// The trajectory datasets of a box and whether they hold integers: per
/// frame, then per particle of the frame.
const TRAJECTORY: [(&str, bool); 12] = [
    ("cycle", true),
    ("box_x_A", false),
    ("box_y_A", false),
    ("box_z_A", false),
    ("npart", true),
    ("x_A", false),
    ("y_A", false),
    ("z_A", false),
    ("image_x", true),
    ("image_y", true),
    ("image_z", true),
    ("species", true),
];

impl Pending {
    fn new(integer: bool) -> Pending {
        if integer {
            Pending::I64(Vec::new())
        } else {
            Pending::F64(Vec::new())
        }
    }

    fn len(&self) -> usize {
        match self {
            Pending::F64(v) => v.len(),
            Pending::I64(v) => v.len(),
        }
    }
}

/// A table written one row at a time: `<name>.<stage>.csv` and the
/// `<stage>/<name>` group of `output.h5`.
struct RowTable {
    /// `<stage>/<name>`.
    name: &'static str,
    header: Table,
    csv: Option<BufWriter<File>>,
    /// The index of its first column among the `output.h5` datasets.
    first: usize,
}

/// The files of a run.
pub struct Output {
    tables: Vec<RowTable>,
    movie: Option<(TrajectoryFile, bool)>,
    h5: Option<H5>,
}

/// What a run writes as it goes.
pub struct OutputSpec<'a> {
    pub csv: bool,
    pub hdf5: bool,
    /// The row tables: path (`<stage>/<name>`) and columns.
    pub tables: Vec<(&'static str, Table)>,
    /// The movie file and its unwrapped flag (`None`: no trajectory).
    pub trajectory: Option<(&'a str, bool)>,
    /// The input as recorded in `output.h5`.
    pub input_json: String,
}

impl Output {
    /// Create the files of a run whose initial state is `ens`.
    ///
    /// # Panics
    ///
    /// If a file cannot be created.
    pub fn create(spec: &OutputSpec, ens: &Ensemble) -> Output {
        let mut first = 0;
        let tables = spec
            .tables
            .iter()
            .map(|(name, header)| {
                let csv = spec.csv.then(|| {
                    let path = csv_path(name);
                    let mut f = BufWriter::new(
                        File::create(&path)
                            .unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}")),
                    );
                    writeln!(f, "{}", header.csv_header())
                        .unwrap_or_else(|e| panic!("Error Writing {path} !!! {e}"));
                    f
                });
                first += header.names.len();
                RowTable {
                    name,
                    header: header.clone(),
                    csv,
                    first: first - header.names.len(),
                }
            })
            .collect();
        let movie = spec
            .trajectory
            .filter(|_| spec.csv)
            .map(|(path, unwrapped)| {
                (
                    TrajectoryFile::create(path).unwrap_or_else(|e| panic!("{e}")),
                    unwrapped,
                )
            });
        let h5 = spec.hdf5.then(|| {
            Self::create_h5(spec, ens).unwrap_or_else(|e| panic!("Error Writing {H5_FILE} !!! {e}"))
        });
        Output { tables, movie, h5 }
    }

    fn create_h5(spec: &OutputSpec, ens: &Ensemble) -> Result<H5, hdf5_pure::Error> {
        let mut builder = hdf5_pure::FileBuilder::new();
        let mut pending = Vec::new();

        let mut input = builder.create_group("input");
        input.set_attr("json", AttrValue::String(spec.input_json.clone()));
        input.set_attr(
            "code_version",
            AttrValue::String(env!("CARGO_PKG_VERSION").to_string()),
        );
        let mut initial = input.create_group("initial_state");
        for sys in &ens.systems {
            let mut b = initial.create_group(&format!("box{}", sys.id + 1));
            b.set_attr(
                "box_length_A",
                AttrValue::F64Array(sys.box_.length().to_vec()),
            );
            b.set_attr("npart", AttrValue::U64(sys.npart() as u64));
            for (k, name) in ["x_A", "y_A", "z_A"].iter().enumerate() {
                let x: Vec<f64> = sys.particles.iter().map(|p| p.position[k]).collect();
                b.create_dataset(name).with_f64_data(&x);
            }
            // The velocities only exist in molecular dynamics; a
            // MonteCarlo file carries none (a restart then draws).
            if ens.md {
                for (k, name) in ["vx_A_per_fs", "vy_A_per_fs", "vz_A_per_fs"]
                    .iter()
                    .enumerate()
                {
                    let v: Vec<f64> = sys.particles.iter().map(|p| p.velocity[k]).collect();
                    b.create_dataset(name).with_f64_data(&v);
                }
            }
            let species: Vec<i64> = sys.particles.iter().map(|p| p.species as i64).collect();
            b.create_dataset("species").with_i64_data(&species);
            initial.add_group(b.finish());
        }
        input.add_group(initial.finish());
        builder.add_group(input.finish());

        // Every stage group exists, so the end-of-stage tables find it.
        for stage in STAGES {
            let mut st = builder.create_group(stage);
            for (table, header) in &spec.tables {
                let Some(name) = table.strip_prefix(stage).and_then(|t| t.strip_prefix('/')) else {
                    continue;
                };
                let mut g = st.create_group(name);
                for (column, &integer) in header.names.iter().zip(&header.integers) {
                    appendable(&mut g, column, integer);
                    pending.push((format!("{table}/{column}"), Pending::new(integer)));
                }
                st.add_group(g.finish());
            }
            builder.add_group(st.finish());
        }

        if spec.trajectory.is_some() {
            let mut g = builder.create_group("trajectory");
            for sys in &ens.systems {
                let name = format!("box{}", sys.id + 1);
                let mut b = g.create_group(&name);
                for (dataset, integer) in TRAJECTORY {
                    appendable(&mut b, dataset, integer);
                    pending.push((
                        format!("trajectory/{name}/{dataset}"),
                        Pending::new(integer),
                    ));
                }
                g.add_group(b.finish());
            }
            builder.add_group(g.finish());
        }

        builder.write(H5_FILE)?;
        let file = hdf5_pure::File::open_rw_with_options(
            H5_FILE,
            FileAccessProperties::new().with_sync_policy(SyncPolicy::OnClose),
        )?;
        Ok(H5 {
            file,
            pending,
            buffered: 0,
        })
    }

    /// Write one row of the row table `name`.
    ///
    /// # Panics
    ///
    /// If `name` is not a row table of the spec or writing fails.
    pub fn row(&mut self, name: &str, row: &[f64]) {
        let table = self
            .tables
            .iter_mut()
            .find(|t| t.name == name)
            .unwrap_or_else(|| panic!("{name} is not a row table"));
        if let Some(f) = &mut table.csv {
            writeln!(f, "{}", table.header.csv_row(row))
                .unwrap_or_else(|e| panic!("Error Writing {} !!! {e}", csv_path(name)));
        }
        if let Some(h5) = &mut self.h5 {
            for (column, &x) in row.iter().enumerate() {
                h5.push(table.first + column, x);
            }
            h5.flush_if_full();
        }
    }

    /// Write one trajectory frame taken at `cycle`. The movie file shows
    /// box 2 next to box 1 (shifted by box 1's edge plus 10 A).
    ///
    /// # Panics
    ///
    /// If writing fails.
    pub fn trajectory_frame(&mut self, ens: &Ensemble, cycle: usize) {
        if let Some((movie, unwrapped)) = &mut self.movie {
            let mut positions = Vec::new();
            let mut names = Vec::new();
            let mut shift = 0.0;
            for sys in &ens.systems {
                let bl = sys.box_.length();
                for p in &sys.particles {
                    let at = if *unwrapped {
                        p.unwrapped(bl)
                    } else {
                        p.position
                    };
                    positions.push([at[0] + shift, at[1], at[2]]);
                    names.push(ens.components[p.species].name.clone());
                }
                shift += bl[0] + 10.0;
            }
            // The boxes side by side along x, 10 A apart.
            let lengths = ens.systems.iter().map(|s| s.box_.length());
            let width = lengths.clone().map(|l| l[0]).sum::<f64>() + 10.0 * (ens.nbox() - 1) as f64;
            let height = lengths.clone().map(|l| l[1]).fold(0.0, f64::max);
            let depth = lengths.map(|l| l[2]).fold(0.0, f64::max);
            movie
                .write_frame([width, height, depth], &positions, &names)
                .unwrap_or_else(|e| panic!("{e}"));
        }
        if let Some(h5) = &mut self.h5 {
            let columns: usize = self.tables.iter().map(|t| t.header.names.len()).sum();
            for sys in &ens.systems {
                let first = columns + sys.id * TRAJECTORY.len();
                h5.push(first, cycle as f64);
                for (k, &l) in sys.box_.length().iter().enumerate() {
                    h5.push(first + 1 + k, l);
                }
                h5.push(first + 4, sys.npart() as f64);
                for k in 0..3 {
                    h5.extend(first + 5 + k, sys.particles.iter().map(|p| p.position[k]));
                    h5.extend(
                        first + 8 + k,
                        sys.particles.iter().map(|p| f64::from(p.image[k])),
                    );
                }
                h5.extend(first + 11, sys.particles.iter().map(|p| p.species as f64));
            }
            h5.flush_if_full();
        }
    }

    /// Close the files, writing the final state of every box into
    /// `output.h5` (the `final_state` group a restart reads back), and
    /// adding the end-of-stage `tables` (`<name>.<stage>.csv` and the
    /// `<stage>/<name>` group of `output.h5`).
    ///
    /// # Panics
    ///
    /// If writing fails.
    pub fn finish(self, ens: &Ensemble, tables: &[(String, Table)], csv: bool) {
        for table in self.tables {
            if let Some(mut f) = table.csv {
                f.flush()
                    .unwrap_or_else(|e| panic!("Error Writing {} !!! {e}", csv_path(table.name)));
            }
        }
        drop(self.movie);
        if csv {
            for (name, table) in tables {
                let path = csv_path(name);
                let mut f = BufWriter::new(
                    File::create(&path).unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}")),
                );
                table
                    .write_csv(&mut f)
                    .unwrap_or_else(|e| panic!("Error Writing {path} !!! {e}"));
            }
        }
        if let Some(mut h5) = self.h5 {
            let result = (|| {
                h5.flush()?;
                let root = h5.file.root();
                write_final_state(&root, ens)?;
                for (name, table) in tables {
                    root.create_group(name)?;
                    for ((column, values), &integer) in
                        table.names.iter().zip(&table.columns).zip(&table.integers)
                    {
                        root.create_dataset(&format!("{name}/{column}"), |b| {
                            if integer {
                                let v: Vec<i64> = values.iter().map(|&x| x as i64).collect();
                                b.with_i64_data(&v);
                            } else {
                                b.with_f64_data(values);
                            }
                        })?;
                    }
                }
                h5.file.close()
            })();
            result.unwrap_or_else(|e| panic!("Error Writing {H5_FILE} !!! {e}"));
        }
    }
}

/// Write the `final_state` group: per box its edge, and per particle the
/// name, the position, the image, the species and (molecular dynamics)
/// the velocity. The state a restart reads back.
fn write_final_state(root: &hdf5_pure::Group, ens: &Ensemble) -> Result<(), hdf5_pure::Error> {
    root.create_group("final_state")?;
    for sys in &ens.systems {
        let path = format!("final_state/box{}", sys.id + 1);
        let group = root.create_group(&path)?;
        group.set_attr(
            "box_length_A",
            AttrValue::F64Array(sys.box_.length().to_vec()),
        )?;
        group.set_attr("npart", AttrValue::U64(sys.npart() as u64))?;
        drop(group);
        let names: Vec<&str> = sys
            .particles
            .iter()
            .map(|p| ens.components[p.species].name.as_str())
            .collect();
        root.create_dataset(&format!("{path}/name"), |b| {
            b.with_vlen_strings(&names);
        })?;
        for (k, name) in ["x_A", "y_A", "z_A"].iter().enumerate() {
            let x: Vec<f64> = sys.particles.iter().map(|p| p.position[k]).collect();
            root.create_dataset(&format!("{path}/{name}"), |b| {
                b.with_f64_data(&x);
            })?;
        }
        for (k, name) in ["image_x", "image_y", "image_z"].iter().enumerate() {
            let image: Vec<i64> = sys
                .particles
                .iter()
                .map(|p| i64::from(p.image[k]))
                .collect();
            root.create_dataset(&format!("{path}/{name}"), |b| {
                b.with_i64_data(&image);
            })?;
        }
        let species: Vec<i64> = sys.particles.iter().map(|p| p.species as i64).collect();
        root.create_dataset(&format!("{path}/species"), |b| {
            b.with_i64_data(&species);
        })?;
        if ens.md {
            for (k, name) in ["vx_A_per_fs", "vy_A_per_fs", "vz_A_per_fs"]
                .iter()
                .enumerate()
            {
                let v: Vec<f64> = sys.particles.iter().map(|p| p.velocity[k]).collect();
                root.create_dataset(&format!("{path}/{name}"), |b| {
                    b.with_f64_data(&v);
                })?;
            }
        }
    }
    Ok(())
}

/// Write the final coordinates: one file per box, named after `file`.
///
/// # Panics
///
/// If a file cannot be written.
pub fn write_final_coordinates(ens: &Ensemble, file: &str) {
    for sys in &ens.systems {
        let positions: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.position).collect();
        let names: Vec<String> = sys
            .particles
            .iter()
            .map(|p| ens.components[p.species].name.clone())
            .collect();
        let path = coord_file(file, sys.id, ens.nbox());
        crate::io::coords::write_box(&path, &names, sys.box_.length(), &positions)
            .unwrap_or_else(|e| panic!("{e}"));
    }
}
