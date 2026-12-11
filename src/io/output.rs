//! The files of a run, written as it goes: the row tables
//! (`samples.equilibration.csv` during the equilibration cycles,
//! `samples.production.csv` during the production) and the movie file
//! (`Output.Format` CSV or Both), and `output.h5` (HDF5 or Both).
//!
//! Every table belongs to a stage: its path is `<stage>/<name>`, written
//! as `<name>.<stage>.csv` and the `<stage>/<name>` group of `output.h5`.
//!
//! The files stay open for the whole run behind buffers, so a long run
//! costs no open/close per row and bounded memory:
//!
//! - the row tables and the movie file write through `BufWriter`s;
//! - `output.h5` is created at the start with the `initial_state` group
//!   (the input as JSON - with the seed the run used - and the initial
//!   boxes) and empty unlimited datasets for the row tables and the
//!   trajectory of every stage. Rows and frames are buffered and appended
//!   in batches of [`BATCH`] values; the file is synced once, when it
//!   closes. After a crash it holds every batch appended before.
//!
//! The end-of-stage tables (averages, Widom, radial, density histogram,
//! NEMD) go to `<name>.<stage>.csv` and the `<stage>/<name>` group of
//! `output.h5` by [`Output::finish`].
//!
//! `output.h5` layout:
//!
//! ```text
//! /                         attrs: status (running until the file is
//!                           closed, then completed, interrupted or
//!                           failed), status_message,
//!                           equilibration_cycles_completed,
//!                           production_cycles_completed, final_state_cycle
//! initial_state             attrs: json, code_version
//!   box<k>                  a state (below): the boxes the run starts from
//! equilibration
//!   samples                 one 1-D dataset per column, one value per row
//!   averages widom radial radial_long density_histogram diffusion
//!   velocity_autocorrelation viscosity thermal_conductivity clusters cluster_bond_lengths
//!   cluster_lifetime cluster_events cluster_diffusion
//!   cluster_fraction_correlation nemd_profile nemd
//!                           one 1-D dataset per column
//!   trajectory/box<k>       per frame: cycle (of the stage), box_x_A box_y_A
//!                           box_z_A, particles; per particle of every frame: x_A
//!                           y_A z_A image_x image_y image_z species
//!   final_state/box<k>      a state: the boxes the equilibration ends in
//! production                the same, without final_state
//! final_state               attrs: random_state (the generator state, JSON:
//!                           the stream a restart continues),
//!                           gibbs_volume_change_max_step_A3
//!   box<k>                  a state: the boxes the run ends in; attrs
//!                           translation_max_step_A, volume_change_max_step_A3,
//!                           thermostat_removed_K
//!
//! a state: attrs box_length_A [x, y, z], particles; per particle name, x_A
//! y_A z_A, image_x image_y image_z, species (and vx_A_per_fs
//! vy_A_per_fs vz_A_per_fs in molecular dynamics)
//! ```
//!
//! A run of patchy monomers (`crate::simulation::molecular`) writes the
//! monomers of its box as the particles of a state (the centres: their
//! positions, images and velocities) with the patch directions `n`
//! (`orientation_x orientation_y orientation_z`) and the angular
//! velocities `w` (`wx_rad_per_fs wy_rad_per_fs wz_rad_per_fs`) beside
//! them, and on `final_state/box1` the `thermostat_removed_K` alone. Its
//! Monte Carlo run (`crate::simulation::molecular_mc`) writes neither
//! velocities, angular velocities nor the thermostat energy, and on
//! `final_state/box1` the `translation_max_step_A` and
//! `rotation_max_step_rad`. Its trajectory frames and final coordinates
//! hold one site per monomer, its centre (named after the component),
//! with the `orientation:R:3` column of the extended XYZ (the final
//! coordinates of molecular dynamics add the `velocities:R:3` and
//! `angular_velocity:R:3` columns).
//!
//! The final state is the state a restart reads back (`RestartFile`:
//! `output.h5`).

use crate::io::coords::{
    ANGULAR_VELOCITY, ORIENTATION, TrajectoryFile, VELOCITIES as VELOCITY_COLUMN, VectorColumn,
    coord_file,
};
use crate::io::table::Table;
use crate::simulation::Stage;
use crate::simulation::status::RunEnd;
use crate::system::{Ensemble, unwrap_position};
use hdf5_pure::{AttrValue, FileAccessProperties, MaxExtent, SyncPolicy};
use std::fs::File;
use std::io::{BufWriter, Write};

/// The buffered values of `output.h5` that trigger an append of all
/// buffers.
pub const BATCH: usize = 1 << 16;

/// The name of the HDF5 output.
pub const H5_FILE: &str = "output.h5";

/// The attributes of `final_state` (the Gibbs volume step) and of its
/// `box<k>` groups (the rest) that a restart continues with.
pub const GIBBS_VOLUME_STEP: &str = "gibbs_volume_change_max_step_A3";
pub const TRANSLATION_STEP: &str = "translation_max_step_A";
pub const ROTATION_STEP: &str = "rotation_max_step_rad";
pub const VOLUME_STEP: &str = "volume_change_max_step_A3";
pub const THERMOSTAT_REMOVED: &str = "thermostat_removed_K";

/// The stages of a run, each a group of `output.h5`, in the order of
/// their `trajectory` offsets.
const STAGES: [Stage; 2] = [Stage::Equilibration, Stage::Production];

/// The per-particle datasets of a state, one per axis: the positions,
/// the images and (molecular dynamics) the velocities. The restart
/// reads the same names back (`crate::io::h5`).
pub(crate) const POSITIONS: [&str; 3] = ["x_A", "y_A", "z_A"];
pub(crate) const IMAGES: [&str; 3] = ["image_x", "image_y", "image_z"];
pub(crate) const VELOCITIES: [&str; 3] = ["vx_A_per_fs", "vy_A_per_fs", "vz_A_per_fs"];
/// The per-monomer datasets a state of patchy monomers adds to those of
/// its centres (positions, images, velocities): the patch directions
/// `n` and the angular velocities `w`.
pub(crate) const ORIENTATIONS: [&str; 3] = ["orientation_x", "orientation_y", "orientation_z"];
pub(crate) const ANGULAR_VELOCITIES: [&str; 3] =
    ["wx_rad_per_fs", "wy_rad_per_fs", "wz_rad_per_fs"];

/// A new buffered file at `path`.
///
/// # Panics
///
/// If the file cannot be created.
fn create_file(path: &str) -> BufWriter<File> {
    BufWriter::new(File::create(path).unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}")))
}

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

/// The open `output.h5`: the appendable datasets (per stage, the
/// columns of its row tables, then per box its trajectory datasets in
/// [`TRAJECTORY`] order) with their buffered values.
struct H5 {
    file: hdf5_pure::File,
    pending: Vec<(String, Pending)>,
    buffered: usize,
    /// Per stage, the index of the first trajectory dataset (`None`: no
    /// trajectory).
    trajectory: [Option<usize>; 2],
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
    ("particles", true),
    ("x_A", false),
    ("y_A", false),
    ("z_A", false),
    ("image_x", true),
    ("image_y", true),
    ("image_z", true),
    ("species", true),
];

/// The offsets of the trajectory datasets of a box in [`TRAJECTORY`]:
/// the cycle, the first of the three box edges, the particle count, the
/// first of the three positions and of the three images, the species.
const TRAJ_CYCLE: usize = 0;
const TRAJ_BOX: usize = 1;
const TRAJ_PARTICLES: usize = 4;
const TRAJ_POSITION: usize = 5;
const TRAJ_IMAGE: usize = 8;
const TRAJ_SPECIES: usize = 11;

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
    /// The movie file of every box and the unwrapped flag.
    movie: Option<(Vec<TrajectoryFile>, bool)>,
    h5: Option<H5>,
    /// Whether the run writes CSV files (the end-of-stage tables too).
    csv: bool,
}

/// What a run writes as it goes.
pub struct OutputSpec<'a> {
    /// Whether the run writes CSV files (and the movie file).
    pub csv: bool,
    /// Whether the run writes `output.h5`.
    pub hdf5: bool,
    /// The row tables: path (`<stage>/<name>`) and columns.
    pub tables: Vec<(&'static str, Table)>,
    /// The movie file and its unwrapped flag (`None`: no trajectory);
    /// a two-box run writes one file per box (see `coord_file`).
    pub trajectory: Option<(&'a str, bool)>,
    /// The input as recorded in `output.h5`.
    pub input_json: String,
}

impl Output {
    /// Create the files of the run `run` from its initial state.
    ///
    /// # Panics
    ///
    /// If a file cannot be created.
    pub fn create(spec: &OutputSpec, run: &dyn RunState) -> Output {
        let h5 = spec.hdf5.then(|| {
            Self::create_h5(spec, run).unwrap_or_else(|e| panic!("Error Writing {H5_FILE} !!! {e}"))
        });
        let tables = spec
            .tables
            .iter()
            .map(|(name, header)| {
                let csv = spec.csv.then(|| {
                    let path = csv_path(name);
                    let mut f = create_file(&path);
                    writeln!(f, "{}", header.csv_header())
                        .unwrap_or_else(|e| panic!("Error Writing {path} !!! {e}"));
                    f
                });
                // The datasets of a stage's tables and trajectory sit
                // together: find the table's first column by its path.
                let first = h5.as_ref().map_or(0, |h5: &H5| {
                    let path = format!("{name}/{}", header.names[0]);
                    h5.pending
                        .iter()
                        .position(|(p, _)| *p == path)
                        .expect("every row table has its datasets")
                });
                RowTable {
                    name,
                    header: header.clone(),
                    csv,
                    first,
                }
            })
            .collect();
        let movie = spec
            .trajectory
            .filter(|_| spec.csv)
            .map(|(path, unwrapped)| {
                let files = (0..run.nbox())
                    .map(|b| {
                        TrajectoryFile::create(&coord_file(path, b, run.nbox()))
                            .unwrap_or_else(|e| panic!("{e}"))
                    })
                    .collect();
                (files, unwrapped)
            });
        Output {
            tables,
            movie,
            h5,
            csv: spec.csv,
        }
    }

    fn create_h5(spec: &OutputSpec, run: &dyn RunState) -> Result<H5, hdf5_pure::Error> {
        let mut builder = hdf5_pure::FileBuilder::new();
        let mut pending = Vec::new();
        let mut trajectory = [None; 2];

        // Every stage group exists, so the end-of-stage tables find it.
        for (s, stage) in STAGES.into_iter().enumerate() {
            let stage = stage.name();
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
            if spec.trajectory.is_some() {
                trajectory[s] = Some(pending.len());
                let mut g = st.create_group("trajectory");
                for b in 0..run.nbox() {
                    let name = format!("box{}", b + 1);
                    let mut b = g.create_group(&name);
                    for (dataset, integer) in TRAJECTORY {
                        appendable(&mut b, dataset, integer);
                        pending.push((
                            format!("{stage}/trajectory/{name}/{dataset}"),
                            Pending::new(integer),
                        ));
                    }
                    g.add_group(b.finish());
                }
                st.add_group(g.finish());
            }
            builder.add_group(st.finish());
        }

        builder.write(H5_FILE)?;
        let file = hdf5_pure::File::open_rw_with_options(
            H5_FILE,
            FileAccessProperties::new().with_sync_policy(SyncPolicy::OnClose),
        )?;
        let root = file.root();
        run.write_state(&root, "initial_state")?;
        let initial = root.group("initial_state")?;
        initial.set_attr("json", AttrValue::String(spec.input_json.clone()))?;
        initial.set_attr(
            "code_version",
            AttrValue::String(env!("CARGO_PKG_VERSION").to_string()),
        )?;
        drop(initial);
        write_status(&root, None)?;
        drop(root);
        // Groups and attributes are staged until a commit: the initial
        // state, the input record and the status reach the disk now, so a
        // run killed before its close still names its input and seed.
        file.commit()?;
        Ok(H5 {
            file,
            pending,
            buffered: 0,
            trajectory,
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

    /// Write one trajectory frame taken at cycle `cycle` of `stage`
    /// (`equilibration` or `production`). Every box has its own movie
    /// file (one for the whole run), each frame with that box's cell.
    ///
    /// # Panics
    ///
    /// If writing fails.
    pub fn trajectory_frame(&mut self, run: &dyn RunState, stage: Stage, cycle: usize) {
        if self.movie.is_none() && self.h5.is_none() {
            return;
        }
        let boxes: Vec<BoxSites> = (0..run.nbox()).map(|b| run.sites(b)).collect();
        if let Some((movies, unwrapped)) = &mut self.movie {
            for (sites, movie) in boxes.iter().zip(movies) {
                // The patch directions of monomers go along; the
                // velocities stay in the final coordinates.
                let orientation: Vec<VectorColumn> = sites
                    .orientations
                    .as_deref()
                    .map(|n| (ORIENTATION, n))
                    .into_iter()
                    .collect();
                let positions: Vec<[f64; 3]> = if *unwrapped {
                    sites.unwrapped().collect()
                } else {
                    sites.positions.clone()
                };
                movie
                    .write_frame(sites.length, &positions, &sites.names, &orientation)
                    .unwrap_or_else(|e| panic!("{e}"));
            }
        }
        if let Some(h5) = &mut self.h5 {
            let s = STAGES.iter().position(|&s| s == stage).expect("a stage");
            let start = h5.trajectory[s].expect("the trajectory is on");
            for (b, sites) in boxes.iter().enumerate() {
                let first = start + b * TRAJECTORY.len();
                h5.push(first + TRAJ_CYCLE, cycle as f64);
                for (k, l) in sites.length.into_iter().enumerate() {
                    h5.push(first + TRAJ_BOX + k, l);
                }
                h5.push(first + TRAJ_PARTICLES, sites.names.len() as f64);
                for k in 0..3 {
                    h5.extend(
                        first + TRAJ_POSITION + k,
                        sites.positions.iter().map(|x| x[k]),
                    );
                    h5.extend(
                        first + TRAJ_IMAGE + k,
                        sites.images.iter().map(|i| i[k] as f64),
                    );
                }
                h5.extend(
                    first + TRAJ_SPECIES,
                    sites.species.iter().map(|&s| s as f64),
                );
            }
            h5.flush_if_full();
        }
    }

    /// Write the boxes the equilibration ends in as the
    /// `equilibration/final_state` group of `output.h5`, committed at
    /// once.
    ///
    /// # Panics
    ///
    /// If writing fails.
    pub fn equilibration_end(&mut self, run: &dyn RunState) {
        if let Some(h5) = &mut self.h5 {
            let result = (|| {
                h5.flush()?;
                run.write_state(&h5.file.root(), "equilibration/final_state")?;
                h5.file.commit()
            })();
            result.unwrap_or_else(|e| panic!("Error Writing {H5_FILE} !!! {e}"));
        }
    }

    /// Close the files, writing the final state of every box into
    /// `output.h5` (the `final_state` group a restart reads back), adding
    /// the end-of-stage `tables` (`<name>.<stage>.csv` and the
    /// `<stage>/<name>` group of `output.h5`) and the status of the run
    /// `end`.
    ///
    /// # Panics
    ///
    /// If writing fails.
    pub fn finish(self, run: &dyn RunState, tables: &[(String, Table)], end: &RunEnd) {
        for table in self.tables {
            if let Some(mut f) = table.csv {
                f.flush()
                    .unwrap_or_else(|e| panic!("Error Writing {} !!! {e}", csv_path(table.name)));
            }
        }
        drop(self.movie);
        if self.csv {
            for (name, table) in tables {
                let path = csv_path(name);
                let mut f = create_file(&path);
                table
                    .write_csv(&mut f)
                    .and_then(|()| f.flush())
                    .unwrap_or_else(|e| panic!("Error Writing {path} !!! {e}"));
            }
        }
        if let Some(mut h5) = self.h5 {
            let result = (|| {
                h5.flush()?;
                let root = h5.file.root();
                run.write_state(&root, "final_state")?;
                run.write_restart_attributes(&root)?;
                write_status(&root, Some(end))?;
                for (name, table) in tables {
                    root.create_group(name)?;
                    if let Some((column, labels)) = &table.labels {
                        let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
                        root.create_dataset(&format!("{name}/{column}"), |b| {
                            b.with_vlen_strings(&labels);
                        })?;
                    }
                    for ((column, values), &integer) in
                        table.names.iter().zip(&table.columns).zip(&table.integers)
                    {
                        let path = format!("{name}/{column}");
                        if integer {
                            let v: Vec<i64> = values.iter().map(|&x| x as i64).collect();
                            write_i64(&root, &path, &v)?;
                        } else {
                            write_f64(&root, &path, values)?;
                        }
                    }
                }
                h5.file.close()
            })();
            result.unwrap_or_else(|e| panic!("Error Writing {H5_FILE} !!! {e}"));
        }
    }
}

/// One box as the files write it: its edges and per site the name, the
/// position in the box, the image, the species and, in molecular
/// dynamics, the velocity. A point particle is one site, and so is a
/// patchy monomer (its centre, with its patch direction).
#[derive(Debug, Clone, PartialEq)]
pub struct BoxSites {
    /// The box edges in Angstrom.
    pub length: [f64; 3],
    /// The atom names.
    pub names: Vec<String>,
    /// The positions in the box `[0, L)` in Angstrom.
    pub positions: Vec<[f64; 3]>,
    /// The box crossings.
    pub images: Vec<[isize; 3]>,
    /// The species: the index of the component.
    pub species: Vec<usize>,
    /// The velocities in Angstrom/fs (molecular dynamics).
    pub velocities: Option<Vec<[f64; 3]>>,
    /// The patch directions (patchy monomers).
    pub orientations: Option<Vec<[f64; 3]>>,
    /// The angular velocities in rad/fs (molecular dynamics of patchy
    /// monomers).
    pub angular_velocities: Option<Vec<[f64; 3]>>,
}

impl BoxSites {
    /// The vector columns of the final coordinates: the velocities, the
    /// orientations and the angular velocities, those present.
    pub fn columns(&self) -> Vec<VectorColumn<'_>> {
        [
            (VELOCITY_COLUMN, &self.velocities),
            (ORIENTATION, &self.orientations),
            (ANGULAR_VELOCITY, &self.angular_velocities),
        ]
        .into_iter()
        .filter_map(|(name, values)| values.as_deref().map(|v| (name, v)))
        .collect()
    }

    /// The unwrapped positions.
    pub fn unwrapped(&self) -> impl Iterator<Item = [f64; 3]> + '_ {
        self.positions
            .iter()
            .zip(&self.images)
            .map(|(&x, &image)| unwrap_position(x, image, self.length))
    }
}

/// The boxes of a run as its files write them: the point particles of
/// an [`Ensemble`], or the patchy monomers of a monomer run
/// (`crate::simulation::molecular`).
pub trait RunState {
    /// The number of boxes.
    fn nbox(&self) -> usize;

    /// The sites of box `b` (0-based): the trajectory frames and the
    /// final coordinates.
    fn sites(&self, b: usize) -> BoxSites;

    /// Write every box as the group `group` of `output.h5`
    /// (`initial_state`, `equilibration/final_state`, `final_state`, the
    /// state a restart reads back), one `box<k>` group per box (see
    /// `write_particles`).
    ///
    /// # Errors
    ///
    /// The errors of the HDF5 writer.
    fn write_state(&self, root: &hdf5_pure::Group, group: &str) -> Result<(), hdf5_pure::Error>;

    /// Set what a restart continues with beyond the state: the
    /// attributes of the `final_state` group and of its boxes.
    ///
    /// # Errors
    ///
    /// The errors of the HDF5 writer.
    fn write_restart_attributes(&self, root: &hdf5_pure::Group) -> Result<(), hdf5_pure::Error>;
}

impl RunState for Ensemble {
    fn nbox(&self) -> usize {
        self.systems.len()
    }

    fn sites(&self, b: usize) -> BoxSites {
        let sys = &self.systems[b];
        let particles = &sys.particles;
        BoxSites {
            length: sys.box_.length(),
            names: self.particle_names(sys),
            positions: particles.iter().map(|p| p.position()).collect(),
            images: particles.iter().map(|p| p.image()).collect(),
            species: particles.iter().map(|p| p.species()).collect(),
            velocities: self
                .md
                .then(|| particles.iter().map(|p| p.velocity()).collect()),
            orientations: None,
            angular_velocities: None,
        }
    }

    /// Per box its particles.
    fn write_state(&self, root: &hdf5_pure::Group, group: &str) -> Result<(), hdf5_pure::Error> {
        root.create_group(group)?;
        for b in 0..self.nbox() {
            write_particles(root, &format!("{group}/box{}", b + 1), &self.sites(b))?;
        }
        Ok(())
    }

    /// The random state and the Gibbs volume step on `final_state`; per
    /// box the move steps and the energy the thermostat removed.
    fn write_restart_attributes(&self, root: &hdf5_pure::Group) -> Result<(), hdf5_pure::Error> {
        let final_state = root.group("final_state")?;
        // The stream a restart from this file continues.
        final_state.set_attr("random_state", AttrValue::String(self.rng.state()))?;
        // The adjusted steps and the thermostat energy a restart
        // continues with.
        final_state.set_attr(
            GIBBS_VOLUME_STEP,
            AttrValue::F64(self.gibbs_volume_change.max_step),
        )?;
        drop(final_state);
        for (b, sys) in self.systems.iter().enumerate() {
            let group = root.group(&format!("final_state/box{}", b + 1))?;
            for (key, value) in [
                (TRANSLATION_STEP, sys.translation.max_step),
                (VOLUME_STEP, sys.volume_change.max_step),
                (THERMOSTAT_REMOVED, sys.thermostat_removed),
            ] {
                group.set_attr(key, AttrValue::F64(value))?;
            }
        }
        Ok(())
    }
}

/// Write `particles` as the box group `path` of a state: the edges
/// (`box_length_A`) and the count (`particles`) as attributes, and per
/// particle the name, the position, the image, the species and
/// (molecular dynamics) the velocity.
///
/// # Errors
///
/// The errors of the HDF5 writer.
pub(crate) fn write_particles(
    root: &hdf5_pure::Group,
    path: &str,
    particles: &BoxSites,
) -> Result<(), hdf5_pure::Error> {
    let group = root.create_group(path)?;
    group.set_attr(
        "box_length_A",
        AttrValue::F64Array(particles.length.to_vec()),
    )?;
    group.set_attr("particles", AttrValue::U64(particles.names.len() as u64))?;
    drop(group);
    let names: Vec<&str> = particles.names.iter().map(String::as_str).collect();
    root.create_dataset(&format!("{path}/name"), |b| {
        b.with_vlen_strings(&names);
    })?;
    write_triples(root, path, POSITIONS, &particles.positions)?;
    for (k, name) in IMAGES.into_iter().enumerate() {
        let image: Vec<i64> = particles.images.iter().map(|i| i[k] as i64).collect();
        write_i64(root, &format!("{path}/{name}"), &image)?;
    }
    let species: Vec<i64> = particles.species.iter().map(|&s| s as i64).collect();
    write_i64(root, &format!("{path}/species"), &species)?;
    if let Some(velocities) = &particles.velocities {
        write_triples(root, path, VELOCITIES, velocities)?;
    }
    Ok(())
}

/// Write the vectors `values` as the datasets `<path>/<names[k]>`, one
/// per axis `k`.
///
/// # Errors
///
/// The errors of the HDF5 writer.
pub(crate) fn write_triples(
    root: &hdf5_pure::Group,
    path: &str,
    names: [&str; 3],
    values: &[[f64; 3]],
) -> Result<(), hdf5_pure::Error> {
    for (k, name) in names.into_iter().enumerate() {
        let x: Vec<f64> = values.iter().map(|v| v[k]).collect();
        write_f64(root, &format!("{path}/{name}"), &x)?;
    }
    Ok(())
}

/// Write `values` as the dataset `path`.
fn write_f64(root: &hdf5_pure::Group, path: &str, values: &[f64]) -> Result<(), hdf5_pure::Error> {
    root.create_dataset(path, |b| {
        b.with_f64_data(values);
    })?;
    Ok(())
}

/// Write the integers `values` as the dataset `path`.
fn write_i64(root: &hdf5_pure::Group, path: &str, values: &[i64]) -> Result<(), hdf5_pure::Error> {
    root.create_dataset(path, |b| {
        b.with_i64_data(values);
    })?;
    Ok(())
}

/// Set the status attributes of the root group: `status` (`running`
/// while the run writes the file, `end` `None`; then `completed`,
/// `interrupted` or `failed`), `status_message` (the reason or the
/// error) and the cycles: the equilibration and the production cycles
/// completed, and the cycle of the final state (0 while running).
fn write_status(root: &hdf5_pure::Group, end: Option<&RunEnd>) -> Result<(), hdf5_pure::Error> {
    let (status, message) = end.map_or(("running", ""), |e| (e.status.name(), e.status.message()));
    let cycle = |f: fn(&RunEnd) -> usize| AttrValue::U64(end.map_or(0, f) as u64);
    root.set_attr("status", AttrValue::String(status.to_string()))?;
    root.set_attr("status_message", AttrValue::String(message.to_string()))?;
    root.set_attr(
        "equilibration_cycles_completed",
        cycle(|e| e.equilibration_cycles),
    )?;
    root.set_attr(
        "production_cycles_completed",
        cycle(|e| e.production_cycles),
    )?;
    root.set_attr("final_state_cycle", cycle(|e| e.final_state_cycle))
}

/// Check at the start that the final coordinates of every box can be
/// written, so a bad `FinalCoordinateFile` path stops the run before its
/// cycles rather than after them. An existing file is left as it is, and a
/// file this check creates is removed again.
///
/// # Panics
///
/// If a file cannot be opened for writing.
pub fn check_final_coordinates(run: &dyn RunState, file: &str) {
    for b in 0..run.nbox() {
        let path = coord_file(file, b, run.nbox());
        let existed = std::path::Path::new(&path).exists();
        std::fs::OpenOptions::new()
            .append(true)
            .create(true)
            .open(&path)
            .and_then(|_| {
                if existed {
                    Ok(())
                } else {
                    std::fs::remove_file(&path)
                }
            })
            .unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}"));
    }
}

/// Write the final coordinates: one file per box, named after `file`;
/// a molecular dynamics run adds the velocities, a run of patchy
/// monomers their orientations (and angular velocities) (an extended
/// XYZ keeps them for a restart, a PDB cannot).
///
/// # Panics
///
/// If a file cannot be written.
pub fn write_final_coordinates(run: &dyn RunState, file: &str) {
    for b in 0..run.nbox() {
        let sites = run.sites(b);
        let path = coord_file(file, b, run.nbox());
        crate::io::coords::write_box(
            &path,
            &sites.names,
            sites.length,
            &sites.positions,
            &sites.columns(),
        )
        .unwrap_or_else(|e| panic!("{e}"));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{ensemble, lj};

    #[test]
    #[should_panic(expected = "Error Opening")]
    fn a_final_coordinate_file_in_a_missing_folder_stops_the_run_at_once() {
        check_final_coordinates(
            &ensemble(&[lj()], &[&[4]], 8.0, 2.0, 1),
            "no-such-folder/coordnew.xyz",
        );
    }

    #[test]
    fn the_trajectory_offsets_name_their_datasets() {
        let name = |k: usize| TRAJECTORY[k].0;
        assert_eq!(name(TRAJ_CYCLE), "cycle");
        assert_eq!(name(TRAJ_BOX), "box_x_A");
        assert_eq!(name(TRAJ_PARTICLES), "particles");
        assert_eq!(name(TRAJ_POSITION), "x_A");
        assert_eq!(name(TRAJ_IMAGE), "image_x");
        assert_eq!(name(TRAJ_SPECIES), "species");
    }

    #[test]
    fn a_two_box_run_writes_one_movie_per_box() {
        let dir = crate::system::testing::TempPath::new("output");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("traject.xyz").to_string_lossy().into_owned();
        let ens = ensemble(&[lj()], &[&[4], &[2]], 8.0, 2.0, 1);
        let spec = OutputSpec {
            csv: true,
            hdf5: false,
            tables: Vec::new(),
            trajectory: Some((&path, false)),
            input_json: String::new(),
        };
        let mut output = Output::create(&spec, &ens);
        output.trajectory_frame(&ens, Stage::Production, 0);
        drop(output);
        for (b, npart) in [(0, 4), (1, 2)] {
            let file = coord_file(&path, b, 2);
            let text = std::fs::read_to_string(&file).unwrap();
            assert_eq!(
                text.lines().next().unwrap().trim(),
                npart.to_string(),
                "{file}"
            );
            assert!(
                text.contains("Lattice=\"8.0 0.0 0.0 0.0 8.0 0.0 0.0 0.0 8.0\""),
                "{text}"
            );
        }
        assert!(!std::path::Path::new(&path).exists());
    }
}
