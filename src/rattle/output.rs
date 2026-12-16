//! Output files of a run.
//!
//! A time series is a raw little-endian `f64` file `<name>.bin` of rows of
//! `ncols` columns with a JSON sidecar `<name>.json` naming the columns
//! (numpy: `np.fromfile(f, '<f8').reshape(-1, ncols)`). Rows are appended;
//! the checkpoint records how many rows each series holds, and a restart
//! truncates every series to that count before it continues, so a restart
//! after a crash neither duplicates nor drops rows.
//!
//! Checkpoints are JSON (exact `f64` round trip), written to a temporary
//! file and renamed into place, so a checkpoint on disk is always whole.

use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use serde::Serialize;
use serde::de::DeserializeOwned;

/// An append-only series of `f64` rows.
#[derive(Debug)]
pub struct Series {
    path: PathBuf,
    ncols: usize,
    rows: u64,
    out: BufWriter<File>,
}

impl Series {
    /// Open `dir/name.bin` with these columns, truncated to `rows` rows
    /// (0 for a fresh run).
    ///
    /// # Errors
    ///
    /// I/O errors, or fewer rows on disk than `rows`.
    pub fn open(dir: &Path, name: &str, columns: &[&str], rows: u64) -> std::io::Result<Series> {
        let path = dir.join(format!("{name}.bin"));
        let meta = serde_json::json!({"columns": columns, "dtype": "<f8", "ncols": columns.len()});
        std::fs::write(
            dir.join(format!("{name}.json")),
            serde_json::to_string_pretty(&meta)?,
        )?;
        let file = OpenOptions::new()
            .create(true)
            .read(true)
            .write(true)
            .truncate(false)
            .open(&path)?;
        let want = rows * columns.len() as u64 * 8;
        let have = file.metadata()?.len();
        if have < want {
            return Err(std::io::Error::other(format!(
                "{} holds {have} bytes, fewer than the {want} of the checkpoint",
                path.display()
            )));
        }
        file.set_len(want)?;
        let mut file = file;
        std::io::Seek::seek(&mut file, std::io::SeekFrom::End(0))?;
        Ok(Series {
            path,
            ncols: columns.len(),
            rows,
            out: BufWriter::with_capacity(1 << 16, file),
        })
    }

    /// Append a row.
    ///
    /// # Errors
    ///
    /// I/O errors.
    ///
    /// # Panics
    ///
    /// When the row has the wrong length.
    pub fn push(&mut self, row: &[f64]) -> std::io::Result<()> {
        assert_eq!(row.len(), self.ncols, "{}", self.path.display());
        for v in row {
            self.out.write_all(&v.to_le_bytes())?;
        }
        self.rows += 1;
        Ok(())
    }

    /// Rows written.
    pub fn rows(&self) -> u64 {
        self.rows
    }

    /// Flush to the file system (and to disk).
    ///
    /// # Errors
    ///
    /// I/O errors.
    pub fn flush(&mut self) -> std::io::Result<()> {
        self.out.flush()?;
        self.out.get_ref().sync_data()
    }
}

/// Write `value` as JSON to `path` atomically.
///
/// # Errors
///
/// I/O or serialization errors.
pub fn write_json_atomic<T: Serialize>(path: &Path, value: &T) -> std::io::Result<()> {
    let tmp = path.with_extension("tmp");
    {
        let mut w = BufWriter::new(File::create(&tmp)?);
        serde_json::to_writer(&mut w, value)?;
        w.flush()?;
        w.get_ref().sync_all()?;
    }
    std::fs::rename(&tmp, path)
}

/// Read JSON from `path`.
///
/// # Errors
///
/// I/O or parse errors.
pub fn read_json<T: DeserializeOwned>(path: &Path) -> std::io::Result<T> {
    let f = File::open(path)?;
    Ok(serde_json::from_reader(std::io::BufReader::new(f))?)
}
