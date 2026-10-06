//! What a run prints and writes besides the cycle loop: the settings
//! header, the trajectory frames, the output tables (CSV / HDF5), the
//! final coordinates, and the end-of-run energy check.

use crate::input::{FileSpec, OutputFormat, Settings};
use crate::io::coords;
use crate::io::table::Table;
use crate::system::Ensemble;
use std::fs::File;
use std::io::BufWriter;

/// The relative difference `|sim - exact| / |exact|` in percent, as
/// printed (`{:.6e} %`): 0 when both agree exactly. When the exact value
/// is 0 (an empty box, or no pair inside the cut-off) a percentage is
/// undefined - the running total then holds only round-off from adding
/// and removing particles - so the absolute difference is printed.
pub fn diff_percent(sim: f64, exact: f64, unit: &str) -> String {
    let diff = (sim - exact).abs();
    if diff == 0.0 {
        format!("{:.6e} %", 0.0)
    } else if exact == 0.0 {
        format!("n/a (exact value 0, |difference| {diff:.6e} {unit})")
    } else {
        format!("{:.6e} %", 100.0 * diff / exact.abs())
    }
}

/// Print the run settings (after the ensemble header), with the move
/// probabilities normalized.
pub fn print_settings(input: &Settings, pdisp: f64, pswap: f64, pvol: f64) {
    println!("Ncycle               : {}", input.ncycle);
    println!("Ninit                : {}", input.ninit);
    println!("Linit                : {}", input.initialize_from_scratch);
    println!("Temp                 : {} K", input.temp);
    println!("Iens                 : {}", input.ensemble.name());
    for comp in &input.components {
        println!("Component            : {}", comp.name);
    }
    println!("Deltax               : {} A", input.deltax);
    println!("Deltav               : {} A^3", input.deltav);
    println!("Pdisp                : {pdisp}");
    println!("Pswap                : {pswap}");
    println!("Pvol                 : {pvol}");
    println!(
        "Restart File         : {} ({})",
        input.restart.path,
        input.restart.format.name()
    );
    println!(
        "Trajectory File      : {} ({})",
        input.trajectory.path,
        input.trajectory.format.name()
    );
    println!("Output Format        : {}", input.output_format.name());
    println!("Write Radial         : {}", input.write_radial);
    println!("Write Radial Long    : {}", input.write_radial_long);
    println!(
        "Final Coord. File    : {} ({})",
        input.final_coordinates.path,
        input.final_coordinates.format.name()
    );
    if input.final_coordinates.format == coords::FileFormat::Pdb {
        println!(
            "Warning !!! The final coordinates are written as PDB: coordinates are truncated to three decimals, so restarting from {} loses precision !!! Use a .xyz file for exact restarts",
            input.final_coordinates.path
        );
    }
}

/// Write one trajectory frame. Like the FORTRAN movie file the
/// coordinates are scaled by 4 and the particles of box 2 are shifted
/// along x, so both Gibbs boxes are visible side by side.
///
/// # Panics
///
/// If writing the frame fails.
pub fn write_trajectory_frame(traject: &mut coords::TrajectoryFile, ens: &Ensemble) {
    let nbox = ens.nbox();
    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    for sys in &ens.systems {
        let dummy = if sys.id == 1 {
            4.0 * (ens.systems[0].box_.length() + 2.0)
        } else {
            0.0
        };
        for p in &sys.particles {
            positions.push([
                4.0 * p.position[0] + dummy,
                4.0 * p.position[1],
                4.0 * p.position[2],
            ]);
            names.push(p.name.clone());
        }
    }
    let lengths = if nbox == 2 {
        let b0 = ens.systems[0].box_.length();
        let b1 = ens.systems[1].box_.length();
        let max = b0.max(b1);
        [4.0 * (b0 + 2.0 + b1), 4.0 * max, 4.0 * max]
    } else {
        [4.0 * ens.systems[0].box_.length(); 3]
    };
    traject
        .write_frame(lengths, &positions, &names)
        .unwrap_or_else(|e| panic!("{e}"));
}

/// Write the end-of-run tables as CSV (all but `results`, which was
/// streamed during the run) and/or as the groups of `output.h5`, as
/// `format` selects.
///
/// # Panics
///
/// If a CSV file or `output.h5` cannot be created or written.
pub fn write_tables(tables: &[(&str, Table)], format: OutputFormat) {
    if format.csv() {
        // results.csv was streamed during the run.
        for (name, table) in &tables[1..] {
            let mut f = BufWriter::new(File::create(format!("{name}.csv")).unwrap());
            table.write_csv(&mut f).unwrap();
        }
    }
    if format.hdf5() {
        let mut h5 = hdf5_pure::FileBuilder::new();
        for (name, table) in tables {
            table.add_to_hdf5(&mut h5, name);
        }
        h5.write("output.h5")
            .unwrap_or_else(|e| panic!("Error Writing output.h5 !!! {e}"));
    }
}

/// Write the final coordinates: one file per box, in the format of the
/// FinalCoordinateFile given in the input.
///
/// # Panics
///
/// If writing a coordinate file fails.
pub fn write_final_coordinates(ens: &Ensemble, file: &FileSpec) {
    let nbox = ens.nbox();
    for sys in &ens.systems {
        let positions: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.position).collect();
        let names: Vec<String> = sys.particles.iter().map(|p| p.name.clone()).collect();
        let path = coords::coord_file(&file.path, sys.id, nbox);
        coords::write_box_named(&path, file.format, &names, sys.box_.length(), &positions)
            .unwrap_or_else(|e| panic!("{e}"));
    }
}

/// The end-of-run check of the energy calculation: the running
/// (incrementally updated) energy and virial of every box against a full
/// recomputation. For a Kick potential the energy includes the
/// coordination penalty, and the running coordination numbers of the
/// final state are checked against a full count.
pub fn energy_check(ens: &Ensemble) {
    for sys in &ens.systems {
        let (v, e) = sys.etot();
        let counts = sys.coordination_counts();
        let e = e + sys.coordination_energy(&counts);

        println!();
        println!("Box                  : {}", sys.id + 1);
        println!("Particles            : {}", sys.npart());
        println!("Box                  : {} A", sys.box_.length());
        println!("Volume               : {} A^3", sys.box_.volume());
        println!("Rho                  : {} A^-3", sys.density());
        println!("Energy               : {e:.6e} K");
        println!("Energy Sim.          : {:.6e} K", sys.etotal);
        println!(
            "Energy Diff (%)      : {}",
            diff_percent(sys.etotal, e, "K")
        );
        println!("Virial               : {v:.6e} K");
        println!("Virial Sim.          : {:.6e} K", sys.vtotal);
        println!(
            "Virial Diff (%)      : {}",
            diff_percent(sys.vtotal, v, "K")
        );
        if sys.coordination.is_some() {
            let full = counts.iter().sum::<f64>() / 1.0f64.max(counts.len() as f64);
            let max_diff = sys
                .particles
                .iter()
                .zip(&counts)
                .map(|(p, n)| (p.cn_old - n).abs())
                .fold(0.0, f64::max);
            println!("Coordination         : {full:.6e}");
            println!("Coordination Sim.    : {:.6e}", sys.mean_coordination());
            println!(
                "Coordination Diff (%): {}",
                diff_percent(sys.mean_coordination(), full, "")
            );
            println!(
                "Coord. Max Diff      : {max_diff:.6e} (largest |running - full| of one particle)"
            );
        }
        println!();
    }
}

#[cfg(test)]
mod tests {
    use super::diff_percent;

    #[test]
    fn diff_is_a_percentage_unless_the_exact_value_is_zero() {
        assert_eq!(diff_percent(2.0, 2.0, "K"), format!("{:.6e} %", 0.0));
        assert_eq!(diff_percent(101.0, 100.0, "K"), format!("{:.6e} %", 1.0));
        assert!(diff_percent(1e-14, 0.0, "K").starts_with("n/a"));
    }
}
