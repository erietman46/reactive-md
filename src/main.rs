//! Port of `FORTRAN/Source/mc.f` (Program Mc): Monte Carlo in the NpT, NVT,
//! muVT, and Gibbs ensembles.
//!
//! Input is a JSON file (RASPA3 style, see `src/input.rs`): `Input.json` in
//! the working directory, or a path given as command line argument; output
//! files `Traject.xyz`, `Results`, `Rho` and `Radial` are written to the
//! working directory, and the final coordinates are written as LAMMPS data
//! files (`Coordnew.data`, or `Coordnew_1.data`/`Coordnew_2.data` in the
//! Gibbs ensemble) through chemfiles.

use mc::fortran_io::fmt_e20;
use mc::sample::Sampler;
use mc::sample_radial::RadialSampler;
use mc::system::{System, MAXPART};
use std::fs::File;
use std::io::{BufWriter, Write};

use mc::coords;
use mc::input::{Ensemble, Settings, SimulationInput};

/// Load and validate the JSON input file. Without a command line argument
/// the file `Input.json` in the working directory is read.
fn load_input() -> Settings {
    let path = std::env::args().nth(1).unwrap_or_else(|| "Input.json".to_string());
    let text = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Error Opening {path} !!! {e}"));
    let input: SimulationInput = serde_json::from_str(&text)
        .unwrap_or_else(|e| panic!("Error Reading {path} !!! {e}"));
    input
        .into_settings()
        .unwrap_or_else(|e| panic!("{e}"))
}

/// Seed the MT19937 from the wall clock, like `Call System_Clock(T1)` in
/// randomnumber.f / ran_uniform.f.
fn time_seed() -> u32 {
    let d = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default();
    (d.as_secs() as u32) ^ d.subsec_nanos()
}

fn main() {
    run(load_input());
}

/// The Program Mc driver: everything after the input file is read.
fn run(input: Settings) {
    let mut pdisp = input.pdisp;
    let mut pswap = input.pswap;
    let mut pvol = input.pvol;
    let mut press = input.press;

    let nbox: usize;

    match input.ensemble {
        Ensemble::Nvt => {
            pswap = 0.0;
            pvol = 0.0;
            nbox = 1;
            println!();
            println!("Nvt Ensemble");
            println!();
        }
        Ensemble::Npt => {
            pswap = 0.0;
            nbox = 1;
            if press <= 0.0 {
                press = 0.0;
            }
            println!();
            println!("Npt Ensemble");
            println!();
            println!("Pressure             : {press}");
            println!();
        }
        Ensemble::Muvt => {
            pvol = 0.0;
            nbox = 1;
            if press < 1.0e-100 {
                panic!("Fugacity Too Low In Muvt Ensemble !!!");
            }
            println!();
            println!("Muvt Ensemble");
            println!();
            let beta = 1.0 / input.temp;
            println!("Mu                   : {}", (beta * press).ln() / beta);
            println!("Fugacity             : {press}");
        }
        Ensemble::Gibbs => {
            nbox = 2;
            println!();
            println!("Gibbs Ensemble");
            println!();
        }
    }

    let dummy = pdisp + pswap + pvol;
    pdisp /= dummy;
    pswap /= dummy;
    pvol /= dummy;

    println!("Ncycle               : {}", input.ncycle);
    println!("Ninit                : {}", input.ninit);
    println!("Linit                : {}", input.initialize_from_scratch);
    println!("Temp                 : {}", input.temp);
    println!("Iens                 : {}", input.ensemble.name());
    println!("Deltax               : {}", input.deltax);
    println!("Deltav               : {}", input.deltav);
    println!("Pdisp                : {pdisp}");
    println!("Pswap                : {pswap}");
    println!("Pvol                 : {pvol}");

    // The swap probability is cumulative with the volume probability.
    pswap += pvol;

    let mut sys = System::new(nbox, input.temp, time_seed());
    sys.set_lj_cutoff();

    // Like ran_uniform.f: print ten random numbers when the RNG starts.
    println!();
    for _ in 0..10 {
        println!("{}", sys.random());
    }
    println!();

    sys.box_ = [input.box1, input.box2];
    sys.npart = input.npart;

    if input.initialize_from_scratch {
        println!();
        println!("Generate Initial Coordinates");
        println!();

        if input.box1.min(input.box2) < 5.0 {
            panic!("Boxes Too Small !!!");
        }

        sys.init();
    } else {
        println!();
        println!("Read Coordinates From Disk");
        println!();

        // One LAMMPS data file per box: Coordold.data for a single box,
        // Coordold_1.data / Coordold_2.data for the Gibbs ensemble.
        sys.npart = 0;
        sys.npbox = [0, 0];
        for b in 0..nbox {
            let path = coords::coord_file("Coordold", b, nbox);
            let (box_len, positions) =
                coords::read_box(&path).unwrap_or_else(|e| panic!("{e}"));
            sys.box_[b] = box_len;
            sys.npbox[b] = positions.len();
            for &pos in &positions {
                if sys.npart >= MAXPART {
                    panic!("Error Npart !!!");
                }
                sys.rx[sys.npart] = pos[0];
                sys.ry[sys.npart] = pos[1];
                sys.rz[sys.npart] = pos[2];
                sys.ibox[sys.npart] = b;
                sys.npart += 1;
            }
        }

        if sys.box_[0].min(sys.box_[1]) < 5.0 {
            panic!("Boxes Too Small !!!");
        }
    }

    println!("Box 1                : {}", sys.box_[0]);
    if sys.nbox == 2 {
        println!("Box 2                : {}", sys.box_[1]);
    }
    println!("Npart                : {}", sys.npart);
    println!("Npbox 1              : {}", sys.npbox[0]);
    if sys.nbox == 2 {
        println!("Npbox 2              : {}", sys.npbox[1]);
    }
    println!("<Rho1>               : {}", sys.npbox[0] as f64 / sys.box_[0].powi(3));
    if sys.nbox == 2 {
        println!("<Rho2>               : {}", sys.npbox[1] as f64 / sys.box_[1].powi(3));
    }

    if input.deltax > 0.25 * input.box1.min(input.box2) {
        panic!("Deltax Too Large !!!");
    }

    for i in 0..sys.nbox {
        let (v, e) = sys.etot(i);
        sys.vtotal[i] = v;
        sys.etotal[i] = e;
    }

    println!();
    println!("Initial Energy Box 1 : {}", sys.etotal[0]);
    if sys.nbox == 2 {
        println!("Initial Energy Box 2 : {}", sys.etotal[1]);
    }
    println!("Initial Virial Box 1 : {}", sys.vtotal[0]);
    if sys.nbox == 2 {
        println!("Initial Virial Box 2 : {}", sys.vtotal[1]);
    }
    println!();

    // Start of the simulation.
    println!();
    println!();
    println!("The Simulation Is Running.....");
    println!();
    println!();

    let mut radial = RadialSampler::new();
    let mut sampler = Sampler::new();
    if input.ensemble == Ensemble::Nvt {
        radial.reset(&sys);
    }
    sampler.reset();

    let mut traject = BufWriter::new(File::create("Traject.xyz").unwrap());
    let mut results = BufWriter::new(File::create("Results").unwrap());

    let mut avd = [0.0; 2]; // displacement (accepted, attempted)
    let mut avs = [0.0; 2]; // swap
    let mut avv = [0.0; 2]; // volume

    for icycle in 1..=input.ncycle {
        let nmove = 20.max(sys.npart);

        for _ in 0..nmove {
            // Select trial move at random.
            let rm = sys.random();

            if rm < pvol && matches!(input.ensemble, Ensemble::Npt | Ensemble::Gibbs) {
                // Volume change.
                if input.ensemble == Ensemble::Npt {
                    sys.volume_npt(&mut avv, input.deltav, press);
                } else {
                    sys.volume_gibbs(&mut avv, input.deltav);
                }
            } else if rm < pswap && matches!(input.ensemble, Ensemble::Muvt | Ensemble::Gibbs) {
                // Particle swap.
                if input.ensemble == Ensemble::Gibbs {
                    sys.swap_gibbs(&mut avs);
                } else if sys.random() < 0.5 {
                    sys.swap_add(&mut avs, press);
                } else {
                    sys.swap_rem(&mut avs, press);
                }
            } else {
                // Particle displacement.
                sys.move_particle(&mut avd, input.deltax);
            }

            if icycle > input.ninit {
                sampler.sample(&sys, input.ensemble.id());
            }
        }

        // Write instantaneous values.
        if sys.nbox == 2 {
            writeln!(
                results,
                "{}{}{}{}{}{}{}",
                fmt_e20(icycle as f64),
                fmt_e20(sys.npbox[0] as f64 / sys.box_[0].powi(3)),
                fmt_e20(sys.npbox[1] as f64 / sys.box_[1].powi(3)),
                fmt_e20(sys.etotal[0] / 0.5f64.max(sys.npbox[0] as f64)),
                fmt_e20(sys.etotal[1] / 0.5f64.max(sys.npbox[1] as f64)),
                fmt_e20(
                    sys.npbox[0] as f64 / (sys.beta * sys.box_[0].powi(3))
                        + sys.vtotal[0] / (3.0 * sys.box_[0].powi(3))
                ),
                fmt_e20(
                    sys.npbox[1] as f64 / (sys.beta * sys.box_[1].powi(3))
                        + sys.vtotal[1] / (3.0 * sys.box_[1].powi(3))
                )
            )
            .unwrap();
        } else {
            writeln!(
                results,
                "{}{}{}{}",
                fmt_e20(icycle as f64),
                fmt_e20(sys.npbox[0] as f64 / sys.box_[0].powi(3)),
                fmt_e20(sys.etotal[0] / 0.5f64.max(sys.npbox[0] as f64)),
                fmt_e20(
                    sys.npbox[0] as f64 / (sys.beta * sys.box_[0].powi(3))
                        + sys.vtotal[0] / (3.0 * sys.box_[0].powi(3))
                )
            )
            .unwrap();
        }

        if icycle > input.ninit {
            if input.ensemble == Ensemble::Nvt {
                radial.sample(&sys);
            }
            sampler.sample_mu(&mut sys, input.ensemble.id());
        }

        // Trajectory frame every Ncycle/100 cycles.
        if icycle % (input.ncycle / 100) == 0 {
            writeln!(traject, "{}", sys.npart).unwrap();
            writeln!(traject).unwrap();

            for j in 0..sys.npart {
                let dummy = if sys.ibox[j] == 1 {
                    4.0 * (sys.box_[0] + 2.0)
                } else {
                    0.0
                };
                writeln!(
                    traject,
                    "Ar  {:>15.5}{:>15.5}{:>15.5}",
                    4.0 * sys.rx[j] + dummy,
                    4.0 * sys.ry[j],
                    4.0 * sys.rz[j]
                )
                .unwrap();
            }
        }
    }

    traject.flush().unwrap();
    results.flush().unwrap();
    drop(traject);
    drop(results);

    if input.ensemble == Ensemble::Nvt {
        let radial_file = File::create("Radial").unwrap();
        radial.write(&sys, &mut BufWriter::new(radial_file));
    }

    let mut rho_file = (input.ensemble == Ensemble::Gibbs || input.ensemble == Ensemble::Npt)
        .then(|| BufWriter::new(File::create("Rho").unwrap()));
    sampler.write(
        &sys,
        input.ensemble.id(),
        &mut std::io::stdout(),
        rho_file
            .as_mut()
            .map(|f| f as &mut dyn Write),
    );
    if let Some(mut f) = rho_file {
        f.flush().unwrap();
    }

    println!("Frac. Acc. Displ.    : {}", avd[0] / 0.5f64.max(avd[1]));
    println!("Frac. Acc. Swap      : {}", avs[0] / 0.5f64.max(avs[1]));
    println!("Frac. Acc. Volume    : {}", avv[0] / 0.5f64.max(avv[1]));

    // Write final coordinates: one LAMMPS data file per box.
    for b in 0..sys.nbox {
        let positions: Vec<[f64; 3]> = (0..sys.npart)
            .filter(|&i| sys.ibox[i] == b)
            .map(|i| [sys.rx[i], sys.ry[i], sys.rz[i]])
            .collect();
        let path = coords::coord_file("Coordnew", b, sys.nbox);
        coords::write_box(&path, sys.box_[b], &positions)
            .unwrap_or_else(|e| panic!("{e}"));
    }

    // Check energy calculation.
    for i in 0..sys.nbox {
        let (v, e) = sys.etot(i);

        println!();
        println!("Box                  : {}", i + 1);
        println!("Particles            : {}", sys.npbox[i]);
        println!("Box                  : {}", sys.box_[i]);
        println!("Volume               : {}", sys.box_[i].powi(3));
        println!("Rho                  : {}", sys.npbox[i] as f64 / sys.box_[i].powi(3));
        println!("Energy               : {e}");
        println!("Energy Sim.          : {}", sys.etotal[i]);
        println!("Diff                 : {}", (sys.etotal[i] - e).abs());
        println!("Virial               : {v}");
        println!("Virial Sim.          : {}", sys.vtotal[i]);
        println!("Diff                 : {}", (sys.vtotal[i] - v).abs());
        println!();
    }

    let mut dd = [0usize; 2];
    for i in 0..sys.npart {
        dd[sys.ibox[i]] += 1;
    }

    if dd[0] != sys.npbox[0] || dd[1] != sys.npbox[1] {
        println!("Error !!!");
        println!("{} {}", dd[0], sys.npbox[0]);
        println!("{} {}", dd[1], sys.npbox[1]);
        panic!("Error !!!");
    }
}
