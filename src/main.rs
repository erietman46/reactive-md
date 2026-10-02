//! Port of `FORTRAN/Source/mc.f` (Program Mc): Monte Carlo in the NpT, NVT,
//! muVT, and Gibbs ensembles.
//!
//! Input is read from the file `Input` in the working directory (same layout
//! as the FORTRAN program); output files `Traject.xyz`, `Results`,
//! `Coordnew`, `Rho` and `Radial` are written to the working directory.

use mc::fortran_io::fmt_e20;
use mc::sample::Sampler;
use mc::sample_radial::RadialSampler;
use mc::system::{System, MAXPART};
use std::fs::File;
use std::io::{BufWriter, Write};

/// Contents of the `Input` file.
#[derive(Debug)]
struct InputParams {
    ncycle: i64,
    ninit: i64,
    npart: i64,
    linit: bool,
    temp: f64,
    iensemble: i64,
    pdisp: f64,
    pswap: f64,
    pvol: f64,
    deltax: f64,
    deltav: f64,
    press: f64,
    box1: f64,
    box2: f64,
}

/// Parse the `Input` file. Mirrors the sequential `Read(21,*)` statements
/// of mc.f: each data line is preceded by a header line.
fn parse_input(text: &str) -> InputParams {
    let mut lines = text.lines();

    fn data_line<'a>(lines: &mut impl Iterator<Item = &'a str>) -> Vec<&'a str> {
        // The header line is consumed by the preceding bare Read(21,*).
        lines.next();
        let line = lines.next().unwrap_or_else(|| panic!("Error Reading Input !!!"));
        line.split_whitespace().collect()
    }

    let v = data_line(&mut lines);
    if v.len() < 6 {
        panic!("Error Reading Input !!!");
    }
    let ncycle = v[0].parse().unwrap_or_else(|_| panic!("Error Reading Ncycle !!!"));
    let ninit = v[1].parse().unwrap_or_else(|_| panic!("Error Reading Ninit !!!"));
    let npart = v[2].parse().unwrap_or_else(|_| panic!("Error Reading Npart !!!"));
    let linit = parse_bool(v[3]);
    let temp = v[4].parse().unwrap_or_else(|_| panic!("Error Reading Temp !!!"));
    let iensemble = v[5]
        .parse()
        .unwrap_or_else(|_| panic!("Error Reading Iensemble !!!"));

    let v = data_line(&mut lines);
    if v.len() < 3 {
        panic!("Error Reading Input !!!");
    }
    let pdisp = v[0].parse().unwrap_or_else(|_| panic!("Error Reading Pdisp !!!"));
    let pswap = v[1].parse().unwrap_or_else(|_| panic!("Error Reading Pswap !!!"));
    let pvol = v[2].parse().unwrap_or_else(|_| panic!("Error Reading Pvol !!!"));

    let v = data_line(&mut lines);
    if v.len() < 3 {
        panic!("Error Reading Input !!!");
    }
    let deltax = v[0].parse().unwrap_or_else(|_| panic!("Error Reading Deltax !!!"));
    let deltav = v[1].parse().unwrap_or_else(|_| panic!("Error Reading Deltav !!!"));
    let press = v[2].parse().unwrap_or_else(|_| panic!("Error Reading Press !!!"));

    let v = data_line(&mut lines);
    if v.len() < 2 {
        panic!("Error Reading Input !!!");
    }
    let box1 = v[0].parse().unwrap_or_else(|_| panic!("Error Reading Box !!!"));
    let box2 = v[1].parse().unwrap_or_else(|_| panic!("Error Reading Box !!!"));

    InputParams {
        ncycle,
        ninit,
        npart,
        linit,
        temp,
        iensemble,
        pdisp,
        pswap,
        pvol,
        deltax,
        deltav,
        press,
        box1,
        box2,
    }
}

/// FORTRAN logical input: `.true.` / `.false.` (also accept t/f, true/false).
fn parse_bool(s: &str) -> bool {
    let t = s.trim().trim_matches('.');
    matches!(t.to_ascii_lowercase().as_str(), "t" | "true")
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
    let text = std::fs::read_to_string("Input")
        .unwrap_or_else(|_| panic!("Error Opening Input !!!"));
    run(parse_input(&text));
}

/// The Program Mc driver: everything after the input file is read.
fn run(input: InputParams) {
    let mut pdisp = input.pdisp;
    let mut pswap = input.pswap;
    let mut pvol = input.pvol;
    let mut press = input.press;

    if input.temp <= 0.0 {
        panic!("Error Temperature !!!");
    }
    if pdisp <= 0.0 {
        pdisp = 0.0;
    }
    if pvol <= 0.0 {
        pvol = 0.0;
    }
    if pswap <= 0.0 {
        pswap = 0.0;
    }
    if input.deltax < 0.0 {
        panic!("Error Deltax !!");
    }
    if input.deltav < 0.0 {
        panic!("Error Deltav !!");
    }
    if input.ncycle < 100 {
        panic!("Minimal 100 Cycles !!!");
    }

    let nbox: usize;

    // Iensemble = 1: Nvt, 2: Npt, 3: Muvt, 4: Gibbs.
    match input.iensemble {
        1 => {
            pswap = 0.0;
            pvol = 0.0;
            nbox = 1;
            println!();
            println!("Nvt Ensemble");
            println!();
        }
        2 => {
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
        3 => {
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
        4 => {
            nbox = 2;
            println!();
            println!("Gibbs Ensemble");
            println!();
        }
        _ => panic!("Error Ensemble !!!"),
    }

    let dummy = pdisp + pswap + pvol;
    pdisp /= dummy;
    pswap /= dummy;
    pvol /= dummy;

    println!("Ncycle               : {}", input.ncycle);
    println!("Ninit                : {}", input.ninit);
    println!("Linit                : {}", input.linit);
    println!("Temp                 : {}", input.temp);
    println!("Iens                 : {}", input.iensemble);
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
    sys.npart = input.npart as usize;

    if input.linit {
        println!();
        println!("Generate Initial Coordinates");
        println!();

        if input.npart < 0 || input.npart as usize > MAXPART {
            panic!("Error Npart !!!");
        }
        if input.box1.min(input.box2) < 5.0 {
            panic!("Boxes Too Small !!!");
        }

        sys.init();
    } else {
        println!();
        println!("Read Coordinates From Disk");
        println!();

        let text = std::fs::read_to_string("Coordold")
            .unwrap_or_else(|_| panic!("Error Opening Coordold !!!"));
        let mut lines = text.lines();
        let boxes: Vec<f64> = lines
            .next()
            .unwrap_or_else(|| panic!("Error Reading Coordold !!!"))
            .split_whitespace()
            .map(|t| t.parse().unwrap())
            .collect();
        sys.box_ = [boxes[0], boxes[1]];
        let npart: usize = lines
            .next()
            .unwrap_or_else(|| panic!("Error Reading Coordold !!!"))
            .trim()
            .parse()
            .unwrap();

        if npart > MAXPART {
            panic!("Error Npart !!!");
        }
        if sys.box_[0].min(sys.box_[1]) < 5.0 {
            panic!("Boxes Too Small !!!");
        }

        sys.npart = npart;
        sys.npbox = [0, 0];
        for i in 0..npart {
            let v: Vec<f64> = lines
                .next()
                .unwrap_or_else(|| panic!("Error Reading Coordold !!!"))
                .split_whitespace()
                .map(|t| t.parse().unwrap())
                .collect();
            sys.rx[i] = v[0];
            sys.ry[i] = v[1];
            sys.rz[i] = v[2];
            let ibox = v[3] as usize;
            if ibox == 2 && input.iensemble != 4 {
                panic!("Particle In Wrong Box !!!");
            }
            sys.ibox[i] = ibox - 1;
            sys.npbox[sys.ibox[i]] += 1;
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
    if input.iensemble == 1 {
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

            if rm < pvol && (input.iensemble == 2 || input.iensemble == 4) {
                // Volume change.
                if input.iensemble == 2 {
                    sys.volume_npt(&mut avv, input.deltav, press);
                } else {
                    sys.volume_gibbs(&mut avv, input.deltav);
                }
            } else if rm < pswap && (input.iensemble == 3 || input.iensemble == 4) {
                // Particle swap.
                if input.iensemble == 4 {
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
                sampler.sample(&sys, input.iensemble as usize);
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
            if input.iensemble == 1 {
                radial.sample(&sys);
            }
            sampler.sample_mu(&mut sys, input.iensemble as usize);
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

    if input.iensemble == 1 {
        let radial_file = File::create("Radial").unwrap();
        radial.write(&sys, &mut BufWriter::new(radial_file));
    }

    let mut rho_file = if input.iensemble == 4 || input.iensemble == 2 {
        Some(BufWriter::new(File::create("Rho").unwrap()))
    } else {
        None
    };
    sampler.write(
        &sys,
        input.iensemble as usize,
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

    // Write final coordinates.
    let coordnew = File::create("Coordnew").unwrap();
    let mut coordnew = BufWriter::new(coordnew);
    writeln!(coordnew, "{} {}", sys.box_[0], sys.box_[1]).unwrap();
    writeln!(coordnew, "{}", sys.npart).unwrap();
    for i in 0..sys.npart {
        writeln!(
            coordnew,
            "{}{}{}{:>5}",
            fmt_e20(sys.rx[i]),
            fmt_e20(sys.ry[i]),
            fmt_e20(sys.rz[i]),
            sys.ibox[i] + 1
        )
        .unwrap();
    }
    coordnew.flush().unwrap();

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

#[cfg(test)]
mod tests {
    use super::*;

    const INPUT: &str = "Ncycle   Ninit   Npart   Linit   Temp   Iensemble\n\
                        1000     100     256    .true.   0.7    1\n\
                        Pdisp    Pswap   Pvol\n\
                        1        1       0.03\n\
                        Deltax   Deltav  Press/Fuga\n\
                        0.5      40       0\n\
                        Box(1)   Box(2)\n\
                        8        8\n";

    #[test]
    fn parse_input_reads_the_example_file() {
        let p = parse_input(INPUT);
        assert_eq!(p.ncycle, 1000);
        assert_eq!(p.ninit, 100);
        assert_eq!(p.npart, 256);
        assert!(p.linit);
        assert_eq!(p.temp, 0.7);
        assert_eq!(p.iensemble, 1);
        assert_eq!(p.pdisp, 1.0);
        assert_eq!(p.pswap, 1.0);
        assert_eq!(p.pvol, 0.03);
        assert_eq!(p.deltax, 0.5);
        assert_eq!(p.deltav, 40.0);
        assert_eq!(p.press, 0.0);
        assert_eq!(p.box1, 8.0);
        assert_eq!(p.box2, 8.0);
    }

    #[test]
    fn parse_bool_accepts_fortran_logicals() {
        assert!(parse_bool(".true."));
        assert!(parse_bool("T"));
        assert!(parse_bool(".t"));
        assert!(parse_bool("true"));
        assert!(!parse_bool(".false."));
        assert!(!parse_bool("F"));
        assert!(!parse_bool(".f."));
        assert!(!parse_bool("false"));
    }

    #[test]
    fn parse_input_reads_false_flag() {
        let text = INPUT.replace(".true.", ".false.");
        let p = parse_input(&text);
        assert!(!p.linit);
    }
}
