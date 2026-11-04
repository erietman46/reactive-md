//! Non-equilibrium molecular dynamics (reverse NEMD) in an NVE run: the
//! box is cut into `NumberOfSlabs` slabs along z; slab 0 is the source
//! and slab `N/2` the sink, so the two halves of the box carry the same
//! flux in opposite directions.
//!
//! - **Shear viscosity, Müller-Plathe** (`muller_plathe.rs`; LAMMPS
//!   `fix viscosity`): every `ExchangeFrequency` time steps the particle
//!   of slab 0 with the largest positive vx and the particle of slab
//!   `N/2` with the most negative vx exchange their x momentum as an
//!   elastic collision (exact for unequal masses). The imposed momentum
//!   flux `J = P / (2 A t)` builds a vx(z) profile; `eta = J / |dvx/dz|`.
//! - **Thermal conductivity, eHEX** (`ehex.rs`; LAMMPS `fix ehex`,
//!   Wirnsberger et al., J. Chem. Phys. 143, 124104, 2015): every time
//!   step the velocities of slab 0 are scaled about their centre of
//!   mass to add `HeatRate * dt`, those of slab `N/2` to remove it, with
//!   the position correction that removes the energy drift of plain HEX.
//!   The imposed heat flux `J = HeatRate / (2 A)` builds a T(z) profile;
//!   `kappa = J / |dT/dz|`.
//!
//! Both conserve the total energy and momentum: the mean temperature is
//! the one the run brings into the production (`EquilibrationThermostat`
//! sets it in the equilibration with the SVR thermostat). The method acts in every cycle: the
//! equilibration builds the steady state, the production measures it;
//! each stage samples its own profile and flux. The gradient is
//! a least-squares line through each half of the box without the source
//! and sink slabs, the mean of the two magnitudes.

mod ehex;
mod muller_plathe;

use crate::io::table::Table;
use crate::system::System;
use crate::units;

/// The NEMD method of a run with its setting.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NemdDrive {
    /// Müller-Plathe momentum exchange.
    MullerPlathe {
        /// The time steps between two exchanges.
        exchange_frequency: usize,
    },
    /// eHEX heat exchange.
    Ehex {
        /// The heat added to slab 0 and removed from slab `N/2` in
        /// Kelvin / fs.
        heat_rate: f64,
    },
}

/// The NEMD of a run: the method, its setting and what it measured.
#[derive(Debug, Clone)]
pub struct Nemd {
    drive: NemdDrive,
    nslab: usize,
    /// The x momentum moved into slab `N/2` during the measurement in
    /// amu Angstrom / fs, and the measured time in fs.
    exchanged: f64,
    time: f64,
    /// The measured time steps.
    samples: usize,
    /// Per slab, summed over the measured time steps: the particles, the
    /// kinetic energy in Kelvin, the mass in amu and the x momentum in
    /// amu Angstrom / fs.
    count: Vec<f64>,
    kinetic: Vec<f64>,
    mass: Vec<f64>,
    momentum_x: Vec<f64>,
}

/// Check that a box of edges `length` suits NEMD: longer along z (the
/// gradient direction) than along x and y. A cubic box puts the source
/// and the sink as close as its periodic images in x and y, so the
/// finite-size error of the profile is at its largest.
///
/// # Panics
///
/// When z is not the longest edge (a cubic box included).
pub fn check_box(length: [f64; 3]) {
    let [x, y, z] = length;
    assert!(
        z > x && z > y,
        "Error Nemd !!! The box must be longer along z (the gradient) than along x and y, not {x} x {y} x {z} A: a cubic box is not allowed (LAMMPS uses Lz = 2 Lx = 2 Ly)"
    );
}

/// The slab of `z` in a box of height `lz` cut into `nslab` slabs.
fn slab_of(z: f64, lz: f64, nslab: usize) -> usize {
    ((z / lz * nslab as f64) as usize).min(nslab - 1)
}

/// The slope of the least-squares line through the points `(x, y)`.
fn slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let (mx, my) = points
        .iter()
        .fold((0.0, 0.0), |(a, b), &(x, y)| (a + x / n, b + y / n));
    let (sxy, sxx) = points.iter().fold((0.0, 0.0), |(a, b), &(x, y)| {
        (a + (x - mx) * (y - my), b + (x - mx) * (x - mx))
    });
    sxy / sxx
}

impl Nemd {
    /// A NEMD driven by `drive` over `nslab` slabs.
    pub fn new(drive: NemdDrive, nslab: usize) -> Nemd {
        Nemd {
            drive,
            nslab,
            exchanged: 0.0,
            time: 0.0,
            samples: 0,
            count: vec![0.0; nslab],
            kinetic: vec![0.0; nslab],
            mass: vec![0.0; nslab],
            momentum_x: vec![0.0; nslab],
        }
    }

    /// The slab of every particle of `sys`.
    fn slabs(&self, sys: &System) -> Vec<usize> {
        let lz = sys.box_.length()[2];
        sys.particles
            .iter()
            .map(|p| slab_of(p.position()[2], lz, self.nslab))
            .collect()
    }

    /// Apply the method after the time step `dt` fs of cycle `cycle`
    /// (1-based), and sample the profile.
    ///
    /// # Panics
    ///
    /// eHEX: when the heat to remove exceeds the kinetic energy of the
    /// sink slab (see `ehex::exchange`).
    pub fn step(&mut self, sys: &mut System, dt: f64, cycle: usize) {
        let slabs = self.slabs(sys);
        let sink = self.nslab / 2;
        match self.drive {
            NemdDrive::MullerPlathe { exchange_frequency } => {
                if cycle.is_multiple_of(exchange_frequency) {
                    self.exchanged += muller_plathe::exchange(sys, &slabs, 0, sink);
                }
            }
            NemdDrive::Ehex { heat_rate } => {
                ehex::exchange(sys, &slabs, 0, heat_rate, dt);
                ehex::exchange(sys, &slabs, sink, -heat_rate, dt);
            }
        }
        self.time += dt;
        self.samples += 1;
        // The correction of eHEX moves particles by O(dt^3): the
        // profile takes the slabs of the step's end. Muller-Plathe swaps
        // velocities only.
        let slabs = match self.drive {
            NemdDrive::MullerPlathe { .. } => slabs,
            NemdDrive::Ehex { .. } => self.slabs(sys),
        };
        for (p, s) in sys.particles.iter().zip(slabs) {
            self.count[s] += 1.0;
            self.kinetic[s] += units::kinetic_kelvin(p.mass(), p.velocity());
            self.mass[s] += p.mass();
            self.momentum_x[s] += p.mass() * p.velocity()[0];
        }
    }

    /// The same method and settings with nothing sampled: the start of
    /// the next stage.
    #[must_use]
    pub fn restarted(&self) -> Nemd {
        Nemd::new(self.drive, self.nslab)
    }

    /// Whether a time step of the stage was measured.
    pub fn measured(&self) -> bool {
        self.samples > 0
    }

    /// Check the start of the method on `sys`: eHEX exchanges heat with
    /// the source and the sink slab, which must hold at least
    /// [`ehex::MIN_SLAB_PARTICLES`] each (an exchange checks again as
    /// the particles move).
    ///
    /// # Panics
    ///
    /// When the source or the sink slab holds too few particles.
    pub fn check_slabs(&self, sys: &System) {
        if matches!(self.drive, NemdDrive::Ehex { .. }) {
            let slabs = self.slabs(sys);
            for slab in [0, self.nslab / 2] {
                ehex::check_slab(slab, slabs.iter().filter(|&&s| s == slab).count());
            }
        }
    }

    /// Bring the running energy of `sys` to its positions at an observed
    /// cycle: the eHEX correction moved them after the step's force pass
    /// (the next step keeps those forces, as LAMMPS `fix ehex`), so the
    /// running energy, virial and coordination are recounted, the forces
    /// left alone. Müller-Plathe moves no position.
    pub fn observe(&self, sys: &mut System) {
        if matches!(self.drive, NemdDrive::Ehex { .. }) {
            sys.recount_energy();
        }
    }

    /// Close the run: the eHEX position correction follows the force
    /// pass of every step, so one more pass (on lists fresh for the
    /// corrected positions) makes the forces and the running energy of
    /// the final state match its positions.
    pub fn finish(&self, sys: &mut System) {
        if matches!(self.drive, NemdDrive::Ehex { .. }) {
            sys.ensure_neighbor_list(sys.list_delta());
            sys.compute_forces();
        }
    }

    /// The profile of the measured time steps per slab: the centre z,
    /// the mean number of particles, the kinetic temperature
    /// `2 K / (3 n)` and the mass-weighted (barycentric) vx. The
    /// temperature keeps the slab's centre-of-mass motion and all `3 n`
    /// degrees of freedom, as LAMMPS `fix ave/chunk temp` (`adof = 3`,
    /// `cdof = 0`); the vx of the Müller-Plathe flow adds `m vx^2 / 3`
    /// per particle.
    fn profile(&self, lz: f64) -> Vec<[f64; 4]> {
        (0..self.nslab)
            .map(|s| {
                let z = (s as f64 + 0.5) * lz / self.nslab as f64;
                let temperature = 2.0 * self.kinetic[s] / (3.0 * self.count[s]);
                let vx = self.momentum_x[s] / self.mass[s];
                [z, self.count[s], temperature, vx]
            })
            .collect()
    }

    /// The slopes of the profile column `k` (2: temperature, 3: vx)
    /// through the first half (slabs `1..N/2`) and the second half
    /// (slabs `N/2 + 1..N`) of the box.
    fn slopes(&self, profile: &[[f64; 4]], k: usize) -> (f64, f64) {
        let sink = self.nslab / 2;
        let half = |range: std::ops::Range<usize>| {
            let points: Vec<(f64, f64)> = range.map(|s| (profile[s][0], profile[s][k])).collect();
            slope(&points)
        };
        (half(1..sink), half(sink + 1..self.nslab))
    }

    /// The flux and the gradients of the two halves in the internal
    /// units (amu, Angstrom, fs, Kelvin) and the transport coefficient
    /// in mPa s or W/(m K), with their column names.
    fn result(&self, sys: &System) -> (Vec<&'static str>, Vec<f64>) {
        let [lx, ly, lz] = sys.box_.length();
        let area = lx * ly;
        let profile = self.profile(lz);
        match self.drive {
            NemdDrive::MullerPlathe { .. } => {
                // The exchange drives vx up in the sink half way and down
                // in the source: the first half rises, the second falls.
                let (rise, fall) = self.slopes(&profile, 3);
                let gradient = 0.5 * (rise - fall);
                let flux = self.exchanged / (2.0 * area * self.time);
                // amu / (Angstrom fs) in Pa s, reported in mPa s.
                let eta = flux / gradient * units::AMU / (units::ANGSTROM * units::FS) * 1.0e3;
                (
                    vec![
                        "momentum_flux_amu_per_A_fs2",
                        "gradient_first_half_per_fs",
                        "gradient_second_half_per_fs",
                        "viscosity_mPa_s",
                    ],
                    vec![flux, rise, fall, eta],
                )
            }
            NemdDrive::Ehex { heat_rate } => {
                // Hot source, cold sink: the first half falls, the second
                // rises.
                let (fall, rise) = self.slopes(&profile, 2);
                let gradient = 0.5 * (rise - fall);
                let flux = heat_rate / (2.0 * area);
                // Kelvin / (fs Angstrom^2) over Kelvin / Angstrom is
                // kB / (fs Angstrom) in W / (m K).
                let kappa = flux / gradient * units::KB / (units::FS * units::ANGSTROM);
                (
                    vec![
                        "heat_flux_K_per_A2_fs",
                        "gradient_first_half_K_per_A",
                        "gradient_second_half_K_per_A",
                        "thermal_conductivity_W_per_m_K",
                    ],
                    vec![flux, fall, rise, kappa],
                )
            }
        }
    }

    /// The tables at the end of the run: `nemd_profile` (one row per
    /// slab) and `nemd` (one row: the flux, the gradients of the two
    /// halves and the transport coefficient).
    pub fn tables(&self, sys: &System) -> Vec<(&'static str, Table)> {
        let mut profile = Table::new(
            &[
                "slab",
                "z_A",
                "particles",
                "temperature_K",
                "velocity_x_A_per_fs",
            ],
            &["slab"],
        );
        let samples = self.samples.max(1) as f64;
        for (s, [z, count, temperature, vx]) in
            self.profile(sys.box_.length()[2]).into_iter().enumerate()
        {
            profile.push_row(&[s as f64, z, count / samples, temperature, vx]);
        }
        let (names, values) = self.result(sys);
        let mut result = Table::new(&names, &[]);
        result.push_row(&values);
        vec![("nemd_profile", profile), ("nemd", result)]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_methods_keep_the_total_energy_and_build_their_profile() {
        use crate::system::testing::{argon, ensemble, jitter};
        use rand_mt::Mt;
        for drive in [
            NemdDrive::MullerPlathe {
                exchange_frequency: 5,
            },
            NemdDrive::Ehex { heat_rate: 2.0 },
        ] {
            let mut ens = ensemble(&[argon()], &[&[256]], 23.4, 120.0, 5);
            jitter(&mut ens, &mut Mt::new(9), 0.5);
            ens.init_velocities();
            let sys = &mut ens.systems[0];
            sys.compute_forces();
            let mut nemd = Nemd::new(drive, 6);
            let h0 = sys.total_energy();
            for cycle in 1..=3000 {
                sys.nve_verlet_step(2.0);
                if cycle == 501 {
                    // The steady state is built: measure from here.
                    nemd = nemd.restarted();
                }
                nemd.step(sys, 2.0, cycle);
            }
            // Both exchange energy between two slabs, never with the
            // outside: the total stays within the integration error
            // (0.01 kT per particle), far below the 12000 K eHEX moves
            // each way here.
            let h1 = sys.total_energy();
            assert!(
                (h1 - h0).abs() < 1e-2 * sys.npart() as f64 * 120.0,
                "{drive:?}: {h0} -> {h1}"
            );
            assert_eq!(nemd.samples, 2500);
            let profile = nemd.profile(23.4);
            let (source, sink) = (profile[0], profile[3]);
            match drive {
                NemdDrive::MullerPlathe { .. } => {
                    assert!(nemd.exchanged > 0.0);
                    assert!(sink[3] > source[3], "vx {} -> {}", source[3], sink[3]);
                }
                NemdDrive::Ehex { .. } => {
                    assert!(source[2] > sink[2], "T {} -> {}", source[2], sink[2]);
                }
            }
        }
    }

    #[test]
    fn an_observed_ehex_state_has_the_energy_of_its_positions() {
        // The eHEX correction moves the positions after the step's force
        // pass: the running energy is that of the positions before it
        // until an observed cycle recounts it (the forces stay).
        use crate::system::testing::{argon, check_running_state, ensemble, jitter};
        use rand_mt::Mt;
        let mut ens = ensemble(&[argon()], &[&[256]], 23.4, 120.0, 5);
        jitter(&mut ens, &mut Mt::new(9), 0.5);
        ens.init_velocities();
        let sys = &mut ens.systems[0];
        sys.md_skin = Some(crate::neighbors::MD_SKIN);
        sys.compute_forces();
        let mut nemd = Nemd::new(NemdDrive::Ehex { heat_rate: 2.0 }, 6);
        for cycle in 1..=200 {
            sys.nve_verlet_step(2.0);
            nemd.step(sys, 2.0, cycle);
        }
        let forces: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.force()).collect();
        let stale = sys.etotal - sys.energy_full_scan().1;
        nemd.observe(sys);
        let left = sys.etotal - sys.energy_full_scan().1;
        assert!(left.abs() < 1e-3 * stale.abs(), "{stale} K -> {left} K");
        let after: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.force()).collect();
        assert_eq!(forces, after);
        check_running_state(&ens, 1e-9, "observed eHEX");
    }

    #[test]
    fn ehex_needs_particles_in_the_source_and_the_sink_at_the_start() {
        // Eight particles at z = 5 and 15 A of a 20 A box in six slabs:
        // slabs 1 and 4, the source (0) and the sink (3) empty.
        use crate::system::testing::{argon, ensemble};
        let ens = ensemble(&[argon()], &[&[8]], 20.0, 120.0, 5);
        Nemd::new(
            NemdDrive::MullerPlathe {
                exchange_frequency: 5,
            },
            6,
        )
        .check_slabs(&ens.systems[0]);
        let ehex = Nemd::new(NemdDrive::Ehex { heat_rate: 1.0 }, 6);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            ehex.check_slabs(&ens.systems[0]);
        }));
        let message = result.unwrap_err();
        let message = message.downcast_ref::<String>().unwrap();
        assert!(
            message.starts_with("Error eHEX !!! Slab 0 holds 0 particle(s)"),
            "{message}"
        );
    }

    #[test]
    fn only_a_box_elongated_along_z_is_accepted() {
        check_box([20.0, 20.0, 40.0]);
        check_box([20.0, 25.0, 25.5]);
        for length in [[20.0; 3], [20.0, 20.0, 10.0], [20.0, 30.0, 25.0]] {
            let result = std::panic::catch_unwind(|| check_box(length));
            let message = result.expect_err(&format!("{length:?}"));
            let message = message.downcast_ref::<String>().unwrap();
            assert!(
                message.starts_with("Error Nemd !!! The box must be longer along z"),
                "{message}"
            );
        }
    }

    #[test]
    fn the_slabs_cover_the_box() {
        assert_eq!(slab_of(0.0, 40.0, 20), 0);
        assert_eq!(slab_of(1.99, 40.0, 20), 0);
        assert_eq!(slab_of(2.0, 40.0, 20), 1);
        assert_eq!(slab_of(39.999, 40.0, 20), 19);
        // A position rounded onto the upper face stays in the last slab.
        assert_eq!(slab_of(40.0, 40.0, 20), 19);
    }

    #[test]
    fn the_fit_recovers_a_line() {
        let points: Vec<(f64, f64)> = (0..9)
            .map(|i| (f64::from(i), 3.0 - 0.25 * f64::from(i)))
            .collect();
        assert!((slope(&points) + 0.25).abs() < 1e-12);
    }
}
