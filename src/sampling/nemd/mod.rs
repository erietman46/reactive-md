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
//! - **Thermal conductivity, eHEX** (`ehex.rs`; Wirnsberger et al.,
//!   J. Chem. Phys. 143, 124104, 2015): every time step the velocities
//!   of slab 0 are scaled about their centre of mass to add `HeatRate *
//!   dt`, those of slab `N/2` to remove it, with the position correction
//!   that removes the energy drift of plain HEX. `eHEX` is the paper's
//!   version: half the heat before the integration, half after (Eq. 19),
//!   the slab temperature of its Eq. 7. `eHEX/a` is LAMMPS `fix ehex`:
//!   all the heat after the integration, the slab temperature `2 K /
//!   (3 n)`. The imposed heat flux `J = HeatRate / (2 A)` builds a T(z)
//!   profile; `kappa = J / |dT/dz|`.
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
        /// `true`: eHEX as in the paper (half the heat before the
        /// integration, half after; the slab temperature of Eq. 7).
        /// `false`: eHEX/a as LAMMPS `fix ehex` (all the heat after;
        /// the slab temperature `2 K / (3 n)`).
        symmetric: bool,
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
    /// Per slab, summed over the measured time steps: the particles and
    /// the numerator and denominator of the method's profile -
    /// Müller-Plathe the x momentum (amu Angstrom / fs) over the mass
    /// (amu), the barycentric vx; eHEX twice the kinetic energy (K) over
    /// its degrees of freedom, the temperature.
    count: Vec<f64>,
    numerator: Vec<f64>,
    denominator: Vec<f64>,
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
            numerator: vec![0.0; nslab],
            denominator: vec![0.0; nslab],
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

    /// The first half of the heat of a step of `eHEX` (the paper's Eq.
    /// 19a), before the integration of the time step `dt` fs: the slabs
    /// of the positions at the step's start, no position correction.
    /// `eHEX/a` (LAMMPS `fix ehex`) and Müller-Plathe act after the
    /// integration only.
    ///
    /// # Panics
    ///
    /// As `ehex::exchange`.
    pub fn start_step(&self, sys: &mut System, dt: f64) {
        if let NemdDrive::Ehex {
            heat_rate,
            symmetric: true,
        } = self.drive
        {
            let slabs = self.slabs(sys);
            let heat = 0.5 * heat_rate * dt;
            ehex::exchange(sys, &slabs, 0, heat, None, dt);
            ehex::exchange(sys, &slabs, self.nslab / 2, -heat, None, dt);
        }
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
            NemdDrive::Ehex {
                heat_rate,
                symmetric,
            } => {
                // eHEX adds the second half here (Eq. 19f), eHEX/a all of
                // it; both correct the positions with the full rate (Eqs.
                // 19g, 20).
                let heat = if symmetric { 0.5 } else { 1.0 } * heat_rate * dt;
                ehex::exchange(sys, &slabs, 0, heat, Some(heat_rate), dt);
                ehex::exchange(sys, &slabs, sink, -heat, Some(-heat_rate), dt);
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
        self.sample(sys, &slabs);
    }

    /// Add the slabs of this step to the sums of the method's profile.
    /// Müller-Plathe: the x momentum and the mass (vx, the viscosity).
    /// `eHEX`: the paper's Eq. 7, twice the kinetic energy relative to
    /// the slab's centre of mass at this step and its `3 n - 3` degrees of
    /// freedom. `eHEX/a`: twice all of it and `3 n`, as LAMMPS `ke/atom /
    /// (1.5 kB)` averaged by `fix ave/chunk`.
    fn sample(&mut self, sys: &System, slabs: &[usize]) {
        // Per slab this step: particles, kinetic energy (K), mass and
        // momentum.
        let mut now = vec![[0.0; 6]; self.nslab];
        for (p, &s) in sys.particles.iter().zip(slabs) {
            let (m, v) = (p.mass(), p.velocity());
            let slab = &mut now[s];
            slab[0] += 1.0;
            slab[1] += units::kinetic_kelvin(m, v);
            slab[2] += m;
            for k in 0..3 {
                slab[3 + k] += m * v[k];
            }
        }
        for (s, &[n, kinetic, mass, px, py, pz]) in now.iter().enumerate() {
            if n < 1.0 {
                continue;
            }
            let (numerator, denominator) = match self.drive {
                NemdDrive::MullerPlathe { .. } => (px, mass),
                NemdDrive::Ehex {
                    symmetric: true, ..
                } => {
                    let vcm = [px / mass, py / mass, pz / mass];
                    let relative = kinetic - units::kinetic_kelvin(mass, vcm);
                    (2.0 * relative, 3.0 * n - 3.0)
                }
                NemdDrive::Ehex {
                    symmetric: false, ..
                } => (2.0 * kinetic, 3.0 * n),
            };
            self.count[s] += n;
            self.numerator[s] += numerator;
            self.denominator[s] += denominator;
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
    /// the summed number of particles and the method's profile, summed
    /// over the steps. Müller-Plathe: the mass-weighted (barycentric) vx.
    /// eHEX: the kinetic temperature `2 sum K / sum dof` - `eHEX` the
    /// paper's Eq. 7 (the kinetic energy relative to the slab's centre of
    /// mass over `3 n - 3`, exact also with the total momentum fixed),
    /// `eHEX/a` all of it over `3 n`, the slab's centre-of-mass motion
    /// kept, as LAMMPS `ke/atom` averaged by `fix ave/chunk` (a factor
    /// `1 - 1/N` below the box temperature, the total momentum being
    /// fixed).
    fn profile(&self, lz: f64) -> Vec<[f64; 3]> {
        (0..self.nslab)
            .map(|s| {
                let z = (s as f64 + 0.5) * lz / self.nslab as f64;
                [z, self.count[s], self.numerator[s] / self.denominator[s]]
            })
            .collect()
    }

    /// The slopes of the profile through the first half (slabs `1..N/2`)
    /// and the second half (slabs `N/2 + 1..N`) of the box.
    fn slopes(&self, profile: &[[f64; 3]]) -> (f64, f64) {
        let sink = self.nslab / 2;
        let half = |range: std::ops::Range<usize>| {
            let points: Vec<(f64, f64)> = range.map(|s| (profile[s][0], profile[s][2])).collect();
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
                let (rise, fall) = self.slopes(&profile);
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
            NemdDrive::Ehex { heat_rate, .. } => {
                // Hot source, cold sink: the first half falls, the second
                // rises.
                let (fall, rise) = self.slopes(&profile);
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
    /// slab: the method's profile, `velocity_x_A_per_fs` for
    /// Müller-Plathe, `temperature_K` for eHEX) and `nemd` (one row: the
    /// flux, the gradients of the two halves and the transport
    /// coefficient).
    pub fn tables(&self, sys: &System) -> Vec<(&'static str, Table)> {
        let value = match self.drive {
            NemdDrive::MullerPlathe { .. } => "velocity_x_A_per_fs",
            NemdDrive::Ehex { .. } => "temperature_K",
        };
        let mut profile = Table::new(&["slab", "z_A", "particles", value], &["slab"]);
        let samples = self.samples.max(1) as f64;
        for (s, [z, count, value]) in self.profile(sys.box_.length()[2]).into_iter().enumerate() {
            profile.push_row(&[s as f64, z, count / samples, value]);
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
            NemdDrive::Ehex {
                heat_rate: 20.0,
                symmetric: true,
            },
            NemdDrive::Ehex {
                heat_rate: 20.0,
                symmetric: false,
            },
        ] {
            let mut ens = ensemble(&[argon()], &[&[256]], 23.4, 120.0, 5);
            jitter(&mut ens, &mut Mt::new(9), 0.5);
            ens.init_velocities();
            let sys = &mut ens.systems[0];
            sys.compute_forces();
            let mut nemd = Nemd::new(drive, 6);
            let h0 = sys.total_energy();
            for cycle in 1..=3000 {
                nemd.start_step(sys, 2.0);
                sys.nve_verlet_step(2.0);
                if cycle == 501 {
                    // The steady state is built: measure from here.
                    nemd = nemd.restarted();
                }
                nemd.step(sys, 2.0, cycle);
            }
            // Both exchange energy between two slabs, never with the
            // outside: the total stays within the integration error
            // (0.01 kT per particle), far below the 120000 K eHEX and
            // eHEX/a move each way here (20 K/fs: a gradient well above
            // the noise of 256 particles at about 450 K).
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
                    assert!(sink[2] > source[2], "vx {} -> {}", source[2], sink[2]);
                }
                NemdDrive::Ehex { .. } => {
                    assert!(source[2] > sink[2], "T {} -> {}", source[2], sink[2]);
                }
            }
        }
    }

    #[test]
    fn ehex_is_ehex_a_shifted_by_half_a_heat_supply() {
        // Two half rescales with no integration between them are one full
        // rescale, and the correction sits between them with the same
        // velocities and rate: after the first half of the next step, eHEX
        // holds the state eHEX/a ends its step with.
        use crate::system::testing::{argon, ensemble, jitter};
        use rand_mt::Mt;
        let run = |symmetric: bool| {
            let mut ens = ensemble(&[argon()], &[&[256]], 23.4, 120.0, 5);
            jitter(&mut ens, &mut Mt::new(9), 0.5);
            ens.init_velocities();
            let sys = &mut ens.systems[0];
            sys.compute_forces();
            let nemd = Nemd::new(
                NemdDrive::Ehex {
                    heat_rate: 2.0,
                    symmetric,
                },
                6,
            );
            // Both start with half a supply, 0.5 * 2 K/fs * 2 fs: eHEX's
            // first half of step 1, eHEX/a's end of the step before.
            let slabs = nemd.slabs(sys);
            ehex::exchange(sys, &slabs, 0, 2.0, None, 2.0);
            ehex::exchange(sys, &slabs, 3, -2.0, None, 2.0);
            let mut nemd = nemd;
            for cycle in 1..=100 {
                if cycle > 1 {
                    nemd.start_step(sys, 2.0);
                }
                sys.nve_verlet_step(2.0);
                nemd.step(sys, 2.0, cycle);
            }
            nemd.start_step(sys, 2.0);
            sys.particles
                .iter()
                .map(|p| (p.position(), p.velocity()))
                .collect::<Vec<_>>()
        };
        let (paper, lammps) = (run(true), run(false));
        for ((x, v), (y, w)) in paper.iter().zip(&lammps) {
            for k in 0..3 {
                assert!((x[k] - y[k]).abs() < 1e-9, "{x:?} vs {y:?}");
                assert!((v[k] - w[k]).abs() < 1e-12, "{v:?} vs {w:?}");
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
        let mut nemd = Nemd::new(
            NemdDrive::Ehex {
                heat_rate: 2.0,
                symmetric: true,
            },
            6,
        );
        for cycle in 1..=200 {
            nemd.start_step(sys, 2.0);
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
        let ehex = Nemd::new(
            NemdDrive::Ehex {
                heat_rate: 1.0,
                symmetric: false,
            },
            6,
        );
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
    fn ehex_takes_the_temperature_of_eq_7_and_ehex_a_all_the_motion() {
        // Every particle at the same velocity: the slabs only drift. The
        // paper's Eq. 7 (eHEX) removes each slab's centre-of-mass motion,
        // so no temperature; eHEX/a keeps it, 2 K / (3 n) = m v^2 / 3.
        use crate::system::testing::{argon, ensemble, jitter};
        use rand_mt::Mt;
        let mut ens = ensemble(&[argon()], &[&[64]], 20.0, 120.0, 5);
        jitter(&mut ens, &mut Mt::new(9), 20.0);
        let sys = &mut ens.systems[0];
        let v = [0.003, -0.001, 0.002];
        for i in 0..sys.npart() {
            sys.particles.get_mut(i).set_velocity(v);
        }
        let drift = 2.0 * units::kinetic_kelvin(sys.particles.get(0).mass(), v) / 3.0;
        for (symmetric, expected) in [(true, 0.0), (false, drift)] {
            let mut nemd = Nemd::new(
                NemdDrive::Ehex {
                    heat_rate: 1.0,
                    symmetric,
                },
                6,
            );
            let slabs = nemd.slabs(sys);
            nemd.sample(sys, &slabs);
            for (s, slab) in nemd.profile(20.0).iter().enumerate() {
                if nemd.count[s] >= 2.0 {
                    assert!(
                        (slab[2] - expected).abs() < 1e-9 * drift,
                        "{symmetric}: {slab:?}"
                    );
                }
            }
        }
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
