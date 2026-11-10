//! Non-equilibrium molecular dynamics (reverse NEMD) in an NVE run: the
//! box is cut into `NumberOfSlabs` slabs along `GradientAxis` (z by
//! default, below); slab 0 is the source and slab `N/2` the sink, so the
//! two halves of the box carry the same flux in opposite directions.
//!
//! - **Shear viscosity, Müller-Plathe** (`muller_plathe.rs`; LAMMPS
//!   `fix viscosity`): every `ExchangeFrequency` time steps the particle
//!   of slab 0 with the largest positive vx and the particle of slab
//!   `N/2` with the most negative vx exchange their x momentum as an
//!   elastic collision (exact for unequal masses); x is
//!   `MomentumComponent` (default), any axis but the gradient's. The
//!   imposed momentum flux `J = P / (2 A t)` (`A` the cross-section
//!   across the gradient) builds a vx(z) profile; `eta = J / |dvx/dz|`.
//! - **Thermal conductivity, Müller-Plathe** (`muller_plathe.rs`; LAMMPS
//!   `fix thermal/conductivity`): every `ExchangeFrequency` time steps
//!   the hottest particle of slab `N/2` and the coldest of slab 0
//!   exchange their velocities, so slab 0 heats and slab `N/2` cools;
//!   `kappa = J / |dT/dz|` with the moved kinetic energy as the flux.
//!   Both swaps shift the shadow energy of velocity Verlet: logged per
//!   swap, given back with `ShadowEnergyCorrection`, or cancelled on
//!   average by `SwapPlacement` `Staggered`.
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
//! Every method keeps the total energy (the swaps up to the drift of the
//! shadow energy above) and the momentum: the mean temperature is
//! the one the run brings into the production (`EquilibrationThermostat`
//! sets it in the equilibration with the SVR thermostat). The method acts in every cycle: the
//! equilibration builds the steady state, the production measures it;
//! each stage samples its own profile (every `ProfileFrequency`-th
//! step) and flux (every step). The gradient is
//! a least-squares line through each half of the box without the source
//! and sink slabs, the mean of the two magnitudes.

mod ehex;
mod muller_plathe;

use crate::input::SwapPlacement;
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
        /// The momentum component exchanged: 0, 1 or 2 (x, y, z).
        component: usize,
        /// Give the shadow-energy change of every swap back (the
        /// velocities relative to each slab's flow scaled by one factor):
        /// no energy drift. Off, the
        /// method of Müller-Plathe and LAMMPS `fix viscosity`.
        correct: bool,
        /// Where in the time step the swap acts.
        placement: SwapPlacement,
    },
    /// Müller-Plathe kinetic-energy exchange (the thermal conductivity,
    /// as LAMMPS `fix thermal/conductivity`): slab 0 turns hot, slab
    /// `N/2` cold, as with eHEX.
    MullerPlatheThermal {
        /// The time steps between two exchanges.
        exchange_frequency: usize,
        /// Give the shadow-energy change of every swap back, as for the
        /// momentum exchange.
        correct: bool,
        /// Where in the time step the swap acts.
        placement: SwapPlacement,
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
    /// The time steps between two samples of the profile.
    profile_frequency: usize,
    /// The gradient axis the slabs cut: 0, 1 or 2 (x, y, z).
    axis: usize,
    /// The momentum (Müller-Plathe's component) moved into slab `N/2`
    /// during the measurement in amu Angstrom / fs, or the kinetic energy
    /// moved into slab 0 in K (the thermal Müller-Plathe), and the
    /// measured time in fs.
    exchanged: f64,
    time: f64,
    /// Müller-Plathe: the summed change of the shadow energy of velocity
    /// Verlet by the swaps (`h^2/12` of the change of `Q`,
    /// [`muller_plathe::exchange`]) in K: the energy drift they predict.
    shadow: f64,
    /// The swaps of the stage so far (the staggered placement alternates
    /// by it), and whether this step's swap already acted in the middle of
    /// the drift ([`Nemd::swap_in_middle`]).
    swaps: usize,
    swapped_in_middle: bool,
    /// The time steps whose profile was sampled.
    samples: usize,
    /// Per slab, summed over the measured time steps: the particles and
    /// the numerator and denominator of the method's profile -
    /// Müller-Plathe the momentum of its component (amu Angstrom / fs)
    /// over the mass (amu), the barycentric velocity; eHEX twice the kinetic energy (K) over
    /// its degrees of freedom, the temperature.
    count: Vec<f64>,
    numerator: Vec<f64>,
    denominator: Vec<f64>,
}

/// The names of the axes 0, 1, 2.
const AXES: [&str; 3] = ["x", "y", "z"];

/// Check that a box of edges `length` suits NEMD with the gradient
/// along `axis` (0, 1, 2: x, y, z): longer along it than along the other
/// two. A cubic box puts the source and the sink as close as its
/// periodic images across the gradient, so the finite-size error of the
/// profile is at its largest.
///
/// # Panics
///
/// When the gradient edge is not the longest (a cubic box included).
pub fn check_box(length: [f64; 3], axis: usize) {
    let [x, y, z] = length;
    let name = AXES[axis];
    assert!(
        (0..3).all(|k| k == axis || length[axis] > length[k]),
        "Error Nemd !!! The box must be longer along {name} (the gradient, Nemd.GradientAxis) than along the other two edges, not {x} x {y} x {z} A: a cubic box is not allowed (LAMMPS uses a gradient edge twice the others)"
    );
}

/// The slab of the coordinate `z` along the gradient in a box `lz` long
/// along it, cut into `nslab` slabs.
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
    /// A NEMD driven by `drive` over `nslab` slabs along the axis `axis`
    /// (0, 1, 2: x, y, z), its profile sampled every `profile_frequency`
    /// time steps.
    pub fn new(drive: NemdDrive, nslab: usize, profile_frequency: usize, axis: usize) -> Nemd {
        Nemd {
            drive,
            nslab,
            profile_frequency,
            axis,
            exchanged: 0.0,
            time: 0.0,
            shadow: 0.0,
            swaps: 0,
            swapped_in_middle: false,
            samples: 0,
            count: vec![0.0; nslab],
            numerator: vec![0.0; nslab],
            denominator: vec![0.0; nslab],
        }
    }

    /// The slab of every particle of `sys`.
    fn slabs(&self, sys: &System) -> Vec<usize> {
        let l = sys.box_.length()[self.axis];
        sys.particles
            .iter()
            .map(|p| slab_of(p.position()[self.axis], l, self.nslab))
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
            ehex::start_step(sys, &slabs, self.nslab / 2, heat_rate, dt);
        }
    }

    /// Apply the method after the time step `dt` fs of cycle `cycle`
    /// (1-based), and sample the profile every `profile_frequency`-th
    /// cycle.
    ///
    /// # Panics
    ///
    /// eHEX: when the heat to remove exceeds the kinetic energy of the
    /// sink slab (see `ehex::exchange`).
    pub fn step(&mut self, sys: &mut System, dt: f64, cycle: usize) {
        let slabs = self.slabs(sys);
        let sink = self.nslab / 2;
        match self.drive {
            NemdDrive::MullerPlathe {
                exchange_frequency, ..
            }
            | NemdDrive::MullerPlatheThermal {
                exchange_frequency, ..
            } => {
                if cycle.is_multiple_of(exchange_frequency) {
                    if self.swapped_in_middle {
                        self.swapped_in_middle = false;
                    } else {
                        self.swap(sys, &slabs, dt, 1.0 / 12.0);
                    }
                }
            }
            NemdDrive::Ehex {
                heat_rate,
                symmetric,
            } => ehex::end_step(sys, &slabs, sink, heat_rate, symmetric, dt),
        }
        self.time += dt;
        if !cycle.is_multiple_of(self.profile_frequency) {
            return;
        }
        self.samples += 1;
        // The correction of eHEX moves particles by O(dt^3): the
        // profile takes the slabs of the step's end. Muller-Plathe swaps
        // velocities only.
        let slabs = match self.drive {
            NemdDrive::MullerPlathe { .. } | NemdDrive::MullerPlatheThermal { .. } => slabs,
            NemdDrive::Ehex { .. } => self.slabs(sys),
        };
        self.sample(sys, &slabs);
    }

    /// Whether the swap of cycle `cycle` acts in the middle of its drift
    /// (`SwapPlacement`): then the integrator calls
    /// [`Nemd::swap_in_middle`] there and [`Nemd::step`] swaps no more.
    pub fn swaps_in_middle(&self, cycle: usize) -> bool {
        match self.drive {
            NemdDrive::MullerPlathe {
                exchange_frequency,
                placement,
                ..
            }
            | NemdDrive::MullerPlatheThermal {
                exchange_frequency,
                placement,
                ..
            } => cycle.is_multiple_of(exchange_frequency) && placement.in_middle(self.swaps),
            NemdDrive::Ehex { .. } => false,
        }
    }

    /// The swap of a Müller-Plathe step of `dt` fs in the middle of its
    /// drift (the slabs of the positions there): the shadow Hamiltonian of
    /// velocity Verlet seen from there carries `-h^2/24 Q`.
    pub fn swap_in_middle(&mut self, sys: &mut System, dt: f64) {
        let slabs = self.slabs(sys);
        self.swap(sys, &slabs, dt, -1.0 / 24.0);
        self.swapped_in_middle = true;
    }

    /// A Müller-Plathe swap of a step of `dt` fs between slab 0 and slab
    /// `N/2` (`slabs`: the slab of every particle): momentum or kinetic
    /// energy as the method has it, its shadow-energy change (`coefficient
    /// dt^2` of the change of `Q`: `1/12` after the step, `-1/24` in the
    /// middle of the drift) logged and, with the correction, given back.
    fn swap(&mut self, sys: &mut System, slabs: &[usize], dt: f64, coefficient: f64) {
        let sink = self.nslab / 2;
        let (moved, dq, correct) = match self.drive {
            NemdDrive::MullerPlathe {
                component, correct, ..
            } => {
                let (moved, dq) = muller_plathe::exchange(sys, slabs, 0, sink, component);
                (moved, dq, correct)
            }
            NemdDrive::MullerPlatheThermal { correct, .. } => {
                let (moved, dq) = muller_plathe::exchange_heat(sys, slabs, 0, sink);
                (moved, dq, correct)
            }
            NemdDrive::Ehex { .. } => return,
        };
        let change = coefficient * dt * dt * dq;
        self.exchanged += moved;
        self.shadow += change;
        self.swaps += 1;
        if correct {
            muller_plathe::give_back(sys, slabs, self.nslab, -change);
        }
    }

    /// Add the slabs of this step to the sums of the method's profile:
    /// [`muller_plathe::profile_terms`] (vx) or [`ehex::profile_terms`]
    /// (the temperature).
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
                NemdDrive::MullerPlathe { component, .. } => {
                    muller_plathe::profile_terms(mass, [px, py, pz][component])
                }
                NemdDrive::Ehex { symmetric, .. } => {
                    ehex::profile_terms(n, kinetic, mass, [px, py, pz], symmetric)
                }
                // The temperature of LAMMPS `fix thermal/conductivity` runs:
                // 2 K / (3 n), as eHEX/a.
                NemdDrive::MullerPlatheThermal { .. } => {
                    ehex::profile_terms(n, kinetic, mass, [px, py, pz], false)
                }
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
        Nemd::new(self.drive, self.nslab, self.profile_frequency, self.axis)
    }

    /// The gradient axis: 0, 1 or 2 (x, y, z).
    pub fn axis(&self) -> usize {
        self.axis
    }

    /// The change of the energy the swaps of this stage cause: their
    /// summed shadow-energy change, which velocity Verlet turns into an
    /// energy drift; 0 when the swaps give it back
    /// (`ShadowEnergyCorrection`) and for eHEX.
    pub fn swap_drift(&self) -> f64 {
        match self.drive {
            NemdDrive::MullerPlathe { correct, .. }
            | NemdDrive::MullerPlatheThermal { correct, .. }
                if !correct =>
            {
                self.shadow
            }
            _ => 0.0,
        }
    }

    /// Whether a time step of the stage was measured.
    pub fn measured(&self) -> bool {
        self.samples > 0
    }

    /// Check the start of the method on `sys`: eHEX exchanges heat with
    /// the source and the sink slab, which must hold at least
    /// `ehex::MIN_SLAB_PARTICLES` (2) each (an exchange checks again as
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
    /// cycle (`ehex::observe`); Müller-Plathe moves no position.
    pub fn observe(&self, sys: &mut System) {
        if matches!(self.drive, NemdDrive::Ehex { .. }) {
            ehex::observe(sys);
        }
    }

    /// Close the run (`ehex::finish`); Müller-Plathe moves no position.
    pub fn finish(&self, sys: &mut System) {
        if matches!(self.drive, NemdDrive::Ehex { .. }) {
            ehex::finish(sys);
        }
    }

    /// The profile of the measured time steps per slab, the box `lz`
    /// long along the gradient: the centre coordinate along it,
    /// the summed number of particles and the method's profile (the
    /// summed numerator over the summed denominator of its
    /// `profile_terms`): vx (Müller-Plathe) or the temperature (eHEX).
    fn profile(&self, lz: f64) -> Vec<[f64; 3]> {
        (0..self.nslab)
            .map(|s| {
                let z = (s as f64 + 0.5) * lz / self.nslab as f64;
                [z, self.count[s], self.numerator[s] / self.denominator[s]]
            })
            .collect()
    }

    /// The slopes of the profile through the first half (slabs `1..N/2`)
    /// and the second half (slabs `N/2 + 1..N`) of the box, without a slab
    /// that stayed empty (its profile is 0/0, NaN in `nemd_profile`).
    fn slopes(&self, profile: &[[f64; 3]]) -> (f64, f64) {
        let sink = self.nslab / 2;
        let half = |range: std::ops::Range<usize>| {
            let points: Vec<(f64, f64)> = range
                .map(|s| (profile[s][0], profile[s][2]))
                .filter(|(_, y)| y.is_finite())
                .collect();
            slope(&points)
        };
        (half(1..sink), half(sink + 1..self.nslab))
    }

    /// The flux, the gradients of the two halves and the transport
    /// coefficient of the method ([`muller_plathe::result`],
    /// [`ehex::result`]), with their column names.
    fn result(&self, sys: &System) -> (Vec<&'static str>, Vec<f64>) {
        let length = sys.box_.length();
        let slopes = self.slopes(&self.profile(length[self.axis]));
        // The cross-section the flux goes through: the two other edges.
        let area: f64 = (0..3)
            .filter(|&k| k != self.axis)
            .map(|k| length[k])
            .product();
        match self.drive {
            NemdDrive::MullerPlathe { .. } => {
                let shadow = self.shadow / sys.particles.len() as f64;
                muller_plathe::result(self.exchanged, self.time, area, slopes, shadow)
            }
            NemdDrive::MullerPlatheThermal { .. } => {
                let (mut names, mut values) =
                    ehex::result(self.exchanged / self.time, area, slopes);
                names.push("swap_shadow_energy_change_K_per_particle");
                values.push(self.shadow / sys.particles.len() as f64);
                (names, values)
            }
            NemdDrive::Ehex { heat_rate, .. } => ehex::result(heat_rate, area, slopes),
        }
    }

    /// The tables at the end of the run: `nemd_profile` (one row per
    /// slab: its centre along the gradient, `z_A` for the z axis, and the
    /// method's profile, `velocity_x_A_per_fs` for Müller-Plathe's x
    /// component, `temperature_K` for eHEX) and `nemd` (one row: the
    /// flux, the gradients of the two halves and the transport
    /// coefficient).
    pub fn tables(&self, sys: &System) -> Vec<(&'static str, Table)> {
        let value = match self.drive {
            NemdDrive::MullerPlathe { component, .. } => muller_plathe::PROFILE[component],
            NemdDrive::Ehex { .. } | NemdDrive::MullerPlatheThermal { .. } => ehex::PROFILE,
        };
        let coordinate = ["x_A", "y_A", "z_A"][self.axis];
        let mut profile = Table::new(&["slab", coordinate, "particles", value], &["slab"]);
        let samples = self.samples.max(1) as f64;
        let l = sys.box_.length()[self.axis];
        for (s, [z, count, value]) in self.profile(l).into_iter().enumerate() {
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
                component: 0,
                correct: false,
                placement: SwapPlacement::End,
            },
            NemdDrive::Ehex {
                heat_rate: 20.0,
                symmetric: true,
            },
            NemdDrive::Ehex {
                heat_rate: 20.0,
                symmetric: false,
            },
            NemdDrive::MullerPlatheThermal {
                exchange_frequency: 5,
                correct: false,
                placement: SwapPlacement::End,
            },
        ] {
            let mut ens = ensemble(&[argon()], &[&[256]], 23.4, 120.0, 5);
            jitter(&mut ens, &mut Mt::new(9), 0.5);
            ens.init_velocities();
            let sys = &mut ens.systems[0];
            sys.compute_forces();
            let mut nemd = Nemd::new(drive, 6, 1, 2);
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
                NemdDrive::Ehex { .. } | NemdDrive::MullerPlatheThermal { .. } => {
                    assert!(source[2] > sink[2], "T {} -> {}", source[2], sink[2]);
                }
            }
        }
    }

    #[test]
    fn an_empty_slab_stays_out_of_the_fit() {
        // A profile v = z in 8 slabs, slab 2 never held a particle: the
        // first half fits slabs 1 and 3, both halves give slope 1.
        let mut nemd = Nemd::new(
            NemdDrive::Ehex {
                heat_rate: 1.0,
                symmetric: true,
            },
            8,
            1,
            2,
        );
        for s in 0..8 {
            let z = (s as f64 + 0.5) * 16.0 / 8.0;
            let n = if s == 2 { 0.0 } else { 1.0 };
            (nemd.numerator[s], nemd.denominator[s], nemd.count[s]) = (z * n, n, n);
        }
        let profile = nemd.profile(16.0);
        assert!(profile[2][2].is_nan());
        let (first, second) = nemd.slopes(&profile);
        assert!(
            (first - 1.0).abs() < 1e-12 && (second - 1.0).abs() < 1e-12,
            "{first} {second}"
        );
    }

    #[test]
    fn a_swap_in_the_middle_logs_minus_half_of_one_at_the_end() {
        // The same swap on two copies: after the step (+h^2/12 of the
        // change of Q) and in the middle of the drift (-h^2/24 of it).
        // The staggered placement puts one swap in three at the end.
        use crate::system::testing::{argon, ensemble, jitter};
        use rand_mt::Mt;
        let liquid = || {
            let mut ens = ensemble(&[argon()], &[&[256]], 23.4, 120.0, 5);
            jitter(&mut ens, &mut Mt::new(9), 0.5);
            ens.init_velocities();
            ens
        };
        let mp = |placement| NemdDrive::MullerPlathe {
            exchange_frequency: 1,
            component: 0,
            correct: false,
            placement,
        };
        let (mut a, mut b) = (liquid(), liquid());
        let mut end = Nemd::new(mp(SwapPlacement::End), 6, 1, 2);
        let mut middle = Nemd::new(mp(SwapPlacement::Middle), 6, 1, 2);
        assert!(!end.swaps_in_middle(1) && middle.swaps_in_middle(1));
        end.step(&mut a.systems[0], 4.0, 1);
        middle.swap_in_middle(&mut b.systems[0], 4.0);
        middle.step(&mut b.systems[0], 4.0, 1);
        assert!(end.shadow != 0.0);
        assert!((middle.shadow + 0.5 * end.shadow).abs() < 1e-15 * end.shadow.abs());
        // The drift the blow-up check expects: the log, unless given back.
        assert_eq!(end.swap_drift(), end.shadow);
        let mut corrected = Nemd::new(
            NemdDrive::MullerPlathe {
                exchange_frequency: 1,
                component: 0,
                correct: true,
                placement: SwapPlacement::End,
            },
            6,
            1,
            2,
        );
        corrected.step(&mut liquid().systems[0], 4.0, 1);
        assert!(corrected.shadow != 0.0 && corrected.swap_drift() == 0.0);
        assert_eq!((end.swaps, middle.swaps), (1, 1));
        assert_eq!(end.exchanged, middle.exchanged);
        let staggered: Vec<bool> = (0..6)
            .map(|k| SwapPlacement::Staggered.in_middle(k))
            .collect();
        assert_eq!(staggered, [false, true, true, false, true, true]);
    }

    #[test]
    fn the_profile_is_sampled_every_profile_frequency_steps() {
        // As LAMMPS fix ave/chunk Nevery: the flux time counts every
        // step, the profile only every 10th.
        use crate::system::testing::{argon, ensemble, jitter};
        use rand_mt::Mt;
        let mut ens = ensemble(&[argon()], &[&[256]], 23.4, 120.0, 5);
        jitter(&mut ens, &mut Mt::new(9), 0.5);
        ens.init_velocities();
        let sys = &mut ens.systems[0];
        sys.compute_forces();
        let drive = NemdDrive::MullerPlathe {
            exchange_frequency: 5,
            component: 0,
            correct: false,
            placement: SwapPlacement::End,
        };
        let mut nemd = Nemd::new(drive, 6, 10, 2);
        for cycle in 1..=95 {
            sys.nve_verlet_step(2.0);
            nemd.step(sys, 2.0, cycle);
        }
        assert_eq!(nemd.samples, 9);
        assert!((nemd.time - 190.0).abs() < 1e-9);
        assert!((nemd.count.iter().sum::<f64>() - 9.0 * 256.0).abs() < 1e-9);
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
                1,
                2,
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
            1,
            2,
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
                component: 0,
                correct: false,
                placement: SwapPlacement::End,
            },
            6,
            1,
            2,
        )
        .check_slabs(&ens.systems[0]);
        let ehex = Nemd::new(
            NemdDrive::Ehex {
                heat_rate: 1.0,
                symmetric: false,
            },
            6,
            1,
            2,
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
                1,
                2,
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
    fn only_a_box_elongated_along_the_gradient_is_accepted() {
        check_box([20.0, 20.0, 40.0], 2);
        check_box([20.0, 25.0, 25.5], 2);
        check_box([40.0, 20.0, 20.0], 0);
        check_box([25.0, 25.5, 20.0], 1);
        for (length, axis) in [
            ([20.0; 3], 2),
            ([20.0, 20.0, 10.0], 2),
            ([20.0, 30.0, 25.0], 2),
            ([20.0, 20.0, 40.0], 0),
            ([30.0, 30.0, 20.0], 1),
        ] {
            let result = std::panic::catch_unwind(|| check_box(length, axis));
            let message = result.expect_err(&format!("{length:?} {axis}"));
            let message = message.downcast_ref::<String>().unwrap();
            let expected = format!("Error Nemd !!! The box must be longer along {}", AXES[axis]);
            assert!(message.starts_with(&expected), "{message}");
        }
    }

    #[test]
    fn the_methods_follow_the_gradient_axis_and_the_momentum_component() {
        // One configuration and its copy with the axes relabelled (x -> y,
        // y -> z, z -> x): positions, velocities and box edges. With the
        // gradient along x and the y momentum exchanged, Muller-Plathe on
        // the copy picks the same particles, moves the same momentum and
        // samples the same profile as with the defaults (z, x), to the
        // last bit; eHEX/a moves the same heat, to rounding (its sums over
        // the three components add in another order).
        use crate::system::testing::{argon, ensemble, jitter};
        use rand_mt::Mt;
        let relabel = |v: [f64; 3]| [v[2], v[0], v[1]];
        let liquid = || {
            let mut ens = ensemble(&[argon()], &[&[256]], 23.4, 120.0, 5);
            jitter(&mut ens, &mut Mt::new(9), 0.5);
            ens.init_velocities();
            ens
        };
        let (mut original, mut copy) = (liquid(), liquid());
        original.systems[0].set_box_length([20.0, 20.0, 40.0]);
        copy.systems[0].set_box_length(relabel([20.0, 20.0, 40.0]));
        for i in 0..256 {
            let p = original.systems[0].particles.get(i);
            let (x, v) = (p.position(), p.velocity());
            let mut q = copy.systems[0].particles.get_mut(i);
            q.set_position(relabel(x));
            *q.velocity_mut() = relabel(v);
        }
        let (a, b) = (&mut original.systems[0], &mut copy.systems[0]);
        a.compute_forces();
        b.compute_forces();
        // Muller-Plathe: exact.
        let mp = |component| NemdDrive::MullerPlathe {
            exchange_frequency: 1,
            component,
            correct: false,
            placement: SwapPlacement::End,
        };
        let (mut na, mut nb) = (Nemd::new(mp(0), 6, 1, 2), Nemd::new(mp(1), 6, 1, 0));
        let (sa, sb) = (na.slabs(a), nb.slabs(b));
        assert_eq!(sa, sb);
        na.step(a, 2.0, 1);
        nb.step(b, 2.0, 1);
        assert!(na.exchanged > 0.0);
        assert_eq!(na.exchanged, nb.exchanged);
        for i in 0..256 {
            assert_eq!(
                relabel(a.particles.get(i).velocity()),
                b.particles.get(i).velocity()
            );
        }
        assert_eq!(
            (&na.numerator, &na.denominator),
            (&nb.numerator, &nb.denominator)
        );
        let (ta, tb) = (na.tables(a), nb.tables(b));
        assert_eq!(
            ta[0].1.names,
            ["slab", "z_A", "particles", "velocity_x_A_per_fs"]
        );
        assert_eq!(
            tb[0].1.names,
            ["slab", "x_A", "particles", "velocity_y_A_per_fs"]
        );
        // The result exactly; the shadow-energy change of the swap (its dot
        // products add the components in another order) to rounding.
        let (ra, rb) = (&ta[1].1.columns, &tb[1].1.columns);
        assert_eq!(ra[..4], rb[..4]);
        assert!((ra[4][0] - rb[4][0]).abs() < 1e-12 * ra[4][0].abs());
        // eHEX/a: the same heat, the same temperature profile.
        let ehex = NemdDrive::Ehex {
            heat_rate: 2.0,
            symmetric: false,
        };
        let (mut ea, mut eb) = (Nemd::new(ehex, 6, 1, 2), Nemd::new(ehex, 6, 1, 0));
        ea.step(a, 2.0, 1);
        eb.step(b, 2.0, 1);
        for i in 0..256 {
            let (va, vb) = (
                relabel(a.particles.get(i).velocity()),
                b.particles.get(i).velocity(),
            );
            for k in 0..3 {
                assert!(
                    (va[k] - vb[k]).abs() < 1e-12 * va[k].abs().max(1e-3),
                    "{i}: {va:?} {vb:?}"
                );
            }
        }
        for s in 0..6 {
            let (pa, pb) = (
                ea.numerator[s] / ea.denominator[s],
                eb.numerator[s] / eb.denominator[s],
            );
            assert!((pa - pb).abs() < 1e-9 * pa, "slab {s}: {pa} {pb}");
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
