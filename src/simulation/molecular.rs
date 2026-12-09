//! The run of rigid molecules: one component with `Sites` and the
//! `KickAnchored` potential (`Settings::molecules`) in NVE or NVT molecular
//! dynamics. Every molecule is two massive sites, its core and its
//! patch, moved by Newton's law under the site forces of the anchor
//! potential (`crate::md::AnchorForces`) and held at the bond length by
//! the RATTLE constraint (`crate::md::rattle`): there is no rotational
//! equation of motion. NVT adds the SVR thermostat after every time
//! step, on the `5 N - 3` degrees of freedom of the sites.
//!
//! The run follows that of the point particles (`super`): the cycles,
//! one time step each, in an equilibration and a production stage, with
//! the time step and the thermostat of each stage; the `samples` rows,
//! the block averages on stdout, the trajectory frames, the `averages`
//! table of each stage, the final state, the stop requests and the
//! roll-back of a failed cycle to the last restart point. The
//! quantities ([`QUANTITIES`]) are per molecule ("particle" in the
//! names, as the files of the point particles name them): the energies
//! and the virial, the molecular pressure `P_mol` and the site pressure
//! `P_site` (`crate::md::pressure`), the temperature of the `5 N - 3`
//! degrees of freedom and its translational (`3 N - 3`) and rotational
//! (`2 N`) parts. `pressure_Pa` is the molecular pressure, the
//! Green-Kubo one; `site_pressure_Pa` equals it to rounding.
//! The time correlations of the transport coefficients
//! (`TransportSampler`) follow the molecules: `Sampling.Diffusion`
//! the unwrapped centres of mass (those of the clusters sampler),
//! `Sampling.VelocityAutocorrelation` their velocities,
//! `Sampling.Viscosity` the Helfand moments of the molecular pressure
//! tensor (`crate::sampling::emd::viscosity`) and
//! `Sampling.ThermalConductivity` those of the molecular heat current
//! (`crate::md::heat_current`), each with its table per stage.
//!
//! **The start.** A fresh run places the cores uniformly in the box, at
//! least [`MIN_CORE_DISTANCE`] sigma apart (closer in a box too full for
//! that: [`insert_fresh`]), with uniform orientations,
//! and draws the site velocities at `ExternalTemperature`. A restart
//! from an extended XYZ (the final coordinates of a run, or a state set
//! by hand) reads the cores, the patches and their velocities. A restart
//! from the `output.h5` of a run of rigid molecules reads its
//! `final_state`: the cores with their images and velocities, the bond
//! vectors and the patch velocities (`crate::io::output`), the random
//! stream and the energy the thermostat removed. The state of a Monte
//! Carlo run (`super::molecular_mc`) holds no velocities: they are drawn
//! at `ExternalTemperature`, so molecular dynamics can follow a Monte
//! Carlo equilibration. The site pressure of every state, the start
//! included, takes the constraint virial of the continuous dynamics at
//! the stored positions and velocities
//! (`MoleculeStore::constraint_virial`), after the thermostat when there
//! is one: it equals the molecular pressure.
//!
//! **Sampling.** Besides the `averages` of each stage, the run samples
//! the bonded clusters of `Sampling.Clusters` (`docs/cluster-sampling.md`)
//! with every table the point particles write: the molecules are the
//! nodes, bonded by the distance of their cores, whose pairs come from
//! the neighbor list of the force pass; the state-gated displacements
//! follow the molecular centres of mass (`MoleculeCores`).
//!
//! **The blow-up check.** At every observed cycle the conserved energy
//! (the total plus what the thermostat removed) must lie within `N kT`
//! of the start, as for the point particles; a non-finite potential
//! energy stops the run at any cycle.

use super::report::{self, BoxTable};
use super::status::{RunEnd, RunStatus, Stop};
use super::{CycleRun, Stage, resume_random_stream, run_cycles, stage};
use crate::input::{Molecules, SimulationInput};
use crate::io::output::{
    BONDS, BoxSites, Output, OutputSpec, RELATIVE_VELOCITIES, RunState, THERMOSTAT_REMOVED,
    check_final_coordinates, write_final_coordinates, write_particles, write_triples,
};
use crate::io::table::Table;
use crate::md::anchor_forces::trace;
use crate::md::{AnchorForces, MolecularPressure, MoleculeStore, SiteModel};
use crate::neighbors::MD_SKIN;
use crate::potentials::KickAnchored;
use crate::random::Generator;
use crate::sampling::blocks::{Blocks, box_statistics_table};
use crate::sampling::clusters::contacts::ContactSpec;
use crate::sampling::clusters::sites::MoleculeCores;
use crate::sampling::{
    Clusters, Diffusion, Every, ThermalConductivity, VelocityAutocorrelation, Viscosity,
};
use crate::units;
use hdf5_pure::AttrValue;

/// The closest two cores of a fresh start may come, in units of the
/// anchor `sigma`: close enough to fill a dense liquid by random
/// insertion, far enough that the first force is moderate.
pub const MIN_CORE_DISTANCE: f64 = 0.9;

/// The closest distance a fresh start falls back to, step by step, when
/// the box has no room at [`MIN_CORE_DISTANCE`] (a liquid at rho* near
/// 1, beyond the jamming of random insertion at 0.9 sigma).
pub const MIN_CORE_DISTANCE_DENSE: f64 = 0.7;

/// Places `count` molecules of species 0 at random, at least
/// [`MIN_CORE_DISTANCE`] sigma apart, or, where the box has no room for
/// that, at the largest of 0.85, 0.8, .. [`MIN_CORE_DISTANCE_DENSE`]
/// sigma that fits (printed): the first Monte Carlo cycles relax the
/// close pairs.
///
/// # Errors
///
/// The overlap error of the last attempt when not even
/// [`MIN_CORE_DISTANCE_DENSE`] sigma fits.
pub fn insert_fresh<R: rand::RngExt + ?Sized>(
    store: &mut MoleculeStore,
    count: usize,
    sigma: f64,
    rng: &mut R,
) -> Result<(), String> {
    let empty = store.clone();
    let mut closest = MIN_CORE_DISTANCE;
    loop {
        match store.insert_random_apart(count, 0, closest * sigma, rng) {
            Ok(()) => {
                if closest < MIN_CORE_DISTANCE {
                    println!(
                        "The fresh start placed the cores at least {closest:.2} sigma apart \
                         (no room at {MIN_CORE_DISTANCE} sigma)"
                    );
                }
                return Ok(());
            }
            Err(e) if closest - 0.05 < MIN_CORE_DISTANCE_DENSE - 1e-9 => return Err(e),
            Err(_) => {
                *store = empty.clone();
                closest -= 0.05;
            }
        }
    }
}

/// The name of the beads `A` in the trajectory and the final
/// coordinates (the beads `B` carry the component name).
pub const BEAD_A_NAME: &str = "X";

/// The relative deviation of a rod length read from a restart file
/// from `2 HalfLength` beyond which the file does not fit the
/// input: far above the rounding of RATTLE, far below another model.
const BOND_TOLERANCE: f64 = 1e-6;

/// The quantities of a state, one column per box (`{}` the box, as in
/// `report::BoxColumn`), in the order of [`Molecular::quantities`].
pub const QUANTITIES: [&str; 11] = [
    "density_box{}_kg_per_m3",
    "potential_energy_per_particle_box{}_K",
    "kinetic_energy_per_particle_box{}_K",
    "total_energy_per_particle_box{}_K",
    "conserved_energy_per_particle_box{}_K",
    "virial_per_particle_box{}_K",
    "pressure_box{}_Pa",
    "site_pressure_box{}_Pa",
    "temperature_box{}_K",
    "translational_temperature_box{}_K",
    "rotational_temperature_box{}_K",
];

/// The quantities of the stdout block averages, as positions in
/// [`QUANTITIES`]: the density, the total and the conserved energy, the
/// pressure and the temperature, as for the point particles.
const BLOCK_QUANTITIES: [usize; 5] = [0, 3, 4, 6, 8];

/// The positions in [`QUANTITIES`] of the potential energy and the
/// virial (the energy check) and of the conserved energy (the blow-up
/// check).
const POTENTIAL_ENERGY: usize = 1;
const CONSERVED_ENERGY: usize = 4;
const VIRIAL: usize = 5;

/// The quantity `name` of [`QUANTITIES`] in box 1.
pub(super) fn box1(name: &str) -> String {
    name.replace("{}", "1")
}

/// The quantity `name` of [`QUANTITIES`] without the box (the report
/// rows and the `averages` columns).
pub(super) fn boxless(name: &str) -> String {
    name.replace("_box{}", "")
}

/// The rigid molecules of a run with their force pass, the random
/// stream, the thermostat and the energy it removed.
pub struct Molecular {
    /// The component name: the name of the cores.
    name: String,
    store: MoleculeStore,
    forces: AnchorForces,
    rng: Generator,
    /// `ExternalTemperature` in Kelvin: of the initial velocities and the
    /// thermostat.
    temperature: f64,
    /// The potential energy of the last force pass in Kelvin.
    potential_energy: f64,
    /// The energy the thermostat removed since the start of the first
    /// run of a chain of restarts, in Kelvin.
    thermostat_removed: f64,
}

impl Molecular {
    /// The molecules of `input` (seeded with `seed`) at the start of the
    /// run, with the forces of their positions.
    ///
    /// # Panics
    ///
    /// When the box has no room for the molecules (see
    /// [`MoleculeStore::insert_random_apart`]) and on a restart file that
    /// does not fit the input (see `Molecular::read_restart`).
    pub fn new(input: &SimulationInput, molecules: &Molecules, seed: u32) -> Molecular {
        let potential = molecules.potential;
        let skin = input.neighbor_list.skin.unwrap_or(MD_SKIN);
        let mut state = Molecular {
            name: molecules.name.clone(),
            store: MoleculeStore::new(input.systems[0].box_lengths, vec![molecules.sites]),
            forces: AnchorForces::new(potential, skin),
            rng: Generator::new(input.random_generator, seed),
            temperature: input.external_temperature,
            potential_energy: 0.0,
            thermostat_removed: 0.0,
        };
        if let Some(file) = &input.restart_file {
            let has_velocities = state
                .read_restart(file, molecules)
                .unwrap_or_else(|e| panic!("{e}"));
            resume_random_stream(&mut state.rng, input, file);
            if !has_velocities {
                state
                    .store
                    .init_velocities(state.temperature, &mut state.rng);
            }
        } else {
            let count = input.components[0].create_number_of_molecules;
            insert_fresh(&mut state.store, count, potential.sigma(), &mut state.rng)
                .unwrap_or_else(|e| panic!("{e}"));
            state
                .store
                .init_velocities(state.temperature, &mut state.rng);
        }
        state.refresh_forces();
        state
    }

    /// Replace the molecules by the `final_state` of the `output.h5` at
    /// `file` and take the energy the thermostat removed from it, or by
    /// the sites of an extended XYZ ([`Molecular::read_xyz_restart`]);
    /// returns whether the file held the velocities (not the state of a
    /// Monte Carlo run, whose velocities the caller draws).
    ///
    /// # Errors
    ///
    /// The errors of [`read_restart_molecules`], of
    /// [`Molecular::read_xyz_restart`] and of the reader.
    fn read_restart(&mut self, file: &str, molecules: &Molecules) -> Result<bool, String> {
        use crate::io::h5::read_f64_attr;
        if crate::io::coords::FileFormat::from_path(file)
            == Some(crate::io::coords::FileFormat::Xyz)
        {
            return self.read_xyz_restart(file, molecules).map(|()| true);
        }
        let (store, has_velocities) = read_restart_molecules(file, molecules)?;
        self.store = store;
        if !has_velocities {
            println!(
                "The molecules continue from {file}, a state without velocities (Monte Carlo): the velocities are drawn at ExternalTemperature"
            );
            return Ok(false);
        }
        self.thermostat_removed = read_f64_attr(file, "final_state/box1", THERMOSTAT_REMOVED)?
            .unwrap_or_else(|| {
                println!(
                    "Warning RestartFile !!! {file} holds no thermostat energy: the conserved energy starts from the total energy"
                );
                0.0
            });
        println!("The molecules and the thermostat energy continue from {file}");
        Ok(true)
    }

    /// Replace the molecules by the sites of the extended XYZ at `file`,
    /// laid out as the final coordinates write them: the `N` beads `B`
    /// (named after the component), then the `N` beads `A` (named
    /// [`BEAD_A_NAME`]), every line with its velocity. The rod of a
    /// molecule is the minimum image `D = A - B`, its centre `B + D/2`;
    /// the centres start without box crossings and the thermostat energy
    /// at 0. This is how a start state is set by hand (a pair, a dimer,
    /// an encounter) or the velocities of a final state are changed.
    ///
    /// # Errors
    ///
    /// `Error RestartFile !!! ...` for an odd number of sites, fewer
    /// than two molecules, wrong names, no velocities, rods of another
    /// length than `2 HalfLength`, bead velocities that stretch a rod
    /// and a box edge below twice the cut-off; the errors of the reader.
    fn read_xyz_restart(&mut self, file: &str, molecules: &Molecules) -> Result<(), String> {
        let read = crate::io::coords::read_box(file)?;
        let sites = read.names.len();
        let n = sites / 2;
        if sites % 2 != 0 || n < 2 {
            return Err(format!(
                "Error RestartFile !!! {file} holds {sites} sites: two beads per molecule, at least 2 molecules"
            ));
        }
        for (i, name) in read.names.iter().enumerate() {
            let expected = if i < n {
                self.name.as_str()
            } else {
                BEAD_A_NAME
            };
            if name != expected {
                return Err(format!(
                    "Error RestartFile !!! Site {} of {file} is '{name}', not '{expected}': the beads B (named after the component) come first, then the beads A ('{BEAD_A_NAME}')",
                    i + 1
                ));
            }
        }
        let velocities = read.velocities.ok_or_else(|| {
            format!("Error RestartFile !!! {file} holds no velocities (the velocities:R:3 column)")
        })?;
        check_restart_box(file, read.length, &molecules.potential)?;
        let model: SiteModel = molecules.sites;
        let mut store = MoleculeStore::new(read.length, vec![model]);
        for i in 0..n {
            let (b, a) = (read.positions[i], read.positions[n + i]);
            let bond: [f64; 3] = std::array::from_fn(|k| {
                let d = a[k] - b[k];
                d - read.length[k] * (d / read.length[k]).round()
            });
            let length = bond.iter().map(|x| x * x).sum::<f64>().sqrt();
            if (length / model.rod_length - 1.0).abs() > BOND_TOLERANCE {
                return Err(format!(
                    "Error RestartFile !!! Molecule {} of {file} has a rod of {length} A, not 2 HalfLength = {} A",
                    i + 1,
                    model.rod_length
                ));
            }
            let (vb, va) = (velocities[i], velocities[n + i]);
            let stretch: f64 = (0..3).map(|k| bond[k] * (va[k] - vb[k])).sum::<f64>() / length;
            let speed = (0..3).map(|k| (va[k] - vb[k]).powi(2)).sum::<f64>().sqrt();
            if stretch.abs() > BOND_TOLERANCE * speed.max(f64::MIN_POSITIVE) {
                return Err(format!(
                    "Error RestartFile !!! The bead velocities of molecule {} of {file} stretch its rod at {stretch} A/fs: the relative velocity must be perpendicular to the rod",
                    i + 1
                ));
            }
            let centre: [f64; 3] = std::array::from_fn(|k| b[k] + 0.5 * bond[k]);
            store.push(centre, bond, 0);
            store.set_velocities(i, va, vb);
        }
        self.store = store;
        self.thermostat_removed = 0.0;
        println!("The molecules start from the sites and velocities of {file}");
        Ok(())
    }

    /// A force pass of the current positions (a fresh start, a state
    /// put back): the forces, the potential energy and the virials.
    fn refresh_forces(&mut self) {
        self.forces.invalidate();
        self.potential_energy = self
            .store
            .compute_site_forces(&mut self.forces.force_field());
    }

    /// One time step of `dt` fs, with `thermostat` (the SVR time
    /// constant in fs) the thermostat after it.
    fn step(&mut self, dt: f64, thermostat: Option<f64>) {
        let step = self.store.rattle_step(dt, &mut self.forces.force_field());
        self.potential_energy = step.potential_energy;
        if let Some(tau) = thermostat {
            self.thermostat_removed +=
                self.store
                    .svr_step(self.temperature, tau, dt, &mut self.rng);
        }
    }

    /// The conserved energy in Kelvin: the total energy plus what the
    /// thermostat removed (the total in NVE).
    fn conserved_energy(&self) -> f64 {
        self.potential_energy + self.store.kinetic_energy() + self.thermostat_removed
    }

    /// The pressure tensors of the current state.
    fn pressure(&self) -> MolecularPressure {
        MolecularPressure::of(&self.store, &self.forces.virials(&self.store))
    }

    /// The values of [`QUANTITIES`] of the current state.
    pub fn quantities(&self) -> [f64; QUANTITIES.len()] {
        let store = &self.store;
        let n = store.len().max(1) as f64;
        let kinetic = store.kinetic_energy();
        let total = self.potential_energy + kinetic;
        let virials = self.forces.virials(store);
        let pressure = MolecularPressure::of(store, &virials);
        [
            store.density(),
            self.potential_energy / n,
            kinetic / n,
            total / n,
            (total + self.thermostat_removed) / n,
            trace(&virials.molecular) / n,
            units::kelvin_per_a3_to_pressure_pa(pressure.molecular_scalar()),
            units::kelvin_per_a3_to_pressure_pa(pressure.site_scalar()),
            store.temperature(),
            store.translational_temperature(),
            store.rotational_temperature(),
        ]
    }

    /// Stop the run on a non-finite potential energy after cycle
    /// `cycle` (overlapping cores, a blown-up step).
    ///
    /// # Panics
    ///
    /// When the potential energy is not finite.
    fn check_finite(&self, cycle: usize) {
        assert!(
            self.potential_energy.is_finite(),
            "Error State !!! The potential energy {} K of box 1 is not finite after cycle {cycle}",
            self.potential_energy
        );
    }

    /// The box, the molecules and [`QUANTITIES`] of the current state.
    fn print_state(&self) {
        let mut t = BoxTable::new(1);
        for (k, axis) in ["x", "y", "z"].into_iter().enumerate() {
            t.row(&format!("box_{axis}_A"), &[self.store.length()[k]]);
        }
        t.row("particles", &[self.store.len() as f64]);
        for (name, value) in QUANTITIES.iter().zip(self.quantities()) {
            t.row(&boxless(name), &[value]);
        }
        t.print();
    }

    /// The energy check: the potential energy and the molecular virial
    /// of the last force pass (with the list) against a pass over all
    /// pairs, per molecule, then the kinetic quantities.
    fn print_energy_check(&self) {
        let n = self.store.len().max(1) as f64;
        let (energy, virials) = self.forces.full_scan(&self.store);
        let running = self.quantities();
        let mut t = BoxTable::new(1);
        for (name, full, k) in [
            ("potential_energy", energy / n, POTENTIAL_ENERGY),
            ("virial", trace(&virials.molecular) / n, VIRIAL),
        ] {
            t.row(&format!("{name}_per_particle_K"), &[full]);
            t.row(&format!("{name}_per_particle_running_K"), &[running[k]]);
            t.row(
                &format!("{name}_diff_percent"),
                &[report::diff_percent(running[k], full)],
            );
        }
        for k in [2, 3, CONSERVED_ENERGY, 8, 9, 10] {
            t.row(&boxless(QUANTITIES[k]), &[running[k]]);
        }
        t.print();
    }

    /// The centres (COMs) as the particles of a state: positions, images
    /// and COM velocities.
    fn cores(&self) -> BoxSites {
        let store = &self.store;
        let n = store.len();
        BoxSites {
            length: store.length(),
            names: vec![self.name.clone(); n],
            positions: (0..n).map(|i| store.core_position(i)).collect(),
            images: (0..n).map(|i| store.core_image(i)).collect(),
            species: vec![0; n],
            velocities: Some((0..n).map(|i| store.centre_of_mass_velocity(i)).collect()),
        }
    }

    /// The molecules as the clusters sampler reads them: by their cores,
    /// through the list of the last force pass.
    fn cluster_sites(&self) -> MoleculeCores<'_> {
        MoleculeCores::new(&self.store, &self.forces)
    }
}

/// The molecules of the `final_state` of the `output.h5` at `file`: the
/// centres with their images, the rod vectors and, when the file holds
/// them, the COM and relative bead velocities (a molecular dynamics run;
/// a Monte Carlo run writes none); returns whether it did.
///
/// # Errors
///
/// `Error RestartFile !!! ...` for a file that is no state of rigid
/// rods (no rod vectors, a COM velocity without the relative
/// velocity), a name other than the component's, fewer than two
/// molecules, rods of another length than `2 HalfLength` and a box edge
/// below twice the cut-off; the errors of the reader.
pub(super) fn read_restart_molecules(
    file: &str,
    molecules: &Molecules,
) -> Result<(MoleculeStore, bool), String> {
    use crate::io::h5::{read_box_vectors, read_final_state};
    let read = read_final_state(file, 1)?.remove(0);
    let npart = read.names.len();
    if npart < 2 {
        return Err(format!(
            "Error RestartFile !!! {file} holds {npart} molecule(s): the box needs at least 2"
        ));
    }
    if let Some(name) = read.names.iter().find(|&n| *n != molecules.name) {
        return Err(format!(
            "Error RestartFile !!! Atom '{name}' in {file} is not the component {}",
            molecules.name
        ));
    }
    let missing = |what: &str| {
        format!("Error RestartFile !!! {file} holds no {what}: it is no state of rigid molecules")
    };
    let bonds =
        read_box_vectors(file, 1, BONDS, npart, "bonds")?.ok_or_else(|| missing("bond vectors"))?;
    let velocities = match read.velocities {
        Some(centre) => {
            let relative =
                read_box_vectors(file, 1, RELATIVE_VELOCITIES, npart, "relative velocities")?
                    .ok_or_else(|| missing("relative bead velocities"))?;
            Some((centre, relative))
        }
        None => None,
    };
    check_restart_box(file, read.length, &molecules.potential)?;
    let model: SiteModel = molecules.sites;
    let mut store = MoleculeStore::new(read.length, vec![model]);
    let images = read.images.unwrap_or_default();
    for (i, (&core, &bond)) in read.positions.iter().zip(&bonds).enumerate() {
        let length = bond.iter().map(|x| x * x).sum::<f64>().sqrt();
        if (length / model.rod_length - 1.0).abs() > BOND_TOLERANCE {
            return Err(format!(
                "Error RestartFile !!! Molecule {} of {file} has a rod of {length} A, not 2 HalfLength = {} A",
                i + 1,
                model.rod_length
            ));
        }
        store.push(core, bond, 0);
        if let Some(&image) = images.get(i) {
            store.set_core_image(i, image);
        }
        if let Some((centre, relative)) = &velocities {
            let (v, u) = (centre[i], relative[i]);
            store.set_velocities(
                i,
                std::array::from_fn(|k| v[k] + 0.5 * u[k]),
                std::array::from_fn(|k| v[k] - 0.5 * u[k]),
            );
        }
    }
    Ok((store, velocities.is_some()))
}

/// The edges `length` of the box of the restart file `file` must hold
/// twice the cut-off of `potential`, as the input's do.
fn check_restart_box(file: &str, length: [f64; 3], potential: &KickAnchored) -> Result<(), String> {
    let shortest = length.into_iter().fold(f64::INFINITY, f64::min);
    let cutoff = potential.cutoff();
    if shortest < 2.0 * cutoff {
        return Err(format!(
            "Error RestartFile !!! The shortest box edge {shortest} A of {file} is smaller than twice the cut-off {cutoff} A"
        ));
    }
    Ok(())
}

/// The beads `B` (named `name`), then the beads `A` (named
/// [`BEAD_A_NAME`]) of `store`, each wrapped into the box with its own
/// image, with the bead velocities when `velocities`.
pub(super) fn bead_sites(store: &MoleculeStore, name: &str, velocities: bool) -> BoxSites {
    let n = store.len();
    let mut sites = BoxSites {
        length: store.length(),
        names: Vec::with_capacity(2 * n),
        positions: Vec::with_capacity(2 * n),
        images: Vec::with_capacity(2 * n),
        species: vec![0; 2 * n],
        velocities: velocities.then(|| Vec::with_capacity(2 * n)),
    };
    for (bead, label) in [(false, name), (true, BEAD_A_NAME)] {
        for i in 0..n {
            let x = if bead {
                store.bead_a_unwrapped(i)
            } else {
                store.bead_b_unwrapped(i)
            };
            let (position, image) = wrap(x, store.length());
            sites.names.push(label.to_string());
            sites.positions.push(position);
            sites.images.push(image);
            if let Some(v) = &mut sites.velocities {
                v.push(if bead {
                    store.velocity_a(i)
                } else {
                    store.velocity_b(i)
                });
            }
        }
    }
    sites
}

/// The point `x` (unwrapped) as its position in the box `[0, L)` and
/// its box crossings.
pub(super) fn wrap(x: [f64; 3], length: [f64; 3]) -> ([f64; 3], [isize; 3]) {
    let image: [f64; 3] = std::array::from_fn(|k| (x[k] / length[k]).floor());
    (
        std::array::from_fn(|k| (x[k] - image[k] * length[k]).clamp(0.0, length[k].next_down())),
        image.map(|i| i as isize),
    )
}

impl RunState for Molecular {
    fn nbox(&self) -> usize {
        1
    }

    /// The beads `B`, then the beads `A`, each wrapped into the box with
    /// its own image and with its velocity.
    fn sites(&self, _b: usize) -> BoxSites {
        bead_sites(&self.store, &self.name, true)
    }

    /// The centres as the particles of `box1`, with the rod vectors and
    /// the relative bead velocities beside them.
    fn write_state(&self, root: &hdf5_pure::Group, group: &str) -> Result<(), hdf5_pure::Error> {
        root.create_group(group)?;
        let path = format!("{group}/box1");
        write_particles(root, &path, &self.cores())?;
        write_triples(root, &path, BONDS, self.store.bonds())?;
        let relative: Vec<[f64; 3]> = (0..self.store.len())
            .map(|i| {
                let (a, b) = (self.store.velocity_a(i), self.store.velocity_b(i));
                std::array::from_fn(|k| a[k] - b[k])
            })
            .collect();
        write_triples(root, &path, RELATIVE_VELOCITIES, &relative)
    }

    /// The random state on `final_state`, the energy the thermostat
    /// removed on its box.
    fn write_restart_attributes(&self, root: &hdf5_pure::Group) -> Result<(), hdf5_pure::Error> {
        root.group("final_state")?
            .set_attr("random_state", AttrValue::String(self.rng.state()))?;
        root.group("final_state/box1")?
            .set_attr(THERMOSTAT_REMOVED, AttrValue::F64(self.thermostat_removed))
    }
}

/// The `averages` table of a stage: the block averages of
/// [`QUANTITIES`], taken every `Sampling.Averages.Frequency`-th cycle
/// of the stage (none when the stage is shorter than that).
struct StageAverages {
    frequency: Option<usize>,
    blocks: Blocks,
    samples: usize,
}

impl StageAverages {
    fn new(frequency: usize, cycles: usize) -> StageAverages {
        StageAverages {
            frequency: (frequency <= cycles).then_some(frequency),
            blocks: Blocks::new(QUANTITIES.len()),
            samples: 0,
        }
    }

    /// Whether the averages sample at cycle `cycle` of the stage.
    fn due(&self, cycle: usize) -> bool {
        self.frequency.is_some_and(|f| cycle.is_multiple_of(f))
    }

    fn add(&mut self, values: &[f64]) {
        self.blocks.add(values);
        self.samples += 1;
    }

    /// The table, a `mean` and a `std` row, once the stage sampled.
    fn table(&self) -> Option<Table> {
        let mut names = vec!["box".to_string()];
        names.extend(QUANTITIES.iter().map(|name| boxless(name)));
        (self.samples > 0).then(|| {
            box_statistics_table(&names, std::slice::from_ref(&self.blocks), |n, sums| {
                sums.iter().map(|s| s / n).collect()
            })
        })
    }
}

/// A sampler of the time correlations of the molecules (the transport
/// coefficients), fed what it correlates at its samples.
trait TransportSampler {
    /// Sample `state` at the end of a time step.
    fn sample(&mut self, state: &Molecular);
    /// The tables `(name, table)` at the end of the stage.
    fn tables(&self) -> Vec<(&'static str, Table)>;
}

impl TransportSampler for Diffusion {
    /// The unwrapped centres of mass, as the clusters sampler builds
    /// them from the cores and their image counts.
    fn sample(&mut self, state: &Molecular) {
        self.add_sites(&state.cluster_sites());
    }

    fn tables(&self) -> Vec<(&'static str, Table)> {
        vec![("diffusion", self.table())]
    }
}

impl TransportSampler for VelocityAutocorrelation {
    /// The centre-of-mass velocities.
    fn sample(&mut self, state: &Molecular) {
        let store = &state.store;
        self.add((0..store.len()).map(|i| store.centre_of_mass_velocity(i)));
    }

    fn tables(&self) -> Vec<(&'static str, Table)> {
        vec![("velocity_autocorrelation", self.table())]
    }
}

impl TransportSampler for Viscosity {
    /// The molecular pressure tensor `P_mol`.
    fn sample(&mut self, state: &Molecular) {
        self.add(&state.pressure().molecular, state.store.temperature());
    }

    fn tables(&self) -> Vec<(&'static str, Table)> {
        vec![("viscosity", self.table())]
    }
}

impl TransportSampler for ThermalConductivity {
    /// The molecular heat current (a pass over the pairs).
    fn sample(&mut self, state: &Molecular) {
        let current = state.forces.heat_current(&state.store);
        let Some((cutoff, energy)) = self.dimers.as_ref().map(|d| (d.bond_cutoff, d.bond_energy))
        else {
            self.add(current, state.store.temperature());
            return;
        };
        let dimer_current = dimer_current(state, cutoff, energy);
        self.add_coupled(current, dimer_current, state.store.temperature());
    }

    fn tables(&self) -> Vec<(&'static str, Table)> {
        vec![("thermal_conductivity", self.table())]
    }
}

/// The number current of the hard dimers of `cutoff` Angstrom (clusters
/// of exactly two cores closer than it, with a pair energy below
/// `energy` Kelvin when given: the bond criterion of `Clusters`): the
/// sum over the dimers of their centre-of-mass velocities, Angstrom /
/// fs, half the sum over the molecules in dimers.
fn dimer_current(state: &Molecular, cutoff: f64, energy: Option<f64>) -> [f64; 3] {
    use crate::sampling::clusters::graph::BondGraph;
    use crate::sampling::clusters::states::{Cutoffs, MONOMER, NEITHER};
    let mut graph = BondGraph::new(
        Cutoffs {
            bond: cutoff,
            dimer: cutoff,
            monomer: cutoff,
        },
        false,
    )
    .with_bond_energy(energy);
    graph.build(&mut state.cluster_sites(), None);
    let mut labels = Vec::new();
    graph.hard_labels(&mut labels);
    let mut j = [0.0; 3];
    for (i, &label) in labels.iter().enumerate() {
        if label != MONOMER && label != NEITHER {
            let v = state.store.centre_of_mass_velocity(i);
            for a in 0..3 {
                j[a] += 0.5 * v[a];
            }
        }
    }
    j
}

/// The terms of the stress table (`Sampling.StressTensor`), in the order
/// of its columns.
const STRESS_TERMS: [&str; 6] = [
    "kinetic",
    "kinetic_com",
    "core",
    "patch",
    "constraint",
    "molecular_virial",
];

/// The components of a tensor, row by row.
const TENSOR_COMPONENTS: [&str; 9] = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"];

/// The time series of the full pressure tensor of the rigid rods split
/// into its terms (roadmap task 10), one row per sample, every
/// component in Pa (positive compression: the Cauchy stress is the
/// negative):
///
/// ```text
/// kinetic           sum_beads m v ⊗ v / V              (bead kinetic tensor)
/// kinetic_com       sum_i M v_i ⊗ v_i / V              (COM kinetic tensor)
/// core              -sum_pairs R ⊗ f_c / V             (Lennard-Jones, centres)
/// patch             -sum_pairs s ⊗ f_a / V             (bond correction w, anchors)
/// constraint        -sum_i lambda_i D_i ⊗ D_i / V      (rod constraint, continuous multiplier)
/// molecular_virial  sum_pairs R ⊗ F_j / V              (COM virial)
/// ```
///
/// The site pressure is `kinetic + core + patch + constraint`, the
/// molecular one `kinetic_com + molecular_virial` (`crate::md::pressure`);
/// both have the same mean and the same Green-Kubo integrals.
struct StressTensor {
    table: Table,
    /// The time between samples in fs.
    interval: f64,
}

impl StressTensor {
    fn new(interval: f64) -> StressTensor {
        let mut names = vec!["time_fs".to_string()];
        for term in STRESS_TERMS {
            for component in TENSOR_COMPONENTS {
                names.push(format!("{term}_{component}_Pa"));
            }
        }
        StressTensor {
            table: Table::new(&names, &[]),
            interval,
        }
    }
}

impl TransportSampler for StressTensor {
    fn sample(&mut self, state: &Molecular) {
        let store = &state.store;
        let virials = state.forces.virials(store);
        let volume: f64 = store.length().iter().product();
        let terms = [
            store.site_kinetic_tensor(),
            store.translational_kinetic_tensor(),
            virials.lennard_jones,
            virials.anchor,
            store.constraint_virial(),
            virials.molecular,
        ];
        let mut row = Vec::with_capacity(1 + 9 * terms.len());
        row.push(self.table.rows() as f64 * self.interval);
        for tensor in &terms {
            for line in tensor {
                row.extend(
                    line.iter()
                        .map(|&x| units::kelvin_per_a3_to_pressure_pa(x / volume)),
                );
            }
        }
        self.table.push_row(&row);
    }

    fn tables(&self) -> Vec<(&'static str, Table)> {
        vec![("stress_tensor", self.table.clone())]
    }
}

/// The conservation checks of the NVE validation (roadmap task 7,
/// `Sampling.Conservation`), one row per sample:
///
/// ```text
/// time_fs
/// momentum_{x,y,z}_amu_A_per_fs          P = sum_beads m v
/// angular_momentum_{x,y,z}_amu_A2_per_fs L = sum_beads m (x - X) x (v - V) of the
///                                        unwrapped beads about the COM X of the box
/// rod_length_residual_max                max_i | |D_i| / 2l - 1 |
/// rod_velocity_residual_max_A_per_fs     max_i | D_i . u_i | / |D_i|, u = v_A - v_B
/// ```
///
/// The total momentum is conserved by the pair forces and RATTLE (zero
/// after the start); the angular momentum only without periodic images
/// in play (an isolated pair or cluster in a large box). The residuals
/// show the constraint solve: rounding for RATTLE.
struct Conservation {
    table: Table,
    /// The time between samples in fs.
    interval: f64,
}

impl Conservation {
    fn new(interval: f64) -> Conservation {
        let names = [
            "time_fs",
            "momentum_x_amu_A_per_fs",
            "momentum_y_amu_A_per_fs",
            "momentum_z_amu_A_per_fs",
            "angular_momentum_x_amu_A2_per_fs",
            "angular_momentum_y_amu_A2_per_fs",
            "angular_momentum_z_amu_A2_per_fs",
            "rod_length_residual_max",
            "rod_velocity_residual_max_A_per_fs",
        ];
        Conservation {
            table: Table::new(&names, &[]),
            interval,
        }
    }
}

/// The total angular momentum of the beads of `store` about their
/// centre of mass, from the unwrapped positions.
fn angular_momentum(store: &MoleculeStore) -> [f64; 3] {
    let n = store.len();
    let (mut mass, mut x0, mut v0) = (0.0, [0.0; 3], [0.0; 3]);
    for i in 0..n {
        let m = store.model(i).mass();
        let (x, v) = (
            store.centre_of_mass_unwrapped(i),
            store.centre_of_mass_velocity(i),
        );
        mass += m;
        for k in 0..3 {
            x0[k] += m * x[k];
            v0[k] += m * v[k];
        }
    }
    let x0 = x0.map(|x| x / mass);
    let v0 = v0.map(|v| v / mass);
    let mut l = [0.0; 3];
    for i in 0..n {
        let m = 0.5 * store.model(i).mass();
        for (x, v) in [
            (store.bead_a_unwrapped(i), store.velocity_a(i)),
            (store.bead_b_unwrapped(i), store.velocity_b(i)),
        ] {
            let r: [f64; 3] = std::array::from_fn(|k| x[k] - x0[k]);
            let u: [f64; 3] = std::array::from_fn(|k| v[k] - v0[k]);
            l[0] += m * (r[1] * u[2] - r[2] * u[1]);
            l[1] += m * (r[2] * u[0] - r[0] * u[2]);
            l[2] += m * (r[0] * u[1] - r[1] * u[0]);
        }
    }
    l
}

impl TransportSampler for Conservation {
    fn sample(&mut self, state: &Molecular) {
        let store = &state.store;
        let (mut length, mut velocity) = (0.0_f64, 0.0_f64);
        for (i, d) in store.bonds().iter().enumerate() {
            let norm = d.iter().map(|x| x * x).sum::<f64>().sqrt();
            let rod = 2.0 * store.model(i).half_length();
            let (va, vb) = (store.velocity_a(i), store.velocity_b(i));
            let rate: f64 = (0..3).map(|k| d[k] * (va[k] - vb[k])).sum();
            length = length.max((norm / rod - 1.0).abs());
            velocity = velocity.max(rate.abs() / norm);
        }
        let mut row = vec![self.table.rows() as f64 * self.interval];
        row.extend(store.total_momentum());
        row.extend(angular_momentum(store));
        row.extend([length, velocity]);
        self.table.push_row(&row);
    }

    fn tables(&self) -> Vec<(&'static str, Table)> {
        vec![("conservation", self.table.clone())]
    }
}

/// The transport samplers of a stage of `cycles` time steps of `dt` fs
/// on the molecules of `store`: every one of `Sampling` the stage
/// reaches the frequency of.
fn stage_transport(
    input: &SimulationInput,
    store: &MoleculeStore,
    dt: f64,
    cycles: usize,
) -> Vec<Every<Box<dyn TransportSampler>>> {
    let sampling = &input.sampling;
    let volume = store.length().iter().product();
    let interval = |frequency: usize| dt * frequency as f64;
    let species = || vec![0; store.len()];
    let names = || vec![input.components[0].name.clone()];
    let mut samplers: Vec<(usize, Box<dyn TransportSampler>)> = Vec::new();
    if let Some(d) = sampling.diffusion {
        let sampler = Diffusion::of_species(
            species(),
            names(),
            d.order_n_blocks,
            d.order_n_block_elements,
            interval(d.frequency),
        );
        samplers.push((d.frequency, Box::new(sampler)));
    }
    if let Some(v) = sampling.velocity_autocorrelation {
        let sampler = VelocityAutocorrelation::of_species(
            species(),
            names(),
            v.max_lag,
            v.origin_interval,
            interval(v.frequency),
        );
        samplers.push((v.frequency, Box::new(sampler)));
    }
    if let Some(v) = sampling.viscosity {
        let sampler = Viscosity::new(
            volume,
            v.order_n_blocks,
            v.order_n_block_elements,
            interval(v.frequency),
        );
        samplers.push((v.frequency, Box::new(sampler)));
    }
    if let Some(t) = sampling.thermal_conductivity {
        let mut sampler = ThermalConductivity::new(
            volume,
            t.order_n_blocks,
            t.order_n_block_elements,
            interval(t.frequency),
        );
        if let Some(c) = sampling.clusters.as_ref() {
            sampler = sampler.with_dimer_flux(
                c.bond_cutoff,
                t.order_n_blocks,
                t.order_n_block_elements,
                interval(t.frequency),
            );
            if let Some(d) = sampler.dimers.as_mut() {
                d.bond_energy = c.bond_energy;
            }
        }
        samplers.push((t.frequency, Box::new(sampler)));
    }
    if let Some(s) = sampling.stress_tensor {
        samplers.push((
            s.frequency,
            Box::new(StressTensor::new(interval(s.frequency))),
        ));
    }
    if let Some(c) = sampling.conservation {
        samplers.push((
            c.frequency,
            Box::new(Conservation::new(interval(c.frequency))),
        ));
    }
    samplers
        .into_iter()
        .filter(|&(frequency, _)| frequency <= cycles)
        .map(|(frequency, sampler)| Every::new(sampler, frequency))
        .collect()
}

/// The restart point of a failed run: the molecules and the thermostat
/// energy after the last trajectory cycle (every observed cycle without
/// a trajectory), the start before the first.
struct Checkpoint {
    cycle: usize,
    store: MoleculeStore,
    thermostat_removed: f64,
}

/// A run of rigid molecules between its setup and its close (the
/// counterpart of `super::Cycles`).
struct MolecularRun<'a> {
    input: &'a SimulationInput,
    state: Molecular,
    output: Output,
    /// The conserved energy of the start, for the blow-up check.
    conserved: f64,
    averages: [StageAverages; 2],
    /// The transport samplers of each stage.
    transport: [Vec<Every<Box<dyn TransportSampler>>>; 2],
    /// The clusters sampler of each stage (`Sampling.Clusters`).
    clusters: [Option<Every<Clusters>>; 2],
    block: report::BlockAverages,
    clock: std::time::Instant,
    checkpoint: Checkpoint,
}

/// The timing of a stage of `cycles` time steps that took `seconds`
/// (`stage` empty for the production) and the list rebuilds of `state`
/// in it.
fn print_timesteps(stage: &str, seconds: f64, cycles: usize, molecules: &Molecular) {
    report::header(format!("{stage} Timesteps").trim_start());
    report::print_timesteps(seconds, cycles);
    report::print_list_rebuilds([molecules.forces.rebuilds()]);
}

/// The position of `stage` in the arrays of both stages.
pub(super) fn stage_index(stage: Stage) -> usize {
    match stage {
        Stage::Equilibration => 0,
        Stage::Production => 1,
    }
}

/// The clusters sampler of `stage` on `molecules` molecules of the
/// anchor potential `potential` (`Sampling.Clusters`, with the patch
/// contacts when asked): none without the block, or when the stage is
/// shorter than its frequency (as `crate::sampling::Samplers` decides).
/// Monte Carlo runs it too, without time correlations (validation).
pub(super) fn stage_clusters(
    input: &SimulationInput,
    stage: Stage,
    molecules: usize,
    potential: &KickAnchored,
) -> Option<Every<Clusters>> {
    let cycles = match stage {
        Stage::Equilibration => input.number_of_equilibration_cycles,
        Stage::Production => input.number_of_cycles,
    };
    let clusters = input.sampling.clusters.as_ref()?;
    let frequency = clusters.frequency;
    if frequency > cycles {
        return None;
    }
    let interval = clusters
        .time_correlations()
        .then(|| stage.time_step(input.md()) * frequency as f64);
    let spec = ContactSpec::of(potential, clusters.bond_cutoff);
    let sampler =
        Clusters::for_boxes(clusters, 1, molecules, interval).with_patch_contacts(clusters, spec);
    Some(Every::new(sampler, frequency))
}

/// The clusters tables of both stages by path `<stage>/<name>`, each
/// only when its stage sampled.
pub(super) fn cluster_tables(clusters: &[Option<Every<Clusters>>; 2]) -> Vec<(String, Table)> {
    let mut tables = Vec::new();
    for s in [Stage::Equilibration, Stage::Production] {
        let sampled = clusters[stage_index(s)].as_ref().and_then(Every::sampled);
        if let Some(clusters) = sampled {
            let named = clusters.stage_tables().into_iter();
            tables.extend(named.map(|(name, table)| (s.path(name), table)));
        }
    }
    tables
}

/// Write the snapshots of the clusters of 3 or more molecules of each
/// stage (`Clusters.ClusterSnapshots`) to `cluster_snapshots.<stage>.xyz`
/// in the run directory, when the stage kept any.
///
/// # Panics
///
/// On an I/O error.
pub(super) fn write_cluster_snapshots(clusters: &[Option<Every<Clusters>>; 2]) {
    for s in [Stage::Equilibration, Stage::Production] {
        let sampled = clusters[stage_index(s)].as_ref().and_then(Every::sampled);
        let Some(frames) = sampled.map(Clusters::snapshots).filter(|f| !f.is_empty()) else {
            continue;
        };
        let path = format!("cluster_snapshots.{}.xyz", s.name());
        std::fs::write(&path, frames.concat())
            .unwrap_or_else(|e| panic!("Error {path} !!! Cannot write it: {e}"));
    }
}

/// The `samples` table of each stage: the cycle and [`QUANTITIES`].
fn samples_table() -> Table {
    let mut names = vec!["cycle".to_string()];
    names.extend(QUANTITIES.iter().map(|name| box1(name)));
    Table::new(&names, &["cycle"])
}

impl MolecularRun<'_> {
    /// The time step and the thermostat of `stage`.
    fn stage_settings(&self, stage: Stage) -> (f64, Option<f64>) {
        let input = self.input;
        let thermostat = match stage {
            Stage::Equilibration => input.equilibration_thermostat(),
            Stage::Production => input.production_thermostat(),
        };
        (stage.time_step(input.md()), thermostat)
    }

    /// The `samples` row of cycle `cycle` of its stage with the values
    /// `values` of [`QUANTITIES`].
    fn samples_row(cycle: usize, values: &[f64]) -> Vec<f64> {
        let mut row = vec![cycle as f64];
        row.extend_from_slice(values);
        row
    }

    /// The blow-up check after cycle `cycle` (time step `dt`): a
    /// conserved energy more than `N kT` from the start (see the module
    /// documentation).
    ///
    /// # Panics
    ///
    /// When the drift exceeds `N kT`, or is not finite.
    fn check_conserved(&self, cycle: usize, dt: f64, values: &[f64]) {
        let n = self.state.store.len() as f64;
        let h = values[CONSERVED_ENERGY] * n;
        let h0 = self.conserved;
        assert!(
            (h - h0).abs() <= n * self.state.temperature,
            "Error TimeStep !!! The conserved energy of box 1 drifted from {h0} K to {h} K by cycle {cycle} (more than kT per molecule): the integration blew up; lower the time step ({dt} fs)"
        );
    }

    /// Run cycle `cycle`: a time step, the state check, and at an
    /// observed cycle (a samples row, the averages, a clusters sample, a
    /// stdout line, a trajectory frame or the end of a stage) the
    /// blow-up check and the quantities, then the clusters sample; then
    /// the end of the equilibration. Returns whether the cycle is a
    /// restart point (as `super::Cycles`).
    fn advance(&mut self, cycle: usize) -> bool {
        let input = self.input;
        let equilibration_cycles = input.number_of_equilibration_cycles;
        let (stage, stage_cycle) = stage(input, cycle);
        let (dt, thermostat) = self.stage_settings(stage);
        self.state.step(dt, thermostat);
        self.state.check_finite(cycle);
        for every in &mut self.transport[stage_index(stage)] {
            if let Some(sampler) = every.due(stage_cycle) {
                sampler.sample(&self.state);
            }
        }
        let (samples_output, samples_path) = match stage {
            Stage::Equilibration => (
                input.output.equilibration_samples.as_ref(),
                "equilibration/samples",
            ),
            Stage::Production => (
                input.output.production_samples.as_ref(),
                "production/samples",
            ),
        };
        let samples_due = samples_output.is_some_and(|s| stage_cycle.is_multiple_of(s.frequency));
        let averages_due = self.averages[stage_index(stage)].due(stage_cycle);
        let clusters_due = self.clusters[stage_index(stage)]
            .as_ref()
            .is_some_and(|c| c.is_due(stage_cycle));
        let trajectory = input.output.trajectory.as_ref();
        let trajectory_cycle = trajectory.is_some_and(|t| stage_cycle.is_multiple_of(t.frequency));
        let stage_end = cycle == equilibration_cycles || cycle == input.total_cycles();
        let observed = samples_due
            || averages_due
            || clusters_due
            || self.block.due(stage_cycle)
            || trajectory_cycle
            || stage_end;
        if observed {
            let values = self.state.quantities();
            self.check_conserved(cycle, dt, &values);
            self.block.add_values(&BLOCK_QUANTITIES.map(|k| values[k]));
            if averages_due {
                self.averages[stage_index(stage)].add(&values);
            }
            if samples_due {
                self.output
                    .row(samples_path, &Self::samples_row(stage_cycle, &values));
            }
        }
        let clusters = self.clusters[stage_index(stage)].as_mut();
        if let Some(clusters) = clusters.and_then(|c| c.due(stage_cycle)) {
            clusters.sample_box(0, &mut self.state.cluster_sites());
        }
        if self.block.due(stage_cycle) {
            println!("{}", self.block.close(stage_cycle));
        }
        if trajectory_cycle {
            self.output
                .trajectory_frame(&self.state, stage, stage_cycle);
        }
        self.stage_boundary(cycle);
        if cycle == equilibration_cycles {
            if let Some(line) = self.block.finish(equilibration_cycles) {
                println!("{line}");
            }
            self.print_timesteps("Equilibration", equilibration_cycles);
            // The production reports its own list rebuilds.
            self.state.forces.reset_rebuilds();
            self.start_stage("Production");
            self.clock = std::time::Instant::now();
        }
        if trajectory.is_some() {
            trajectory_cycle
        } else {
            observed
        }
    }

    /// After cycle `cycle` (0: the start of the run): the final state of
    /// the equilibration at its end, and the cycle-0 row of the stage
    /// that starts there (as `super::stage_boundary`).
    fn stage_boundary(&mut self, cycle: usize) {
        let input = self.input;
        let equilibration_cycles = input.number_of_equilibration_cycles;
        if cycle == equilibration_cycles && equilibration_cycles > 0 {
            self.output.equilibration_end(&self.state);
        }
        let starts = [
            (
                cycle == 0 && equilibration_cycles > 0,
                input.output.equilibration_samples.is_some(),
                "equilibration/samples",
            ),
            (
                cycle == equilibration_cycles,
                input.output.production_samples.is_some(),
                "production/samples",
            ),
        ];
        for (starts_here, written, path) in starts {
            if starts_here && written {
                let row = Self::samples_row(0, &self.state.quantities());
                self.output.row(path, &row);
            }
        }
    }

    /// Open the stdout section `title` of a stage: the header of its
    /// block averages and the line of its cycle 0.
    fn start_stage(&self, title: &str) {
        report::header(title);
        println!("{}", self.block.header());
        let values = self.state.quantities();
        println!(
            "{}",
            self.block.line(0, &BLOCK_QUANTITIES.map(|k| values[k]))
        );
    }

    /// The timing of the stage in progress after `cycles` time steps
    /// (`stage` empty for the production) and its list rebuilds.
    fn print_timesteps(&self, stage: &str, cycles: usize) {
        print_timesteps(
            stage,
            self.clock.elapsed().as_secs_f64(),
            cycles,
            &self.state,
        );
    }

    /// The end-of-stage tables by path `<stage>/<name>`: the `averages`,
    /// the transport and the clusters tables of each stage, each only when it sampled.
    fn end_tables(&self) -> Vec<(String, Table)> {
        let mut tables = Vec::new();
        for s in [Stage::Equilibration, Stage::Production] {
            if let Some(table) = self.averages[stage_index(s)].table() {
                tables.push((s.path("averages"), table));
            }
            for sampler in self.transport[stage_index(s)]
                .iter()
                .filter_map(Every::sampled)
            {
                let named = sampler.tables().into_iter();
                tables.extend(named.map(|(name, table)| (s.path(name), table)));
            }
        }
        tables.extend(cluster_tables(&self.clusters));
        tables
    }

    /// The warnings of the clusters sampler of the production, if it
    /// sampled (the equilibration need not be stationary).
    fn warnings(&self) -> Vec<String> {
        let stage = Stage::Production;
        let clusters = self.clusters[stage_index(stage)].as_ref();
        let warnings = clusters.and_then(Every::sampled).map(Clusters::warnings);
        let named = warnings.into_iter().flatten();
        named.map(|w| format!("{}: {w}", stage.name())).collect()
    }

    /// Close the run that ended as `end` after cycle `completed`, as
    /// `super::Cycles::close`: the files first, then the reports.
    fn close(mut self, end: &RunEnd, completed: usize) {
        let input = self.input;
        let equilibration_cycles = input.number_of_equilibration_cycles;
        let (_, stage_cycle) = stage(input, completed);
        let seconds = self.clock.elapsed().as_secs_f64();
        let tables = self.end_tables();
        let warnings = self.warnings();
        let state = &self.state;
        self.output.finish(state, &tables, end);
        write_cluster_snapshots(&self.clusters);
        write_final_coordinates(state, &input.output.final_coordinate_file);
        for warning in &warnings {
            eprintln!("{warning}");
        }

        if let Some(line) = self.block.finish(stage_cycle) {
            println!("{line}");
        }
        if end.status != RunStatus::Completed {
            report::header("Stopped");
            println!(
                "The run stopped after cycle {completed} ({}: {}); it closes with the cycles it completed and the state of cycle {}",
                end.status.name(),
                end.status.message(),
                end.final_state_cycle
            );
        }
        if completed < equilibration_cycles {
            print_timesteps("Equilibration", seconds, completed, state);
        }
        report::header("Averages");
        let mut averages = BoxTable::new(1);
        if let Some((_, table)) = tables
            .iter()
            .find(|(name, _)| name == "production/averages")
        {
            averages.columns_of(table);
        }
        averages.print();
        if end.production_cycles > 0 {
            print_timesteps("", seconds, end.production_cycles, state);
        }
        report::header("Final State");
        state.print_state();
        report::header("Energy Check");
        state.print_energy_check();
        report::header("Status");
        report::print_status(end, equilibration_cycles, input.number_of_cycles);
    }
}

impl CycleRun for MolecularRun<'_> {
    fn cycle(&mut self, cycle: usize) -> bool {
        self.advance(cycle)
    }

    fn keep(&mut self, cycle: usize) {
        self.checkpoint.cycle = cycle;
        self.checkpoint.store.clone_from(&self.state.store);
        self.checkpoint.thermostat_removed = self.state.thermostat_removed;
    }

    /// The molecules of the restart point with a fresh force pass and
    /// list.
    fn roll_back(&mut self) -> usize {
        self.state.store.clone_from(&self.checkpoint.store);
        self.state.thermostat_removed = self.checkpoint.thermostat_removed;
        self.state.refresh_forces();
        self.checkpoint.cycle
    }
}

/// Run the rigid molecules of `molecules` as `input` says (`seed` the
/// seed of the run, `json` its input record) until the last cycle, a
/// stop request of `stop` or an illegal state, and close the run (see
/// `super::run`).
///
/// # Panics
///
/// On the I/O errors of the output files, a box without room for the
/// molecules and a restart file that does not fit the input.
pub fn run(
    input: &SimulationInput,
    molecules: &Molecules,
    seed: u32,
    json: String,
    stop: &Stop,
) -> RunEnd {
    let state = Molecular::new(input, molecules, seed);
    report::header("Initial State");
    println!("instruction_set      : {}", report::instruction_set());
    state.print_state();

    check_final_coordinates(&state, &input.output.final_coordinate_file);
    let tables = [
        (
            "equilibration/samples",
            input.output.equilibration_samples.is_some(),
        ),
        (
            "production/samples",
            input.output.production_samples.is_some(),
        ),
    ]
    .into_iter()
    .filter(|&(_, on)| on)
    .map(|(name, _)| (name, samples_table()))
    .collect();
    let output = Output::create(
        &OutputSpec {
            csv: input.output.format.csv(),
            hdf5: input.output.format.hdf5(),
            tables,
            trajectory: input
                .output
                .trajectory
                .as_ref()
                .map(|t| (t.file.as_str(), t.unwrapped)),
            input_json: json,
        },
        &state,
    );
    let every = input.output.print_frequency;
    let frequency = input.sampling.averages.frequency;
    let equilibration_cycles = input.number_of_equilibration_cycles;
    let mut run = MolecularRun {
        input,
        output,
        conserved: state.conserved_energy(),
        averages: [
            StageAverages::new(frequency, equilibration_cycles),
            StageAverages::new(frequency, input.number_of_cycles),
        ],
        transport: [
            stage_transport(
                input,
                &state.store,
                input.md().equilibration_dt(),
                equilibration_cycles,
            ),
            stage_transport(
                input,
                &state.store,
                input.md().time_step,
                input.number_of_cycles,
            ),
        ],
        clusters: [
            stage_clusters(
                input,
                Stage::Equilibration,
                state.store.len(),
                &molecules.potential,
            ),
            stage_clusters(
                input,
                Stage::Production,
                state.store.len(),
                &molecules.potential,
            ),
        ],
        block: report::BlockAverages::of_names(
            BLOCK_QUANTITIES
                .iter()
                .map(|&k| box1(QUANTITIES[k]))
                .collect(),
            every,
        ),
        clock: std::time::Instant::now(),
        checkpoint: Checkpoint {
            cycle: 0,
            store: state.store.clone(),
            thermostat_removed: state.thermostat_removed,
        },
        state,
    };
    run.stage_boundary(0);
    run.start_stage(if equilibration_cycles > 0 {
        "Equilibration"
    } else {
        "Production"
    });
    let (end, completed) = run_cycles(&mut run, input, stop);
    run.close(&end, completed);
    end
}

#[cfg(test)]
mod fresh_start_tests {
    use super::*;
    use rand::SeedableRng;

    #[test]
    fn a_fresh_start_fills_a_liquid_too_dense_for_the_usual_distance() {
        // 256 cores at rho* = 1.03 (liquid N2O4): random insertion jams
        // at 0.9 sigma; the fallback places them all, none closer than
        // MIN_CORE_DISTANCE_DENSE sigma.
        let (sigma, n, rho) = (3.727, 256, 1.03);
        let edge = (n as f64 / rho).cbrt() * sigma;
        let mut rng = rand::rngs::StdRng::seed_from_u64(7);
        let mut store = MoleculeStore::new([edge; 3], vec![SiteModel::rod(46.0, 0.6)]);
        insert_fresh(&mut store, n, sigma, &mut rng).unwrap();
        assert_eq!(store.len(), n);
        // A dilute box keeps the usual distance and its first attempt.
        let mut dilute = MoleculeStore::new([4.0 * edge; 3], vec![SiteModel::rod(46.0, 0.6)]);
        insert_fresh(&mut dilute, n, sigma, &mut rng).unwrap();
        assert_eq!(dilute.len(), n);
        // A box with no room even at the closest fallback is an error.
        let mut full = MoleculeStore::new([edge / 2.0; 3], vec![SiteModel::rod(46.0, 0.6)]);
        assert!(insert_fresh(&mut full, n, sigma, &mut rng).is_err());
    }
}
