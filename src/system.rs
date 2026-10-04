//! Object-oriented port of `FORTRAN/Source/commons.inc`: the global
//! simulation state.
//!
//! The FORTRAN code shares flat arrays (`Rx`, `Ry`, `Rz`, `Ibox`, `Box`,
//! ...) between all subroutines through the common block `/Mycomms/`. Here
//! that state is packaged into objects:
//!
//! - [`Ensemble`]: the overarching simulation, holding one [`System`] per
//!   simulation box plus the settings shared by all of them (temperature,
//!   the simulated [`Component`], RNG).
//! - [`System`]: one simulation box with its particles and its energy
//!   and virial.
//! - [`SimulationBox`]: the geometry of one box (lengths x, y, z).
//! - [`Particle`]: all particle-specific properties (name, position, mass,
//!   force field).
//!
//! The particles of a system are kept in one contiguous, packed
//! `Vec<Particle>` (an array of structs). That is less efficient to
//! vectorize than the flat FORTRAN arrays, but the data packaging is
//! easier to maintain.
//!
//! All box and particle indices are 0-based in this port (the FORTRAN code
//! is 1-based): systems run over `0..nbox`, particles over
//! `0..system.npart()`.
//!
//! The MT19937 random number generator is the one deliberate difference
//! with the FORTRAN code: instead of `randomnumber.f` / `ran_uniform.f` we
//! use the `rand_mt` crate through the `rand` crate.
//!
//! Units are the RASPA3 unit system (see [`crate::units`]): lengths in
//! Angstrom, mass in amu, temperature in Kelvin, and energies in Kelvin
//! through the Boltzmann constant.

use crate::selectint::selectint;
use crate::verlet::VerletList;
use rand::RngExt;
use rand_mt::Mt;

/// The Lennard-Jones force field of a particle: the 12-6 potential, shifted
/// to zero at the cut-off radius.
///
/// Every particle carries its own settings (see [`Particle`]), so the
/// systems can in principle hold particles with different force fields;
/// pair parameters follow the Lorentz-Berthelot combining rules (see
/// [`LennardJones::combine`]). The default is the pure Lennard-Jones fluid
/// of the FORTRAN code.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LennardJones {
    /// Well depth `epsilon` in Kelvin.
    pub epsilon: f64,
    /// Size parameter `sigma` in Angstrom.
    pub sigma: f64,
    /// Cut-off radius in Angstrom: pairs at a larger distance do not
    /// interact, and the pair potential is shifted to zero there.
    pub cutoff: f64,
}

impl Default for LennardJones {
    /// The pure 1-1 Lennard-Jones fluid of the FORTRAN code
    /// (`Rcut = 2.5` in `mc.f`).
    fn default() -> LennardJones {
        LennardJones {
            epsilon: 1.0,
            sigma: 1.0,
            cutoff: 2.5,
        }
    }
}

impl LennardJones {
    /// A Lennard-Jones force field with the given `epsilon`, `sigma` and
    /// cut-off radius.
    pub fn new(epsilon: f64, sigma: f64, cutoff: f64) -> LennardJones {
        LennardJones {
            epsilon,
            sigma,
            cutoff,
        }
    }

    /// The pair force field of two particles, with the Lorentz-Berthelot
    /// combining rules: `epsilon_ij = sqrt(epsilon_i * epsilon_j)`,
    /// `sigma_ij = (sigma_i + sigma_j)/2` and the smaller of the two
    /// cut-off radii.
    pub fn combine(a: &LennardJones, b: &LennardJones) -> LennardJones {
        LennardJones {
            epsilon: (a.epsilon * b.epsilon).sqrt(),
            sigma: 0.5 * (a.sigma + b.sigma),
            cutoff: a.cutoff.min(b.cutoff),
        }
    }

    /// The shifted potential at the cut-off radius (`Ecut` in the FORTRAN
    /// code): the value subtracted from every pair energy so that it is
    /// zero at the cut-off.
    pub fn cutoff_energy(&self) -> f64 {
        let rcutsq = self.cutoff * self.cutoff;
        let inv6 = self.sigma.powi(6) / rcutsq.powi(3); // (sigma/rcut)^6
        4.0 * self.epsilon * inv6 * (inv6 - 1.0)
    }
}

/// The Wang-Frenkel pair potential (Wang, Ramirez-Hinestrosa, Dobnikar and
/// Frenkel, PCCP 22, 10624 (2020), with the exponents `mu = nu = 1` as in
/// LAMMPS' `pair_style wf/cut` and HOOMD-blue's `WangFrenkel`):
///
/// `U(r) = epsilon * alpha * ((sigma/r)^2 - 1) * ((rcut/r)^2 - 1)^2`
///
/// for `r < rcut` and zero otherwise. The normalization constant `alpha`
/// is chosen so the minimum of the potential is exactly `-epsilon`
/// (see [`WangFrenkel::alpha`]). Like the Lennard-Jones potential it is
/// repulsive below `sigma` and attractive above, but it is finite ranged
/// and goes to zero quadratically at the cut-off, so it needs no
/// shifting. The well depth `epsilon` is in Kelvin, `sigma` and the
/// cut-off in Angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WangFrenkel {
    /// Well depth `epsilon` in Kelvin: the potential minimum is
    /// `-epsilon`.
    pub epsilon: f64,
    /// Size parameter `sigma` in Angstrom: the potential is zero at
    /// `sigma`.
    pub sigma: f64,
    /// Cut-off radius in Angstrom (larger than `sigma`): the potential
    /// and its derivative are zero there and beyond.
    pub cutoff: f64,
}

impl WangFrenkel {
    /// A Wang-Frenkel force field with the given `epsilon` (Kelvin),
    /// `sigma` (Angstrom) and cut-off radius (Angstrom).
    pub fn new(epsilon: f64, sigma: f64, cutoff: f64) -> WangFrenkel {
        WangFrenkel {
            epsilon,
            sigma,
            cutoff,
        }
    }

    /// The normalization constant `alpha` (Wang 2020, LAMMPS `wf/cut`):
    /// `alpha = 27 m / (4 (m - 1)^3)` with `m = (rcut/sigma)^2`, chosen
    /// so the potential minimum is exactly `-epsilon`.
    pub fn alpha(&self) -> f64 {
        let m = self.cutoff * self.cutoff / (self.sigma * self.sigma);
        27.0 * m / (4.0 * (m - 1.0).powi(3))
    }

    /// The position of the potential minimum:
    /// `rmin = rcut * sqrt(3 / (1 + 2 (rcut/sigma)^2))`.
    pub fn r_min(&self) -> f64 {
        let m = self.cutoff * self.cutoff / (self.sigma * self.sigma);
        self.cutoff * (3.0 / (1.0 + 2.0 * m)).sqrt()
    }

    /// The pair energy (vir, upot) in Kelvin at the squared distance `r2`
    /// (Angstrom^2). The virial is `-r dU/dr`, like in the Lennard-Jones
    /// routines. Returns `(0.0, 0.0)` at the cut-off and beyond.
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        let rcutsq = self.cutoff * self.cutoff;
        if r2 < rcutsq {
            let s2 = self.sigma * self.sigma / r2; // (sigma/r)^2
            let c2 = rcutsq / r2; // (rcut/r)^2
            let a = s2 - 1.0;
            let b = c2 - 1.0;
            let pref = self.epsilon * self.alpha();
            (
                pref * (2.0 * s2 * b * b + 4.0 * c2 * a * b),
                pref * a * b * b,
            )
        } else {
            (0.0, 0.0)
        }
    }
}

/// The force field of a particle: the pair potential with its parameters.
/// Every particle carries its own settings (see [`Particle`]); pair
/// parameters follow the Lorentz-Berthelot combining rules (see
/// [`ForceField::combine`]). The default is the pure Lennard-Jones fluid
/// of the FORTRAN code.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ForceField {
    /// The 12-6 Lennard-Jones potential, shifted at the cut-off.
    LennardJones(LennardJones),
    /// The Wang-Frenkel potential (see [`WangFrenkel`]).
    WangFrenkel(WangFrenkel),
}

impl Default for ForceField {
    /// The pure 1-1 Lennard-Jones fluid of the FORTRAN code.
    fn default() -> ForceField {
        ForceField::LennardJones(LennardJones::default())
    }
}

impl ForceField {
    /// A Lennard-Jones force field with the given `epsilon` (Kelvin),
    /// `sigma` (Angstrom) and cut-off radius (Angstrom).
    pub fn lennard_jones(epsilon: f64, sigma: f64, cutoff: f64) -> ForceField {
        ForceField::LennardJones(LennardJones::new(epsilon, sigma, cutoff))
    }

    /// A Wang-Frenkel force field with the given `epsilon` (Kelvin),
    /// `sigma` (Angstrom) and cut-off radius (Angstrom).
    pub fn wang_frenkel(epsilon: f64, sigma: f64, cutoff: f64) -> ForceField {
        ForceField::WangFrenkel(WangFrenkel::new(epsilon, sigma, cutoff))
    }

    /// The well depth `epsilon` in Kelvin.
    pub fn epsilon(&self) -> f64 {
        match self {
            ForceField::LennardJones(lj) => lj.epsilon,
            ForceField::WangFrenkel(wf) => wf.epsilon,
        }
    }

    /// The size parameter `sigma` in Angstrom.
    pub fn sigma(&self) -> f64 {
        match self {
            ForceField::LennardJones(lj) => lj.sigma,
            ForceField::WangFrenkel(wf) => wf.sigma,
        }
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        match self {
            ForceField::LennardJones(lj) => lj.cutoff,
            ForceField::WangFrenkel(wf) => wf.cutoff,
        }
    }

    /// The pair force field of two particles, with the Lorentz-Berthelot
    /// combining rules: `epsilon_ij = sqrt(epsilon_i * epsilon_j)`,
    /// `sigma_ij = (sigma_i + sigma_j)/2` and the smaller of the two
    /// cut-off radii. Mixing particles with different potential types is
    /// not supported (the simulation is single-component).
    pub fn combine(a: &ForceField, b: &ForceField) -> ForceField {
        match (a, b) {
            (ForceField::LennardJones(x), ForceField::LennardJones(y)) => {
                ForceField::LennardJones(LennardJones::combine(x, y))
            }
            (ForceField::WangFrenkel(x), ForceField::WangFrenkel(y)) => {
                ForceField::WangFrenkel(WangFrenkel {
                    epsilon: (x.epsilon * y.epsilon).sqrt(),
                    sigma: 0.5 * (x.sigma + y.sigma),
                    cutoff: x.cutoff.min(y.cutoff),
                })
            }
            _ => panic!(
                "Mixing Lennard-Jones and Wang-Frenkel particles is not supported !!!"
            ),
        }
    }

    /// The pair energy and virial (vir, upot) in Kelvin at the squared
    /// distance `r2` (Angstrom^2). The virial is `-r dU/dr`.
    /// Returns `(0.0, 0.0)` beyond the cut-off.
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        match self {
            ForceField::LennardJones(lj) => {
                let rcutsq = lj.cutoff * lj.cutoff;
                if r2 < rcutsq {
                    let ecut = lj.cutoff_energy();
                    let sr2 = lj.sigma * lj.sigma / r2; // (sigma/r)^2
                    let sr6 = sr2 * sr2 * sr2; // (sigma/r)^6
                    (
                        48.0 * lj.epsilon * sr6 * (sr6 - 0.5),
                        4.0 * lj.epsilon * sr6 * (sr6 - 1.0) - ecut,
                    )
                } else {
                    (0.0, 0.0)
                }
            }
            ForceField::WangFrenkel(wf) => wf.energy_virial(r2),
        }
    }
}

/// The precomputed pair kernel of two species: the combined pair
/// potential with all derived constants folded in, so the pair loop of
/// `epart`/`etot` is plain arithmetic.
///
/// Built once per (species, species) combination by [`PairPotential::table`]
/// from the components' force fields (Lorentz-Berthelot mixing); the hot
/// loops used to recompute the mixing rules and the cut-off shift
/// (`powi(6)`/`powi(3)`) for *every* pair interaction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PairPotential {
    /// The 12-6 Lennard-Jones potential, shifted at the cut-off:
    /// `U(r) = 4 eps ((s/r)^12 - (s/r)^6) - ecut` for `r^2 < rcutsq`.
    LennardJones {
        /// Well depth `epsilon` in Kelvin.
        epsilon: f64,
        /// `sigma^2` in Angstrom^2.
        sigma2: f64,
        /// Cut-off radius squared in Angstrom^2.
        rcutsq: f64,
        /// The shifted potential at the cut-off (`Ecut`).
        ecut: f64,
    },
    /// The Wang-Frenkel potential (see [`WangFrenkel`]):
    /// `U(r) = eps alpha ((s/r)^2 - 1)((rc/r)^2 - 1)^2` for
    /// `r^2 < rcutsq`; no shift is needed (it vanishes at the cut-off).
    WangFrenkel {
        /// Well depth `epsilon` in Kelvin.
        epsilon: f64,
        /// The normalization constant `alpha` (see [`WangFrenkel::alpha`]).
        alpha: f64,
        /// `sigma^2` in Angstrom^2.
        sigma2: f64,
        /// Cut-off radius squared in Angstrom^2.
        rcutsq: f64,
    },
}

impl PairPotential {
    /// The precomputed kernel of a (combined) pair force field.
    pub fn of(ff: &ForceField) -> PairPotential {
        match ff {
            ForceField::LennardJones(lj) => PairPotential::LennardJones {
                epsilon: lj.epsilon,
                sigma2: lj.sigma * lj.sigma,
                rcutsq: lj.cutoff * lj.cutoff,
                ecut: lj.cutoff_energy(),
            },
            ForceField::WangFrenkel(wf) => PairPotential::WangFrenkel {
                epsilon: wf.epsilon,
                alpha: wf.alpha(),
                sigma2: wf.sigma * wf.sigma,
                rcutsq: wf.cutoff * wf.cutoff,
            },
        }
    }

    /// The pair-potential table of a set of species: entry `(i, j)` is
    /// the kernel of species `i` and species `j`, combined with the
    /// Lorentz-Berthelot mixing rules. Mixing potential types
    /// (Lennard-Jones with Wang-Frenkel) is not supported.
    pub fn table(components: &[Component]) -> Vec<Vec<PairPotential>> {
        let mixed = |i: usize, j: usize| {
            PairPotential::of(&ForceField::combine(
                &components[i].force_field,
                &components[j].force_field,
            ))
        };
        (0..components.len())
            .map(|i| (0..components.len()).map(|j| mixed(i, j)).collect())
            .collect()
    }

    /// The pair energy and virial (vir, upot) in Kelvin at the squared
    /// distance `r2` (Angstrom^2). The virial is `-r dU/dr`.
    /// Returns `(0.0, 0.0)` beyond the cut-off.
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        match self {
            PairPotential::LennardJones {
                epsilon,
                sigma2,
                rcutsq,
                ecut,
            } => {
                if r2 < *rcutsq {
                    let sr2 = *sigma2 / r2; // (sigma/r)^2
                    let sr6 = sr2 * sr2 * sr2; // (sigma/r)^6
                    (
                        48.0 * *epsilon * sr6 * (sr6 - 0.5),
                        4.0 * *epsilon * sr6 * (sr6 - 1.0) - *ecut,
                    )
                } else {
                    (0.0, 0.0)
                }
            }
            PairPotential::WangFrenkel {
                epsilon,
                alpha,
                sigma2,
                rcutsq,
            } => {
                if r2 < *rcutsq {
                    let s2 = *sigma2 / r2; // (sigma/r)^2
                    let c2 = *rcutsq / r2; // (rcut/r)^2
                    let a = s2 - 1.0;
                    let b = c2 - 1.0;
                    let pref = *epsilon * *alpha;
                    (
                        pref * (2.0 * s2 * b * b + 4.0 * c2 * a * b),
                        pref * a * b * b,
                    )
                } else {
                    (0.0, 0.0)
                }
            }
        }
    }

    /// The cut-off radius of the kernel in Angstrom.
    pub fn cutoff(&self) -> f64 {
        match self {
            PairPotential::LennardJones { rcutsq, .. }
            | PairPotential::WangFrenkel { rcutsq, .. } => rcutsq.sqrt(),
        }
    }
}

/// One particle: all particle-specific properties.
#[derive(Debug, Clone)]
pub struct Particle {
    /// Name of the component this particle belongs to.
    pub name: String,
    /// Position `(x, y, z)` in Angstrom.
    pub position: [f64; 3],
    /// Mass in amu.
    pub mass: f64,
    /// The force field settings of this particle.
    pub force_field: ForceField,
    /// The index of the component (species) this particle belongs to,
    /// into the ensemble's `components` and the systems'
    /// `pair_potentials` table.
    pub species: usize,
}

impl Particle {
    /// A particle of component `name` (species `species`) at
    /// `position`, with unit mass and force field `force_field`.
    pub fn new(name: &str, position: [f64; 3], force_field: ForceField, species: usize) -> Particle {
        Particle {
            name: name.to_string(),
            position,
            mass: 1.0,
            force_field,
            species,
        }
    }
}

/// The single molecular component: the template of its particles.
#[derive(Debug, Clone)]
pub struct Component {
    /// Component name (used as the atom name in the coordinate files).
    pub name: String,
    /// Mass in amu.
    pub mass: f64,
    /// The force field of the particles of this component.
    pub force_field: ForceField,
}

impl Component {
    /// The component `name` with unit mass and the default Lennard-Jones
    /// force field.
    pub fn new(name: &str) -> Component {
        Component {
            name: name.to_string(),
            mass: 1.0,
            force_field: ForceField::default(),
        }
    }

    /// A particle of this component (species `species`) at `position`:
    /// it carries the name, mass and force field of the component.
    pub fn make_particle(&self, position: [f64; 3], species: usize) -> Particle {
        Particle {
            name: self.name.clone(),
            position,
            mass: self.mass,
            force_field: self.force_field,
            species,
        }
    }
}

/// The simulation box of a system (the FORTRAN array `Box`).
#[derive(Debug, Clone)]
pub struct SimulationBox {
    /// Box lengths `(x, y, z)`. The simulation is cubic, so all three are
    /// equal; they are kept as an array to make the three lengths explicit.
    pub lengths: [f64; 3],
}

impl SimulationBox {
    /// A cubic box with `length` in all three directions.
    pub fn new(length: f64) -> SimulationBox {
        SimulationBox {
            lengths: [length; 3],
        }
    }

    /// The box length (`x = y = z`; only meaningful for a cubic box).
    pub fn length(&self) -> f64 {
        self.lengths[0]
    }

    /// The box volume `x * y * z` (FORTRAN `Box**3`).
    pub fn volume(&self) -> f64 {
        self.lengths[0] * self.lengths[1] * self.lengths[2]
    }

    /// Change the length of the cubic box in all three directions.
    pub fn set_length(&mut self, length: f64) {
        self.lengths = [length; 3];
    }
}

/// One simulation box with its particles: the per-box slice of the common
/// block `/Mycomms/`. A system contains exactly one [`SimulationBox`].
#[derive(Debug, Clone)]
pub struct System {
    /// System (box) id: the 0-based index of this system in the ensemble.
    pub id: usize,
    /// The single simulation box of this system.
    pub box_: SimulationBox,
    /// The particles of this system, in one contiguous packed array
    /// (FORTRAN `Rx`/`Ry`/`Rz`/`Ibox` for this box).
    ///
    /// The array lives on the heap and grows dynamically (geometrically,
    /// so appends are amortized O(1) and the buffer stays contiguous -
    /// the same cache behavior as a fixed-size array, without the
    /// FORTRAN `Parameter (Maxpart = 512)` limit).
    pub particles: Vec<Particle>,
    /// The precomputed species pair-potential table (entry `(i, j)` is
    /// the kernel of species `i` and `j`): the same table is shared by
    /// every system, built once from the components at construction.
    pub pair_potentials: Vec<Vec<PairPotential>>,
    /// The Verlet neighbor list of this system (see `verlet.rs`):
    /// derived, rebuildable state - the positions above stay the single
    /// source of truth. Rebuilt lazily: a dirty or stale list is
    /// rebuilt by the next `ensure_neighbor_list`.
    pub verlet: VerletList,
    /// Total energy of the system in Kelvin (`Etotal`).
    pub etotal: f64,
    /// Total virial of the system in Kelvin (`Vtotal`).
    pub vtotal: f64,
}

impl System {
    /// An empty system with id `id` and a cubic box of edge `length`,
    /// simulating the species `components`.
    pub fn new(id: usize, length: f64, components: &[Component]) -> System {
        System {
            id,
            box_: SimulationBox::new(length),
            particles: Vec::new(),
            pair_potentials: PairPotential::table(components),
            verlet: VerletList::default(),
            etotal: 0.0,
            vtotal: 0.0,
        }
    }

    /// Number of particles in this system (`Npbox`).
    pub fn npart(&self) -> usize {
        self.particles.len()
    }

    /// Number of particles of `species` in this system.
    pub fn npart_of_species(&self, species: usize) -> usize {
        self.particles
            .iter()
            .filter(|p| p.species == species)
            .count()
    }

    /// Add a particle to this system. The Verlet list no longer
    /// reflects the packed array, so it is marked dirty (see
    /// `verlet.rs`).
    pub fn add_particle(&mut self, particle: Particle) {
        // The Verlet list is index-based and this appends - it goes
        // stale; the cell grid folds the new particle in O(1) instead.
        self.verlet.valid = false;
        self.particles.push(particle);
        self.note_inserted();
    }

    /// Remove the particle with local index `index`, moving the last
    /// particle into its slot so the array stays contiguous, and return
    /// the removed particle. The reordering invalidates the Verlet
    /// list; the cell grid is relinked in O(1) (see `verlet.rs`).
    pub fn remove_particle(&mut self, index: usize) -> Particle {
        self.verlet.valid = false;
        let removed = self.particles.swap_remove(index);
        self.note_removed(index);
        removed
    }

    /// Number density: particles per cubic Angstrom.
    pub fn density(&self) -> f64 {
        self.npart() as f64 / self.box_.volume()
    }

    /// The largest cut-off radius among the particles of this system
    /// (0.0 when the system is empty).
    pub fn max_cutoff(&self) -> f64 {
        self.particles
            .iter()
            .map(|p| p.force_field.cutoff())
            .fold(0.0, f64::max)
    }
}

/// The overarching simulation: one [`System`] per simulation box, plus the
/// settings shared by all systems.
pub struct Ensemble {
    /// The simulation boxes (`Nbox`: 2 for the Gibbs ensemble, 1 for the
    /// others); the number of boxes is `systems.len()`.
    pub systems: Vec<System>,
    /// The simulated species: the templates of the particles. Index `i`
    /// is the species index carried by the particles and the
    /// pair-potential table.
    pub components: Vec<Component>,
    /// 1 / temperature in 1/Kelvin (`Beta`): with energies expressed in
    /// Kelvin, `exp(-beta * U)` is dimensionless.
    pub beta: f64,
    /// The maximum displacement of the trial moves
    /// (`MaximumDisplacement` in Angstrom). It sets the Verlet-list
    /// skin policy of the probes that do not displace themselves
    /// (swap insertions and removals, the Widom insertions): the
    /// displacement moves derive their policy from their own `delta`
    /// argument. The default 0.5 is the equilibration displacement of
    /// `init.f` (whose equilibration moves also run through the
    /// list); the driver sets it from the input's
    /// `MaximumDisplacement`.
    pub max_displacement: f64,
    /// Random number generator (MT19937 via the `rand_mt` crate).
    pub rng: Mt,
}

impl Ensemble {
    /// An ensemble with one empty system per entry of `box_lengths`, at
    /// temperature `temp`, with RNG `seed`, simulating the species
    /// `components`. The species pair-potential table is precomputed
    /// here, once.
    pub fn new(
        box_lengths: &[f64],
        temp: f64,
        seed: u32,
        components: &[Component],
    ) -> Ensemble {
        Ensemble {
            systems: box_lengths
                .iter()
                .enumerate()
                .map(|(id, &length)| System::new(id, length, components))
                .collect(),
            components: components.to_vec(),
            beta: 1.0 / temp,
            max_displacement: 0.5,
            rng: Mt::new(seed),
        }
    }

    /// Number of simulation boxes (`Nbox`).
    pub fn nbox(&self) -> usize {
        self.systems.len()
    }

    /// Total number of particles over all systems (`Npart`).
    pub fn npart(&self) -> usize {
        self.systems.iter().map(|s| s.npart()).sum()
    }

    /// The largest cut-off radius among the particles of all systems
    /// (0.0 when the ensemble is empty).
    pub fn max_cutoff(&self) -> f64 {
        self.systems.iter().map(|s| s.max_cutoff()).fold(0.0, f64::max)
    }

    /// Uniform random number in [0, 1): the port of `Randomnumber()` /
    /// `Ran_Uniform()`, now backed by MT19937.
    pub fn random(&mut self) -> f64 {
        self.rng.random()
    }

    /// Map a global particle index (counted over all systems) to
    /// `(system index, index within that system)`.
    pub fn locate(&self, global: usize) -> (usize, usize) {
        let mut remaining = global;
        for (i, sys) in self.systems.iter().enumerate() {
            if remaining < sys.particles.len() {
                return (i, remaining);
            }
            remaining -= sys.particles.len();
        }
        // Unreachable for global < self.npart().
        (
            self.systems.len() - 1,
            self.systems.last().map(|s| s.npart()).unwrap_or(0),
        )
    }

    /// Select a random particle from all systems (the FORTRAN
    /// `Ipart = 1 + Int(Dble(Npart)*Randomnumber())`), returning
    /// `(system index, index within that system)`. Only call this on a
    /// non-empty ensemble.
    pub fn select_particle(&mut self) -> (usize, usize) {
        let total = self.npart();
        let global = selectint(&mut self.rng, total);
        self.locate(global)
    }
}

/// Test helpers shared by the unit tests of the other modules.
#[cfg(test)]
pub(crate) mod testing {
    use super::*;

    /// The first `npart` points of a simple cubic lattice in a box of
    /// edge `box_len`.
    fn lattice(npart: usize, box_len: f64) -> Vec<[f64; 3]> {
        let n = (npart as f64).cbrt().ceil() as usize;
        let step = box_len / n as f64;
        let mut positions = Vec::new();
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    if positions.len() < npart {
                        positions.push([
                            (ix as f64 + 0.5) * step,
                            (iy as f64 + 0.5) * step,
                            (iz as f64 + 0.5) * step,
                        ]);
                    }
                }
            }
        }
        positions
    }

    /// A single-box ensemble with `npart` particles on a simple cubic
    /// lattice, box of edge `box_len`, temperature `temp`, RNG `seed`.
    pub fn test_ensemble(npart: usize, box_len: f64, temp: f64, seed: u32) -> Ensemble {
        let mut e = Ensemble::new(&[box_len], temp, seed, &[Component::new("LJ")]);
        for position in lattice(npart, box_len) {
            let particle = e.components[0].make_particle(position, 0);
            e.systems[0].add_particle(particle);
        }
        e
    }

    /// A two-box (Gibbs) ensemble with `n0` particles in box 0 and `n1`
    /// particles in box 1, both boxes of edge `box_len`, temperature
    /// `temp`, RNG `seed`.
    pub fn test_gibbs_ensemble(
        n0: usize,
        n1: usize,
        box_len: f64,
        temp: f64,
        seed: u32,
    ) -> Ensemble {
        let mut e = Ensemble::new(&[box_len, box_len], temp, seed, &[Component::new("LJ")]);
        for position in lattice(n0, box_len) {
            let particle = e.components[0].make_particle(position, 0);
            e.systems[0].add_particle(particle);
        }
        for position in lattice(n1, box_len) {
            let particle = e.components[0].make_particle(position, 0);
            e.systems[1].add_particle(particle);
        }
        e
    }

    /// A two-species (argon/xenon-like LJ) ensemble with `per_box[b]`
    /// giving the (Ar, Xe) counts in box `b`: the mixture test setup.
    pub fn test_mixture_ensemble(
        per_box: &[(usize, usize)],
        box_len: f64,
        temp: f64,
        seed: u32,
    ) -> Ensemble {
        let ar = Component {
            name: "Ar".to_string(),
            mass: 39.948,
            force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
        };
        let xe = Component {
            name: "Xe".to_string(),
            mass: 131.29,
            force_field: ForceField::lennard_jones(229.0, 4.1, 8.5),
        };
        let lengths: Vec<f64> = (0..per_box.len()).map(|_| box_len).collect();
        let mut e = Ensemble::new(&lengths, temp, seed, &[ar, xe]);
        for (b, &(nar, nxe)) in per_box.iter().enumerate() {
            // Both species share one lattice: the first `nar` points are
            // argon, the next `nxe` xenon (no overlapping pairs).
            let positions = lattice(nar + nxe, box_len);
            for (species, count) in [(0usize, nar), (1usize, nxe)] {
                for &position in &positions[if species == 0 { 0 } else { nar }..][..count] {
                    let particle = e.components[species].make_particle(position, species);
                    e.systems[b].add_particle(particle);
                }
            }
        }
        e
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};

    #[test]
    fn default_force_field_is_the_pure_lj_fluid() {
        let ff = ForceField::default();
        assert_eq!(ff, ForceField::lennard_jones(1.0, 1.0, 2.5));
    }

    #[test]
    fn combine_uses_lorentz_berthelot_rules() {
        let a = ForceField::lennard_jones(4.0, 1.0, 3.0);
        let b = ForceField::lennard_jones(9.0, 3.0, 2.5);
        let pair = ForceField::combine(&a, &b);
        assert_eq!(pair.epsilon(), 6.0);
        assert_eq!(pair.sigma(), 2.0);
        assert_eq!(pair.cutoff(), 2.5); // the smaller of the two
        // The rules are symmetric.
        assert_eq!(pair, ForceField::combine(&b, &a));
        // A particle with itself gives its own parameters back.
        let self_pair = ForceField::combine(&a, &a);
        assert_eq!(self_pair.epsilon(), a.epsilon());
        assert_eq!(self_pair.sigma(), a.sigma());
        assert_eq!(self_pair.cutoff(), a.cutoff());
    }

    #[test]
    fn wang_frenkel_combine_uses_lorentz_berthelot_rules() {
        let a = ForceField::wang_frenkel(4.0, 1.0, 3.0);
        let b = ForceField::wang_frenkel(9.0, 3.0, 2.5);
        let pair = ForceField::combine(&a, &b);
        assert_eq!(pair, ForceField::wang_frenkel(6.0, 2.0, 2.5));
        // Mixing potential types is rejected.
        let lj = ForceField::lennard_jones(1.0, 1.0, 2.5);
        let result = std::panic::catch_unwind(|| ForceField::combine(&a, &lj));
        assert!(result.is_err());
    }

    #[test]
    fn cutoff_energy_matches_fortran() {
        // mc.f: Rcutsq = (2.5d0)**2, Ecut = Rcutsq**3; Ecut = 1/Ecut;
        //      Ecut = 4*Ecut*(Ecut-1)
        let ff = LennardJones::default();
        let inv6 = 1.0f64 / 2.5f64.powi(6);
        assert_eq!(ff.cutoff_energy(), 4.0 * inv6 * (inv6 - 1.0));
        // The Lennard-Jones potential at the cut-off radius.
        assert!((ff.cutoff_energy() - 4.0 * (inv6 * inv6 - inv6)).abs() < 1e-15);
    }

    #[test]
    fn wang_frenkel_minimum_is_minus_epsilon() {
        // alpha and rmin as in Wang 2020 / the LAMMPS wf/cut docs:
        // alpha = 27 m / (4 (m-1)^3), rmin = rcut sqrt(3/(1+2m)), m = (rcut/sigma)^2.
        for &(sigma, cutoff) in &[(1.0, 1.5), (3.405, 8.5), (2.0, 2.4)] {
            let wf = WangFrenkel::new(119.8, sigma, cutoff);
            let m = cutoff * cutoff / (sigma * sigma);
            assert_eq!(wf.alpha(), 27.0 * m / (4.0 * (m - 1.0).powi(3)));
            assert_eq!(wf.r_min(), cutoff * (3.0 / (1.0 + 2.0 * m)).sqrt());
            // The potential minimum is exactly -epsilon.
            let (_, upot) = wf.energy_virial(wf.r_min() * wf.r_min());
            assert!(
                (upot + wf.epsilon).abs() < 1e-9 * wf.epsilon,
                "minimum {upot} is not -{}",
                wf.epsilon
            );
        }
    }

    #[test]
    fn wang_frenkel_shape_virial_and_cutoff() {
        let wf = WangFrenkel::new(119.8, 3.405, 6.0);
        // Zero at sigma and at the cut-off, attractive in between,
        // repulsive inside sigma.
        assert_eq!(wf.energy_virial(wf.sigma * wf.sigma).1, 0.0);
        assert_eq!(wf.energy_virial(wf.cutoff * wf.cutoff), (0.0, 0.0));
        assert_eq!(wf.energy_virial(wf.cutoff * wf.cutoff * 1.1), (0.0, 0.0));
        let (v_mid, u_mid) = wf.energy_virial(5.0 * 5.0);
        assert!(u_mid < 0.0);
        assert!(v_mid < 0.0, "at the minimum the virial is zero, and it is negative on the attractive slope");
        let (v_in, u_in) = wf.energy_virial(2.0 * 2.0);
        assert!(u_in > 0.0);
        assert!(v_in > 0.0);
        // The virial is -r dU/dr: check against a central difference.
        for &r in &[2.0, 3.0, 4.0, 5.0, 5.9] {
            let h = 1e-6 * r;
            let um = wf.energy_virial((r - h) * (r - h)).1;
            let up = wf.energy_virial((r + h) * (r + h)).1;
            let fd = -r * (up - um) / (2.0 * h);
            let (v, _) = wf.energy_virial(r * r);
            assert!((v - fd).abs() < 1e-5 * fd.abs().max(1.0), "virial at r={r}");
        }
    }

    #[test]
    fn lennard_jones_energy_virial_matches_the_fortran_terms() {
        let lj = LennardJones::default();
        let (vir, upot) = lj_terms(&lj, 1.0);
        assert_eq!(
            ForceField::lennard_jones(lj.epsilon, lj.sigma, lj.cutoff).energy_virial(1.0),
            (vir, upot)
        );
        // Beyond the cut-off.
        assert_eq!(
            ForceField::lennard_jones(1.0, 1.0, 2.5).energy_virial(2.6 * 2.6),
            (0.0, 0.0)
        );
    }

    /// The FORTRAN epart terms at squared distance `r2` (sigma = 1).
    fn lj_terms(lj: &LennardJones, r2: f64) -> (f64, f64) {
        let mut x = 1.0 / r2;
        x = x * x * x; // 1/r^6
        (48.0 * x * (x - 0.5), 4.0 * x * (x - 1.0) - lj.cutoff_energy())
    }

    #[test]
    fn particle_new_sets_the_properties() {
        let ff = ForceField::lennard_jones(0.5, 2.0, 3.0);
        let p = Particle::new("Xe", [1.0, 2.0, 3.0], ff, 0);
        assert_eq!(p.name, "Xe");
        assert_eq!(p.position, [1.0, 2.0, 3.0]);
        assert_eq!(p.mass, 1.0);
        assert_eq!(p.force_field, ff);
    }

    #[test]
    fn component_makes_particles_in_its_own_image() {
        let mut component = Component::new("LJ");
        component.mass = 2.0;
        component.force_field = ForceField::lennard_jones(0.5, 2.0, 3.0);
        let p = component.make_particle([0.0; 3], 0);
        assert_eq!(p.name, "LJ");
        assert_eq!(p.mass, 2.0);
        assert_eq!(p.force_field, component.force_field);
        // The default component is the pure LJ fluid.
        assert_eq!(Component::new("LJ").force_field, ForceField::default());
    }

    #[test]
    fn simulation_box_is_cubic_and_computes_volume() {
        let mut b = SimulationBox::new(8.0);
        assert_eq!(b.lengths, [8.0; 3]);
        assert_eq!(b.length(), 8.0);
        assert_eq!(b.volume(), 512.0);
        b.set_length(9.0);
        assert_eq!(b.lengths, [9.0; 3]);
        assert_eq!(b.volume(), 729.0);
    }

    #[test]
    fn system_starts_empty_and_counts_particles() {
        let mut s = System::new(1, 8.0, &[Component::new("LJ")]);
        assert_eq!(s.id, 1);
        assert_eq!(s.npart(), 0);
        assert_eq!(s.etotal, 0.0);
        assert_eq!(s.vtotal, 0.0);
        assert_eq!(s.max_cutoff(), 0.0);
        s.add_particle(Particle::new("LJ", [0.0; 3], ForceField::default(), 0));
        s.add_particle(Particle::new("LJ", [1.0; 3], ForceField::lennard_jones(1.0, 1.0, 3.0), 0));
        assert_eq!(s.npart(), 2);
        assert_eq!(s.density(), 2.0 / 512.0);
        assert_eq!(s.max_cutoff(), 3.0);
    }

    #[test]
    fn remove_particle_keeps_the_array_contiguous() {
        let mut s = System::new(0, 8.0, &[Component::new("LJ")]);
        for i in 0..3 {
            s.add_particle(Particle::new("LJ", [i as f64; 3], ForceField::default(), 0));
        }
        let removed = s.remove_particle(0);
        assert_eq!(removed.position, [0.0; 3]);
        assert_eq!(s.npart(), 2);
        // The last particle moved into the removed slot.
        assert_eq!(s.particles[0].position, [2.0; 3]);
        assert_eq!(s.particles[1].position, [1.0; 3]);
    }

    #[test]
    fn ensemble_holds_one_system_per_box() {
        let e = Ensemble::new(&[8.0, 9.0], 0.5, 42, &[Component::new("LJ")]);
        assert_eq!(e.nbox(), 2);
        assert_eq!(e.npart(), 0);
        assert_eq!(e.systems[0].id, 0);
        assert_eq!(e.systems[1].id, 1);
        assert_eq!(e.systems[0].box_.length(), 8.0);
        assert_eq!(e.systems[1].box_.length(), 9.0);
        assert_eq!(e.components.len(), 1);
        assert_eq!(e.components[0].name, "LJ");
        assert_eq!(e.components[0].force_field, ForceField::default());
        assert_eq!(e.beta, 2.0);
    }

    #[test]
    fn locate_maps_global_indices_to_systems() {
        let e = test_gibbs_ensemble(3, 2, 8.0, 1.0, 1);
        assert_eq!(e.npart(), 5);
        assert_eq!(e.locate(0), (0, 0));
        assert_eq!(e.locate(2), (0, 2));
        assert_eq!(e.locate(3), (1, 0));
        assert_eq!(e.locate(4), (1, 1));
    }

    #[test]
    fn max_cutoff_is_the_largest_over_all_particles() {
        let mut e = test_ensemble(0, 8.0, 1.0, 1);
        assert_eq!(e.max_cutoff(), 0.0);
        let particle =
            Particle::new("LJ", [0.0; 3], ForceField::lennard_jones(1.0, 1.0, 4.0), 0);
        e.systems[0].add_particle(particle);
        assert_eq!(e.max_cutoff(), 4.0);
    }

    #[test]
    fn random_is_in_unit_interval_and_reproducible() {
        let mut a = test_ensemble(0, 8.0, 1.0, 123);
        let mut b = test_ensemble(0, 8.0, 1.0, 123);
        for _ in 0..1000 {
            let x = a.random();
            let y = b.random();
            assert_eq!(x, y);
            assert!((0.0..1.0).contains(&x));
        }
        let mut c = test_ensemble(0, 8.0, 1.0, 124);
        assert_ne!(a.random(), c.random());
    }

    #[test]
    fn random_matches_direct_mt19937_stream() {
        let mut e = test_ensemble(0, 8.0, 2.0, 7);
        let mut mt = Mt::new(7);
        for _ in 0..10 {
            let direct: f64 = mt.random();
            assert_eq!(e.random(), direct);
        }
    }
}
