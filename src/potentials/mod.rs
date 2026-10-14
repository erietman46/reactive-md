//! The pair potentials. Every potential has its own module with the same
//! layout: a parameter struct (what the input sets) whose `kernel()`
//! builds a precomputed kernel struct with
//! `virial_energy(r2) -> (vir, upot)`, `forces_virial_energy(r2) ->
//! (c, vir, upot)` and `cutoff()`.
//!
//! - [`ForceField`]: the parameters of a species - an enum over the
//!   potentials;
//! - [`PairPotential`]: the kernel of a pair of species - an enum over
//!   the kernels, what [`ForceField::kernel`] builds;
//! - [`PairTable`]: the kernels of every species pair of a system, one
//!   potential type per table ([`Kernels`]), handed out as a borrowed
//!   [`PairRef`] and evaluated by the hot loops.
//!
//! Pair parameters of two species follow the Lorentz-Berthelot combining
//! rules ([`ForceField::combine`]; Morse: the geometric mean of the
//! depths, the arithmetic means of `bond_distance` and `beta`); different
//! potential types do not mix.
//! Units are the RASPA3 unit system (see [`crate::units`]): energies in
//! Kelvin, lengths in Angstrom.

pub mod kick;
pub mod lennardjones;
pub mod morse;
pub mod wangfrenkel;

pub use kick::{Kick, KickBond, KickKernel};
pub use lennardjones::{LennardJones, LjKernel};
pub use morse::{Morse, MorseKernel};
pub use wangfrenkel::{WangFrenkel, WfKernel};

use crate::system::Component;

/// The force field of a species: the pair potential with its parameters.
/// The default is the pure Lennard-Jones fluid of the FORTRAN code.
#[derive(Debug, Clone, PartialEq)]
pub enum ForceField {
    /// The 12-6 Lennard-Jones potential, shifted at the cut-off (or with
    /// the tail corrections).
    LennardJones(LennardJones),
    /// The Wang-Frenkel potential.
    WangFrenkel(WangFrenkel),
    /// The Morse potential, shifted at the cut-off.
    Morse(Morse),
    /// The Kick potential with its coordination penalty (KickMorse /
    /// KickWF); single component only. Boxed: it is much larger than the
    /// other variants.
    Kick(Box<Kick>),
}

impl Default for ForceField {
    fn default() -> ForceField {
        ForceField::LennardJones(LennardJones::default())
    }
}

impl ForceField {
    /// Lennard-Jones (see [`LennardJones::new`]).
    pub fn lennard_jones(epsilon: f64, sigma: f64, cutoff: f64) -> ForceField {
        ForceField::LennardJones(LennardJones::new(epsilon, sigma, cutoff))
    }

    /// Wang-Frenkel (see [`WangFrenkel::new`]).
    pub fn wang_frenkel(epsilon: f64, sigma: f64, cutoff: f64) -> ForceField {
        ForceField::WangFrenkel(WangFrenkel::new(epsilon, sigma, cutoff))
    }

    /// Morse (see [`Morse::new`]).
    pub fn morse(epsilon: f64, bond_distance: f64, beta: f64, cutoff: f64) -> ForceField {
        ForceField::Morse(Morse::new(epsilon, bond_distance, beta, cutoff))
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        match self {
            ForceField::LennardJones(lj) => lj.cutoff,
            ForceField::WangFrenkel(wf) => wf.cutoff,
            ForceField::Morse(m) => m.cutoff,
            ForceField::Kick(k) => k.cutoff(),
        }
    }

    /// The precomputed pair kernel.
    pub fn kernel(&self) -> PairPotential {
        match self {
            ForceField::LennardJones(lj) => PairPotential::LennardJones(lj.kernel()),
            ForceField::WangFrenkel(wf) => PairPotential::WangFrenkel(wf.kernel()),
            ForceField::Morse(m) => PairPotential::Morse(m.kernel()),
            ForceField::Kick(k) => PairPotential::Kick(k.kernel()),
        }
    }

    /// The pair force field of two species: Lorentz-Berthelot,
    /// `epsilon_ij = sqrt(epsilon_i epsilon_j)`, `sigma_ij = (sigma_i +
    /// sigma_j)/2` (Morse: `bond_distance` and `beta` the same way) and the
    /// mean of the two cut-off radii (cut-offs of `k sigma_i` combine to
    /// `k sigma_ij`, as in the reaction/Gibbs code of Polat et al.).
    ///
    /// # Panics
    ///
    /// If the two force fields are of different potential types, or two
    /// different Kick potentials.
    pub fn combine(a: &ForceField, b: &ForceField) -> ForceField {
        let mix = |e1: f64, s1: f64, c1: f64, e2: f64, s2: f64, c2: f64| {
            (
                (e1 * e2).sqrt(),
                f64::midpoint(s1, s2),
                f64::midpoint(c1, c2),
            )
        };
        match (a, b) {
            (ForceField::LennardJones(x), ForceField::LennardJones(y)) => {
                let (e, s, c) = mix(x.epsilon, x.sigma, x.cutoff, y.epsilon, y.sigma, y.cutoff);
                ForceField::LennardJones(LennardJones {
                    tail: x.tail || y.tail,
                    ..LennardJones::new(e, s, c)
                })
            }
            (ForceField::WangFrenkel(x), ForceField::WangFrenkel(y)) => {
                let (e, s, c) = mix(x.epsilon, x.sigma, x.cutoff, y.epsilon, y.sigma, y.cutoff);
                ForceField::wang_frenkel(e, s, c)
            }
            (ForceField::Morse(x), ForceField::Morse(y)) => {
                let (e, r, c) = mix(
                    x.epsilon,
                    x.bond_distance,
                    x.cutoff,
                    y.epsilon,
                    y.bond_distance,
                    y.cutoff,
                );
                ForceField::morse(e, r, f64::midpoint(x.beta, y.beta), c)
            }
            (ForceField::Kick(x), ForceField::Kick(y)) if x == y => ForceField::Kick(x.clone()),
            _ => panic!(
                "Error ForceField !!! Mixing different potentials (or two different Kick potentials) is not supported"
            ),
        }
    }
}

/// The precomputed pair kernel of two species, owned (see
/// [`PairRef`] for the evaluations).
#[derive(Debug, Clone, PartialEq)]
pub enum PairPotential {
    /// Lennard-Jones, truncated and shifted or with tail corrections.
    LennardJones(LjKernel),
    /// Wang-Frenkel.
    WangFrenkel(WfKernel),
    /// Morse, truncated and shifted.
    Morse(MorseKernel),
    /// Kick (the pair part).
    Kick(KickKernel),
}

/// The kernels of every pair of species, all of one potential type
/// ([`ForceField::combine`] does not mix types): the kernel of species
/// `i` with species `j` (Lorentz-Berthelot mixed) at `i * nspecies + j`.
/// With one type per table, a loop over pairs can pick the kernel type
/// once instead of per pair.
#[derive(Debug, Clone, PartialEq)]
pub enum Kernels {
    /// Lennard-Jones.
    LennardJones(Vec<LjKernel>),
    /// Wang-Frenkel.
    WangFrenkel(Vec<WfKernel>),
    /// Morse.
    Morse(Vec<MorseKernel>),
    /// Kick.
    Kick(Vec<KickKernel>),
}

/// One kernel of a [`PairTable`], borrowed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PairRef<'a> {
    /// Lennard-Jones.
    LennardJones(&'a LjKernel),
    /// Wang-Frenkel.
    WangFrenkel(&'a WfKernel),
    /// Morse.
    Morse(&'a MorseKernel),
    /// Kick.
    Kick(&'a KickKernel),
}

/// The kernel of every pair of species (see [`Kernels`]), one lookup per
/// pair.
#[derive(Debug, Clone, PartialEq)]
pub struct PairTable {
    nspecies: usize,
    kernels: Kernels,
}

impl PairTable {
    /// The table of the species `components`.
    pub fn new(components: &[Component]) -> PairTable {
        let pairs: Vec<PairPotential> = components
            .iter()
            .flat_map(|a| {
                components
                    .iter()
                    .map(|b| ForceField::combine(&a.force_field, &b.force_field).kernel())
            })
            .collect();
        PairTable {
            nspecies: components.len(),
            kernels: Kernels::of(&pairs),
        }
    }

    /// The number of species.
    pub fn nspecies(&self) -> usize {
        self.nspecies
    }

    /// The kernel of species `i` with species `j`.
    #[inline]
    pub fn pair(&self, i: usize, j: usize) -> PairRef<'_> {
        self.kernels.get(i * self.nspecies + j)
    }

    /// Every kernel, row by row.
    pub fn iter(&self) -> impl Iterator<Item = PairRef<'_>> {
        (0..self.nspecies * self.nspecies).map(|k| self.kernels.get(k))
    }

    /// The kernels by type (the hot loops pick it once, see
    /// `dispatch_kernels!`).
    pub fn kernels(&self) -> &Kernels {
        &self.kernels
    }
}

/// `dispatch_kernels!(table, |kernel_of| { body })`: the body with
/// `kernel_of(si, sj)` the kernel of species `si` with species `sj` as
/// its concrete type (`&LjKernel`, ...). The kernel type is picked once,
/// outside the loops of the body, so the kernel inlines into them. The
/// body is expanded once per kernel type, and per type once for a single
/// species (`kernel_of` ignores the species, which are then not read)
/// and once for several.
macro_rules! dispatch_kernels {
    ($table:expr, |$kernel_of:ident| $body:block) => {{
        let table: &$crate::potentials::PairTable = $table;
        let n = table.nspecies();
        match table.kernels() {
            $crate::potentials::Kernels::LennardJones(v) => {
                $crate::potentials::dispatch_kernels!(@typed n, v, $kernel_of, $body)
            }
            $crate::potentials::Kernels::WangFrenkel(v) => {
                $crate::potentials::dispatch_kernels!(@typed n, v, $kernel_of, $body)
            }
            $crate::potentials::Kernels::Morse(v) => {
                $crate::potentials::dispatch_kernels!(@typed n, v, $kernel_of, $body)
            }
            $crate::potentials::Kernels::Kick(v) => {
                $crate::potentials::dispatch_kernels!(@typed n, v, $kernel_of, $body)
            }
        }
    }};
    (@typed $n:ident, $v:ident, $kernel_of:ident, $body:block) => {{
        if $n == 1 {
            let only = &$v[0];
            let $kernel_of = |_: usize, _: usize| only;
            $body
        } else {
            let $kernel_of = |si: usize, sj: usize| &$v[si * $n + sj];
            $body
        }
    }};
}

pub(crate) use dispatch_kernels;

impl Kernels {
    /// The kernels of `pairs` (row by row), typed by the first of them;
    /// an empty table is Lennard-Jones.
    fn of(pairs: &[PairPotential]) -> Kernels {
        macro_rules! typed {
            ($variant:ident) => {
                Kernels::$variant(
                    pairs
                        .iter()
                        .map(|p| {
                            let PairPotential::$variant(k) = p else {
                                unreachable!(
                                    "ForceField::combine keeps one potential type per table"
                                )
                            };
                            *k
                        })
                        .collect(),
                )
            };
        }
        match pairs.first() {
            None | Some(PairPotential::LennardJones(_)) => typed!(LennardJones),
            Some(PairPotential::WangFrenkel(_)) => typed!(WangFrenkel),
            Some(PairPotential::Morse(_)) => typed!(Morse),
            Some(PairPotential::Kick(_)) => typed!(Kick),
        }
    }

    /// Kernel number `k` (row by row).
    #[inline]
    fn get(&self, k: usize) -> PairRef<'_> {
        match self {
            Kernels::LennardJones(v) => PairRef::LennardJones(&v[k]),
            Kernels::WangFrenkel(v) => PairRef::WangFrenkel(&v[k]),
            Kernels::Morse(v) => PairRef::Morse(&v[k]),
            Kernels::Kick(v) => PairRef::Kick(&v[k]),
        }
    }
}

impl PairRef<'_> {
    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2` (Angstrom^2); the virial is `-r dU/dr`. `(0, 0)` at
    /// and beyond the cut-off.
    #[inline]
    pub fn virial_energy(self, r2: f64) -> (f64, f64) {
        match self {
            PairRef::LennardJones(k) => k.virial_energy(r2),
            PairRef::WangFrenkel(k) => k.virial_energy(r2),
            PairRef::Morse(k) => k.virial_energy(r2),
            PairRef::Kick(k) => k.virial_energy(r2),
        }
    }

    /// The pair virial and energy at the interaction scale `lambda` of
    /// a fractional molecule (the CFC moves): the plain kernel at
    /// `lambda >= 1`, else the Lennard-Jones soft core
    /// ([`LjKernel::virial_energy_lambda`]).
    ///
    /// # Panics
    ///
    /// Below full strength on a potential other than Lennard-Jones (the
    /// input allows fractional molecules only on Lennard-Jones).
    #[inline]
    pub fn virial_energy_lambda(self, r2: f64, lambda: f64) -> (f64, f64) {
        if lambda >= 1.0 {
            return self.virial_energy(r2);
        }
        match self {
            PairRef::LennardJones(k) => k.virial_energy_lambda(r2, lambda),
            _ => panic!("Error CFC !!! Fractional molecules need the Lennard-Jones potential"),
        }
    }

    /// The tail corrections `[energy, virial]` of the pair (see
    /// [`LjKernel::tail`]); `None` without them.
    pub fn tail(self) -> Option<[f64; 2]> {
        match self {
            PairRef::LennardJones(k) => k.tail,
            _ => None,
        }
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(self) -> f64 {
        match self {
            PairRef::LennardJones(k) => k.cutoff(),
            PairRef::WangFrenkel(k) => k.cutoff(),
            PairRef::Morse(k) => k.cutoff(),
            PairRef::Kick(k) => k.cutoff(),
        }
    }

    /// The pair force coefficient, virial and energy `(c, vir, upot)`
    /// in Kelvin at the squared distance `r2` (each kernel's own
    /// `forces_virial_energy`): `c = -dU/dr / r` in K/Angstrom^2, so
    /// the force on one particle of the pair is `c (r_i - r_j)` and
    /// its partner's the mirror; the virial and the energy are the
    /// ones of [`PairRef::virial_energy`] in the same order.
    /// `(0, 0, 0)` at and beyond the cut-off.
    ///
    /// # Panics
    ///
    /// On a Kick potential (no force kernel).
    #[inline]
    pub fn forces_virial_energy(self, r2: f64) -> (f64, f64, f64) {
        match self {
            PairRef::LennardJones(k) => k.forces_virial_energy(r2),
            PairRef::WangFrenkel(k) => k.forces_virial_energy(r2),
            PairRef::Morse(k) => k.forces_virial_energy(r2),
            PairRef::Kick(k) => k.forces_virial_energy(r2),
        }
    }
}

impl PairPotential {
    /// The kernel borrowed, as [`PairTable::pair`] hands it out.
    pub fn as_pair_ref(&self) -> PairRef<'_> {
        match self {
            PairPotential::LennardJones(k) => PairRef::LennardJones(k),
            PairPotential::WangFrenkel(k) => PairRef::WangFrenkel(k),
            PairPotential::Morse(k) => PairRef::Morse(k),
            PairPotential::Kick(k) => PairRef::Kick(k),
        }
    }

    /// See [`PairRef::virial_energy`].
    pub fn virial_energy(&self, r2: f64) -> (f64, f64) {
        self.as_pair_ref().virial_energy(r2)
    }

    /// See [`PairRef::virial_energy_lambda`].
    ///
    /// # Panics
    ///
    /// As [`PairRef::virial_energy_lambda`].
    pub fn virial_energy_lambda(&self, r2: f64, lambda: f64) -> (f64, f64) {
        self.as_pair_ref().virial_energy_lambda(r2, lambda)
    }

    /// See [`PairRef::tail`].
    pub fn tail(&self) -> Option<[f64; 2]> {
        self.as_pair_ref().tail()
    }

    /// See [`PairRef::cutoff`].
    pub fn cutoff(&self) -> f64 {
        self.as_pair_ref().cutoff()
    }

    /// See [`PairRef::forces_virial_energy`].
    ///
    /// # Panics
    ///
    /// As [`PairRef::forces_virial_energy`].
    pub fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        self.as_pair_ref().forces_virial_energy(r2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn combine_uses_lorentz_berthelot_rules() {
        for (ctor, a, b) in [
            (
                ForceField::lennard_jones as fn(f64, f64, f64) -> ForceField,
                ForceField::lennard_jones(4.0, 1.0, 3.0),
                ForceField::lennard_jones(9.0, 3.0, 2.5),
            ),
            (
                ForceField::wang_frenkel,
                ForceField::wang_frenkel(4.0, 1.0, 3.0),
                ForceField::wang_frenkel(9.0, 3.0, 2.5),
            ),
        ] {
            let pair = ForceField::combine(&a, &b);
            assert_eq!(pair, ctor(6.0, 2.0, 2.75));
            assert_eq!(pair, ForceField::combine(&b, &a));
            assert_eq!(ForceField::combine(&a, &a), a);
        }
        // Morse mixes its width like the minimum.
        let pair = ForceField::combine(
            &ForceField::morse(4.0, 3.0, 1.0, 9.0),
            &ForceField::morse(9.0, 4.0, 2.0, 8.0),
        );
        assert_eq!(pair, ForceField::morse(6.0, 3.5, 1.5, 8.5));
        // Mixing potential types is rejected.
        let lj = ForceField::default();
        let wf = ForceField::wang_frenkel(1.0, 1.0, 2.5);
        assert!(std::panic::catch_unwind(|| ForceField::combine(&wf, &lj)).is_err());
    }

    #[test]
    fn the_table_holds_every_species_pair() {
        let component = |name: &str, ff| Component {
            name: name.to_string(),
            mass: 1.0,
            force_field: ff,
        };
        let components = [
            component("Ar", ForceField::lennard_jones(119.8, 3.405, 8.5)),
            component("Xe", ForceField::lennard_jones(229.0, 4.1, 9.0)),
        ];
        let table = PairTable::new(&components);
        assert_eq!(table.nspecies(), 2);
        assert_eq!(
            table.pair(0, 0),
            components[0].force_field.kernel().as_pair_ref()
        );
        assert_eq!(
            table.pair(1, 1),
            components[1].force_field.kernel().as_pair_ref()
        );
        assert_eq!(table.pair(0, 1), table.pair(1, 0));
        let mixed = ForceField::combine(&components[0].force_field, &components[1].force_field);
        assert_eq!(table.pair(0, 1), mixed.kernel().as_pair_ref());
        assert_eq!(table.pair(0, 1).cutoff(), 8.75);
        assert_eq!(table.iter().count(), 4);
        assert!(matches!(table.kernels, Kernels::LennardJones(_)));
    }

    #[test]
    fn the_table_is_typed_by_its_potential() {
        let component = |ff| Component {
            name: "A".to_string(),
            mass: 1.0,
            force_field: ff,
        };
        let wf = PairTable::new(&[component(ForceField::wang_frenkel(1.0, 1.0, 2.5))]);
        assert!(matches!(wf.kernels, Kernels::WangFrenkel(_)));
        let morse = PairTable::new(&[component(ForceField::morse(1.0, 1.0, 1.0, 2.5))]);
        assert!(matches!(morse.kernels, Kernels::Morse(_)));
        assert_eq!(morse.pair(0, 0).cutoff(), 2.5);
    }
}
