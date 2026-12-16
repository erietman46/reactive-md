//! The force pass of the patchy monomers: the centre forces, the
//! generalized forces on the orientations, the potential energy and the
//! virials of a [`MoleculeStore`] under the PatchyLJ pair potential
//! ([`PatchyLj`], `crate::potentials::patchy_lj`), in the form the time
//! step takes (`FnMut(&MoleculeStore, &mut MonomerForces) -> f64`, see
//! [`PatchyForces::force_field`]).
//!
//! **Forces.** The kernel takes the minimum-image centre displacement
//! `R = c_j - c_i` and the orientations `n_i`, `n_j` and returns the
//! force `f` on centre `i` (`-f` on `j`) and the generalized forces `t_i
//! = -dU/dn_i`, `t_j = -dU/dn_j` on the orientations; the pass sums them
//! per monomer into [`MonomerForces`] (the torque is `n x t`,
//! [`MoleculeStore::torque`]).
//!
//! **Pairs.** The kernel is zero for every pair at a centre distance
//! `R >= r_c`, so the pair search runs over the centres with the cut-off
//! `r_c`. The search is a half Verlet list of the centres
//! (`crate::neighbors`: every pair once) of radius `r_c + skin`, and
//! without a list (a box too small for it) a pass over all pairs.
//!
//! **Freshness.** The list holds every pair within `r_c` while no centre
//! is half the skin from its position at the rebuild
//! (`VerletList::md_policy`). Every pass takes the sum of the largest
//! per-axis centre drifts of the time steps since the pass before
//! ([`MoleculeStore::core_drift_since_forces`]); `sqrt(3)` times their
//! sum since the rebuild bounds the net displacement of every centre, so
//! the pass rebuilds only once that bound reaches half the skin. Right
//! after a pass the list holds every pair within its radius less twice
//! that bound, at least `r_c`: the clusters sampler searches its bonds
//! there ([`PatchyForces::list_reach`],
//! [`PatchyForces::for_each_listed_pair`]).
//!
//! **Virials.** With `f = f_core + f_patch` the force of the pair on
//! centre `i` (`f_core = (1 - w) (U_0'/R) R` the Lennard-Jones core
//! suppressed by the bond weight `w`, `f_patch` the bond term with the
//! radial force `w U_b'` and the angular forces), the pass accumulates
//!
//! ```text
//! W_mol   = sum_pairs R ⊗ (-f) + W_offset = W_LJ + W_patch + W_offset
//! W_LJ    = -sum_pairs R ⊗ f_core = -sum (1 - w) (U_0' / R) R ⊗ R ("core" term)
//! W_patch = sum_pairs R ⊗ (-f_patch)                            ("patch" term)
//! W_offset = sum_i h_i n_i ⊗ F_i                                ("offset" term)
//! ```
//!
//! `W_mol = sum_i x_i ⊗ F_i` with the centres of mass `x_i = c_i + h_i
//! n_i`: `R` is the separation of the Lennard-Jones centres, and
//! `W_offset` adds the offset `h_i` of the centre of mass along the patch
//! (the core-and-dummy form, `crate::md::molecules`; `F_i` the total
//! force on molecule `i`); it vanishes when the centres are the centres
//! of mass. Its average vanishes in equilibrium (`<n_i . F_i> = 0`), so it
//! changes the instantaneous stress, not the mean pressure.
//! `W_mol` is the virial of the pressure (`crate::md::pressure`). `W_LJ`
//! is symmetric; `W_patch` is not (the bond term exerts torques). The
//! traces follow the convention of `crate::energy::forces` (`-R dU/dR`
//! per pair, positive for repulsion). Units: Kelvin.

use super::molecules::{MoleculeStore, MonomerForces, add_scaled};
use crate::neighbors::{Lattice, SQRT_3, VerletList};
use crate::potentials::{GeneralizedPair, PatchyLj};
use crate::system::{fixed_displacement, norm2};

/// A 3 x 3 tensor, row by row.
pub type Tensor = [[f64; 3]; 3];

/// `t += a ⊗ b`.
#[inline]
pub(super) fn add_outer(t: &mut Tensor, a: [f64; 3], b: [f64; 3]) {
    for (row, &x) in t.iter_mut().zip(&a) {
        *row = add_scaled(*row, x, b);
    }
}

/// The trace of `t`.
pub fn trace(t: &Tensor) -> f64 {
    t[0][0] + t[1][1] + t[2][2]
}

/// The virial tensors of a force pass in Kelvin (see the module
/// documentation).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Virials {
    /// `W_mol = W_LJ + W_patch + W_offset`: the virial of the pressure.
    pub molecular: Tensor,
    /// `W_LJ`: the Lennard-Jones term of the centres ("core").
    pub lennard_jones: Tensor,
    /// `W_patch`: the bond term ("patch").
    pub patch: Tensor,
    /// `W_offset = sum_i h_i n_i ⊗ F_i`: the centres of mass `c + h n`
    /// off the Lennard-Jones centres (the core-and-dummy form); zero
    /// when every centre is its centre of mass.
    pub offset: Tensor,
}

impl Virials {
    /// The virials of the sums of a pass.
    fn of(sums: &Sums) -> Virials {
        let [xx, yy, zz, xy, xz, yz] = sums.lennard_jones;
        let lennard_jones = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]];
        Virials {
            molecular: std::array::from_fn(|k| {
                std::array::from_fn(|l| lennard_jones[k][l] + sums.patch[k][l] + sums.offset[k][l])
            }),
            lennard_jones,
            patch: sums.patch,
            offset: sums.offset,
        }
    }
}

/// What a pass sums besides the forces. The Lennard-Jones virial
/// `-u'(R)/R R ⊗ R` is symmetric: its six components (xx, yy, zz, xy, xz,
/// yz). The patch virial `R ⊗ (-f_patch)` is summed only over the pairs
/// with a bond term, the few with facing patches within the bond reach.
#[derive(Debug, Default, Clone, Copy)]
struct Sums {
    energy: f64,
    lennard_jones: [f64; 6],
    patch: Tensor,
    offset: Tensor,
}

impl Sums {
    /// Add `W_offset = sum_i h_i n_i ⊗ F_i` of the complete forces
    /// `forces` of `store` (nothing when no centre is off its centre of
    /// mass).
    fn add_offset(&mut self, store: &MoleculeStore, forces: &MonomerForces) {
        for i in 0..store.len() {
            let h = store.core_offset(i);
            if h != 0.0 {
                add_outer(
                    &mut self.offset,
                    store.orientation(i).map(|x| h * x),
                    forces.centre[i],
                );
            }
        }
    }
}

/// The force pass of the PatchyLJ potential with its neighbor list of
/// the centres and the virials of its last pass.
#[derive(Debug, Clone)]
pub struct PatchyForces {
    kernel: PatchyLj,
    /// `r_c^2`: the pairs a pass hands to the kernel.
    cutoff2: f64,
    /// The list skin in Angstrom.
    skin: f64,
    list: VerletList,
    /// The molecules the list was built for.
    listed: usize,
    /// An upper bound of the net displacement of every core since the
    /// list was built (see the module documentation).
    drift_bound: f64,
    /// The sums of the last pass.
    sums: Sums,
}

impl PatchyForces {
    /// The force pass of `kernel` with a neighbor list of skin `skin`
    /// Angstrom.
    pub fn new(kernel: PatchyLj, skin: f64) -> PatchyForces {
        PatchyForces {
            kernel,
            cutoff2: kernel.cutoff() * kernel.cutoff(),
            skin,
            list: VerletList::default(),
            listed: 0,
            drift_bound: 0.0,
            sums: Sums::default(),
        }
    }

    /// The pair potential.
    pub fn kernel(&self) -> &PatchyLj {
        &self.kernel
    }

    /// The list rebuilds since the last [`PatchyForces::reset_rebuilds`].
    pub fn rebuilds(&self) -> usize {
        self.list.rebuilds
    }

    /// Start counting the list rebuilds from 0.
    pub fn reset_rebuilds(&mut self) {
        self.list.rebuilds = 0;
    }

    /// Mark the list for a rebuild: the molecules moved other than by
    /// the time steps (a configuration put back).
    pub fn invalidate(&mut self) {
        self.list.invalidate();
    }

    /// The force pass as the force field of [`MoleculeStore::md_step`]
    /// and [`MoleculeStore::compute_forces`].
    pub fn force_field(&mut self) -> impl FnMut(&MoleculeStore, &mut MonomerForces) -> f64 + '_ {
        |store, forces| self.add_forces(store, forces)
    }

    /// Add the centre and orientation forces of the monomers of `store`
    /// to `forces` (one per monomer, zero on entry) and return the potential energy in
    /// Kelvin; keeps the virials for [`PatchyForces::virials`].
    pub fn add_forces(&mut self, store: &MoleculeStore, forces: &mut MonomerForces) -> f64 {
        self.refresh_list(store);
        let mut sums = if self.list.valid {
            self.list_pass(store, forces)
        } else {
            self.all_pairs_pass(store, forces)
        };
        sums.add_offset(store, forces);
        self.sums = sums;
        sums.energy
    }

    /// The virials of the last pass, which filled the forces of `store`.
    pub fn virials(&self, _store: &MoleculeStore) -> Virials {
        Virials::of(&self.sums)
    }

    /// The distance within which the half list holds every pair of the
    /// cores of `store`: the list radius less twice the drift bound, as
    /// no core has moved further since the rebuild. 0 when the list was
    /// not built for the current positions: no list (a box too small for
    /// one), another molecule count, or a time step since the last pass.
    pub fn list_reach(&self, store: &MoleculeStore) -> f64 {
        let current =
            self.list.valid && self.listed == store.len() && store.core_drift_since_forces() <= 0.0;
        if current {
            self.list.radius - 2.0 * self.drift_bound
        } else {
            0.0
        }
    }

    /// Call `pair(i, j)` once for every pair of molecules in the half
    /// list (none without a list); [`PatchyForces::list_reach`] says how
    /// far it reaches.
    pub fn for_each_listed_pair(&self, mut pair: impl FnMut(usize, usize)) {
        if !self.list.valid {
            return;
        }
        for i in 0..self.listed {
            for &j in self.list.neighbors_of(i) {
                pair(i, j as usize);
            }
        }
    }

    /// The potential energy and the virials of `store` from a pass over
    /// all pairs, without the list: the reference of the running values.
    pub fn full_scan(&self, store: &MoleculeStore) -> (f64, Virials) {
        let mut forces = MonomerForces::default();
        forces.reset(store.len());
        let mut sums = self.all_pairs_pass(store, &mut forces);
        sums.add_offset(store, &forces);
        (sums.energy, Virials::of(&sums))
    }

    /// Rebuild the list when the centres may have left its skin (see the
    /// module documentation) or the monomers changed.
    fn refresh_list(&mut self, store: &MoleculeStore) {
        self.drift_bound += SQRT_3 * store.core_drift_since_forces();
        if self.listed != store.len() {
            self.list.invalidate();
        } else if self.list.valid && self.drift_bound < self.list.threshold {
            return;
        }
        let lattice = Lattice {
            points: store.cores(),
            spacing: store.spacing(),
            bl: store.length(),
        };
        self.list.note_net_drift(lattice);
        let policy = VerletList::md_policy(self.kernel.cutoff(), store.length(), self.skin);
        self.list.ensure(lattice, policy, true, true);
        self.drift_bound = self.list.displacement_max;
        self.listed = store.len();
    }

    /// The pairs of the half list.
    fn list_pass(&self, store: &MoleculeStore, forces: &mut MonomerForces) -> Sums {
        let mut sums = Sums::default();
        for i in 0..store.len() {
            for &j in self.list.neighbors_of(i) {
                monomer_pair(&self.kernel, store, i, j as usize, forces, &mut sums);
            }
        }
        sums
    }

    /// Every pair `i < j`.
    fn all_pairs_pass(&self, store: &MoleculeStore, forces: &mut MonomerForces) -> Sums {
        let mut sums = Sums::default();
        for i in 0..store.len() {
            for j in i + 1..store.len() {
                monomer_pair(&self.kernel, store, i, j, forces, &mut sums);
            }
        }
        sums
    }

    /// The pair energy in Kelvin of monomers `i` and `j` of `store`.
    pub fn pair_energy(&self, store: &MoleculeStore, i: usize, j: usize) -> f64 {
        let r = fixed_displacement(store.cores()[j], store.cores()[i], store.spacing());
        self.kernel
            .energy(r, store.orientation(i), store.orientation(j))
    }

    /// The bond weight `phi` of the pair `i`, `j` of `store` (see
    /// [`PatchyLj::bond_weight`]).
    pub fn pair_bond_weight(&self, store: &MoleculeStore, i: usize, j: usize) -> f64 {
        let r = fixed_displacement(store.cores()[j], store.cores()[i], store.spacing());
        self.kernel
            .bond_weight(r, store.orientation(i), store.orientation(j))
    }

    /// The energy and generalized forces of the pair `i`, `j` of `store`
    /// (zero at and beyond the cut-off, see
    /// [`PatchyLj::generalized_forces`]), with the centre
    /// displacement `R = c_j - c_i`.
    #[inline]
    pub fn generalized_pair(
        &self,
        store: &MoleculeStore,
        i: usize,
        j: usize,
    ) -> (GeneralizedPair, [f64; 3]) {
        let r = fixed_displacement(store.cores()[j], store.cores()[i], store.spacing());
        if norm2(r) >= self.cutoff2 {
            return (GeneralizedPair::default(), r);
        }
        let g = self
            .kernel
            .generalized_forces(r, store.orientation(i), store.orientation(j));
        (g, r)
    }
}

/// The PatchyLJ pair of monomers `i` and `j` of `store` with the kernel
/// `kernel`: its forces on the centres and orientations are added to
/// `forces`, its energy and virials to `sums`.
#[inline]
fn monomer_pair(
    kernel: &PatchyLj,
    store: &MoleculeStore,
    i: usize,
    j: usize,
    forces: &mut MonomerForces,
    sums: &mut Sums,
) {
    let r = fixed_displacement(store.cores()[j], store.cores()[i], store.spacing());
    let t = kernel.pair(r, store.orientation(i), store.orientation(j));
    sums.energy += t.upot;
    let c = -t.u_r_over_r;
    let lj = &mut sums.lennard_jones;
    lj[0] += c * r[0] * r[0];
    lj[1] += c * r[1] * r[1];
    lj[2] += c * r[2] * r[2];
    lj[3] += c * r[0] * r[1];
    lj[4] += c * r[0] * r[2];
    lj[5] += c * r[1] * r[2];
    let mut f = r.map(|x| t.u_r_over_r * x);
    if t.bonded {
        f = add_scaled(f, 1.0, t.f_patch);
        forces.orientation[i] = add_scaled(forces.orientation[i], 1.0, t.t_i);
        forces.orientation[j] = add_scaled(forces.orientation[j], 1.0, t.t_j);
        add_outer(&mut sums.patch, r, t.f_patch.map(|x| -x));
    }
    forces.centre[i] = add_scaled(forces.centre[i], 1.0, f);
    forces.centre[j] = add_scaled(forces.centre[j], -1.0, f);
}

#[cfg(test)]
mod tests;
