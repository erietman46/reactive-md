//! The force pass of the rigid anchor molecules: the site forces, the
//! potential energy and the virials of a [`MoleculeStore`] under the
//! anchor pair potential (`crate::potentials::anchor`), in the form the
//! RATTLE step takes (`FnMut(&MoleculeStore, &mut SiteForces) -> f64`,
//! see [`AnchorForces::force_field`]).
//!
//! **Pairs.** The kernel takes the minimum-image core displacement `R =
//! r_j - r_i` and the patch displacement `s = R + d_j - d_i`, built from
//! that same core image and the unwrapped bond vectors: the patches need
//! no image of their own. The kernel is zero for every pair at a core
//! distance `R >= r_c` (the patches act only below `2a + max(s_hi,
//! z_hi)`, which the kernel keeps inside `r_c`), so the pair search runs
//! over the cores alone with the cut-off `r_c`: no `2a` is added. A box
//! of at least twice `r_c` makes the minimum image of the cores the
//! image of the whole pair. The search is a half Verlet list of the
//! cores (`crate::neighbors`: every pair once) of radius `r_c + skin`,
//! and without a list (a box too small for it) a pass over all pairs.
//!
//! **Freshness.** The list holds every pair within `r_c` while no core
//! is half the skin from its position at the rebuild
//! (`VerletList::md_policy`). Every pass takes the sum of the largest
//! per-axis core drifts of the time steps since the pass before
//! ([`MoleculeStore::core_drift_since_forces`]); `sqrt(3)` times their
//! sum since the rebuild bounds the net displacement of every core, so
//! the pass measures the net displacements (one pass over the cores)
//! and rebuilds only once that bound reaches half the skin. A pass
//! without a step in between (the energy of a state put back) adds
//! nothing. Right after a pass the list holds every pair within its
//! radius less twice that bound, at least `r_c`: the clusters sampler
//! searches its bonds there ([`AnchorForces::list_reach`],
//! [`AnchorForces::for_each_listed_pair`]) rather than keeping a list
//! of its own.
//!
//! **Virials.** With `F_j = f_j,core + f_j,patch = -(f_core + f_patch)`
//! the force of the pair on molecule `j`, the pass accumulates the core
//! virial `W_core = sum_pairs R ⊗ F_j`: the derivative `-dU/de` of the
//! energy under the affine deformation `x -> (1 + e) x` of the cores, the
//! bonds fixed. The other two follow per molecule from the site forces
//! (`F_i` the force on molecule `i`, `f_p,i` on its patch, `e_i = (m_p /
//! m) d_i` the COM relative to the core):
//!
//! ```text
//! W_mol  = sum_pairs R_com ⊗ F_j                   = W_core + sum_i e_i ⊗ F_i
//! W_site = sum_pairs (R ⊗ f_j,core + s ⊗ f_j,patch) = W_core + sum_i d_i ⊗ f_p,i
//! ```
//!
//! with `R_com = R + e_j - e_i`: the pair terms `(e_j - e_i) ⊗ F_j` and
//! `(d_j - d_i) ⊗ f_j,patch` collect per molecule, as the force of `j`
//! on `i` is the negative of that of `i` on `j`. `W_mol` deforms the COMs
//! with the bonds fixed (the molecular pressure), `W_site` every site,
//! the bonds included (the site pressure, which adds the constraint
//! virial); both are the virials of `crate::md::pressure`. Neither is
//! symmetric: the patch forces exert torques. Their traces follow the
//! convention of `crate::energy::forces` (`-R dU/dR` per pair, positive
//! for repulsion). Units: Kelvin.

use super::molecules::{MoleculeStore, SiteForces, add_scaled};
use crate::neighbors::{Lattice, SQRT_3, VerletList};
use crate::potentials::Anchor;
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
    /// `W_mol`: the COMs deformed, the bonds fixed.
    pub molecular: Tensor,
    /// `W_site`: every site deformed, the bonds included.
    pub site: Tensor,
}

impl Virials {
    /// The virials of the core virial `core` of a pass and its site
    /// forces `forces` on the molecules of `store`.
    fn of(core: Tensor, store: &MoleculeStore, forces: &SiteForces) -> Virials {
        let (mut molecular, mut site) = (core, core);
        for (i, &d) in store.bonds().iter().enumerate() {
            let model = store.model(i);
            let com = d.map(|x| x * model.patch_mass / model.mass());
            let total = add_scaled(forces.core[i], 1.0, forces.patch[i]);
            add_outer(&mut molecular, com, total);
            add_outer(&mut site, d, forces.patch[i]);
        }
        Virials { molecular, site }
    }
}

/// What a pass sums besides the forces.
#[derive(Debug, Default)]
struct Sums {
    energy: f64,
    core_virial: Tensor,
}

/// The force pass of the anchor potential with its neighbor list of the
/// cores and the core virial of its last pass.
#[derive(Debug, Clone)]
pub struct AnchorForces {
    kernel: Anchor,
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
    /// `W_core` of the last pass.
    core_virial: Tensor,
}

impl AnchorForces {
    /// The force pass of `kernel` with a neighbor list of skin `skin`
    /// Angstrom.
    pub fn new(kernel: Anchor, skin: f64) -> AnchorForces {
        AnchorForces {
            kernel,
            cutoff2: kernel.cutoff() * kernel.cutoff(),
            skin,
            list: VerletList::default(),
            listed: 0,
            drift_bound: 0.0,
            core_virial: Tensor::default(),
        }
    }

    /// The pair kernel.
    pub fn kernel(&self) -> &Anchor {
        &self.kernel
    }

    /// The list rebuilds since the last [`AnchorForces::reset_rebuilds`].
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

    /// The force pass as the force field of
    /// [`MoleculeStore::rattle_step`] and
    /// [`MoleculeStore::compute_site_forces`].
    pub fn force_field(&mut self) -> impl FnMut(&MoleculeStore, &mut SiteForces) -> f64 + '_ {
        |store, forces| self.add_forces(store, forces)
    }

    /// Add the site forces of the molecules of `store` to `forces` (one
    /// per molecule, zero on entry) and return the potential energy in
    /// Kelvin; keeps the core virial for [`AnchorForces::virials`].
    pub fn add_forces(&mut self, store: &MoleculeStore, forces: &mut SiteForces) -> f64 {
        self.refresh_list(store);
        let sums = if self.list.valid {
            self.list_pass(store, forces)
        } else {
            self.all_pairs_pass(store, forces)
        };
        self.core_virial = sums.core_virial;
        sums.energy
    }

    /// The virials of the last pass, which filled the forces of `store`.
    pub fn virials(&self, store: &MoleculeStore) -> Virials {
        Virials::of(self.core_virial, store, store.forces())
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
    /// list (none without a list); [`AnchorForces::list_reach`] says how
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
        let mut forces = SiteForces::default();
        forces.reset(store.len());
        let sums = self.all_pairs_pass(store, &mut forces);
        (sums.energy, Virials::of(sums.core_virial, store, &forces))
    }

    /// Rebuild the list when the cores may have left its skin (see the
    /// module documentation) or the molecules changed.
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
    fn list_pass(&self, store: &MoleculeStore, forces: &mut SiteForces) -> Sums {
        let (cores, bonds, spacing) = (store.cores(), store.bonds(), store.spacing());
        let mut sums = Sums::default();
        for (i, (&q_i, &d_i)) in cores.iter().zip(bonds).enumerate() {
            let (mut core, mut patch) = ([0.0; 3], [0.0; 3]);
            for &j in self.list.neighbors_of(i) {
                let j = j as usize;
                let r = fixed_displacement(cores[j], q_i, spacing);
                let (f_core, f_patch) = self.pair(r, d_i, j, bonds[j], forces, &mut sums);
                core = add_scaled(core, 1.0, f_core);
                patch = add_scaled(patch, 1.0, f_patch);
            }
            forces.core[i] = add_scaled(forces.core[i], 1.0, core);
            forces.patch[i] = add_scaled(forces.patch[i], 1.0, patch);
        }
        sums
    }

    /// Every pair `i < j`.
    fn all_pairs_pass(&self, store: &MoleculeStore, forces: &mut SiteForces) -> Sums {
        let (cores, bonds, spacing) = (store.cores(), store.bonds(), store.spacing());
        let mut sums = Sums::default();
        for (i, (&q_i, &d_i)) in cores.iter().zip(bonds).enumerate() {
            let (mut core, mut patch) = ([0.0; 3], [0.0; 3]);
            for j in i + 1..cores.len() {
                let r = fixed_displacement(cores[j], q_i, spacing);
                let (f_core, f_patch) = self.pair(r, d_i, j, bonds[j], forces, &mut sums);
                core = add_scaled(core, 1.0, f_core);
                patch = add_scaled(patch, 1.0, f_patch);
            }
            forces.core[i] = add_scaled(forces.core[i], 1.0, core);
            forces.patch[i] = add_scaled(forces.patch[i], 1.0, patch);
        }
        sums
    }

    /// The pair of molecule `i` (bond `d_i`) and molecule `j` (bond
    /// `d_j`) at the core displacement `r = r_j - r_i`: its forces on
    /// the core and the patch of `i` are returned, their negatives added
    /// to the sites of `j` in `forces`, its energy and core virial to
    /// `sums`. Zero at and beyond the cut-off.
    #[inline]
    fn pair(
        &self,
        r: [f64; 3],
        d_i: [f64; 3],
        j: usize,
        d_j: [f64; 3],
        forces: &mut SiteForces,
        sums: &mut Sums,
    ) -> ([f64; 3], [f64; 3]) {
        if norm2(r) >= self.cutoff2 {
            return ([0.0; 3], [0.0; 3]);
        }
        let s = add_scaled(add_scaled(r, 1.0, d_j), -1.0, d_i);
        let pair = self.kernel.forces_virial_energy_sites(r, s);
        let on_j = add_scaled(pair.f_core, 1.0, pair.f_patch).map(|f| -f);
        sums.energy += pair.upot;
        add_outer(&mut sums.core_virial, r, on_j);
        forces.core[j] = add_scaled(forces.core[j], -1.0, pair.f_core);
        forces.patch[j] = add_scaled(forces.patch[j], -1.0, pair.f_patch);
        (pair.f_core, pair.f_patch)
    }
}

#[cfg(test)]
mod tests;
