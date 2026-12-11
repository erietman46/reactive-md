//! The force pass of the rigid rods: the bead forces, the potential
//! energy and the virials of a [`MoleculeStore`] under its pair potential
//! ([`RodPotential`]: KickAnchored, `crate::potentials::kick_anchored`,
//! or PatchyLJ, `crate::potentials::patchy_lj`), in the form the RATTLE
//! step takes (`FnMut(&MoleculeStore, &mut SiteForces) -> f64`, see
//! [`AnchorForces::force_field`]). A pass picks the model once and runs
//! its kernel in the loops over the pairs.
//!
//! The rest of this documentation is the KickAnchored pass; PatchyLJ
//! differs in the forces only: the kernel returns the force `f` on
//! centre `i` (`-f` on `j`) and the generalized forces `t_i`, `t_j` on
//! the orientations `e = D / 2l`, which are linear in the beads, so
//! bead `A` takes `f/2 + t/2l` and bead `B` `f/2 - t/2l`. Its "core"
//! virial is that of the Lennard-Jones core `U_0` of the centres, its
//! "patch" virial the site virial of the bond term (symmetric), and
//! `W_mol - W_LJ` the centre forces of the bond term (`R ⊗ (-f_bond)`).
//!
//! **Virtual sites.** The kernel takes the minimum-image centre
//! displacement `R = c_j - c_i` and the anchor displacement `s = R + d
//! (e_j - e_i)`, built from that same centre image and the unwrapped rod
//! vectors (`e = D / 2l`): the anchors need no image of their own. It
//! returns the forces on the centre (`f_c`) and the anchor (`f_a`) of
//! `i`. Both virtual sites are fixed linear combinations of the beads,
//! `c = (A + B)/2` and `a = lambda_A A + lambda_B B` with `lambda_{A,B} =
//! (1 +- d/l)/2`, so their forces spread exactly onto the beads:
//!
//! ```text
//! f_A = f_c / 2 + lambda_A f_a,      f_B = f_c / 2 + lambda_B f_a.
//! ```
//!
//! **Pairs.** The kernel is zero for every pair at a centre distance
//! `R >= r_c`, so the pair search runs over the centres alone with the
//! cut-off `r_c`. A box of at least twice `r_c` makes the minimum image
//! of the centres the image of the whole pair. The search is a half
//! Verlet list of the centres (`crate::neighbors`: every pair once) of
//! radius `r_c + skin`, and without a list (a box too small for it) a
//! pass over all pairs.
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
//! there ([`AnchorForces::list_reach`],
//! [`AnchorForces::for_each_listed_pair`]).
//!
//! **Virials.** With `F_j = -(f_c + f_a)` the force of the pair on
//! molecule `j`, the pass accumulates three tensors:
//!
//! ```text
//! W_mol    = sum_pairs R ⊗ F_j              (the centres are the COMs)
//! W_LJ     = -sum_pairs R ⊗ f_c = -sum (u_R / R) R ⊗ R      ("core" term)
//! W_anchor = -sum_pairs s ⊗ f_a = -sum (u_s / s) s ⊗ s      ("patch" term)
//! ```
//!
//! `W_mol` deforms the COMs with the rods fixed (the molecular pressure);
//! `W_site = W_LJ + W_anchor` is the site-based intermolecular virial of
//! the virtual sites (eq. 24-25 of the roadmap), equal to that of the
//! beads, `W_site - W_mol = sum_i D_i ⊗ (f_A - f_B)/2 = sum_i d e_i ⊗
//! f_a,i`. Both are the virials of `crate::md::pressure`. `W_LJ` and
//! `W_anchor` are symmetric; `W_mol` is not (the anchor forces exert
//! torques). Their traces follow the convention of
//! `crate::energy::forces` (`-R dU/dR` per pair, positive for
//! repulsion). Units: Kelvin.

use super::molecules::{MoleculeStore, SiteForces, add_scaled};
use crate::neighbors::{Lattice, SQRT_3, VerletList};
use crate::potentials::{AnchorPair, GeneralizedPair, KickAnchored, PatchyLj, RodPotential};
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
    /// `W_mol`: the COMs deformed, the rods fixed.
    pub molecular: Tensor,
    /// `W_site = W_LJ + W_anchor`: every virtual site deformed.
    pub site: Tensor,
    /// `W_LJ`: the Lennard-Jones term of the centres ("core").
    pub lennard_jones: Tensor,
    /// `W_anchor`: the bond-correction term of the anchors ("patch").
    pub anchor: Tensor,
}

impl Virials {
    /// The virials of the sums of a pass.
    fn of(sums: &Sums) -> Virials {
        let [xx, yy, zz, xy, xz, yz] = sums.lennard_jones;
        let lennard_jones = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]];
        let plus = |a: &Tensor, b: &Tensor| -> Tensor {
            std::array::from_fn(|k| std::array::from_fn(|l| a[k][l] + b[k][l]))
        };
        Virials {
            molecular: plus(&lennard_jones, &sums.cross),
            site: plus(&lennard_jones, &sums.anchor),
            lennard_jones,
            anchor: sums.anchor,
        }
    }
}

/// What a pass sums besides the forces. The Lennard-Jones virial
/// `-u'(R)/R R ⊗ R` is symmetric: its six components (xx, yy, zz, xy, xz,
/// yz). The anchor virial `s ⊗ (-f_patch)` and the cross term
/// `R ⊗ (-f_patch)` of the molecular virial `W_mol = W_LJ + R ⊗
/// (-f_patch)` are summed only over the bonded pairs, the few with
/// `s < s_c`.
#[derive(Debug, Default, Clone, Copy)]
struct Sums {
    energy: f64,
    lennard_jones: [f64; 6],
    anchor: Tensor,
    cross: Tensor,
}

/// The weight `lambda_A = (1 + d/l)/2` of bead `A` in the anchor of a rod
/// of bead distance `rod_length` at the anchor offset `d`.
#[inline]
fn anchor_weight(d: f64, rod_length: f64) -> f64 {
    0.5 + d / rod_length
}

/// The forces on beads `A` and `B` of the centre force `f_c` and the
/// anchor force `f_a`, `lambda_A` the anchor weight of bead `A`.
#[inline]
pub fn spread_onto_beads(f_c: [f64; 3], f_a: [f64; 3], lambda_a: f64) -> ([f64; 3], [f64; 3]) {
    let lambda_b = 1.0 - lambda_a;
    (
        std::array::from_fn(|k| 0.5 * f_c[k] + lambda_a * f_a[k]),
        std::array::from_fn(|k| 0.5 * f_c[k] + lambda_b * f_a[k]),
    )
}

/// The force pass of a rod potential with its neighbor list of the
/// centres and the virials of its last pass.
#[derive(Debug, Clone)]
pub struct AnchorForces {
    kernel: RodPotential,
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

impl AnchorForces {
    /// The force pass of `kernel` with a neighbor list of skin `skin`
    /// Angstrom.
    pub fn new(kernel: impl Into<RodPotential>, skin: f64) -> AnchorForces {
        let kernel = kernel.into();
        AnchorForces {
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
    pub fn kernel(&self) -> &RodPotential {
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

    /// Add the bead forces of the molecules of `store` to `forces` (one
    /// per molecule, zero on entry) and return the potential energy in
    /// Kelvin; keeps the virials for [`AnchorForces::virials`].
    pub fn add_forces(&mut self, store: &MoleculeStore, forces: &mut SiteForces) -> f64 {
        self.refresh_list(store);
        let sums = if self.list.valid {
            self.list_pass(store, forces)
        } else {
            self.all_pairs_pass(store, forces)
        };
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
        (sums.energy, Virials::of(&sums))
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
        match &self.kernel {
            RodPotential::KickAnchored(k) => {
                self.list_pass_with(store, forces, |i, j, f, sums, on_i| {
                    self.pair(k, store, i, j, f, sums, on_i);
                })
            }
            RodPotential::PatchyLj(k) => {
                self.list_pass_with(store, forces, |i, j, f, sums, on_i| {
                    patchy_pair(k, store, i, j, f, sums, on_i);
                })
            }
        }
    }

    /// The pairs of the half list with the pair function `pair`.
    #[inline]
    fn list_pass_with(
        &self,
        store: &MoleculeStore,
        forces: &mut SiteForces,
        mut pair: impl FnMut(usize, usize, &mut SiteForces, &mut Sums, &mut Accumulated),
    ) -> Sums {
        let mut sums = Sums::default();
        let d = self.kernel.anchor_offset();
        for i in 0..store.len() {
            let mut on_i = Accumulated::default();
            for &j in self.list.neighbors_of(i) {
                pair(i, j as usize, forces, &mut sums, &mut on_i);
            }
            on_i.add_to(store, i, d, forces);
        }
        sums
    }

    /// Every pair `i < j`.
    fn all_pairs_pass(&self, store: &MoleculeStore, forces: &mut SiteForces) -> Sums {
        match &self.kernel {
            RodPotential::KickAnchored(k) => {
                self.all_pairs_pass_with(store, forces, |i, j, f, sums, on_i| {
                    self.pair(k, store, i, j, f, sums, on_i);
                })
            }
            RodPotential::PatchyLj(k) => {
                self.all_pairs_pass_with(store, forces, |i, j, f, sums, on_i| {
                    patchy_pair(k, store, i, j, f, sums, on_i);
                })
            }
        }
    }

    /// Every pair `i < j` with the pair function `pair`.
    fn all_pairs_pass_with(
        &self,
        store: &MoleculeStore,
        forces: &mut SiteForces,
        mut pair: impl FnMut(usize, usize, &mut SiteForces, &mut Sums, &mut Accumulated),
    ) -> Sums {
        let mut sums = Sums::default();
        let d = self.kernel.anchor_offset();
        for i in 0..store.len() {
            let mut on_i = Accumulated::default();
            for j in i + 1..store.len() {
                pair(i, j, forces, &mut sums, &mut on_i);
            }
            on_i.add_to(store, i, d, forces);
        }
        sums
    }

    /// The centre displacement `R = c_j - c_i` (minimum image) and the
    /// patch-site displacement `s = R + p (e_j - e_i)` of molecules `i`
    /// and `j` of `store` (`p` the patch offset of the potential: the
    /// KickAnchored anchor offset `d`, half the PatchyLJ bond length).
    #[inline]
    pub fn pair_displacements(
        &self,
        store: &MoleculeStore,
        i: usize,
        j: usize,
    ) -> ([f64; 3], [f64; 3]) {
        let r = fixed_displacement(store.cores()[j], store.cores()[i], store.spacing());
        let d = self.kernel.patch_offset();
        let (e_i, e_j) = (store.orientation(i), store.orientation(j));
        (r, std::array::from_fn(|k| r[k] + d * (e_j[k] - e_i[k])))
    }

    /// The pair energy in Kelvin of molecules `i` and `j` of `store`.
    pub fn pair_energy(&self, store: &MoleculeStore, i: usize, j: usize) -> f64 {
        let r = fixed_displacement(store.cores()[j], store.cores()[i], store.spacing());
        self.kernel
            .energy(r, store.orientation(i), store.orientation(j))
    }

    /// The bond weight of the pair `i`, `j` of `store` (see
    /// [`RodPotential::bond_weight`]).
    pub fn pair_bond_weight(&self, store: &MoleculeStore, i: usize, j: usize) -> Option<f64> {
        let r = fixed_displacement(store.cores()[j], store.cores()[i], store.spacing());
        self.kernel
            .bond_weight(r, store.orientation(i), store.orientation(j))
    }

    /// The energy and virtual-site forces of the KickAnchored pair `i`,
    /// `j` of `store` (zero at and beyond the cut-off), with its
    /// displacements.
    ///
    /// # Panics
    ///
    /// For a potential other than KickAnchored.
    #[inline]
    pub fn pair_terms(
        &self,
        store: &MoleculeStore,
        i: usize,
        j: usize,
    ) -> (AnchorPair, [f64; 3], [f64; 3]) {
        let kernel = self
            .kernel
            .kick_anchored()
            .expect("pair_terms: the virtual-site forces of KickAnchored");
        let (r, s) = self.pair_displacements(store, i, j);
        if norm2(r) >= self.cutoff2 {
            return (AnchorPair::default(), r, s);
        }
        (kernel.forces_virial_energy_sites(r, s), r, s)
    }

    /// The energy and generalized forces of the pair `i`, `j` of `store`
    /// (zero at and beyond the cut-off, see
    /// [`RodPotential::generalized_forces`]), with the centre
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

    /// The velocity `v_c + d (v_A - v_B) / 2l` of the anchor of molecule
    /// `i` of `store` (KickAnchored; the centre velocity for a potential
    /// without an anchor).
    pub fn anchor_velocity(&self, store: &MoleculeStore, i: usize) -> [f64; 3] {
        let factor = self.kernel.anchor_offset() / store.model(i).rod_length;
        let (va, vb) = (store.velocity_a(i), store.velocity_b(i));
        std::array::from_fn(|k| 0.5 * (va[k] + vb[k]) + factor * (va[k] - vb[k]))
    }

    /// The KickAnchored pair of molecules `i` and `j`: its virtual-site
    /// forces on `i` are added to `on_i`, those on `j` spread onto the
    /// beads of `j` in `forces`, its energy and virials to `sums`.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn pair(
        &self,
        kernel: &KickAnchored,
        store: &MoleculeStore,
        i: usize,
        j: usize,
        forces: &mut SiteForces,
        sums: &mut Sums,
        on_i: &mut Accumulated,
    ) {
        let (r, s) = self.pair_displacements(store, i, j);
        // The cut-off is a mask in the kernel: a listed pair beyond it
        // (in the skin) adds zeros, no data-dependent branch.
        let t = kernel.pair_terms(norm2(r), norm2(s));
        sums.energy += t.u;
        let c = -t.u_r_over_r;
        let lj = &mut sums.lennard_jones;
        lj[0] += c * r[0] * r[0];
        lj[1] += c * r[1] * r[1];
        lj[2] += c * r[2] * r[2];
        lj[3] += c * r[0] * r[1];
        lj[4] += c * r[0] * r[2];
        lj[5] += c * r[1] * r[2];
        let f_core = r.map(|x| t.u_r_over_r * x);
        on_i.centre = add_scaled(on_i.centre, 1.0, f_core);
        // Half the centre force on each bead of j; the anchor force only
        // for the bonded pairs (s < s_c), rare and so predicted.
        #[allow(clippy::float_cmp)]
        let plain = t.u_s_over_s == 0.0;
        let (f_a, f_b) = if plain {
            let half = f_core.map(|f| 0.5 * f);
            (half, half)
        } else {
            let f_patch = s.map(|x| t.u_s_over_s * x);
            let minus = f_patch.map(|f| -f);
            add_outer(&mut sums.anchor, s, minus);
            add_outer(&mut sums.cross, r, minus);
            on_i.anchor = add_scaled(on_i.anchor, 1.0, f_patch);
            let lambda = anchor_weight(kernel.anchor_offset(), store.model(j).rod_length);
            spread_onto_beads(f_core, f_patch, lambda)
        };
        forces.a[j] = add_scaled(forces.a[j], -1.0, f_a);
        forces.b[j] = add_scaled(forces.b[j], -1.0, f_b);
    }
}

/// The PatchyLJ pair of molecules `i` and `j` of `store` with the kernel
/// `kernel`: its forces on `i` are added to `on_i` (the centre force and
/// the generalized force on the orientation), those on `j` spread onto
/// the beads of `j` in `forces`, its energy and virials to `sums`.
#[inline]
fn patchy_pair(
    kernel: &PatchyLj,
    store: &MoleculeStore,
    i: usize,
    j: usize,
    forces: &mut SiteForces,
    sums: &mut Sums,
    on_i: &mut Accumulated,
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
    let f_core = r.map(|x| t.u_r_over_r * x);
    let (f_a, f_b) = if t.bonded {
        let f = add_scaled(f_core, 1.0, t.f_patch);
        on_i.centre = add_scaled(on_i.centre, 1.0, f);
        on_i.orientation = add_scaled(on_i.orientation, 1.0, t.t_i);
        for (row, w) in sums.anchor.iter_mut().zip(&t.virial_patch) {
            *row = add_scaled(*row, 1.0, *w);
        }
        add_outer(&mut sums.cross, r, t.f_patch.map(|x| -x));
        let inv = 1.0 / store.model(j).rod_length;
        let half = f.map(|x| 0.5 * x);
        (add_scaled(half, -inv, t.t_j), add_scaled(half, inv, t.t_j))
    } else {
        on_i.centre = add_scaled(on_i.centre, 1.0, f_core);
        let half = f_core.map(|f| 0.5 * f);
        (half, half)
    };
    // The forces on the beads of j: -f/2 -+ ... and +t_j/L on A.
    forces.a[j] = add_scaled(forces.a[j], -1.0, f_a);
    forces.b[j] = add_scaled(forces.b[j], -1.0, f_b);
}

/// The forces on one molecule summed over its pairs: on the centre, on
/// the KickAnchored anchor, and the generalized force on the orientation
/// (PatchyLJ).
#[derive(Debug, Default, Clone, Copy)]
struct Accumulated {
    centre: [f64; 3],
    anchor: [f64; 3],
    orientation: [f64; 3],
}

impl Accumulated {
    /// Spread onto the beads of molecule `i` and add to `forces`.
    #[inline]
    fn add_to(&self, store: &MoleculeStore, i: usize, d: f64, forces: &mut SiteForces) {
        let length = store.model(i).rod_length;
        let lambda = anchor_weight(d, length);
        let (f_a, f_b) = spread_onto_beads(self.centre, self.anchor, lambda);
        let inv = 1.0 / length;
        forces.a[i] = add_scaled(add_scaled(forces.a[i], 1.0, f_a), inv, self.orientation);
        forces.b[i] = add_scaled(add_scaled(forces.b[i], 1.0, f_b), -inv, self.orientation);
    }
}

#[cfg(test)]
mod tests;
