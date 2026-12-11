//! The pair potential of the rigid two-bead rods: one of the anisotropic
//! models the rods run with, [`RodPotential`].
//!
//! - [`KickAnchored`]: a Lennard-Jones centre and a bond anchor on the
//!   axis with the controlled-barrier double well (`kick_anchored.rs`);
//! - [`PatchyLj`]: a Lennard-Jones core with one bonding patch along the
//!   axis, angularly and radially switched (`patchy_lj.rs`).
//!
//! Both are functions of the centre displacement `R = c_j - c_i` and the
//! orientations `e_i`, `e_j`; every pair beyond the centre cut-off is
//! zero, so the force pass, the Monte Carlo moves and the samplers search
//! the pairs by the centres alone. The force pass
//! (`crate::md::anchor_forces`) and the Monte Carlo energy pick the model
//! once per pass and run its own kernel.
//!
//! **Patch sites.** For the clusters sampler (the patch contacts and the
//! snapshots) every model has a *patch site* on the axis, `c + p e`:
//! the KickAnchored anchor (`p = d`) and, for PatchyLJ, the point half a
//! bond length out (`p = r_b / 2`), where the patches of a bond at `r_b`
//! meet.

use super::kick_anchored::{AnchorTail, KickAnchored};
use super::patchy_lj::PatchyLj;

/// The pair potential of the rigid rods.
#[derive(Debug, Clone, Copy, PartialEq)]
// KickAnchored carries its tabulated axis profile by value (it was
// passed and copied whole before the enum too): no box on the hot path.
#[allow(clippy::large_enum_variant)]
pub enum RodPotential {
    /// The KickAnchored anchor model.
    KickAnchored(KickAnchored),
    /// The patchy Lennard-Jones model.
    PatchyLj(PatchyLj),
}

impl From<KickAnchored> for RodPotential {
    fn from(k: KickAnchored) -> RodPotential {
        RodPotential::KickAnchored(k)
    }
}

impl From<PatchyLj> for RodPotential {
    fn from(p: PatchyLj) -> RodPotential {
        RodPotential::PatchyLj(p)
    }
}

impl RodPotential {
    /// The input name of the potential.
    pub fn name(&self) -> &'static str {
        match self {
            RodPotential::KickAnchored(_) => "KickAnchored",
            RodPotential::PatchyLj(_) => "PatchyLJ",
        }
    }

    /// The core Lennard-Jones size `sigma` in Angstrom.
    pub fn sigma(&self) -> f64 {
        match self {
            RodPotential::KickAnchored(k) => k.sigma(),
            RodPotential::PatchyLj(p) => p.sigma(),
        }
    }

    /// The cut-off `r_c` of the centre distance in Angstrom.
    pub fn cutoff(&self) -> f64 {
        match self {
            RodPotential::KickAnchored(k) => k.cutoff(),
            RodPotential::PatchyLj(p) => p.cutoff(),
        }
    }

    /// The tail treatment at the cut-off.
    pub fn tail(&self) -> AnchorTail {
        match self {
            RodPotential::KickAnchored(k) => k.tail(),
            RodPotential::PatchyLj(p) => p.tail(),
        }
    }

    /// The bond criterion `R_c` of the model in Angstrom.
    pub fn bond_cutoff(&self) -> f64 {
        match self {
            RodPotential::KickAnchored(k) => k.bond_cutoff(),
            RodPotential::PatchyLj(p) => p.bond_cutoff(),
        }
    }

    /// The patch-site offset `p` in Angstrom (see the module docs).
    pub fn patch_offset(&self) -> f64 {
        match self {
            RodPotential::KickAnchored(k) => k.anchor_offset(),
            RodPotential::PatchyLj(p) => 0.5 * p.params().bond_distance,
        }
    }

    /// The KickAnchored anchor offset `d` in Angstrom; 0 for a model
    /// without an anchor site.
    pub fn anchor_offset(&self) -> f64 {
        match self {
            RodPotential::KickAnchored(k) => k.anchor_offset(),
            RodPotential::PatchyLj(_) => 0.0,
        }
    }

    /// The pair energy in Kelvin of the bond minimum (facing patches).
    pub fn bond_minimum(&self) -> f64 {
        match self {
            RodPotential::KickAnchored(k) => k.bond_minimum(),
            RodPotential::PatchyLj(p) => p.bond_minimum(),
        }
    }

    /// The KickAnchored kernel, if this is one.
    pub fn kick_anchored(&self) -> Option<&KickAnchored> {
        match self {
            RodPotential::KickAnchored(k) => Some(k),
            RodPotential::PatchyLj(_) => None,
        }
    }

    /// The PatchyLJ kernel, if this is one.
    pub fn patchy_lj(&self) -> Option<&PatchyLj> {
        match self {
            RodPotential::PatchyLj(p) => Some(p),
            RodPotential::KickAnchored(_) => None,
        }
    }

    /// The pair energy in Kelvin of the centre displacement `r = c_j -
    /// c_i` (minimum image) and the orientations `e_i`, `e_j` (unit
    /// vectors); zero at and beyond the cut-off.
    #[inline]
    pub fn energy(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> f64 {
        match self {
            RodPotential::KickAnchored(k) => k.energy(r, e_i, e_j),
            RodPotential::PatchyLj(p) => p.energy(r, e_i, e_j),
        }
    }

    /// The bond weight of the pair in `[0, 1]`: for PatchyLJ `phi = g_i
    /// g_j B(r)`, the share of the bond in the pair energy; `None` for
    /// KickAnchored, whose contacts are classed by the anchor distance.
    pub fn bond_weight(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> Option<f64> {
        match self {
            RodPotential::KickAnchored(_) => None,
            RodPotential::PatchyLj(p) => Some(p.bond_weight(r, e_i, e_j)),
        }
    }

    /// The energy and the generalized forces of the pair: the total force
    /// `f` on centre `i` (`-f` on centre `j`) and the generalized forces
    /// `t_i = -dU/de_i`, `t_j = -dU/de_j` on the orientations, Kelvin and
    /// Kelvin/Angstrom. The beads of rod `i` (length `L`) take `f/2 +
    /// t_i/L` (`A`) and `f/2 - t_i/L` (`B`).
    pub fn generalized_forces(&self, r: [f64; 3], e_i: [f64; 3], e_j: [f64; 3]) -> GeneralizedPair {
        match self {
            RodPotential::KickAnchored(k) => {
                // The anchor force f_a at c + d e is f_a on the centre and
                // d f_a on the orientation; -f_a acts on the anchor of j.
                let p = k.forces_virial_energy(r, e_i, e_j);
                let d = k.anchor_offset();
                GeneralizedPair {
                    upot: p.upot,
                    f: std::array::from_fn(|q| p.f_core[q] + p.f_patch[q]),
                    t_i: p.f_patch.map(|x| d * x),
                    t_j: p.f_patch.map(|x| -d * x),
                }
            }
            RodPotential::PatchyLj(k) => {
                let p = k.pair(r, e_i, e_j);
                GeneralizedPair {
                    upot: p.upot,
                    f: std::array::from_fn(|q| p.u_r_over_r * r[q] + p.f_patch[q]),
                    t_i: p.t_i,
                    t_j: p.t_j,
                }
            }
        }
    }
}

/// The energy and generalized forces of one pair of rods (see
/// [`RodPotential::generalized_forces`]).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct GeneralizedPair {
    /// The pair energy in Kelvin.
    pub upot: f64,
    /// The force on centre `i` in Kelvin/Angstrom.
    pub f: [f64; 3],
    /// `-dU/de_i` in Kelvin.
    pub t_i: [f64; 3],
    /// `-dU/de_j` in Kelvin.
    pub t_j: [f64; 3],
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::norm2;

    /// The generalized forces of either model are the gradients of the
    /// energy with respect to the centre displacement and the
    /// orientations.
    #[test]
    fn the_generalized_forces_are_gradients() {
        let models = vec![
            (RodPotential::from(KickAnchored::no2_baseline()), 0.62),
            (RodPotential::from(PatchyLj::toy(4.0, 3.0).unwrap()), 0.84),
        ];
        for (model, distance) in models {
            let s = model.sigma();
            let r = [distance * s, 0.05 * s, -0.03 * s];
            let n = r.map(|x| x / norm2(r).sqrt());
            let unit = |v: [f64; 3]| v.map(|x| x / norm2(v).sqrt());
            // Tilted into the patch switch, where the orientations feel the pair.
            let e_i = unit([n[0], n[1] + 0.45, n[2] + 0.1]);
            let e_j = unit([-n[0] + 0.07, -n[1] - 0.1, -n[2] + 0.4]);
            let g = model.generalized_forces(r, e_i, e_j);
            assert!(
                norm2(g.t_i) > 0.0,
                "{}: the orientations feel the pair",
                model.name()
            );
            let h = 1e-6 * s;
            for axis in 0..3 {
                let at = |which: usize, step: f64| {
                    let mut v = [r, e_i, e_j];
                    v[which][axis] += step;
                    model.energy(v[0], v[1], v[2])
                };
                let grad = |which| (at(which, h) - at(which, -h)) / (2.0 * h);
                let scale = 1e-5 * (1.0 + g.upot.abs()) / s;
                assert!((g.f[axis] - grad(0)).abs() < scale, "{}", model.name());
                assert!((g.t_i[axis] + grad(1)).abs() < scale * s);
                assert!((g.t_j[axis] + grad(2)).abs() < scale * s);
            }
        }
    }
}
