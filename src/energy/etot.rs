//! Port of `FORTRAN_SMIT_VLUGT/Source/etot.f`: the total energy of a box.
//!
//! One function, [`System::etot`], over the shared walk of
//! `crate::neighbors::walk`: the plain O(N^2) scan over all pairs of
//! `etot.f` - the exact reference, the audit path and the fallback -
//! or, with [`WalkMode::Auto`], the gather over the Verlet list / the
//! cell grid while their skin covers the probed rescale (the volume
//! moves; see the module docs of `crate::neighbors`).

use crate::neighbors::WalkMode;
use crate::neighbors::walk_pairs;
use crate::system::System;
use crate::system::distance2;

impl System {
    /// Start (or restart) the running energy from full scans: `vtotal`
    /// and `etotal` from [`System::etot`], plus, for a Kick potential,
    /// the coordination penalty of a full count (which also resets every
    /// particle's coordination number and `vcoord`).
    pub fn reset_energy(&mut self) {
        let (v, e) = self.etot(1.0, WalkMode::FullScan);
        self.vtotal = v;
        self.etotal = e + self.coordination_reset();
    }

    /// Compute the total energy and virial of this system, each
    /// unordered pair once. Returns `(vir, upot)`.
    ///
    /// `scale` is the linear scale factor of the configuration probed
    /// relative to the current one: the volume moves rescale the
    /// positions (and the box) in place *before* computing the new
    /// energy, so they pass their `df`; for the current configuration
    /// pass `1.0`. Only the [`WalkMode::Auto`] walk uses it - the
    /// rescale bound that decides whether the list / grid skin still
    /// covers every contributing pair; the walk always reads the
    /// current positions.
    ///
    /// `mode` selects the walk (the shared engine of
    /// `crate::neighbors`): [`WalkMode::FullScan`] is the exact
    /// reference scan of `etot.f` - the audit path, independent of
    /// the list and the grid ([`WalkMode::List`]/[`WalkMode::Grid`]
    /// also serve a single level, for the tests); [`WalkMode::Auto`]
    /// runs the dynamic check: the gather over a *valid* list, the
    /// same gather over a *live* cell grid (the grid stays current
    /// through insertions and removals, which only dirty the list),
    /// and the exact full scan whenever neither structure covers the
    /// probed rescale - so the caller never has to worry. The caller
    /// of the fast levels must have ensured a fresh list
    /// ([`System::ensure_neighbor_list`]).
    ///
    /// The pair parameters come from the precomputed species table - no
    /// mixing rules or cut-off constants are evaluated in this loop.
    pub fn etot(&self, scale: f64, mode: WalkMode) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();

        walk_pairs!(
            self,
            mode,
            crate::neighbors::ListKind::Pair,
            scale,
            |i, j, pi, pj| {
                // The precomputed kernel of the two species.
                let pair = &self.pair_potentials[pi.species][pj.species];

                let r2 = distance2(pi.position, pj.position, bx);

                let (dvir, dupot) = pair.energy_virial(r2);
                upot += dupot;
                vir += dvir;
            }
        );

        (vir, upot)
    }
}

#[cfg(test)]
mod tests {
    use crate::neighbors::WalkMode;
    use crate::potentials::{ForceField, LennardJones, WangFrenkel};
    use crate::system::Particle;
    use crate::system::testing::{argon, jitter};
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};
    use crate::system::{Component, Ensemble};
    use rand_mt::Mt;

    #[test]
    fn single_pair() {
        let mut s = test_ensemble(2, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[0].particles[1].position = [2.0, 1.0, 1.0];
        let (vir, upot) = s.systems[0].etot(1.0, WalkMode::FullScan);
        let x = 1.0f64; // r = 1: (sigma/r)^6 = 1
        assert!(
            (upot - (4.0 * x * (x - 1.0) - LennardJones::default().cutoff_energy())).abs() < 1e-12
        );
        assert!((vir - 48.0 * x * (x - 0.5)).abs() < 1e-12);
    }

    #[test]
    fn mixed_force_fields_combine_pairwise() {
        // Two species: etot must use the precomputed cross pair of the
        // species table (Lorentz-Berthelot mixing).
        let a = Component {
            name: "A".to_string(),
            mass: 1.0,
            force_field: ForceField::lennard_jones(1.0, 1.0, 3.0),
        };
        let b = Component {
            name: "B".to_string(),
            mass: 2.0,
            force_field: ForceField::lennard_jones(4.0, 2.0, 3.0),
        };
        let mut s = Ensemble::new(&[20.0], 1.0, 1, &[a.clone(), b.clone()]);
        s.systems[0].add_particle(a.make_particle([0.0; 3], 0));
        s.systems[0].add_particle(b.make_particle([2.0, 0.0, 0.0], 1));

        let (vir, upot) = s.systems[0].etot(1.0, WalkMode::FullScan);

        let pair = ForceField::combine(&a.force_field, &b.force_field);
        let lj = LennardJones::new(pair.epsilon(), pair.sigma(), pair.cutoff());
        let x = (lj.sigma / 2.0f64).powi(6);
        assert!((upot - (4.0 * lj.epsilon * x * (x - 1.0) - lj.cutoff_energy())).abs() < 1e-12);
        assert!((vir - 48.0 * lj.epsilon * x * (x - 0.5)).abs() < 1e-12);
    }

    #[test]
    fn wang_frenkel_pairs_counted_by_etot() {
        let component = Component {
            name: "Ar".to_string(),
            mass: 39.948,
            force_field: ForceField::wang_frenkel(119.8, 3.405, 6.0),
        };
        let mut s = Ensemble::new(&[20.0], 1.0, 1, std::slice::from_ref(&component));
        s.systems[0].add_particle(component.make_particle([0.0; 3], 0));
        s.systems[0].add_particle(component.make_particle([4.0, 0.0, 0.0], 0));

        let (vir, upot) = s.systems[0].etot(1.0, WalkMode::FullScan);

        let expected = WangFrenkel::new(119.8, 3.405, 6.0).energy_virial(4.0 * 4.0);
        assert!((upot - expected.1).abs() < 1e-9);
        assert!((vir - expected.0).abs() < 1e-9);
        assert!(upot < 0.0);
    }

    #[test]
    fn empty_system_has_zero_energy() {
        let s = test_ensemble(0, 8.0, 1.0, 1);
        assert_eq!(s.systems[0].etot(1.0, WalkMode::FullScan), (0.0, 0.0));
        let s = test_ensemble(1, 8.0, 1.0, 1);
        assert_eq!(s.systems[0].etot(1.0, WalkMode::FullScan), (0.0, 0.0));
    }

    #[test]
    fn etot_is_half_the_sum_of_epart() {
        let mut s = test_ensemble(8, 8.0, 1.0, 5);
        // Jitter the lattice so not all distances are the same.
        for (i, p) in s.systems[0].particles.iter_mut().enumerate() {
            p.position[0] += 0.13 * (i as f64 % 3.0) - 0.1;
        }
        let (vir_tot, upot_tot) = s.systems[0].etot(1.0, WalkMode::FullScan);
        let mut sum_u = 0.0;
        let mut sum_v = 0.0;
        for i in 0..s.systems[0].npart() {
            let (v, u) = s.systems[0].epart(
                s.systems[0].particles[i].position,
                Some(i),
                s.systems[0].particles[i].species,
                WalkMode::FullScan,
            );
            sum_u += u;
            sum_v += v;
        }
        assert!((upot_tot - 0.5 * sum_u).abs() < 1e-9 * (1.0 + upot_tot.abs()));
        assert!((vir_tot - 0.5 * sum_v).abs() < 1e-9 * (1.0 + vir_tot.abs()));
    }

    #[test]
    fn two_systems_are_independent() {
        let mut s = test_gibbs_ensemble(2, 2, 8.0, 1.0, 1);
        // Give both systems the same close pair; even though the pairs are
        // within the cut-off of each other across the boxes, each system
        // only counts its own pair.
        let positions = [[1.0, 1.0, 1.0], [2.0, 1.0, 1.0]];
        for sys in &mut s.systems {
            for (p, &pos) in sys.particles.iter_mut().zip(&positions) {
                p.position = pos;
            }
        }
        let (v0, u0) = s.systems[0].etot(1.0, WalkMode::FullScan);
        let (v1, u1) = s.systems[1].etot(1.0, WalkMode::FullScan);
        // Both boxes contain one close pair; energies must match.
        assert_eq!(u0, u1);
        assert_eq!(v0, v1);
        assert!(u0.abs() > 1e-3, "the pair is within the cut-off: {u0}");
    }

    #[test]
    fn every_walk_mode_matches_the_full_scan() {
        // The list- and grid-accelerated total energy against the
        // exact one, on every state: a fresh list, a drifted-but-fresh
        // list, the dirty-list/grid tier (an insertion), and the
        // disabled list (the Auto fallback must be the exact scan,
        // bit for bit).
        let mut ens = argon(64, 60.0);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &ens.systems[0];
        for mode in [WalkMode::Auto, WalkMode::List, WalkMode::Grid] {
            let (v_l, u_l) = sys.etot(1.0, mode);
            let (v_f, u_f) = sys.etot(1.0, WalkMode::FullScan);
            assert!(
                (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                "mode {mode:?}: {u_l} vs {u_f}"
            );
            assert!(
                (v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
                "mode {mode:?}: {v_l} vs {v_f}"
            );
        }

        // A drifted-but-fresh list (accepted translation moves eat the
        // skin budget).
        let mut ens = argon(64, 60.0);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        let mut av = [0.0; 2];
        for _ in 0..1000 {
            ens.translation(&mut av, 0.5);
        }
        let sys = &ens.systems[0];
        let (v_l, u_l) = sys.etot(1.0, WalkMode::Auto);
        let (v_f, u_f) = sys.etot(1.0, WalkMode::FullScan);
        assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));

        // The grid tier: an insertion dirties the list, the live grid
        // serves the total energy.
        let mut ens = argon(64, 60.0);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        ens.systems[0].add_particle(Particle::new(
            "Ar",
            [3.0, 3.0, 3.0],
            ForceField::lennard_jones(119.8, 3.405, 8.5),
            0,
        ));
        assert!(!ens.systems[0].verlet.valid);
        assert!(ens.systems[0].verlet.grid_valid);
        let sys = &ens.systems[0];
        let (v_g, u_g) = sys.etot(1.0, WalkMode::Auto);
        let (v_f, u_f) = sys.etot(1.0, WalkMode::FullScan);
        assert!((u_g - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_g - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));

        // The disabled list: the exact fallback, bit for bit.
        let mut small = argon(256, 23.4);
        small.systems[0].ensure_neighbor_list(0.5);
        assert!(!small.systems[0].verlet.valid);
        assert_eq!(
            small.systems[0].etot(1.0, WalkMode::Auto),
            small.systems[0].etot(1.0, WalkMode::FullScan)
        );
    }

    #[test]
    fn volume_rescale_walk_stays_exact() {
        // The stress walk of the volume-move bound: step-by-step
        // contractions (as accepted volume moves produce them), each
        // probed through the list at its own scale. Whenever the skin
        // budget covers the rescale the gather must reproduce the
        // exact full scan; whenever it does not, the Auto walk falls
        // back to it. Either way the energies agree - and the plain
        // probes stay exact throughout (the generalization of the
        // displacement freshness).
        let mut ens = argon(16, 100.0);
        jitter(&mut ens, &mut Mt::new(4), 5.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid);
        let rebuilds0 = ens.systems[0].verlet.rebuilds;
        let df = 0.97;
        for _ in 0..40 {
            let sys = &mut ens.systems[0];
            for p in &mut sys.particles {
                for c in &mut p.position {
                    *c *= df;
                }
            }
            sys.box_.set_length(sys.box_.length() * df);
            // The total energy of the rescaled configuration, list vs
            // exact: the serviceability bound decides which tier
            // runs, the answer must not care.
            let (v_l, u_l) = sys.etot(df, WalkMode::Auto);
            let (v_e, u_e) = sys.etot(df, WalkMode::FullScan);
            assert!((u_l - u_e).abs() < 1e-9 * (1.0 + u_e.abs()));
            assert!((v_l - v_e).abs() < 1e-9 * (1.0 + v_e.abs()));
            // Accept the rescale, then keep the plain probes honest.
            sys.note_volume_accepted(df);
            sys.ensure_neighbor_list(0.5);
            let sys = &ens.systems[0];
            for i in 0..sys.npart() {
                let species = sys.particles[i].species;
                let (v_l, u_l) =
                    sys.epart(sys.particles[i].position, Some(i), species, WalkMode::Auto);
                let (v_f, u_f) = sys.epart(
                    sys.particles[i].position,
                    Some(i),
                    species,
                    WalkMode::FullScan,
                );
                assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "probe {i}");
                assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()), "probe {i}");
            }
        }
        // The cumulative contraction spent the skin budget repeatedly:
        // the drift-driven rebuilds fired (the walk contracts from
        // 100 A to ~30 A, staying inside the active-list regime most
        // of the way).
        assert!(
            ens.systems[0].verlet.rebuilds > rebuilds0,
            "{} rebuilds in 40 accepted contractions",
            ens.systems[0].verlet.rebuilds - rebuilds0
        );
    }
}
