//! Port of `FORTRAN_SMIT_VLUGT/Source/epart.f`: the energy of a single particle.
//!
//! One function, [`System::epart`], over the shared walk of
//! `crate::neighbors::walk`: the full scan of `epart.f` (the exact
//! reference, and the fallback of the two fast levels), or - with
//! [`WalkMode::Auto`] - the Verlet-list gather of an existing particle
//! and the cell-grid stencil of an insertion probe, whichever the
//! dynamic check finds fresh and worth its overhead. The candidate set
//! of every level is a superset of the pairs that contribute; the
//! distance test of the pair kernel drops the rest, so the levels are
//! interchangeable (the tests below hold them against the full scan).

use crate::neighbors::WalkMode;
use crate::neighbors::walk_probe;
use crate::system::System;
use crate::system::distance2;

impl System {
    /// Compute the energy and virial at `position` in this system, for a
    /// particle of species `probe_species`, excluding the interaction
    /// with the particle at local index `exclude` (its own
    /// contribution). Pass `exclude = None` for a test insertion
    /// (FORTRAN passes `Ipart = 0`). Returns `(vir, upot)`.
    ///
    /// `mode` selects the walk (the shared engine of
    /// `crate::neighbors`): [`WalkMode::Auto`] runs the dynamic check -
    /// the Verlet list of a probed particle, the cell grid of an
    /// insertion (or of a probed particle while the list is dirty),
    /// the full scan when neither structure is fresh or worth its
    /// overhead - and [`WalkMode::FullScan`] forces the exact reference
    /// scan of `epart.f` (the audit path; also the path every level
    /// falls back to). The caller of the fast levels must have ensured
    /// a fresh list ([`System::ensure_neighbor_list`]).
    ///
    /// The pair parameters come from the precomputed species table - no
    /// mixing rules or cut-off constants are evaluated in this loop.
    pub fn epart(
        &self,
        position: [f64; 3],
        exclude: Option<usize>,
        probe_species: usize,
        mode: WalkMode,
    ) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let table = &self.pair_potentials[probe_species];

        walk_probe!(
            self,
            mode,
            exclude,
            position,
            crate::neighbors::ListKind::Pair,
            |j, p| {
                // FORTRAN: If(Ibox(I).Eq.Ib.And.I.Ne.Ipart)
                // (the probe itself never reaches the kernel).
                //
                // The precomputed kernel of the two species.
                let pair = &table[p.species];

                let r2 = distance2(p.position, position, bx);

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
    use crate::system::testing::{argon, jitter, liquid_box, test_mixture_ensemble};
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};
    use crate::system::{Component, Ensemble};
    use rand::RngExt;
    use rand_mt::Mt;

    /// Lennard-Jones pair potential and virial as computed by epart.f for
    /// the default (unit) force field.
    fn lj_pair(r: f64) -> (f64, f64) {
        let x = 1.0 / r.powi(6);
        (
            48.0 * x * (x - 0.5),                                        // virial
            4.0 * x * (x - 1.0) - LennardJones::default().kernel().ecut, // shifted potential
        )
    }

    #[test]
    fn single_pair_at_unit_distance() {
        let mut s = test_ensemble(2, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[0].particles[1].position = [2.0, 1.0, 1.0];
        let (vir, upot) = s.systems[0].epart([2.0, 1.0, 1.0], Some(1), 0, WalkMode::FullScan);
        let (exp_vir, exp_u) = lj_pair(1.0);
        assert!((upot - exp_u).abs() < 1e-12);
        assert!((vir - exp_vir).abs() < 1e-12);
        // Particle 1 sees the same pair.
        let (vir0, u0) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot, u0);
        assert_eq!(vir, vir0);
    }

    #[test]
    fn pair_kernel_matches_the_reference_force_field() {
        // epart uses the precomputed species table; for a single species
        // its entry is the kernel of the particles' own force field.
        let s = test_ensemble(2, 8.0, 1.0, 1);
        for i in 0..2 {
            let ff = &s.systems[0].particles[i].force_field;
            assert_eq!(
                s.systems[0].pair_potentials[0][0],
                ff.kernel(),
                "particle {i}"
            );
        }
    }

    #[test]
    fn wang_frenkel_pairs_are_seen_by_epart() {
        // An ensemble whose single species is Wang-Frenkel argon.
        let component = Component {
            name: "Ar".to_string(),
            mass: 39.948,
            force_field: ForceField::wang_frenkel(119.8, 3.405, 6.0),
        };
        let mut s = Ensemble::new(&[20.0], 1.0, 1, std::slice::from_ref(&component));
        s.systems[0].add_particle(component.make_particle([0.0; 3], 0));

        let r = 4.0;
        let (vir, upot) = s.systems[0].epart([r, 0.0, 0.0], None, 0, WalkMode::FullScan);
        let expected = WangFrenkel::new(119.8, 3.405, 6.0)
            .kernel()
            .energy_virial(r * r);
        assert!((upot - expected.1).abs() < 1e-9);
        assert!((vir - expected.0).abs() < 1e-9);
        // Attractive in this range.
        assert!(upot < 0.0);
        // Beyond the cut-off nothing contributes.
        let (vir, upot) = s.systems[0].epart([7.0, 0.0, 0.0], None, 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn pair_beyond_cutoff_contributes_nothing() {
        let mut s = test_ensemble(2, 20.0, 1.0, 1);
        s.systems[0].particles[0].position = [0.0; 3];
        s.systems[0].particles[1].position = [2.6, 0.0, 0.0]; // > cut-off 2.5
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn minimum_image_wraps_through_boundary() {
        let mut s = test_ensemble(2, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [0.0; 3];
        s.systems[0].particles[1].position = [7.5, 0.0, 0.0]; // image distance 0.5
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0), 0, WalkMode::FullScan);
        let (exp_vir, exp_u) = lj_pair(0.5);
        assert!((upot - exp_u).abs() < 1e-9);
        assert!((vir - exp_vir).abs() < 1e-6);
    }

    #[test]
    fn insertion_excludes_no_particle() {
        let s = test_ensemble(4, 8.0, 1.0, 1);
        // Insertion point far from all particles (box corner region).
        let (vir, upot) = s.systems[0].epart([7.9, 7.9, 7.9], None, 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn self_contribution_is_excluded_for_existing_particle() {
        let mut s = test_ensemble(1, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        let (vir, upot) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn particles_of_other_systems_are_not_seen() {
        let mut s = test_gibbs_ensemble(1, 1, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[1].particles[0].position = [1.5, 1.0, 1.0]; // would interact strongly if in the same box
        let (_, upot) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        let (_, upot2) = s.systems[1].epart([1.5, 1.0, 1.0], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot2, 0.0);
    }

    #[test]
    fn energy_at_cutoff_radius_is_zero() {
        let mut s = test_ensemble(2, 20.0, 1.0, 1);
        s.systems[0].particles[0].position = [0.0; 3];
        s.systems[0].particles[1].position = [2.5, 0.0, 0.0]; // exactly the cut-off: R2.Lt.Rcutsq is strict
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    /// Assert that the probe of particle `i` agrees between `mode` and
    /// the exact full scan, in energy and virial.
    #[track_caller]
    fn assert_probe_matches_the_full_scan(sys: &crate::system::System, i: usize, mode: WalkMode) {
        let species = sys.particles[i].species;
        let position = sys.particles[i].position;
        let (v_m, u_m) = sys.epart(position, Some(i), species, mode);
        let (v_f, u_f) = sys.epart(position, Some(i), species, WalkMode::FullScan);
        assert!(
            (u_m - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
            "particle {i}, mode {mode:?}: {u_m} vs full {u_f}"
        );
        assert!(
            (v_m - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
            "particle {i}, mode {mode:?}: {v_m} vs full {v_f}"
        );
    }

    #[test]
    fn every_walk_mode_matches_the_full_scan_for_a_probe() {
        // A fresh list at both sizes: Auto picks the list for the
        // probes of existing particles; List and Grid are forced
        // against their preconditions by the walk engine.
        for &(npart, box_len) in &[(256, 40.0), (1024, liquid_box(1024))] {
            let mut ens = argon(npart, box_len);
            jitter(&mut ens, &mut Mt::new(11), 2.0);
            assert!(ens.systems[0].verlet_policy(0.5).0.powi(3) * 4.19 / box_len.powi(3) < 0.35);
            ens.systems[0].ensure_neighbor_list(0.5);
            let sys = &ens.systems[0];
            for i in 0..sys.npart() {
                assert_probe_matches_the_full_scan(sys, i, WalkMode::Auto);
                assert_probe_matches_the_full_scan(sys, i, WalkMode::List);
                assert_probe_matches_the_full_scan(sys, i, WalkMode::Grid);
            }
        }

        // The full-scan fallbacks, each for its own reason: the small
        // box whose list the volume-fraction cutoff disables, and the
        // dirty list of an insertion with the grid too coarse to help.
        let mut small = argon(256, 23.4);
        small.systems[0].ensure_neighbor_list(0.5);
        assert!(!small.systems[0].verlet.valid);
        assert_probe_matches_the_full_scan(&small.systems[0], 0, WalkMode::Auto);
    }

    #[test]
    fn every_walk_mode_of_a_mixture_uses_the_species_table() {
        let mut ens = test_mixture_ensemble(&[(4, 4)], 20.0, 200.0, 3);
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &ens.systems[0];
        for i in 0..sys.npart() {
            assert_probe_matches_the_full_scan(sys, i, WalkMode::Auto);
        }
    }

    #[test]
    fn insertion_probes_match_the_full_scan() {
        // Insertion probes at arbitrary positions: via the real cell
        // stencil (1024 particles in a 60 A box, 8 cells per
        // dimension), and via the full-scan fallback in small boxes
        // (both the too-small grid and the disabled-by-cutoff list).
        for &(npart, box_len) in &[(1024, 60.0), (256, 23.4), (2, 12.0)] {
            let mut ens = argon(npart, box_len);
            jitter(&mut ens, &mut Mt::new(17), 2.0);
            ens.systems[0].ensure_neighbor_list(0.5);
            let mut rng = Mt::new(21);
            for _ in 0..200 {
                let bl = ens.systems[0].box_.length();
                let position = [
                    rng.random::<f64>() * bl,
                    rng.random::<f64>() * bl,
                    rng.random::<f64>() * bl,
                ];
                let sys = &ens.systems[0];
                // The grid level is only forcible where a grid exists
                // (the small boxes disable the list before building
                // one); Auto there is the full-scan fallback.
                let modes = if npart >= 1024 {
                    &[WalkMode::Auto, WalkMode::Grid][..]
                } else {
                    &[WalkMode::Auto][..]
                };
                for mode in modes {
                    let (v_c, u_c) = sys.epart(position, None, 0, *mode);
                    let (v_f, u_f) = sys.epart(position, None, 0, WalkMode::FullScan);
                    assert!(
                        (u_c - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                        "{npart} particles, mode {mode:?}: cells {u_c} vs full {u_f}"
                    );
                    assert!(
                        (v_c - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
                        "{npart} particles, mode {mode:?}: cells {v_c} vs full {v_f}"
                    );
                }
            }
        }
    }
}
