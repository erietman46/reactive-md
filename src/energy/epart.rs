//! Port of `FORTRAN_SMIT_VLUGT/Source/epart.f`: the energy of one
//! particle, a pair kernel over the probe walk of `crate::neighbors`.

use crate::neighbors::walk_probe;
use crate::neighbors::{ListKind, WalkLevel, WalkMode};
use crate::potentials::{PairRef, dispatch_kernels};
use crate::system::{Fixed, System, fixed_distance2};

impl System {
    /// The virial and energy `(vir, upot)` of a particle of species
    /// `probe_species` at `position`, without the particle `exclude`
    /// (itself; `None` for a test insertion), with the whole particles
    /// and (scaled) the fractional ones. [`WalkMode::Auto`] needs fresh
    /// lists ([`System::ensure_neighbor_list`]). The probe is the
    /// lattice point of `position` (see [`System::epart_at`]).
    pub fn epart(
        &self,
        position: [f64; 3],
        exclude: Option<usize>,
        probe_species: usize,
        mode: WalkMode,
    ) -> (f64, f64) {
        let q = self.particles.lattice_point(position);
        self.epart_at(q, exclude, probe_species, mode)
    }

    /// [`System::epart`] of a probe at the lattice point `q`: every pair
    /// distance is the branchless integer minimum image.
    pub fn epart_at(
        &self,
        q: [Fixed; 3],
        exclude: Option<usize>,
        probe_species: usize,
        mode: WalkMode,
    ) -> (f64, f64) {
        let (vir, upot) = self.epart_wholes(q, exclude, probe_species, mode);
        if self.fractional.is_empty() {
            return (vir, upot);
        }
        let (v, u) = self.fractional_terms(q, probe_species, 1.0, &[]);
        (vir + v, upot + u)
    }

    /// The virial and energy `(vir, upot)` of particle `i` of species
    /// `species` at the lattice points `old` and `new`, each the
    /// [`System::epart_at`] of that point ([`WalkMode::Auto`], without
    /// `i`). The list and full-scan levels visit the same particles for
    /// both points, so one walk sums both, each in the order of its own
    /// walk; the grid level (a stencil per point) and a box with
    /// fractional molecules take two walks.
    pub fn epart_old_new(
        &self,
        old: [Fixed; 3],
        new: [Fixed; 3],
        i: usize,
        species: usize,
    ) -> ((f64, f64), (f64, f64)) {
        if !self.fractional.is_empty()
            || self.probe_level(Some(i), ListKind::Pair) == WalkLevel::Grid
        {
            return (
                self.epart_at(old, Some(i), species, WalkMode::Auto),
                self.epart_at(new, Some(i), species, WalkMode::Auto),
            );
        }
        let (mut vir_old, mut u_old, mut vir_new, mut u_new) = (0.0, 0.0, 0.0, 0.0);
        let s = self.particles.spacing();
        dispatch_kernels!(&self.pair_potentials, |kernel_of| {
            walk_probe!(
                self,
                WalkMode::Auto,
                Some(i),
                old,
                ListKind::Pair,
                |j, p| {
                    let kernel = kernel_of(species, p.species());
                    let (dvir, dupot) = kernel.virial_energy(fixed_distance2(p.fixed(), old, s));
                    u_old += dupot;
                    vir_old += dvir;
                    let (dvir, dupot) = kernel.virial_energy(fixed_distance2(p.fixed(), new, s));
                    u_new += dupot;
                    vir_new += dvir;
                }
            );
        });
        ((vir_old, u_old), (vir_new, u_new))
    }

    /// [`System::epart`] with the whole particles only; the kernel type is
    /// picked once per walk (`dispatch_kernels!`).
    pub(crate) fn epart_wholes(
        &self,
        q: [Fixed; 3],
        exclude: Option<usize>,
        probe_species: usize,
        mode: WalkMode,
    ) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;
        let s = self.particles.spacing();
        dispatch_kernels!(&self.pair_potentials, |kernel_of| {
            walk_probe!(
                self,
                mode,
                exclude,
                q,
                crate::neighbors::ListKind::Pair,
                |j, p| {
                    let r2 = fixed_distance2(p.fixed(), q, s);
                    let (dvir, dupot) = kernel_of(probe_species, p.species()).virial_energy(r2);
                    upot += dupot;
                    vir += dvir;
                }
            );
        });
        (vir, upot)
    }

    /// The virial and energy `(vir, upot)` of a probe of species
    /// `probe_species` at the lattice point `q` with the whole particles but
    /// `exclude`, each pair from `kernel(pair kernel, r^2)`. Inlined
    /// with its kernel: the walk of the scaled probes of the CFC moves.
    #[inline]
    pub(crate) fn probe_wholes(
        &self,
        q: [Fixed; 3],
        exclude: Option<usize>,
        probe_species: usize,
        mode: WalkMode,
        kernel: impl Fn(PairRef<'_>, f64) -> (f64, f64),
    ) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;

        let s = self.particles.spacing();

        walk_probe!(
            self,
            mode,
            exclude,
            q,
            crate::neighbors::ListKind::Pair,
            |j, p| {
                let r2 = fixed_distance2(p.fixed(), q, s);
                let (dvir, dupot) =
                    kernel(self.pair_potentials.pair(probe_species, p.species()), r2);
                upot += dupot;
                vir += dvir;
            }
        );

        (vir, upot)
    }
}

#[cfg(test)]
mod tests {
    use crate::neighbors::{ListKind, WalkLevel, WalkMode};
    use crate::potentials::{LennardJones, WangFrenkel};
    use crate::system::Ensemble;
    use crate::system::testing::*;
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
        let mut s = ensemble(&[lj()], &[&[2]], 8.0, 1.0, 1);
        s.systems[0]
            .particles
            .get_mut(0)
            .set_position([1.0, 1.0, 1.0]);
        s.systems[0]
            .particles
            .get_mut(1)
            .set_position([2.0, 1.0, 1.0]);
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
        // its entry is the kernel of the component's force field.
        let s = ensemble(&[lj()], &[&[2]], 8.0, 1.0, 1);
        assert_eq!(
            s.systems[0].pair_potentials.pair(0, 0),
            s.components[0].force_field.kernel().as_pair_ref()
        );
    }

    #[test]
    fn wang_frenkel_pairs_are_seen_by_epart() {
        // An ensemble whose single species is Wang-Frenkel argon.
        let component = wf_argon();
        let mut s = Ensemble::new(&[[20.0; 3]], 1.0, 1, std::slice::from_ref(&component));
        s.systems[0].add_particle(component.make_particle([0.0; 3], 0));

        let r = 4.0;
        let (vir, upot) = s.systems[0].epart([r, 0.0, 0.0], None, 0, WalkMode::FullScan);
        let expected = WangFrenkel::new(119.8, 3.405, 6.0)
            .kernel()
            .virial_energy(r * r);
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
        let mut s = ensemble(&[lj()], &[&[2]], 20.0, 1.0, 1);
        s.systems[0].particles.get_mut(0).set_position([0.0; 3]);
        s.systems[0]
            .particles
            .get_mut(1)
            .set_position([2.6, 0.0, 0.0]); // > cut-off 2.5
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn minimum_image_wraps_through_boundary() {
        let mut s = ensemble(&[lj()], &[&[2]], 8.0, 1.0, 1);
        s.systems[0].particles.get_mut(0).set_position([0.0; 3]);
        s.systems[0]
            .particles
            .get_mut(1)
            .set_position([7.5, 0.0, 0.0]); // image distance 0.5
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0), 0, WalkMode::FullScan);
        let (exp_vir, exp_u) = lj_pair(0.5);
        assert!((upot - exp_u).abs() < 1e-9);
        assert!((vir - exp_vir).abs() < 1e-6);
    }

    #[test]
    fn insertion_excludes_no_particle() {
        let s = ensemble(&[lj()], &[&[4]], 8.0, 1.0, 1);
        // Insertion point far from all particles (box corner region).
        let (vir, upot) = s.systems[0].epart([7.9, 7.9, 7.9], None, 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn self_contribution_is_excluded_for_existing_particle() {
        let mut s = ensemble(&[lj()], &[&[1]], 8.0, 1.0, 1);
        s.systems[0]
            .particles
            .get_mut(0)
            .set_position([1.0, 1.0, 1.0]);
        let (vir, upot) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn particles_of_other_systems_are_not_seen() {
        let mut s = ensemble(&[lj()], &[&[1], &[1]], 8.0, 1.0, 1);
        s.systems[0]
            .particles
            .get_mut(0)
            .set_position([1.0, 1.0, 1.0]);
        s.systems[1]
            .particles
            .get_mut(0)
            .set_position([1.5, 1.0, 1.0]); // would interact strongly if in the same box
        let (_, upot) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        let (_, upot2) = s.systems[1].epart([1.5, 1.0, 1.0], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot2, 0.0);
    }

    #[test]
    fn energy_at_cutoff_radius_is_zero() {
        let mut s = ensemble(&[lj()], &[&[2]], 20.0, 1.0, 1);
        s.systems[0].particles.get_mut(0).set_position([0.0; 3]);
        s.systems[0]
            .particles
            .get_mut(1)
            .set_position([2.5, 0.0, 0.0]); // exactly the cut-off: R2.Lt.Rcutsq is strict
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0), 0, WalkMode::FullScan);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    /// Assert that the probe of particle `i` agrees between `mode` and
    /// the exact full scan, in energy and virial.
    #[track_caller]
    fn assert_probe_matches_the_full_scan(sys: &crate::system::System, i: usize, mode: WalkMode) {
        let species = sys.particles.get(i).species();
        let position = sys.particles.get(i).position();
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
        // A fresh list at both sizes, walked at the list and the grid
        // level (the cap selects the level).
        for &(npart, box_len) in &[(256, 40.0), (1024, liquid_box(1024))] {
            let mut ens = ensemble(&[argon()], &[&[npart]], box_len, 87.3, 42);
            jitter(&mut ens, &mut Mt::new(11), 2.0);
            assert!(ens.systems[0].verlet_policy(0.5).0.powi(3) * 4.19 / box_len.powi(3) < 0.35);
            ens.systems[0].ensure_neighbor_list(0.5);
            for level in [WalkLevel::List, WalkLevel::Grid] {
                ens.systems[0].max_walk_level = level;
                let sys = &ens.systems[0];
                // (The 40 A box's stencil covers the box: no grid level.)
                let expected = if level == WalkLevel::Grid && !sys.verlet.grid_usable() {
                    WalkLevel::FullScan
                } else {
                    level
                };
                assert_eq!(sys.probe_level(Some(0), ListKind::Pair), expected);
                for i in 0..sys.npart() {
                    assert_probe_matches_the_full_scan(sys, i, WalkMode::Auto);
                }
            }
        }

        // The full-scan fallbacks, each for its own reason: the small
        // box whose list the volume-fraction cutoff disables, and the
        // dirty list of an insertion with the grid too coarse to help.
        let mut small = ensemble(&[argon()], &[&[256]], 23.4, 87.3, 42);
        small.systems[0].ensure_neighbor_list(0.5);
        assert!(!small.systems[0].verlet.valid);
        assert_probe_matches_the_full_scan(&small.systems[0], 0, WalkMode::Auto);
    }

    #[test]
    fn the_old_new_walk_is_the_two_probes_bit_for_bit() {
        // Every particle displaced by up to 0.5 A per axis (the delta of
        // the lists), on the list, the grid and the full-scan level, one
        // species and a mixture.
        let cases = [
            (vec![argon()], vec![1024], liquid_box(1024)),
            (vec![argon()], vec![256], 23.4),
            (vec![argon(), xenon()], vec![300, 300], 40.0),
        ];
        for (components, counts, box_len) in cases {
            let mut ens = ensemble(&components, &[&counts], box_len, 87.3, 42);
            jitter(&mut ens, &mut Mt::new(11), 2.0);
            ens.systems[0].ensure_neighbor_list(0.5);
            let mut rng = Mt::new(5);
            for level in [WalkLevel::List, WalkLevel::Grid, WalkLevel::FullScan] {
                ens.systems[0].max_walk_level = level;
                let sys = &ens.systems[0];
                for i in 0..sys.npart() {
                    let p = sys.particles.get(i);
                    let (species, old) = (p.species(), p.fixed());
                    let d: [f64; 3] = std::array::from_fn(|_| rng.random::<f64>() - 0.5);
                    let (new, _) = sys.particles.displaced(old, d);
                    let expected = (
                        sys.epart_at(old, Some(i), species, WalkMode::Auto),
                        sys.epart_at(new, Some(i), species, WalkMode::Auto),
                    );
                    assert_eq!(
                        sys.epart_old_new(old, new, i, species),
                        expected,
                        "particle {i}"
                    );
                }
            }
        }
    }

    #[test]
    fn every_walk_mode_of_a_mixture_uses_the_species_table() {
        let mut ens = ensemble(&[argon(), xenon()], &[&[4, 4]], 20.0, 200.0, 3);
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
            let mut ens = ensemble(&[argon()], &[&[npart]], box_len, 87.3, 42);
            jitter(&mut ens, &mut Mt::new(17), 2.0);
            ens.systems[0].ensure_neighbor_list(0.5);
            let mut rng = Mt::new(21);
            for _ in 0..200 {
                let bl = ens.systems[0].box_.length();
                let position = [
                    rng.random::<f64>() * bl[0],
                    rng.random::<f64>() * bl[1],
                    rng.random::<f64>() * bl[2],
                ];
                let sys = &ens.systems[0];
                // Auto walks the cell grid where one exists and falls
                // back to the full scan in the small boxes (no list or
                // grid there); either way it matches the full scan.
                let (v_c, u_c) = sys.epart(position, None, 0, WalkMode::Auto);
                let (v_f, u_f) = sys.epart(position, None, 0, WalkMode::FullScan);
                assert!(
                    (u_c - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                    "{npart} particles, cells {u_c} vs full {u_f}"
                );
                assert!(
                    (v_c - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
                    "{npart} particles, cells {v_c} vs full {v_f}"
                );
            }
        }
    }
}
