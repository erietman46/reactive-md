//! Port of `FORTRAN/Source/epart.f`: energy of a single particle - the
//! full scan `epart`, and the fast probes `epart_list` (the Verlet list),
//! `epart_cells` / `epart_grid` (the cell grid) of `crate::neighbors`.

use crate::system::System;

impl System {
    /// Compute the energy and virial at `position` in this system, for a
    /// particle of species `probe_species`, excluding the interaction
    /// with the particle at local index `exclude` (its own
    /// contribution). Pass `exclude = None` for a test insertion
    /// (FORTRAN passes `Ipart = 0`). Returns `(vir, upot)`.
    ///
    /// The pair parameters come from the precomputed species table - no
    /// mixing rules or cut-off constants are evaluated in this loop.
    pub fn epart(
        &self,
        position: [f64; 3],
        exclude: Option<usize>,
        probe_species: usize,
    ) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;

        for (i, p) in self.particles.iter().enumerate() {
            // FORTRAN: If(Ibox(I).Eq.Ib.And.I.Ne.Ipart)
            if Some(i) == exclude {
                continue;
            }

            // The precomputed kernel of the two species.
            let pair = &self.pair_potentials[probe_species][p.species];

            let mut dx = p.position[0] - position[0];
            let mut dy = p.position[1] - position[1];
            let mut dz = p.position[2] - position[2];

            // Minimum image convention.
            if dx > hbx {
                dx -= bx;
            } else if dx < -hbx {
                dx += bx;
            }
            if dy > hbx {
                dy -= bx;
            } else if dy < -hbx {
                dy += bx;
            }
            if dz > hbx {
                dz -= bx;
            } else if dz < -hbx {
                dz += bx;
            }

            let r2 = dx * dx + dy * dy + dz * dz;

            let (dvir, dupot) = pair.energy_virial(r2);
            upot += dupot;
            vir += dvir;
        }

        (vir, upot)
    }
}

// The fast probes served by the neighbor list and the cell grid of
// `crate::neighbors` (the full scan above is their exact reference).

impl System {
    /// The pair energy and virial of the particle with local index
    /// `index` probed at `position` (its own position, or a trial
    /// position of itself), gathered over its Verlet-list neighbors
    /// instead of all particles. Returns `(vir, upot)`.
    ///
    /// The probe particle is excluded implicitly (it is not its own
    /// neighbor). The caller must have ensured a fresh list for the
    /// displacement policy of the probe ([`System::ensure_neighbor_list`]).
    pub fn epart_list(&self, index: usize, position: [f64; 3], probe_species: usize) -> (f64, f64) {
        // An invalid list (never built, invalidated by an insertion or
        // removal, or disabled by the volume-fraction cutoff): the
        // live cell grid - which insertions and removals keep current -
        // and failing that the full scan, both excluding the probe.
        if !self.verlet.valid {
            return self.epart_grid(position, probe_species, Some(index));
        }
        // The generalized freshness bound of the module docs (with no
        // volume change since the rebuild this is the plain
        // displacement-maximum check).
        debug_assert!(
            self.verlet.volume_scale_since_rebuild * self.verlet.radius
                - 2.0 * self.verlet.displacement_max
                >= self.verlet.radius - 2.0 * self.verlet.threshold,
            "epart_list on a stale neighbor list"
        );

        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;

        let table = &self.pair_potentials[probe_species];
        let start = self.verlet.offsets[index] as usize;
        let end = self.verlet.offsets[index + 1] as usize;

        for &k in &self.verlet.neighbors[start..end] {
            let p = &self.particles[k as usize];
            let pair = &table[p.species];

            let mut dx = p.position[0] - position[0];
            let mut dy = p.position[1] - position[1];
            let mut dz = p.position[2] - position[2];

            // Minimum image convention.
            if dx > hbx {
                dx -= bx;
            } else if dx < -hbx {
                dx += bx;
            }
            if dy > hbx {
                dy -= bx;
            } else if dy < -hbx {
                dy += bx;
            }
            if dz > hbx {
                dz -= bx;
            } else if dz < -hbx {
                dz += bx;
            }

            let r2 = dx * dx + dy * dy + dz * dz;

            let (dvir, dupot) = pair.energy_virial(r2);
            upot += dupot;
            vir += dvir;
        }

        (vir, upot)
    }

    /// The pair energy and virial at an arbitrary `position` for a
    /// particle of species `probe_species` (a test insertion: Widom
    /// probes, muVT and Gibbs swap insertions) - served by the cell
    /// grid of the Verlet list ([`System::epart_grid`] without an
    /// exclusion). Returns `(vir, upot)`.
    pub fn epart_cells(&self, position: [f64; 3], probe_species: usize) -> (f64, f64) {
        self.epart_grid(position, probe_species, None)
    }

    /// The pair energy and virial at an arbitrary `position` for a
    /// particle of species `probe_species`, served by the cell grid:
    /// every particle that can contribute was within
    /// `rcut + threshold <= radius <= reach * cell size` of the probe
    /// at build time, so the `(2*reach+1)^3`-cell stencil around the
    /// probe finds it. `exclude` skips one particle index - the probe
    /// of an existing particle (a displacement trial, a swap removal),
    /// which is not its own neighbor. Returns `(vir, upot)`.
    ///
    /// With a dirty grid (nothing built yet, an accepted volume move,
    /// or the volume-fraction cutoff) or fewer than `2*reach+1` cells
    /// per dimension (the stencil would visit cells twice) the probe
    /// falls back to the full scan of [`System::epart`] - exactly what
    /// those system sizes want. The caller must have ensured a fresh
    /// list first: the grid is fresh as long as the displacement
    /// counters are inside the threshold.
    pub fn epart_grid(
        &self,
        position: [f64; 3],
        probe_species: usize,
        exclude: Option<usize>,
    ) -> (f64, f64) {
        let nc = self.verlet.cell_nc;
        let reach = self.verlet.cell_reach;
        let stencil = (2 * reach + 1) as f64;
        if !self.verlet.grid_valid
            || reach == 0
            || nc < 2 * reach + 1
            || (stencil / nc as f64).powi(3) >= self.verlet.max_stencil_fraction
        {
            // Too coarse to help (or nothing built yet), or a stencil
            // that covers most of the box (the chain hops lose to the
            // sequential full scan): the full scan.
            return self.epart(position, exclude, probe_species);
        }
        debug_assert!(
            self.verlet.volume_scale_since_rebuild * self.verlet.radius
                - 2.0 * self.verlet.displacement_max
                >= self.verlet.radius - 2.0 * self.verlet.threshold,
            "epart_grid on a stale cell grid"
        );

        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;
        let inv_nc = nc as f64 / bx;
        let nci = nc as i64;
        let rch = reach as i64;

        let table = &self.pair_potentials[probe_species];

        let cx = ((position[0] * inv_nc).floor() as i64).clamp(0, nci - 1);
        let cy = ((position[1] * inv_nc).floor() as i64).clamp(0, nci - 1);
        let cz = ((position[2] * inv_nc).floor() as i64).clamp(0, nci - 1);

        for dz in -rch..=rch {
            let z = (cz + dz).rem_euclid(nci);
            for dy in -rch..=rch {
                let y = (cy + dy).rem_euclid(nci);
                for dx in -rch..=rch {
                    let x = (cx + dx).rem_euclid(nci);
                    let c = ((x * nci + y) * nci + z) as usize;
                    let mut k = self.verlet.cell_head[c];
                    while k >= 0 {
                        let k_usize = k as usize;
                        k = self.verlet.cell_next[k_usize];
                        if Some(k_usize) == exclude {
                            continue;
                        }
                        let p = &self.particles[k_usize];
                        let pair = &table[p.species];

                        let mut ddx = p.position[0] - position[0];
                        let mut ddy = p.position[1] - position[1];
                        let mut ddz = p.position[2] - position[2];

                        // Minimum image convention.
                        if ddx > hbx {
                            ddx -= bx;
                        } else if ddx < -hbx {
                            ddx += bx;
                        }
                        if ddy > hbx {
                            ddy -= bx;
                        } else if ddy < -hbx {
                            ddy += bx;
                        }
                        if ddz > hbx {
                            ddz -= bx;
                        } else if ddz < -hbx {
                            ddz += bx;
                        }

                        let r2 = ddx * ddx + ddy * ddy + ddz * ddz;

                        let (dvir, dupot) = pair.energy_virial(r2);
                        upot += dupot;
                        vir += dvir;
                    }
                }
            }
        }

        (vir, upot)
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::{argon, jitter, liquid_box, test_mixture_ensemble};
    use rand::RngExt;
    use rand_mt::Mt;
    use crate::potentials::{ForceField, LennardJones, WangFrenkel};
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};
    use crate::system::{Component, Ensemble};

    /// Lennard-Jones pair potential and virial as computed by epart.f for
    /// the default (unit) force field.
    fn lj_pair(r: f64) -> (f64, f64) {
        let x = 1.0 / r.powi(6);
        (
            48.0 * x * (x - 0.5),                  // virial
            4.0 * x * (x - 1.0) - LennardJones::default().cutoff_energy(), // shifted potential
        )
    }

    #[test]
    fn single_pair_at_unit_distance() {
        let mut s = test_ensemble(2, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[0].particles[1].position = [2.0, 1.0, 1.0];
        let (vir, upot) = s.systems[0].epart([2.0, 1.0, 1.0], Some(1), 0);
        let (exp_vir, exp_u) = lj_pair(1.0);
        assert!((upot - exp_u).abs() < 1e-12);
        assert!((vir - exp_vir).abs() < 1e-12);
        // Particle 1 sees the same pair.
        let (vir0, u0) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0), 0);
        assert_eq!(upot, u0);
        assert_eq!(vir, vir0);
    }

    #[test]
    fn pair_kernel_matches_the_reference_force_field() {
        // epart uses the precomputed species table; its kernel must be
        // identical to the reference ForceField::energy_virial.
        let s = test_ensemble(2, 8.0, 1.0, 1);
        for i in 0..2 {
            let ff = s.systems[0].particles[i].force_field;
            let reference = ff.energy_virial(1.0);
            let kernel = s.systems[0].pair_potentials[0][0].energy_virial(1.0);
            assert_eq!(kernel, reference, "particle {i}");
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
        let mut s = Ensemble::new(&[20.0], 1.0, 1, &[component.clone()]);
        s.systems[0].add_particle(component.make_particle([0.0; 3], 0));

        let r = 4.0;
        let (vir, upot) = s.systems[0].epart([r, 0.0, 0.0], None, 0);
        let expected = WangFrenkel::new(119.8, 3.405, 6.0).energy_virial(r * r);
        assert!((upot - expected.1).abs() < 1e-9);
        assert!((vir - expected.0).abs() < 1e-9);
        // Attractive in this range.
        assert!(upot < 0.0);
        // Beyond the cut-off nothing contributes.
        let (vir, upot) = s.systems[0].epart([7.0, 0.0, 0.0], None, 0);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn pair_beyond_cutoff_contributes_nothing() {
        let mut s = test_ensemble(2, 20.0, 1.0, 1);
        s.systems[0].particles[0].position = [0.0; 3];
        s.systems[0].particles[1].position = [2.6, 0.0, 0.0]; // > cut-off 2.5
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0), 0);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn minimum_image_wraps_through_boundary() {
        let mut s = test_ensemble(2, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [0.0; 3];
        s.systems[0].particles[1].position = [7.5, 0.0, 0.0]; // image distance 0.5
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0), 0);
        let (exp_vir, exp_u) = lj_pair(0.5);
        assert!((upot - exp_u).abs() < 1e-9);
        assert!((vir - exp_vir).abs() < 1e-6);
    }

    #[test]
    fn insertion_excludes_no_particle() {
        let s = test_ensemble(4, 8.0, 1.0, 1);
        // Insertion point far from all particles (box corner region).
        let (vir, upot) = s.systems[0].epart([7.9, 7.9, 7.9], None, 0);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn self_contribution_is_excluded_for_existing_particle() {
        let mut s = test_ensemble(1, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        let (vir, upot) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0), 0);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn particles_of_other_systems_are_not_seen() {
        let mut s = test_gibbs_ensemble(1, 1, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[1].particles[0].position = [1.5, 1.0, 1.0]; // would interact strongly if in the same box
        let (_, upot) = s.systems[0].epart([1.0, 1.0, 1.0], Some(0), 0);
        assert_eq!(upot, 0.0);
        let (_, upot2) = s.systems[1].epart([1.5, 1.0, 1.0], Some(0), 0);
        assert_eq!(upot2, 0.0);
    }

    #[test]
    fn energy_at_cutoff_radius_is_zero() {
        let mut s = test_ensemble(2, 20.0, 1.0, 1);
        s.systems[0].particles[0].position = [0.0; 3];
        s.systems[0].particles[1].position = [2.5, 0.0, 0.0]; // exactly the cut-off: R2.Lt.Rcutsq is strict
        let (vir, upot) = s.systems[0].epart([0.0; 3], Some(0), 0);
        assert_eq!(upot, 0.0);
        assert_eq!(vir, 0.0);
    }

    #[test]
    fn epart_list_matches_the_full_scan() {
        for &(npart, box_len) in &[(256, 40.0), (1024, liquid_box(1024))] {
            let mut ens = argon(npart, box_len);
            jitter(&mut ens, &mut Mt::new(11), 2.0);
            assert!(ens.systems[0].verlet_policy(0.5).0.powi(3) * 4.19 / box_len.powi(3) < 0.35);
            ens.systems[0].ensure_neighbor_list(0.5);
            let sys = &ens.systems[0];
            for i in 0..sys.npart() {
                let species = sys.particles[i].species;
                let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
                let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
                assert!(
                    (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                    "{npart} particles, {i}: list {u_l} vs full {u_f}"
                );
                assert!(
                    (v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
                    "{npart} particles, {i}: list {v_l} vs full {v_f}"
                );
            }
        }
    }

    #[test]
    fn epart_list_of_a_mixture_uses_the_species_table() {
        let mut ens = test_mixture_ensemble(&[(4, 4)], 20.0, 200.0, 3);
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &ens.systems[0];
        for i in 0..sys.npart() {
            let species = sys.particles[i].species;
            let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
            let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
            assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "particle {i}");
            assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()), "particle {i}");
        }
    }

    #[test]
    fn epart_cells_matches_the_full_scan() {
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
                let (v_c, u_c) = sys.epart_cells(position, 0);
                let (v_f, u_f) = sys.epart(position, None, 0);
                assert!(
                    (u_c - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                    "{npart} particles: cells {u_c} vs full {u_f}"
                );
                assert!(
                    (v_c - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
                    "{npart} particles: cells {v_c} vs full {v_f}"
                );
            }
        }
    }
}
