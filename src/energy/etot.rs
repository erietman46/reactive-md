//! Port of `FORTRAN/Source/etot.f`: total energy of a box - the full scan
//! `etot`, and `etot_list`, the energy after a volume rescale served by the
//! neighbor list and the cell grid of `crate::neighbors`.

use crate::system::System;

impl System {
    /// Compute the total energy and virial of this system.
    /// Returns `(vir, upot)`.
    ///
    /// The pair parameters come from the precomputed species table - no
    /// mixing rules or cut-off constants are evaluated in this loop.
    pub fn etot(&self) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;

        for i in 0..self.particles.len() {
            for j in i + 1..self.particles.len() {
                // The precomputed kernel of the two species.
                let pair =
                    &self.pair_potentials[self.particles[i].species][self.particles[j].species];

                let mut dx = self.particles[i].position[0] - self.particles[j].position[0];
                let mut dy = self.particles[i].position[1] - self.particles[j].position[1];
                let mut dz = self.particles[i].position[2] - self.particles[j].position[2];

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
        }

        (vir, upot)
    }
}

// The fast whole-box energy after a volume rescale, served by the
// neighbor list and the cell grid of `crate::neighbors` (the full scan
// above is its exact reference).

impl System {
    /// The total energy and virial of this system gathered over the
    /// Verlet neighbor list instead of scanning all pairs: every
    /// unordered in-list pair is evaluated once (the list is symmetric,
    /// so the `j < i` half is skipped) through the precomputed species
    /// kernel - the list-accelerated sibling of [`System::etot`].
    ///
    /// `scale` is the linear scale factor of the configuration probed
    /// relative to the current one. The volume moves rescale the
    /// positions (and the box) in place *before* computing the new
    /// energy, so they pass their `df`; for the current configuration
    /// pass `1.0`.
    ///
    /// Validity (the module docs): a pair *not* in the list is at least
    /// `volume_scale_since_rebuild * radius - 2 * displacement_max`
    /// apart at the current geometry, so every pair that can contribute
    /// after the extra uniform rescale is covered as long as
    /// `scale * (that bound) >= rcut`. Three tiers, fastest first:
    ///
    /// 1. a *valid* list (swap-heavy ensembles dirty the index-based
    ///    list per accepted swap) serves the gather directly;
    /// 2. a *live* cell grid serves the same gather through its
    ///    stencil - the grid covers arbitrary probe positions (the
    ///    insertion probes rely on exactly that) under the same bound,
    ///    and it stays current through insertions and removals;
    /// 3. otherwise the exact full scan of [`System::etot`] - the same
    ///    fallback discipline as the other probes, so the caller never
    ///    has to worry.
    pub fn etot_list(&self, scale: f64) -> (f64, f64) {
        let verlet = &self.verlet;
        let rcut = self.max_pair_cutoff();
        let covers = scale
            * (verlet.volume_scale_since_rebuild * verlet.radius
                - 2.0 * verlet.displacement_max)
            >= rcut;
        if !covers || verlet.radius <= 0.0 {
            // The rescale is more than the skin budget can see (or no
            // list was ever built): the exact full scan.
            return self.etot();
        }
        if verlet.valid {
            return self.etot_gather_list();
        }
        self.etot_gather_grid()
    }

    /// The total energy gathered over the CSR neighbor list (the list
    /// is valid and its bound covers the probed rescale). Each
    /// unordered pair once.
    fn etot_gather_list(&self) -> (f64, f64) {
        let verlet = &self.verlet;
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;
        let n = self.particles.len();

        for i in 0..n {
            let table = &self.pair_potentials[self.particles[i].species];
            let start = verlet.offsets[i] as usize;
            let end = verlet.offsets[i + 1] as usize;
            for &k in &verlet.neighbors[start..end] {
                let j = k as usize;
                // The list stores both orders: each pair once.
                if j < i {
                    continue;
                }
                let p = &self.particles[j];
                let pair = &table[p.species];

                let mut dx = p.position[0] - self.particles[i].position[0];
                let mut dy = p.position[1] - self.particles[i].position[1];
                let mut dz = p.position[2] - self.particles[i].position[2];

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
        }

        (vir, upot)
    }

    /// The total energy gathered over the cell-grid stencil (the grid
    /// is live and the bound covers the probed rescale): the
    /// insertion-probe engine of [`System::epart_grid`], walked for
    /// every particle with each unordered pair counted once. Falls
    /// back to the exact full scan where the grid is too coarse to
    /// help (the same conditions as `epart_grid`).
    fn etot_gather_grid(&self) -> (f64, f64) {
        let verlet = &self.verlet;
        let nc = verlet.cell_nc;
        let reach = verlet.cell_reach;
        let stencil = (2 * reach + 1) as f64;
        if !verlet.grid_valid
            || reach == 0
            || nc < 2 * reach + 1
            || (stencil / nc as f64).powi(3) >= verlet.max_stencil_fraction
        {
            // Too coarse to help (or nothing built): the exact scan.
            return self.etot();
        }

        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_.length();
        let hbx = 0.5 * bx;
        let inv_nc = nc as f64 / bx;
        let nci = nc as i64;
        let rch = reach as i64;
        let n = self.particles.len();

        for i in 0..n {
            let table = &self.pair_potentials[self.particles[i].species];
            let p = &self.particles[i];
            let cx = ((p.position[0] * inv_nc).floor() as i64).clamp(0, nci - 1);
            let cy = ((p.position[1] * inv_nc).floor() as i64).clamp(0, nci - 1);
            let cz = ((p.position[2] * inv_nc).floor() as i64).clamp(0, nci - 1);

            for dz in -rch..=rch {
                let z = (cz + dz).rem_euclid(nci);
                for dy in -rch..=rch {
                    let y = (cy + dy).rem_euclid(nci);
                    for dx in -rch..=rch {
                        let x = (cx + dx).rem_euclid(nci);
                        let c = ((x * nci + y) * nci + z) as usize;
                        let mut k = verlet.cell_head[c];
                        while k >= 0 {
                            let j = k as usize;
                            k = verlet.cell_next[j];
                            // The stencil holds both orders of every
                            // pair: each pair once, and never the
                            // particle itself.
                            if j <= i {
                                continue;
                            }
                            let q = &self.particles[j];
                            let pair = &table[q.species];

                            let mut ddx = q.position[0] - p.position[0];
                            let mut ddy = q.position[1] - p.position[1];
                            let mut ddz = q.position[2] - p.position[2];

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
        }

        (vir, upot)
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::{argon, jitter};
    use crate::system::Particle;
    use rand_mt::Mt;
    use crate::system::testing::{test_ensemble, test_gibbs_ensemble};
    use crate::potentials::{ForceField, LennardJones, WangFrenkel};
    use crate::system::{Component, Ensemble};

    #[test]
    fn single_pair() {
        let mut s = test_ensemble(2, 8.0, 1.0, 1);
        s.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        s.systems[0].particles[1].position = [2.0, 1.0, 1.0];
        let (vir, upot) = s.systems[0].etot();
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

        let (vir, upot) = s.systems[0].etot();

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
        let mut s = Ensemble::new(&[20.0], 1.0, 1, &[component.clone()]);
        s.systems[0].add_particle(component.make_particle([0.0; 3], 0));
        s.systems[0].add_particle(component.make_particle([4.0, 0.0, 0.0], 0));

        let (vir, upot) = s.systems[0].etot();

        let expected = WangFrenkel::new(119.8, 3.405, 6.0).energy_virial(4.0 * 4.0);
        assert!((upot - expected.1).abs() < 1e-9);
        assert!((vir - expected.0).abs() < 1e-9);
        assert!(upot < 0.0);
    }

    #[test]
    fn empty_system_has_zero_energy() {
        let s = test_ensemble(0, 8.0, 1.0, 1);
        assert_eq!(s.systems[0].etot(), (0.0, 0.0));
        let s = test_ensemble(1, 8.0, 1.0, 1);
        assert_eq!(s.systems[0].etot(), (0.0, 0.0));
    }

    #[test]
    fn etot_is_half_the_sum_of_epart() {
        let mut s = test_ensemble(8, 8.0, 1.0, 5);
        // Jitter the lattice so not all distances are the same.
        for (i, p) in s.systems[0].particles.iter_mut().enumerate() {
            p.position[0] += 0.13 * (i as f64 % 3.0) - 0.1;
        }
        let (vir_tot, upot_tot) = s.systems[0].etot();
        let mut sum_u = 0.0;
        let mut sum_v = 0.0;
        for i in 0..s.systems[0].npart() {
            let (v, u) = s.systems[0].epart(s.systems[0].particles[i].position, Some(i), s.systems[0].particles[i].species);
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
        let (v0, u0) = s.systems[0].etot();
        let (v1, u1) = s.systems[1].etot();
        // Both boxes contain one close pair; energies must match.
        assert_eq!(u0, u1);
        assert_eq!(v0, v1);
        assert!(u0.abs() > 1e-3, "the pair is within the cut-off: {u0}");
    }

    #[test]
    fn etot_list_matches_the_full_scan() {
        // The list-accelerated total energy against the exact one, on
        // every tier: a fresh list, a drifted-but-fresh list, the
        // dirty-list/grid tier (an insertion), and the disabled list
        // (the fallback must be the exact scan, bit for bit).
        let mut ens = argon(64, 60.0);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &ens.systems[0];
        let (v_l, u_l) = sys.etot_list(1.0);
        let (v_f, u_f) = sys.etot();
        assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));

        // A drifted-but-fresh list (accepted displacement moves eat the
        // skin budget).
        let mut ens = argon(64, 60.0);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        let mut av = [0.0; 2];
        for _ in 0..1000 {
            ens.move_particle(&mut av, 0.5);
        }
        let sys = &ens.systems[0];
        let (v_l, u_l) = sys.etot_list(1.0);
        let (v_f, u_f) = sys.etot();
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
        let (v_g, u_g) = sys.etot_list(1.0);
        let (v_f, u_f) = sys.etot();
        assert!((u_g - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_g - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));

        // The disabled list: the exact fallback, bit for bit.
        let mut small = argon(256, 23.4);
        small.systems[0].ensure_neighbor_list(0.5);
        assert!(!small.systems[0].verlet.valid);
        assert_eq!(small.systems[0].etot_list(1.0), small.systems[0].etot());
    }

    #[test]
    fn volume_rescale_walk_stays_exact() {
        // The stress walk of the volume-move bound: step-by-step
        // contractions (as accepted volume moves produce them), each
        // probed through the list at its own scale. Whenever the skin
        // budget covers the rescale the gather must reproduce the
        // exact full scan; whenever it does not, etot_list falls back
        // to it. Either way the energies agree - and the plain probes
        // stay exact throughout (the generalization of the displacement
        // freshness).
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
            let (v_l, u_l) = sys.etot_list(df);
            let (v_e, u_e) = sys.etot();
            assert!((u_l - u_e).abs() < 1e-9 * (1.0 + u_e.abs()));
            assert!((v_l - v_e).abs() < 1e-9 * (1.0 + v_e.abs()));
            // Accept the rescale, then keep the plain probes honest.
            sys.note_volume_accepted(df);
            sys.ensure_neighbor_list(0.5);
            let sys = &ens.systems[0];
            for i in 0..sys.npart() {
                let species = sys.particles[i].species;
                let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
                let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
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
