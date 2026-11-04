//! Port of `FORTRAN_SMIT_VLUGT/Source/etot.f`: the energy of a whole
//! box, a pair kernel over the all-pairs walk of `crate::neighbors`.

use crate::neighbors::{ListKind, WalkMode, walk_pairs};
use crate::potentials::dispatch_kernels;
use crate::system::{System, fixed_distance2};

impl System {
    /// Start the running energy and virial from full scans (for a Kick
    /// potential this also resets the coordination counts).
    pub fn reset_energy(&mut self) {
        let (v, e) = self.etot(1.0, WalkMode::FullScan);
        self.vtotal = v;
        self.etotal = e + self.coordination_reset();
    }

    /// Recount the running energy and virial, and the coordination counts
    /// and virial, of the current positions over the walks
    /// ([`WalkMode::Auto`]: a list that no longer covers them is passed
    /// over): positions moved without a force pass (the eHEX correction).
    pub fn recount_energy(&mut self) {
        let (v, e) = self.etot(1.0, WalkMode::Auto);
        let counts = self.coordination_counts(WalkMode::Auto, 1.0);
        if self.coordination.is_some() {
            self.particles.set_coordination(&counts);
            self.vcoord = self.coordination_virial();
        }
        self.vtotal = v;
        self.etotal = e + self.coordination_energy(&counts);
    }

    /// The virial and energy `(vir, upot)` from full scans: the pair
    /// terms plus the coordination penalty of a full count. The
    /// reference of the running `etotal` and `vtotal`.
    pub fn energy_full_scan(&self) -> (f64, f64) {
        let (v, e) = self.etot(1.0, WalkMode::FullScan);
        let counts = self.coordination_counts(WalkMode::FullScan, 1.0);
        (v, e + self.coordination_energy(&counts))
    }

    /// The virial and energy `(vir, upot)` of all pairs. `scale` is the
    /// linear scale of the current positions relative to the list's
    /// geometry (the volume moves rescale in place and pass their scale;
    /// otherwise `1.0`). [`WalkMode::Auto`] needs fresh lists.
    pub fn etot(&self, scale: f64, mode: WalkMode) -> (f64, f64) {
        let (mut vir, mut upot) = (0.0, 0.0);

        let s = self.particles.spacing();

        dispatch_kernels!(&self.pair_potentials, |kernel_of| {
            walk_pairs!(self, mode, ListKind::Pair, scale, |i, j, pi, pj| {
                let r2 = fixed_distance2(pi.fixed(), pj.fixed(), s);
                let (dvir, dupot) = kernel_of(pi.species(), pj.species()).virial_energy(r2);
                vir += dvir;
                upot += dupot;
            });
        });
        let (vt, ut) = self.tail_total();

        (vir + vt, upot + ut)
    }

    /// Whether the pairs carry tail corrections (`TailCorrections`).
    pub fn has_tail(&self) -> bool {
        self.pair_potentials.iter().any(|p| p.tail().is_some())
    }

    /// The particle counts of the tail corrections per species.
    pub fn tail_counts(&self) -> Vec<f64> {
        (0..self.pair_potentials.nspecies())
            .map(|s| self.particles.count_of(s) as f64)
            .collect()
    }

    /// The tail virial and energy `(vir, upot)` of `counts` particles
    /// per species at the box volume: `sum_ij N_i N_j tail_ij / V`
    /// (Brick `energy_correction.f`); `(0, 0)` without tail corrections.
    pub fn tail_terms(&self, counts: &[f64]) -> (f64, f64) {
        let (mut vir, mut upot) = (0.0, 0.0);
        let n = self.pair_potentials.nspecies();
        for i in 0..n {
            for j in 0..n {
                if let Some([u, w]) = self.pair_potentials.pair(i, j).tail() {
                    upot += counts[i] * counts[j] * u;
                    vir += counts[i] * counts[j] * w;
                }
            }
        }
        let volume = self.box_.volume();
        (vir / volume, upot / volume)
    }

    /// The tail virial and energy `(vir, upot)` of the box as it is;
    /// `(0, 0)` without tail corrections (and no allocation).
    pub fn tail_total(&self) -> (f64, f64) {
        if self.has_tail() {
            self.tail_terms(&self.tail_counts())
        } else {
            (0.0, 0.0)
        }
    }

    /// The change `(dvir, dupot)` of the tail terms when the counts per
    /// species change by `dn`.
    pub fn tail_change(&self, dn: &[f64]) -> (f64, f64) {
        if !self.has_tail() {
            return (0.0, 0.0);
        }
        let counts = self.tail_counts();
        let new: Vec<f64> = counts.iter().zip(dn).map(|(n, d)| n + d).collect();
        let (v0, u0) = self.tail_terms(&counts);
        let (v1, u1) = self.tail_terms(&new);
        (v1 - v0, u1 - u0)
    }

    /// The tail change of one particle of `species` added (`sign` 1) or
    /// removed (`sign` -1).
    pub fn tail_change_one(&self, species: usize, sign: f64) -> (f64, f64) {
        if !self.has_tail() {
            return (0.0, 0.0);
        }
        let mut dn = vec![0.0; self.pair_potentials.nspecies()];
        dn[species] = sign;
        self.tail_change(&dn)
    }
}

#[cfg(test)]
mod tests {
    use crate::neighbors::{ListKind, WalkLevel, WalkMode};
    use crate::potentials::{ForceField, LennardJones, WangFrenkel};
    use crate::system::testing::*;
    use crate::system::{Component, Ensemble};
    use rand_mt::Mt;

    #[test]
    fn single_pair() {
        let mut s = ensemble(&[lj()], &[&[2]], 8.0, 1.0, 1);
        s.systems[0]
            .particles
            .get_mut(0)
            .set_position([1.0, 1.0, 1.0]);
        s.systems[0]
            .particles
            .get_mut(1)
            .set_position([2.0, 1.0, 1.0]);
        let (vir, upot) = s.systems[0].etot(1.0, WalkMode::FullScan);
        let x = 1.0f64; // r = 1: (sigma/r)^6 = 1
        assert!(
            (upot - (4.0 * x * (x - 1.0) - LennardJones::default().kernel().ecut)).abs() < 1e-12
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
        let mut s = Ensemble::new(&[[20.0; 3]], 1.0, 1, &[a.clone(), b.clone()]);
        s.systems[0].add_particle(a.make_particle([0.0; 3], 0));
        s.systems[0].add_particle(b.make_particle([2.0, 0.0, 0.0], 1));

        let (vir, upot) = s.systems[0].etot(1.0, WalkMode::FullScan);

        // Lorentz-Berthelot: epsilon 2, sigma 1.5.
        let lj = LennardJones::new(2.0, 1.5, 3.0);
        let x = (lj.sigma / 2.0f64).powi(6);
        assert!((upot - (4.0 * lj.epsilon * x * (x - 1.0) - lj.kernel().ecut)).abs() < 1e-12);
        assert!((vir - 48.0 * lj.epsilon * x * (x - 0.5)).abs() < 1e-12);
    }

    #[test]
    fn wang_frenkel_pairs_counted_by_etot() {
        let component = wf_argon();
        let mut s = Ensemble::new(&[[20.0; 3]], 1.0, 1, std::slice::from_ref(&component));
        s.systems[0].add_particle(component.make_particle([0.0; 3], 0));
        s.systems[0].add_particle(component.make_particle([4.0, 0.0, 0.0], 0));

        let (vir, upot) = s.systems[0].etot(1.0, WalkMode::FullScan);

        let expected = WangFrenkel::new(119.8, 3.405, 6.0)
            .kernel()
            .virial_energy(4.0 * 4.0);
        assert!((upot - expected.1).abs() < 1e-9);
        assert!((vir - expected.0).abs() < 1e-9);
        assert!(upot < 0.0);
    }

    #[test]
    fn empty_system_has_zero_energy() {
        let s = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 1);
        assert_eq!(s.systems[0].etot(1.0, WalkMode::FullScan), (0.0, 0.0));
        let s = ensemble(&[lj()], &[&[1]], 8.0, 1.0, 1);
        assert_eq!(s.systems[0].etot(1.0, WalkMode::FullScan), (0.0, 0.0));
    }

    #[test]
    fn etot_is_half_the_sum_of_epart() {
        let mut s = ensemble(&[lj()], &[&[8]], 8.0, 1.0, 5);
        // Jitter the lattice so not all distances are the same.
        for i in 0..s.systems[0].npart() {
            let mut p = s.systems[0].particles.get_mut(i);
            let mut x = p.position();
            x[0] += 0.13 * (i as f64 % 3.0) - 0.1;
            p.set_position(x);
        }
        let (vir_tot, upot_tot) = s.systems[0].etot(1.0, WalkMode::FullScan);
        let mut sum_u = 0.0;
        let mut sum_v = 0.0;
        for i in 0..s.systems[0].npart() {
            let (v, u) = s.systems[0].epart(
                s.systems[0].particles.get(i).position(),
                Some(i),
                s.systems[0].particles.get(i).species(),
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
        let mut s = ensemble(&[lj()], &[&[2], &[2]], 8.0, 1.0, 1);
        // Give both systems the same close pair; even though the pairs are
        // within the cut-off of each other across the boxes, each system
        // only counts its own pair.
        let positions = [[1.0, 1.0, 1.0], [2.0, 1.0, 1.0]];
        for sys in &mut s.systems {
            for (i, &pos) in positions.iter().enumerate() {
                sys.particles.get_mut(i).set_position(pos);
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
        let mut ens = ensemble(&[argon()], &[&[64]], 60.0, 87.3, 42);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        for level in [WalkLevel::List, WalkLevel::Grid] {
            ens.systems[0].max_walk_level = level;
            let sys = &ens.systems[0];
            assert_eq!(sys.pair_level(ListKind::Pair, 1.0), level);
            let (v_l, u_l) = sys.etot(1.0, WalkMode::Auto);
            let (v_f, u_f) = sys.etot(1.0, WalkMode::FullScan);
            assert!(
                (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                "{level:?}: {u_l} vs {u_f}"
            );
            assert!(
                (v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
                "{level:?}: {v_l} vs {v_f}"
            );
        }

        // A drifted-but-fresh list (accepted translation moves eat the
        // skin budget).
        let mut ens = ensemble(&[argon()], &[&[64]], 60.0, 87.3, 42);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        for _ in 0..1000 {
            ens.translation();
        }
        let sys = &ens.systems[0];
        let (v_l, u_l) = sys.etot(1.0, WalkMode::Auto);
        let (v_f, u_f) = sys.etot(1.0, WalkMode::FullScan);
        assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));

        // The grid tier: an insertion dirties the list, the live grid
        // serves the total energy.
        let mut ens = ensemble(&[argon()], &[&[64]], 60.0, 87.3, 42);
        jitter(&mut ens, &mut Mt::new(9), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        ens.systems[0].add_particle(ens.components[0].make_particle([3.0, 3.0, 3.0], 0));
        assert!(!ens.systems[0].verlet.valid);
        assert!(ens.systems[0].verlet.grid_valid);
        let sys = &ens.systems[0];
        let (v_g, u_g) = sys.etot(1.0, WalkMode::Auto);
        let (v_f, u_f) = sys.etot(1.0, WalkMode::FullScan);
        assert!((u_g - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_g - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));

        // The disabled list: the exact fallback, bit for bit.
        let mut small = ensemble(&[argon()], &[&[256]], 23.4, 87.3, 42);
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
        let mut ens = ensemble(&[argon()], &[&[16]], 100.0, 87.3, 42);
        jitter(&mut ens, &mut Mt::new(4), 5.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        assert!(ens.systems[0].verlet.valid);
        let rebuilds0 = ens.systems[0].verlet.rebuilds;
        let scale = 0.97;
        for _ in 0..40 {
            let sys = &mut ens.systems[0];
            sys.set_box_length(sys.box_.length().map(|l| l * scale));
            // The total energy of the rescaled configuration, list vs
            // exact: the serviceability bound decides which tier
            // runs, the answer must not care.
            let (v_l, u_l) = sys.etot(scale, WalkMode::Auto);
            let (v_e, u_e) = sys.etot(scale, WalkMode::FullScan);
            assert!((u_l - u_e).abs() < 1e-9 * (1.0 + u_e.abs()));
            assert!((v_l - v_e).abs() < 1e-9 * (1.0 + v_e.abs()));
            // Accept the rescale, then keep the plain probes honest.
            sys.note_volume_accepted(scale);
            sys.ensure_neighbor_list(0.5);
            let sys = &ens.systems[0];
            for i in 0..sys.npart() {
                let species = sys.particles.get(i).species();
                let (v_l, u_l) = sys.epart(
                    sys.particles.get(i).position(),
                    Some(i),
                    species,
                    WalkMode::Auto,
                );
                let (v_f, u_f) = sys.epart(
                    sys.particles.get(i).position(),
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

    #[test]
    fn the_virial_is_the_volume_derivative_of_the_energy() {
        // Scaling every position with the box, `U(V)` changes as `dU/dV
        // = -W / (3V)`: the virial `W = -sum r dU/dr` of the pressure
        // `P = N kT / V + W / (3V)` (Allen and Tildesley, Sec. 2.4). A
        // central difference of the full energy over a relative volume
        // change of 1e-6 against the running virial, the pairs and the
        // coordination penalty, for every potential and a mixture.
        let mut cases: Vec<(String, Ensemble)> = all_potentials()
            .into_iter()
            .map(|(name, c, t)| (name.to_string(), ensemble(&[c], &[&[64]], 13.0, t, 1)))
            .collect();
        cases.push((
            "Ar-Xe".to_string(),
            ensemble(&[argon(), xenon()], &[&[48, 16]], 18.0, 150.0, 1),
        ));
        for (name, mut ens) in cases {
            jitter(&mut ens, &mut Mt::new(3), 1.5);
            let sys = &mut ens.systems[0];
            sys.vcoord = sys.coordination_virial();
            let volume = sys.box_.volume();
            let h = 1e-6;
            let mut energy_at = |v: f64| {
                let (_, before) = sys.rescale(v);
                let (_, u) = sys.energy_full_scan();
                sys.restore(before);
                u
            };
            let du_dv = (energy_at(volume * (1.0 + h)) - energy_at(volume * (1.0 - h)))
                / (2.0 * h * volume);
            assert_close(-3.0 * volume * du_dv, sys.virial(), 1e-5, &name);
        }
    }

    #[test]
    fn the_tail_corrections_are_the_textbook_integrals() {
        // Lennard-Jones truncated at rc with the homogeneous fluid beyond
        // it (g = 1): per species pair `U_tail = (8/3) pi N_i N_j / V eps
        // sigma^3 [(sigma/rc)^9 / 3 - (sigma/rc)^3]` and `P_tail V =
        // (16/3) pi N_i N_j / V eps sigma^3 [2/3 (sigma/rc)^9 -
        // (sigma/rc)^3]` (Allen and Tildesley, Eqs. 2.143-2.144), the
        // virial `W = 3 P V`; Lorentz-Berthelot pairs in the mixture.
        let rc = 8.5;
        let tail = |n: f64, eps: f64, sigma: f64, volume: f64| {
            let (x3, x9) = ((sigma / rc).powi(3), (sigma / rc).powi(9));
            let pi = std::f64::consts::PI;
            let energy = 8.0 / 3.0 * pi * n / volume * eps * sigma.powi(3) * (x9 / 3.0 - x3);
            let pv = 16.0 / 3.0 * pi * n / volume * eps * sigma.powi(3) * (2.0 / 3.0 * x9 - x3);
            (3.0 * pv, energy)
        };
        let (ar, xe): ((f64, f64), (f64, f64)) = ((119.8, 3.405), (229.0, 4.1));
        let mixed = ((ar.0 * xe.0).sqrt(), f64::midpoint(ar.1, xe.1));
        let ens = ensemble(
            &[with_tail(argon()), with_tail(xenon())],
            &[&[30, 10]],
            25.0,
            150.0,
            1,
        );
        let sys = &ens.systems[0];
        let volume = sys.box_.volume();
        let terms = [
            tail(30.0 * 30.0, ar.0, ar.1, volume),
            tail(10.0 * 10.0, xe.0, xe.1, volume),
            tail(2.0 * 30.0 * 10.0, mixed.0, mixed.1, volume),
        ];
        let (vir, upot) = sys.tail_total();
        assert_close(vir, terms.iter().map(|t| t.0).sum(), 1e-12, "virial");
        assert_close(upot, terms.iter().map(|t| t.1).sum(), 1e-12, "energy");
        // One particle more changes the terms by the difference of the
        // counts' squares.
        let (dvir, dupot) = sys.tail_change_one(0, 1.0);
        let more = [
            tail(31.0 * 31.0, ar.0, ar.1, volume),
            tail(10.0 * 10.0, xe.0, xe.1, volume),
            tail(2.0 * 31.0 * 10.0, mixed.0, mixed.1, volume),
        ];
        let sum = |t: &[(f64, f64)], k: usize| t.iter().map(|x| [x.0, x.1][k]).sum::<f64>();
        assert_close(dvir, sum(&more, 0) - sum(&terms, 0), 1e-10, "virial change");
        assert_close(
            dupot,
            sum(&more, 1) - sum(&terms, 1),
            1e-10,
            "energy change",
        );
    }
}
