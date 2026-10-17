//! The coordination penalty of the Kick potentials: the many-body term
//! that lets every particle form one bond but not more.
//!
//! ```text
//! t     = (r - r_s)/W + 1
//! s(r)  = 1 - t^3 (10 - 15 t + 6 t^2)  1 below r_s - W (t <= 0), 0 beyond r_s (t >= 1); C²
//! n_i   = sum_j s(r_ij)                 the coordination number of particle i
//! P(n)  = (n - 1)^2 (1 + tanh((n - 1)/delta))/2
//! E_c   = lambda sum_i [P(n_i) - P(0)]
//! ```
//!
//! `P` is (nearly) zero for `n <= 1` and grows as `(n - 1)^2` above it.
//!
//! The coordination numbers are kept like the energy: a full count at
//! the start ([`System::coordination_reset`]), running updates by every
//! accepted move, and a full count at the end to check them. Every
//! particle stores its committed count (`cn_old`) and the trial count of
//! the move in progress (`cn_new`; equal outside a move). A move computes
//! the trial counts of the particles it touches and the change of `E_c`
//! (`coordination_trial_*`), the acceptance uses that change, and the
//! move then commits or restores them. A regrow (`coordination_trial_regrow`)
//! walks both its old and its new position. `E_c` is part of the running
//! energy `System::etotal`; its virial `System::vcoord` is refreshed once
//! per cycle. The pairs within the switch come from the walks of
//! `crate::neighbors` on the coordination list.
//!
//! Every method returns 0 for a system without a Kick potential
//! (`System::coordination` is `None`).

use crate::neighbors::{ListKind, WalkMode};
use crate::system::{Ensemble, Fixed, ParticleRef, System, fixed_distance2};

/// The coordination penalty: strength `lambda` (Kelvin), the switch
/// cut-off `r_s` (where `s` reaches 0) and its width `w` (Angstrom; `s = 1`
/// up to `r_s - w`), and the penalty width `delta`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoordinationPenalty {
    /// The strength `lambda` in Kelvin (`CoordinationStrength`).
    pub strength: f64,
    /// The switch cut-off `r_s` in Angstrom: `s(r_s) = 0`
    /// (`SwitchCutoff`).
    pub switch_cutoff: f64,
    /// The switch width `w` in Angstrom: `s = 1` up to `r_s - w`
    /// (`SwitchWidth`).
    pub switch_width: f64,
    /// The penalty width `delta` in coordination numbers
    /// (`PenaltyWidth`).
    pub penalty_width: f64,
}

impl CoordinationPenalty {
    /// The distance up to which a neighbor counts fully (`s = 1`).
    pub fn start(&self) -> f64 {
        self.switch_cutoff - self.switch_width
    }

    /// The switch `s(r)` and `ds/dr`.
    pub fn switch(&self, r: f64) -> (f64, f64) {
        let t = (r - self.switch_cutoff) / self.switch_width + 1.0;
        if t <= 0.0 {
            (1.0, 0.0)
        } else if t >= 1.0 {
            (0.0, 0.0)
        } else {
            let t2 = t * t;
            (
                1.0 - t2 * t * (10.0 - 15.0 * t + 6.0 * t2),
                -30.0 * t2 * (1.0 - t) * (1.0 - t) / self.switch_width,
            )
        }
    }

    /// `P(n)` and `dP/dn`.
    pub fn penalty(&self, n: f64) -> (f64, f64) {
        let x = n - 1.0;
        let th = (x / self.penalty_width).tanh();
        (
            x * x * 0.5 * (1.0 + th),
            x * (1.0 + th) + x * x * 0.5 * (1.0 - th * th) / self.penalty_width,
        )
    }

    /// The energy of one particle with coordination `n`: `lambda (P(n) - P(0))`.
    pub fn energy(&self, n: f64) -> f64 {
        self.strength * (self.penalty(n).0 - self.penalty(0.0).0)
    }
}

impl Ensemble {
    /// Refresh the coordination virial of every box from its committed
    /// counts.
    pub fn refresh_coordination_virials(&mut self) {
        for sys in &mut self.systems {
            sys.vcoord = sys.coordination_virial();
        }
    }
}

impl System {
    /// The end-of-run coordination check: per particle the running
    /// coordination number and a full recount.
    pub fn coordination_check(&self) -> (Vec<f64>, Vec<f64>) {
        let running = self.particles.iter().map(ParticleRef::cn_old).collect();
        (running, self.coordination_counts(WalkMode::FullScan, 1.0))
    }

    /// The coordination numbers of all particles of the configuration
    /// rescaled by `scale` (see `System::pair_level`); zeros without a
    /// penalty.
    pub fn coordination_counts(&self, mode: WalkMode, scale: f64) -> Vec<f64> {
        let mut n = vec![0.0; self.npart()];
        if let Some(pen) = self.coordination {
            let (points, s) = (self.particles.fixed_positions(), self.particles.spacing());
            self.for_each_candidate_pair(mode, ListKind::Coordination, scale, |i, j| {
                let r = fixed_distance2(points[i], points[j], s).sqrt();
                let w = pen.switch(r).0;
                n[i] += w;
                n[j] += w;
            });
        }
        n
    }

    /// The coordination energy `E_c` of the given coordination numbers.
    pub fn coordination_energy(&self, counts: &[f64]) -> f64 {
        match self.coordination {
            Some(pen) => counts.iter().map(|&n| pen.energy(n)).sum(),
            None => 0.0,
        }
    }

    /// Full count: set `cn_old = cn_new` of every particle to its fresh
    /// coordination number and return `E_c` (the start of a run, or a
    /// restart). Also refreshes `vcoord`.
    pub fn coordination_reset(&mut self) -> f64 {
        if self.coordination.is_none() {
            return 0.0;
        }
        let counts = self.coordination_counts(WalkMode::FullScan, 1.0);
        self.particles.set_coordination(&counts);
        self.cn_touched.clear();
        self.vcoord = self.coordination_virial();
        self.coordination_energy(&counts)
    }

    /// Set the trial count of particle `j` to `n` and return the change
    /// of its energy (`n` relative to its committed count).
    fn coordination_set_trial(&mut self, j: usize, n: f64) -> f64 {
        let pen = self.coordination.unwrap();
        let mut p = self.particles.get_mut(j);
        p.set_cn_new(n);
        let old = p.cn_old();
        self.cn_touched.push(j);
        pen.energy(n) - pen.energy(old)
    }

    /// Trial of a displacement of particle `i` from the lattice point
    /// `old` to `new`: the trial counts of `i` and of every neighbor whose
    /// count changes, and the change of `E_c`. The move has ensured the
    /// neighbor list.
    // The switch is exactly 0 or 1 outside its range, so the changed-count
    // check is an exact comparison on purpose.
    #[allow(clippy::float_cmp)]
    pub fn coordination_trial_move(&mut self, i: usize, old: [Fixed; 3], new: [Fixed; 3]) -> f64 {
        let Some(pen) = self.coordination else {
            return 0.0;
        };
        let s = self.particles.spacing();
        let mut n_i = 0.0;
        let mut changed = Vec::new();
        self.for_each_candidate(WalkMode::Auto, Some(i), new, ListKind::Coordination, |j| {
            let qj = self.particles.get(j).fixed();
            let s_old = pen.switch(fixed_distance2(qj, old, s).sqrt()).0;
            let s_new = pen.switch(fixed_distance2(qj, new, s).sqrt()).0;
            n_i += s_new;
            if s_new != s_old {
                changed.push((j, self.particles.get(j).cn_old() - s_old + s_new));
            }
        });
        let de: f64 = changed
            .into_iter()
            .map(|(j, n_j)| self.coordination_set_trial(j, n_j))
            .sum();
        de + self.coordination_set_trial(i, n_i)
    }

    /// Trial of a regrow of particle `i` from `old` to `new` (anywhere in
    /// the box): the neighbors within the switch of `old` lose their
    /// contact with `i`, those of `new` gain one, a neighbor of both
    /// changes by `s_new - s_old`; `i` is counted afresh at `new`.
    /// Returns the change of `E_c`. The move has ensured the neighbor
    /// list.
    // As in `coordination_trial_move`: an exact comparison on purpose.
    #[allow(clippy::float_cmp)]
    pub fn coordination_trial_regrow(&mut self, i: usize, old: [f64; 3], new: [f64; 3]) -> f64 {
        let Some(pen) = self.coordination else {
            return 0.0;
        };
        // (j, s_old, s_new) of every neighbor of either position.
        let mut contacts: Vec<(usize, f64, f64)> = self
            .coordination_contacts(&pen, WalkMode::Auto, Some(i), old)
            .into_iter()
            .map(|(j, s)| (j, s, 0.0))
            .collect();
        let mut n_i = 0.0;
        for (j, s) in self.coordination_contacts(&pen, WalkMode::Relocated, Some(i), new) {
            n_i += s;
            match contacts.iter_mut().find(|c| c.0 == j) {
                Some(c) => c.2 = s,
                None => contacts.push((j, 0.0, s)),
            }
        }
        let mut de = 0.0;
        for (j, s_old, s_new) in contacts {
            if s_new != s_old {
                de +=
                    self.coordination_set_trial(j, self.particles.get(j).cn_old() - s_old + s_new);
            }
        }
        de + self.coordination_set_trial(i, n_i)
    }

    /// The neighbors of a probe at `position` within the switch (`j`,
    /// `s(r_j)`), from the candidates of [`System::for_each_candidate`]
    /// with walk `mode`.
    fn coordination_contacts(
        &self,
        pen: &CoordinationPenalty,
        mode: WalkMode,
        index: Option<usize>,
        position: [f64; 3],
    ) -> Vec<(usize, f64)> {
        let spacing = self.particles.spacing();
        let q = self.particles.lattice_point(position);
        let mut contacts = Vec::new();
        self.for_each_candidate(mode, index, q, ListKind::Coordination, |j| {
            let r = fixed_distance2(self.particles.get(j).fixed(), q, spacing).sqrt();
            let s = pen.switch(r).0;
            if s > 0.0 {
                contacts.push((j, s));
            }
        });
        contacts
    }

    /// Trial of an insertion at `position`: the trial counts of the
    /// neighbors, and `(change of E_c, coordination of the new particle)`.
    pub fn coordination_trial_insert(&mut self, position: [f64; 3]) -> (f64, f64) {
        let Some(pen) = self.coordination else {
            return (0.0, 0.0);
        };
        let mut n_new = 0.0;
        let mut de = 0.0;
        for (j, s) in self.coordination_contacts(&pen, WalkMode::Auto, None, position) {
            n_new += s;
            de += self.coordination_set_trial(j, self.particles.get(j).cn_old() + s);
        }
        (de + pen.energy(n_new), n_new)
    }

    /// Trial of the removal of particle `i`: the trial counts of its
    /// neighbors and the change of `E_c`.
    pub fn coordination_trial_remove(&mut self, i: usize) -> f64 {
        let Some(pen) = self.coordination else {
            return 0.0;
        };
        let mut de = -pen.energy(self.particles.get(i).cn_old());
        for (j, s) in self.coordination_contacts(
            &pen,
            WalkMode::Auto,
            Some(i),
            self.particles.get(i).position(),
        ) {
            de += self.coordination_set_trial(j, self.particles.get(j).cn_old() - s);
        }
        de
    }

    /// Trial of a volume move whose positions are already rescaled by
    /// `scale` (the move's scale): the trial counts of all particles and
    /// the new `E_c` (the total, not the change).
    pub fn coordination_trial_volume(&mut self, scale: f64) -> f64 {
        if self.coordination.is_none() {
            return 0.0;
        }
        let counts = self.coordination_counts(WalkMode::Auto, scale);
        self.cn_touched.clear();
        for (j, &n) in counts.iter().enumerate() {
            self.particles.get_mut(j).set_cn_new(n);
            self.cn_touched.push(j);
        }
        self.coordination_energy(&counts)
    }

    /// Close the trial: commit it when `accepted`, else restore. Runs
    /// before any particle of the trial is removed or added: the touched
    /// particles are indices of the configuration of the trial.
    pub fn coordination_finish(&mut self, accepted: bool) {
        if accepted {
            self.coordination_commit();
        } else {
            self.coordination_restore();
        }
    }

    /// Accept the trial: `cn_old = cn_new` for the touched particles.
    pub fn coordination_commit(&mut self) {
        self.coordination_settle(true);
    }

    /// Reject the trial: `cn_new = cn_old` for the touched particles.
    pub fn coordination_restore(&mut self) {
        self.coordination_settle(false);
    }

    /// End the trial of the touched particles: the trial counts become
    /// the committed ones (`accepted`) or are reset to them.
    fn coordination_settle(&mut self, accepted: bool) {
        for &j in &self.cn_touched {
            let mut p = self.particles.get_mut(j);
            if accepted {
                let n = p.cn_new();
                p.set_cn_old(n);
            } else {
                let n = p.cn_old();
                p.set_cn_new(n);
            }
        }
        self.cn_touched.clear();
    }

    /// The coordination virial `-sum_{i<j} r dE_c/dr` of the committed
    /// counts over the candidate pairs (all pairs before the list is
    /// built): `dE_c/dr_ij = lambda (P'(n_i) + P'(n_j)) s'(r_ij)`.
    pub fn coordination_virial(&self) -> f64 {
        let Some(pen) = self.coordination else {
            return 0.0;
        };
        let (points, s) = (self.particles.fixed_positions(), self.particles.spacing());
        let mut vir = 0.0;
        self.for_each_candidate_pair(WalkMode::Auto, ListKind::Coordination, 1.0, |i, j| {
            let r = fixed_distance2(points[i], points[j], s).sqrt();
            let ds = pen.switch(r).1;
            if ds != 0.0 {
                let dp = pen.penalty(self.particles.get(i).cn_old()).1
                    + pen.penalty(self.particles.get(j).cn_old()).1;
                vir -= pen.strength * dp * ds * r;
            }
        });
        vir
    }

    /// The mean coordination number of the committed counts (0 for an
    /// empty box).
    pub fn mean_coordination(&self) -> f64 {
        if self.npart() == 0 {
            return 0.0;
        }
        self.particles.iter().map(ParticleRef::cn_old).sum::<f64>() / self.npart() as f64
    }
}

#[cfg(test)]
// The switch and penalty reference values are copied verbatim from the
// explorer page's JavaScript.
#[allow(clippy::unreadable_literal)]
mod tests {
    use super::*;
    use crate::potentials::ForceField;
    use crate::potentials::kick::{KickBond, tests::page_kick};
    use crate::system::{Component, Ensemble};

    #[test]
    fn switch_and_penalty_match_the_explorer_page() {
        // Cut-off 2.8, width 1.2: the page's switch with r1 = 2.2, W = 1.2.
        let pen = CoordinationPenalty {
            strength: 1.0,
            switch_cutoff: 2.8,
            switch_width: 1.2,
            penalty_width: 0.05,
        };
        // smooth5((r - r1)/W + 1/2) from the page's JavaScript.
        for (r, s) in [
            (1.5, 1.0),
            (1.6, 1.0),
            (1.9, 0.8964843750000002),
            (2.2, 0.5),
            (2.5, 0.10351562500000022),
            (3.0, 0.0),
        ] {
            assert!((pen.switch(r).0 - s).abs() < 1e-15, "s({r})");
        }
        // cPen(n) from the page's JavaScript.
        for (n, p) in [
            (0.0, 0.0),
            (0.9, 0.0001798620996209154),
            (1.0, 0.0),
            (1.1, 0.009820137900379102),
            (1.5, 0.24999999948471158),
            (2.0, 1.0),
            (3.0, 4.0),
        ] {
            assert!((pen.penalty(n).0 - p).abs() < 1e-15, "P({n})");
        }
        assert!((pen.start() - 1.6).abs() < 1e-12);
        // The derivatives against central differences.
        let h = 1e-6;
        for x in [1.7, 2.0, 2.4, 2.7] {
            let fd = (pen.switch(x + h).0 - pen.switch(x - h).0) / (2.0 * h);
            assert!((pen.switch(x).1 - fd).abs() < 1e-6, "s'({x})");
        }
        for n in [0.3, 0.98, 1.02, 1.6, 2.5] {
            let fd = (pen.penalty(n + h).0 - pen.penalty(n - h).0) / (2.0 * h);
            assert!((pen.penalty(n).1 - fd).abs() < 1e-5, "P'({n})");
        }
    }

    /// A single-box Kick system with particles at `positions` in a box of
    /// edge `box_len`, with the counts and `E_c` reset.
    fn kick_system(positions: &[[f64; 3]], box_len: f64) -> (Ensemble, f64) {
        let kick = page_kick(KickBond::Morse { beta: 2.5 }, None);
        let component = Component {
            name: "K".to_string(),
            mass: 46.0,
            force_field: ForceField::Kick(Box::new(kick)),
        };
        let mut ens = Ensemble::new(&[[box_len; 3]], 300.0, 1, &[component]);
        for &p in positions {
            let particle = ens.components[0].make_particle(p, 0);
            ens.systems[0].add_particle(particle);
        }
        let ec = ens.systems[0].coordination_reset();
        (ens, ec)
    }

    #[test]
    fn a_dimer_is_free_and_a_trimer_pays_about_lambda() {
        let lambda = page_kick(KickBond::Morse { beta: 2.5 }, None)
            .coordination
            .strength;
        // The switch starts beyond the bond length: a bonded neighbor
        // counts fully.
        let s_b = page_kick(KickBond::Morse { beta: 2.5 }, None)
            .coordination
            .switch(1.7)
            .0;
        assert_eq!(s_b, 1.0);
        // A bonded pair: n = s(r_b) each, a vanishing penalty.
        let (ens, ec) = kick_system(&[[5.0, 5.0, 5.0], [6.7, 5.0, 5.0]], 20.0);
        assert!((ens.systems[0].particles.get(0).cn_old() - s_b).abs() < 1e-12);
        assert_eq!(ec, 0.0, "dimer E_c");
        // A linear trimer at the bond length: the middle one has n = 2
        // with P close to 1, so E_c is about lambda (the page's claim).
        let (ens, ec) = kick_system(&[[5.0, 5.0, 5.0], [6.7, 5.0, 5.0], [8.4, 5.0, 5.0]], 20.0);
        assert!((ens.systems[0].particles.get(1).cn_old() - 2.0 * s_b).abs() < 1e-12);
        assert!((ec / lambda - 1.0).abs() < 0.03, "trimer E_c = {ec}");
        // Far apart: nothing counted.
        let (_, ec) = kick_system(&[[2.0, 2.0, 2.0], [12.0, 12.0, 12.0]], 20.0);
        assert!(ec.abs() < 1e-9 * lambda);
    }

    #[test]
    fn the_virial_is_minus_the_volume_derivative_of_e_c() {
        // A cluster with partial counts (distances inside the switch):
        // under a uniform scaling r -> (1 + e) r, dE_c/de = -W.
        let positions = [
            [5.0, 5.0, 5.0],
            [6.9, 5.1, 5.0],
            [5.3, 6.95, 5.2],
            [7.2, 7.0, 5.6],
            [4.0, 4.4, 6.5],
        ];
        let (ens, _) = kick_system(&positions, 20.0);
        let w = ens.systems[0].coordination_virial();
        let e = |scale: f64| {
            let scaled: Vec<[f64; 3]> = positions.iter().map(|p| p.map(|c| c * scale)).collect();
            kick_system(&scaled, 20.0 * scale).1
        };
        let h = 1e-6;
        let fd = -(e(1.0 + h) - e(1.0 - h)) / (2.0 * h);
        assert!(w.abs() > 1.0, "the test needs a nonzero virial");
        assert!((w - fd).abs() < 1e-5 * w.abs(), "virial {w} vs -dE/de {fd}");
    }

    #[test]
    fn trials_commit_and_restore_the_counts() {
        let (mut ens, ec0) =
            kick_system(&[[5.0, 5.0, 5.0], [6.7, 5.0, 5.0], [9.5, 5.0, 5.0]], 20.0);
        let sys = &mut ens.systems[0];
        // Move particle 2 next to particle 1: a trimer forms.
        let old = sys.particles.get(2).fixed();
        let new = sys.particles.lattice_point([8.4, 5.0, 5.0]);
        let de = sys.coordination_trial_move(2, old, new);
        assert!(de > 0.0);
        // Rejected: nothing changes.
        sys.coordination_restore();
        assert!(sys.particles.iter().all(|p| p.cn_new() == p.cn_old()));
        // Accepted: the counts equal a fresh full count, E_c moves by de.
        let de = sys.coordination_trial_move(2, old, new);
        sys.particles.get_mut(2).set_fixed(new);
        sys.coordination_commit();
        let fresh = sys.coordination_counts(WalkMode::FullScan, 1.0);
        for (p, n) in sys.particles.iter().zip(&fresh) {
            assert!((p.cn_old() - n).abs() < 1e-12);
            assert_eq!(p.cn_new(), p.cn_old());
        }
        assert!((ec0 + de - sys.coordination_energy(&fresh)).abs() < 1e-6);
        // Removal and re-insertion of the middle particle.
        let ec = sys.coordination_energy(&fresh);
        let de_rem = sys.coordination_trial_remove(1);
        sys.coordination_restore();
        let pos = sys.particles.get(1).position();
        let removed = sys.coordination_trial_remove(1);
        assert_eq!(removed, de_rem);
        sys.coordination_commit();
        let mut particle = sys.remove_particle(1);
        let without = sys.coordination_energy(&sys.coordination_counts(WalkMode::FullScan, 1.0));
        assert!((ec + de_rem - without).abs() < 1e-6);
        let (de_ins, n) = sys.coordination_trial_insert(pos);
        sys.coordination_commit();
        particle.cn_old = n;
        particle.cn_new = n;
        sys.add_particle(particle);
        assert!((without + de_ins - ec).abs() < 1e-6);
        for (p, n) in sys
            .particles
            .iter()
            .zip(sys.coordination_counts(WalkMode::FullScan, 1.0))
        {
            assert!((p.cn_old() - n).abs() < 1e-12);
        }
    }

    #[test]
    fn moves_through_the_lists_and_the_grids_keep_the_counts_exact() {
        // The three regimes of a Kick system: both lists on, only the
        // short coordination list on (a long pair cut-off), both off.
        // The small-box walks of the moves only see the last one. Every
        // cycle the coordination probes through the list, through the
        // grid and over all particles must give the full count of every
        // particle, and the virial over the candidate pairs the
        // all-pairs one.
        use crate::system::testing::*;
        // (dispersion cut-off ratio, box, particles per box, max displacement, pair list on, coordination list on)
        let cases = [
            (1.2, 26.0, 300, 0.15, true, true),
            (2.5, 18.0, 100, 0.15, false, true),
            (1.2, 18.0, 100, 1.0, false, false),
        ];
        for (ratio, box_len, n, delta, pair_on, coord_on) in cases {
            let what = format!("cut-off ratio {ratio}, box {box_len}, delta {delta}");
            let component = kick(KickBond::Morse { beta: 2.5 }, 300.0, ratio);
            let mut s = ensemble(&[component], &[&[n], &[n]], box_len, 300.0, 11);
            // The list radius follows the maximum displacement.
            for sys in &mut s.systems {
                sys.translation.max_step = delta;
            }
            s.gibbs_volume_change.max_step = 150.0;
            for _ in 0..6 {
                // Enough moves per cycle (~30 per particle) to drift
                // particles past the skin: the lists must rebuild
                // themselves in between.
                for _ in 0..20_000 {
                    s.translation();
                }
                s.gibbs_swap();
                s.gibbs_volume_change();
                check_running_state(&s, 1e-7, &what);
                for sys in &mut s.systems {
                    // Fresh lists (an accepted swap leaves them invalid).
                    sys.invalidate_neighbor_list();
                    sys.ensure_neighbor_list(delta);
                    assert_eq!(
                        (sys.verlet.valid, sys.verlet_coord.valid),
                        (pair_on, coord_on),
                        "{what}"
                    );
                    let full = sys.coordination_counts(WalkMode::FullScan, 1.0);
                    let mut grid = sys.clone();
                    grid.verlet_coord.valid = false;
                    let mut all = sys.clone();
                    all.invalidate_neighbor_list();
                    if coord_on {
                        assert!(grid.verlet_coord.grid_usable(), "{what}");
                    }
                    for probe in [&*sys, &grid, &all] {
                        let pen = probe.coordination.unwrap();
                        for (i, &n_full) in full.iter().enumerate() {
                            let pos = probe.particles.get(i).position();
                            let n: f64 = probe
                                .coordination_contacts(&pen, WalkMode::Auto, Some(i), pos)
                                .iter()
                                .map(|c| c.1)
                                .sum();
                            assert!(
                                (n - n_full).abs() < 1e-12,
                                "{what}, particle {i}: {n} vs {n_full}"
                            );
                            // An insertion probe on top of i also counts i (s(0) = 1).
                            let m: f64 = probe
                                .coordination_contacts(&pen, WalkMode::Auto, None, pos)
                                .iter()
                                .map(|c| c.1)
                                .sum();
                            assert!(
                                (m - n_full - 1.0).abs() < 1e-12,
                                "{what}, probe at {i}: {m} vs {n_full} + 1"
                            );
                        }
                    }
                    let (w, w_all) = (sys.coordination_virial(), all.coordination_virial());
                    assert!(
                        (w - w_all).abs() <= 1e-9 * (1.0 + w_all.abs()),
                        "{what}: virial {w} vs {w_all}"
                    );
                }
            }
            let accepted = s.systems[0].translation.accepted + s.systems[1].translation.accepted;
            assert!(accepted > 0 && s.gibbs_volume_change.accepted > 0, "{what}");
            check_running_state(&s, 1e-7, &what);
            assert!(
                s.systems[0].mean_coordination() > 0.0,
                "{what}: some bonds must form"
            );
        }
    }

    #[test]
    fn systems_without_a_kick_potential_have_no_coordination() {
        use crate::system::testing::{ensemble, lj};
        let mut ens = ensemble(&[lj()], &[&[8]], 8.0, 1.0, 1);
        let sys = &mut ens.systems[0];
        assert!(sys.coordination.is_none());
        assert_eq!(sys.coordination_reset(), 0.0);
        let (a, b) = (
            sys.particles.lattice_point([0.0; 3]),
            sys.particles.lattice_point([1.0; 3]),
        );
        assert_eq!(sys.coordination_trial_move(0, a, b), 0.0);
        assert_eq!(sys.coordination_trial_insert([1.0; 3]), (0.0, 0.0));
        assert_eq!(sys.coordination_trial_volume(1.0), 0.0);
        assert_eq!(sys.coordination_virial(), 0.0);
        assert_eq!(sys.cn_touched, [] as [usize; 0]);
    }
}
