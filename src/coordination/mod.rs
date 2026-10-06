//! The coordination penalty of the Kick potentials: the many-body term
//! that lets every particle form one bond but not more.
//!
//! ```text
//! s(r)  = smooth5((r - r1)/W + 1/2)   1 below r1 - W/2, 0 beyond r1 + W/2 (C²)
//! n_i   = sum_j s(r_ij)                the coordination number of particle i
//! E_c   = lambda sum_i [P(n_i) - P(0)] P(n) = (n - 1)^2 (1 + tanh((n - 1)/delta))/2
//! ```
//!
//! `P` is (nearly) zero for `n <= 1` and grows as `(n - 1)^2` above it.
//!
//! The coordination numbers are kept like the energy: a full count at the
//! start ([`System::coordination_reset`]), running updates by every
//! accepted move, and a full count at the end to check the running values.
//! Every particle stores its committed count (`cn_old`) and the trial
//! count of the move in progress (`cn_new`); outside a move the two are
//! equal. A move computes the trial counts of the particles it touches and
//! the change of `E_c` (`coordination_trial_*`), the acceptance uses that
//! change, and the move then commits or restores them. `E_c` is part of
//! the running energy `System::etotal`; its virial is refreshed once per
//! cycle into `System::vcoord` (see [`System::coordination_virial_update`]).
//!
//! Every method is a no-op returning 0 for a system without a Kick
//! potential (`System::coordination` is `None`).

use crate::system::System;

/// The coordination penalty: strength `lambda` (Kelvin), switch midpoint
/// `r1` and full width `w` (Angstrom), and the penalty width `delta`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoordinationPenalty {
    pub lambda: f64,
    pub midpoint: f64,
    pub width: f64,
    pub delta: f64,
}

impl CoordinationPenalty {
    pub fn new(lambda: f64, midpoint: f64, width: f64, delta: f64) -> CoordinationPenalty {
        CoordinationPenalty {
            lambda,
            midpoint,
            width,
            delta,
        }
    }

    /// The explorer page's automatic switch for the wells: from 0.1 A
    /// inside the bond length to 0.2 A past the barrier (but 0.3 A short
    /// of the dispersion minimum), at least 0.2 A wide, both rounded to
    /// 1e-3 A. Returns `(midpoint, width)`.
    pub fn page_switch(bond_distance: f64, barrier_distance: f64, dispersion_distance: f64) -> (f64, f64) {
        let round3 = |x: f64| (x * 1000.0).round() / 1000.0;
        let start = bond_distance - 0.1;
        let end = (barrier_distance + 0.2).min(dispersion_distance - 0.3);
        let width = round3(0.2f64.max(end - start));
        (round3(start + 0.5 * width), width)
    }

    /// The distance beyond which a neighbor is not counted.
    pub fn reach(&self) -> f64 {
        self.midpoint + 0.5 * self.width
    }

    /// The switch `s(r)` and `ds/dr`.
    pub fn switch(&self, r: f64) -> (f64, f64) {
        let t = (r - self.midpoint) / self.width + 0.5;
        if t <= 0.0 {
            (1.0, 0.0)
        } else if t >= 1.0 {
            (0.0, 0.0)
        } else {
            let t2 = t * t;
            (
                1.0 - t2 * t * (10.0 - 15.0 * t + 6.0 * t2),
                -30.0 * t2 * (1.0 - t) * (1.0 - t) / self.width,
            )
        }
    }

    /// `P(n)` and `dP/dn`.
    pub fn penalty(&self, n: f64) -> (f64, f64) {
        let x = n - 1.0;
        let th = (x / self.delta).tanh();
        (
            x * x * 0.5 * (1.0 + th),
            x * (1.0 + th) + x * x * 0.5 * (1.0 - th * th) / self.delta,
        )
    }

    /// The energy of one particle with coordination `n`: `lambda (P(n) - P(0))`.
    pub fn energy(&self, n: f64) -> f64 {
        self.lambda * (self.penalty(n).0 - self.penalty(0.0).0)
    }
}

/// The minimum-image distance between two positions in a cubic box.
fn distance(a: [f64; 3], b: [f64; 3], bl: f64) -> f64 {
    let mut r2 = 0.0;
    for k in 0..3 {
        let d = a[k] - b[k];
        let d = d - bl * (d / bl).round();
        r2 += d * d;
    }
    r2.sqrt()
}

impl System {
    /// The coordination numbers of all particles from a full O(N^2)
    /// count (the reference for the running values).
    pub fn coordination_counts(&self) -> Vec<f64> {
        let mut n = vec![0.0; self.npart()];
        if let Some(pen) = self.coordination {
            let bl = self.box_.length();
            for i in 0..self.npart() {
                for j in (i + 1)..self.npart() {
                    let s = pen.switch(distance(self.particles[i].position, self.particles[j].position, bl)).0;
                    n[i] += s;
                    n[j] += s;
                }
            }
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
        let counts = self.coordination_counts();
        for (p, &n) in self.particles.iter_mut().zip(&counts) {
            p.cn_old = n;
            p.cn_new = n;
        }
        self.cn_touched.clear();
        self.vcoord = self.coordination_virial_full();
        self.coordination_energy(&counts)
    }

    /// Set the trial count of particle `j` to `n` and return the change
    /// of its energy (`n` relative to its committed count).
    fn coordination_set_trial(&mut self, j: usize, n: f64) -> f64 {
        let pen = self.coordination.unwrap();
        let p = &mut self.particles[j];
        p.cn_new = n;
        self.cn_touched.push(j);
        pen.energy(n) - pen.energy(p.cn_old)
    }

    /// Trial of a displacement of particle `i` from `old` to `new`: the
    /// trial counts of `i` and of every neighbor whose count changes, and
    /// the change of `E_c`. The neighbors come from the Verlet list when it
    /// is valid (the move has ensured it), else from all particles.
    pub fn coordination_trial_move(&mut self, i: usize, old: [f64; 3], new: [f64; 3]) -> f64 {
        let Some(pen) = self.coordination else {
            return 0.0;
        };
        let bl = self.box_.length();
        let (start, end) = if self.verlet.valid {
            (self.verlet.offsets[i] as usize, self.verlet.offsets[i + 1] as usize)
        } else {
            (0, self.npart())
        };
        let mut n_i = 0.0;
        let mut de = 0.0;
        for k in start..end {
            let j = if self.verlet.valid { self.verlet.neighbors[k] as usize } else { k };
            if j == i {
                continue;
            }
            let pj = self.particles[j].position;
            let s_old = pen.switch(distance(pj, old, bl)).0;
            let s_new = pen.switch(distance(pj, new, bl)).0;
            n_i += s_new;
            if s_new != s_old {
                let n_j = self.particles[j].cn_old - s_old + s_new;
                de += self.coordination_set_trial(j, n_j);
            }
        }
        de + self.coordination_set_trial(i, n_i)
    }

    /// Trial of an insertion at `position`: the trial counts of the
    /// neighbors, and `(change of E_c, coordination of the new particle)`.
    // ponytail: full O(N) scan; walk the cell grid if insertions dominate.
    pub fn coordination_trial_insert(&mut self, position: [f64; 3]) -> (f64, f64) {
        let Some(pen) = self.coordination else {
            return (0.0, 0.0);
        };
        let bl = self.box_.length();
        let mut n_new = 0.0;
        let mut de = 0.0;
        for j in 0..self.npart() {
            let s = pen.switch(distance(self.particles[j].position, position, bl)).0;
            if s > 0.0 {
                n_new += s;
                let n_j = self.particles[j].cn_old + s;
                de += self.coordination_set_trial(j, n_j);
            }
        }
        (de + pen.energy(n_new), n_new)
    }

    /// Trial of the removal of particle `i`: the trial counts of its
    /// neighbors and the change of `E_c`.
    // ponytail: full O(N) scan, like the insertion.
    pub fn coordination_trial_remove(&mut self, i: usize) -> f64 {
        let Some(pen) = self.coordination else {
            return 0.0;
        };
        let bl = self.box_.length();
        let pi = self.particles[i].position;
        let mut de = -pen.energy(self.particles[i].cn_old);
        for j in 0..self.npart() {
            if j == i {
                continue;
            }
            let s = pen.switch(distance(self.particles[j].position, pi, bl)).0;
            if s > 0.0 {
                let n_j = self.particles[j].cn_old - s;
                de += self.coordination_set_trial(j, n_j);
            }
        }
        de
    }

    /// Trial of a volume move (the positions are already rescaled): the
    /// trial counts of all particles from a full count, and the new
    /// `E_c` (the total, not the change).
    // ponytail: full O(N^2) count per volume move; use the list if volume
    // moves of large Kick systems get slow.
    pub fn coordination_trial_volume(&mut self) -> f64 {
        if self.coordination.is_none() {
            return 0.0;
        }
        let counts = self.coordination_counts();
        self.cn_touched.clear();
        for (j, &n) in counts.iter().enumerate() {
            self.particles[j].cn_new = n;
            self.cn_touched.push(j);
        }
        self.coordination_energy(&counts)
    }

    /// Accept the trial: `cn_old = cn_new` for the touched particles.
    pub fn coordination_commit(&mut self) {
        for &j in &self.cn_touched {
            let p = &mut self.particles[j];
            p.cn_old = p.cn_new;
        }
        self.cn_touched.clear();
    }

    /// Reject the trial: `cn_new = cn_old` for the touched particles.
    pub fn coordination_restore(&mut self) {
        for &j in &self.cn_touched {
            let p = &mut self.particles[j];
            p.cn_new = p.cn_old;
        }
        self.cn_touched.clear();
    }

    /// The coordination virial `-sum_{i<j} r dE_c/dr` of the committed
    /// counts, from a full O(N^2) scan:
    /// `dE_c/dr_ij = lambda (P'(n_i) + P'(n_j)) s'(r_ij)`.
    pub fn coordination_virial_full(&self) -> f64 {
        let Some(pen) = self.coordination else {
            return 0.0;
        };
        let bl = self.box_.length();
        let mut vir = 0.0;
        for i in 0..self.npart() {
            let dp_i = pen.penalty(self.particles[i].cn_old).1;
            for j in (i + 1)..self.npart() {
                let r = distance(self.particles[i].position, self.particles[j].position, bl);
                let ds = pen.switch(r).1;
                if ds != 0.0 {
                    vir -= pen.lambda * (dp_i + pen.penalty(self.particles[j].cn_old).1) * ds * r;
                }
            }
        }
        vir
    }

    /// Refresh `vcoord`, the coordination virial of the pressure, from the
    /// committed counts (once per cycle, before sampling). It is not kept
    /// running: moving one particle changes `P'(n_j)` of all its
    /// neighbors and so every pair of theirs.
    // ponytail: full O(N^2) scan per cycle; gather over the Verlet list if
    // large Kick systems spend noticeable time here.
    pub fn coordination_virial_update(&mut self) {
        self.vcoord = self.coordination_virial_full();
    }

    /// The mean coordination number of the committed counts (0 for an
    /// empty box).
    pub fn mean_coordination(&self) -> f64 {
        if self.npart() == 0 {
            return 0.0;
        }
        self.particles.iter().map(|p| p.cn_old).sum::<f64>() / self.npart() as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::potentials::kick::{tests::page_kick, KickBond};
    use crate::potentials::ForceField;
    use crate::system::{Component, Ensemble};

    #[test]
    fn switch_and_penalty_match_the_explorer_page() {
        let pen = CoordinationPenalty::new(1.0, 2.2, 1.2, 0.05);
        // smooth5((r - r1)/W + 1/2) from the page's JavaScript.
        for (r, s) in [(1.5, 1.0), (1.6, 1.0), (1.9, 0.8964843750000002), (2.2, 0.5), (2.5, 0.10351562500000022), (3.0, 0.0)] {
            assert!((pen.switch(r).0 - s).abs() < 1e-15, "s({r})");
        }
        // cPen(n) from the page's JavaScript.
        for (n, p) in [(0.0, 0.0), (0.9, 0.0001798620996209154), (1.0, 0.0), (1.1, 0.009820137900379102), (1.5, 0.24999999948471158), (2.0, 1.0), (3.0, 4.0)] {
            assert!((pen.penalty(n).0 - p).abs() < 1e-15, "P({n})");
        }
        assert!((pen.reach() - 2.8).abs() < 1e-12);
        // The page's automatic switch for its default wells.
        assert_eq!(CoordinationPenalty::page_switch(1.7, 2.6, 3.5), (2.2, 1.2));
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
        let mut ens = Ensemble::new(&[box_len], 300.0, 1, &[component]);
        for &p in positions {
            let particle = ens.components[0].make_particle(p, 0);
            ens.systems[0].add_particle(particle);
        }
        let ec = ens.systems[0].coordination_reset();
        (ens, ec)
    }

    #[test]
    fn a_dimer_is_free_and_a_trimer_pays_about_lambda() {
        let lambda = page_kick(KickBond::Morse { beta: 2.5 }, None).coordination.lambda;
        // The page's switch starts 0.1 A inside the bond length, so a
        // bonded neighbor counts s(r_b) = 0.995, slightly below 1.
        let s_b = page_kick(KickBond::Morse { beta: 2.5 }, None).coordination.switch(1.7).0;
        assert!((s_b - 0.995).abs() < 1e-3);
        // A bonded pair: n = s(r_b) each, a vanishing penalty.
        let (ens, ec) = kick_system(&[[5.0, 5.0, 5.0], [6.7, 5.0, 5.0]], 20.0);
        assert!((ens.systems[0].particles[0].cn_old - s_b).abs() < 1e-12);
        assert!(ec.abs() < 1e-4 * lambda, "dimer E_c = {ec}");
        // A linear trimer at the bond length: the middle one has n = 2 s(r_b)
        // with P close to 1, so E_c is about lambda (the page's claim).
        let (ens, ec) = kick_system(&[[5.0, 5.0, 5.0], [6.7, 5.0, 5.0], [8.4, 5.0, 5.0]], 20.0);
        assert!((ens.systems[0].particles[1].cn_old - 2.0 * s_b).abs() < 1e-12);
        assert!((ec / lambda - 1.0).abs() < 0.03, "trimer E_c = {ec}");
        // Far apart: nothing counted.
        let (_, ec) = kick_system(&[[2.0, 2.0, 2.0], [12.0, 12.0, 12.0]], 20.0);
        assert!(ec.abs() < 1e-9 * lambda);
    }

    #[test]
    fn the_virial_is_minus_the_volume_derivative_of_e_c() {
        // A cluster with partial counts (distances inside the switch):
        // under a uniform scaling r -> (1 + e) r, dE_c/de = -W.
        let positions = [[5.0, 5.0, 5.0], [6.9, 5.1, 5.0], [5.3, 6.95, 5.2], [7.2, 7.0, 5.6], [4.0, 4.4, 6.5]];
        let (ens, _) = kick_system(&positions, 20.0);
        let w = ens.systems[0].coordination_virial_full();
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
        let (mut ens, ec0) = kick_system(&[[5.0, 5.0, 5.0], [6.7, 5.0, 5.0], [9.5, 5.0, 5.0]], 20.0);
        let sys = &mut ens.systems[0];
        // Move particle 2 next to particle 1: a trimer forms.
        let old = sys.particles[2].position;
        let new = [8.4, 5.0, 5.0];
        let de = sys.coordination_trial_move(2, old, new);
        assert!(de > 0.0);
        // Rejected: nothing changes.
        sys.coordination_restore();
        assert!(sys.particles.iter().all(|p| p.cn_new == p.cn_old));
        // Accepted: the counts equal a fresh full count, E_c moves by de.
        let de = sys.coordination_trial_move(2, old, new);
        sys.particles[2].position = new;
        sys.coordination_commit();
        let fresh = sys.coordination_counts();
        for (p, n) in sys.particles.iter().zip(&fresh) {
            assert!((p.cn_old - n).abs() < 1e-12);
            assert_eq!(p.cn_new, p.cn_old);
        }
        assert!((ec0 + de - sys.coordination_energy(&fresh)).abs() < 1e-6);
        // Removal and re-insertion of the middle particle.
        let ec = sys.coordination_energy(&fresh);
        let de_rem = sys.coordination_trial_remove(1);
        sys.coordination_restore();
        let pos = sys.particles[1].position;
        let removed = sys.coordination_trial_remove(1);
        assert_eq!(removed, de_rem);
        sys.coordination_commit();
        let mut particle = sys.remove_particle(1);
        let without = sys.coordination_energy(&sys.coordination_counts());
        assert!((ec + de_rem - without).abs() < 1e-6);
        let (de_ins, n) = sys.coordination_trial_insert(pos);
        sys.coordination_commit();
        particle.cn_old = n;
        particle.cn_new = n;
        sys.add_particle(particle);
        assert!((without + de_ins - ec).abs() < 1e-6);
        for (p, n) in sys.particles.iter().zip(sys.coordination_counts()) {
            assert!((p.cn_old - n).abs() < 1e-12);
        }
    }

    #[test]
    fn systems_without_a_kick_potential_have_no_coordination() {
        let mut ens = crate::system::testing::test_ensemble(8, 8.0, 1.0, 1);
        let sys = &mut ens.systems[0];
        assert!(sys.coordination.is_none());
        assert_eq!(sys.coordination_reset(), 0.0);
        assert_eq!(sys.coordination_trial_move(0, [0.0; 3], [1.0; 3]), 0.0);
        assert_eq!(sys.coordination_trial_insert([1.0; 3]), (0.0, 0.0));
        assert_eq!(sys.coordination_trial_volume(), 0.0);
        assert_eq!(sys.coordination_virial_full(), 0.0);
        assert!(sys.cn_touched.is_empty());
    }
}
