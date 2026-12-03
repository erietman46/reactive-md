//! The classification of the particles of a Kick box into monomers,
//! dimers and neither, by the three methods of [`KickMethod`]
//! (`docs/kick/dimer-sampling.md`).

use super::KickMethod;
use crate::coordination::CoordinationPenalty;
use crate::neighbors::{ListKind, WalkMode, walk_pairs};
use crate::sampling::clusters::states::{Cutoffs, MONOMER, Within, pair_label};
use crate::system::{System, fixed_distance2};

/// The neighbors of every particle of one configuration.
pub struct Neighbors {
    /// Per particle: the neighbors within the bond cut-off.
    bond: Vec<Within>,
    /// The same within the monomer cut-off, and the squared distance to
    /// the last one found.
    monomer: Vec<Within>,
    monomer_r2: Vec<f64>,
    /// The neighbor of the largest switch and that switch (0 without
    /// one).
    pub strongest: Vec<(u32, f64)>,
}

impl Neighbors {
    /// One walk over the pairs of the coordination list of `sys` (the
    /// switch cut-off plus the skin; validation keeps every cut-off within
    /// the switch cut-off). The switch is that of the coordination
    /// penalty.
    pub fn of(sys: &mut System, cutoffs: Cutoffs) -> Neighbors {
        let delta = sys.list_delta();
        sys.ensure_neighbor_list(delta);
        let sys = &*sys;
        let n = sys.npart();
        let mut nb = Neighbors {
            bond: vec![Within::default(); n],
            monomer: vec![Within::default(); n],
            monomer_r2: vec![f64::INFINITY; n],
            strongest: vec![(MONOMER, 0.0); n],
        };
        let switch: Option<CoordinationPenalty> = sys.coordination;
        let s = sys.particles.spacing();
        let (bond2, monomer2) = (cutoffs.bond.powi(2), cutoffs.monomer.powi(2));
        walk_pairs!(
            sys,
            WalkMode::Auto,
            ListKind::Coordination,
            1.0,
            |i, j, pi, pj| {
                let r2 = fixed_distance2(pi.fixed(), pj.fixed(), s);
                for (a, b) in [(i, j), (j, i)] {
                    if r2 < bond2 {
                        nb.bond[a].add(b);
                    }
                    if r2 < monomer2 {
                        nb.monomer[a].add(b);
                        nb.monomer_r2[a] = r2;
                    }
                    if let Some(pen) = switch {
                        let w = pen.switch(r2).0;
                        if w > nb.strongest[a].1 {
                            nb.strongest[a] = (b as u32, w);
                        }
                    }
                }
            }
        );
        nb
    }

    /// The label of every particle by `method`: the partner of a dimer,
    /// [`MONOMER`] or `NEITHER` ([`pair_label`]). Coordination: the
    /// neighbor of the largest switch, [`MONOMER`] without one.
    pub fn labels(&self, method: KickMethod, cutoffs: Cutoffs) -> Vec<u32> {
        let dimer2 = cutoffs.dimer.powi(2);
        (0..self.bond.len())
            .map(|i| match method {
                KickMethod::Hard => pair_label(&self.bond, i, true),
                KickMethod::StableStates => {
                    pair_label(&self.monomer, i, self.monomer_r2[i] < dimer2)
                }
                KickMethod::Coordination => self.strongest[i].0,
            })
            .collect()
    }
}

/// The Coordination counts of `sys` from the committed coordination numbers
/// (kept by the moves and set by every force pass): the dimers
/// `sum_i min(n_i, 1) / 2`, the rest monomers, none in neither.
pub fn coordination_counts(sys: &System) -> [f64; 3] {
    // shortcut: Monte Carlo updates `cn_old` by `n - s_old + s_new` per
    // accepted move, so only a pair inside the switch window (s not
    // exactly 0 or 1) can leave a rounding residue against a fresh count;
    // the end-of-run `coordination_max_diff` reports it (0 after the 11000
    // cycles of examples/kick-morse.json), far below the block errors of
    // these counts. Count afresh in the walk if a test ever needs exact
    // values such as `n == 1`.
    let dimers = sys
        .particles
        .iter()
        .map(|p| p.cn_old().min(1.0))
        .sum::<f64>()
        / 2.0;
    [sys.npart() as f64 - 2.0 * dimers, dimers, 0.0]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::clusters::states::{NEITHER, counts};
    use crate::system::testing::{ensemble, kick_morse};

    /// The test Kick potential (`r_b` 1.7, `r_h` 2.6, switch 1.8 to
    /// 2.8 A) with the default cut-offs.
    const CUTOFFS: Cutoffs = Cutoffs {
        bond: 2.6,
        dimer: 1.8,
        monomer: 2.8,
    };

    /// Particles at `positions` in a 30 A box, the coordination numbers
    /// counted afresh.
    fn placed(positions: &[[f64; 3]]) -> System {
        let mut ens = ensemble(&[kick_morse(300.0)], &[&[positions.len()]], 30.0, 300.0, 1);
        let sys = &mut ens.systems[0];
        for (i, &r) in positions.iter().enumerate() {
            sys.particles.get_mut(i).move_to(r);
        }
        sys.invalidate_neighbor_list();
        sys.coordination_reset();
        ens.systems.swap_remove(0)
    }

    #[test]
    fn every_method_sorts_dimers_monomers_and_the_rest() {
        let mut sys = placed(&[
            // 0-1: a dimer at the bond length.
            [5.0, 5.0, 5.0],
            [6.7, 5.0, 5.0],
            // 2: a monomer.
            [15.0, 15.0, 15.0],
            // 3-4-5: a chain of three, 2.0 A apart.
            [5.0, 20.0, 5.0],
            [7.0, 20.0, 5.0],
            [9.0, 20.0, 5.0],
            // 6-7: a pair at 2.2 A, in the window between the stable
            // states; across the boundary.
            [29.0, 5.0, 25.0],
            [1.2, 5.0, 25.0],
        ]);
        let nb = Neighbors::of(&mut sys, CUTOFFS);
        let (m, n) = (MONOMER, NEITHER);
        assert_eq!(
            nb.labels(KickMethod::Hard, CUTOFFS),
            [1, 0, m, n, n, n, 7, 6]
        );
        assert_eq!(
            nb.labels(KickMethod::StableStates, CUTOFFS),
            [1, 0, m, n, n, n, n, n]
        );
        assert_eq!(
            counts(&nb.labels(KickMethod::Hard, CUTOFFS)),
            [1.0, 2.0, 3.0]
        );
        assert_eq!(
            counts(&nb.labels(KickMethod::StableStates, CUTOFFS)),
            [1.0, 1.0, 5.0]
        );
        // Coordination: s = 1 at 1.7 A; the switch at 2.0 and 2.2 A.
        let s = |r: f64| sys.coordination.unwrap().switch(r * r).0;
        let ends = s(2.0).min(1.0);
        let middle = (2.0 * s(2.0)).min(1.0);
        let dimers = (2.0 + 2.0 * ends + middle + 2.0 * s(2.2)) / 2.0;
        let [mono, di, none] = coordination_counts(&sys);
        assert!((di - dimers).abs() < 1e-12, "{di} {dimers}");
        assert!((mono - (8.0 - 2.0 * dimers)).abs() < 1e-12);
        assert_eq!(none, 0.0);
        let strongest = nb.labels(KickMethod::Coordination, CUTOFFS);
        assert_eq!(&strongest[..3], [1, 0, m]);
        assert_eq!(&strongest[6..], [7, 6]);
    }
}
