//! Port of `reaction.f` of the reaction/Gibbs ensemble code of Polat et
//! al. (Fluid Phase Equilib. 582, 114084, 2024; the reaction ensemble of
//! Johnson, Panagiotopoulos and Gubbins, Mol. Phys. 81, 717, 1994): one
//! reaction runs once, forward or reverse, in a random box - its
//! reactants removed, its products inserted at random positions. The
//! energy change is computed without touching the box (the probes of the
//! removed particles and of the products, corrected for the pairs among
//! them), so only an accepted reaction dirties the neighbor list.

use crate::moves::TrialMove;
use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::random::select_int;
use crate::system::{Ensemble, Fixed, fixed_distance2};

/// One chemical reaction of the reaction move: its stoichiometric
/// coefficient per component (reactants negative, products positive,
/// 0 for a spectator) and its acceptance counts. The weight of its
/// `TrialMove` is the reaction move's weight over the number of
/// reactions.
#[derive(Debug, Clone, PartialEq)]
pub struct Reaction {
    /// The stoichiometric coefficient of every component.
    pub stoichiometry: Vec<i32>,
    /// The weight and the acceptance counts of the reaction.
    pub trial: TrialMove,
}

/// `ln(N! / (N + nu)!)`: the count factor of `nu` particles of a species
/// with `n` particles removed (`nu < 0`) or added (`nu > 0`).
pub(crate) fn ln_count_factor(n: usize, nu: i32) -> f64 {
    let range = |a: usize, b: usize| (a + 1..=b).map(|k| (k as f64).ln()).sum::<f64>();
    let m = nu.unsigned_abs() as usize;
    if nu > 0 {
        -range(n, n + m)
    } else {
        range(n - m, n)
    }
}

/// Acceptance rule of a reaction step with the signed coefficients `nu`
/// (the direction applied) in a box of volume `volume` holding `counts`
/// particles per species (paper Eq. 9, `reaction.f`):
/// `prod_i N_i! / (N_i + nu_i)! (V q_i)^nu_i exp(-beta dU)`, with
/// `ln_q[i]` = `ln(q_i / Lambda_i^3)` in `ln(1 / Angstrom^3)`. Summed in
/// logarithms: the single terms overflow (`ln q` of N2O4 is about 870).
#[inline]
pub fn reaction_factor(
    beta: f64,
    counts: &[usize],
    nu: &[i32],
    volume: f64,
    ln_q: &[f64],
    du: f64,
) -> f64 {
    let ln_factor: f64 = counts
        .iter()
        .zip(nu)
        .zip(ln_q)
        .filter(|&((_, &nu), _)| nu != 0)
        .map(|((&n, &nu), &ln_q)| ln_count_factor(n, nu) + f64::from(nu) * (volume.ln() + ln_q))
        .sum();
    (ln_factor - beta * du).exp()
}

impl Ensemble {
    /// Run reaction `r` forward or reverse (50% each) in a random box
    /// (FORTRAN `Subroutine Reaction`). Too few reactants in the box is a
    /// rejected trial.
    pub fn reaction(&mut self, r: usize) {
        let sign = if self.random() < 0.5 { 1 } else { -1 };
        let nbox = self.nbox();
        let b = select_int(&mut self.rng, nbox);
        let nu: Vec<i32> = self.reactions[r]
            .stoichiometry
            .iter()
            .map(|n| sign * n)
            .collect();
        let counts: Vec<usize> = (0..nu.len())
            .map(|s| self.systems[b].npart_of_species(s))
            .collect();
        if nu
            .iter()
            .zip(&counts)
            .any(|(&nu, &n)| nu < 0 && n < nu.unsigned_abs() as usize)
        {
            self.reactions[r].trial.record(false);
            return;
        }

        // The reactants: distinct random particles of each species.
        let mut removed = Vec::new();
        for (s, &n) in nu.iter().enumerate().filter(|&(_, &n)| n < 0) {
            let mut candidates: Vec<usize> = (0..self.systems[b].npart())
                .filter(|&i| self.systems[b].particles.get(i).species() == s)
                .collect();
            for _ in 0..n.unsigned_abs() {
                let k = select_int(&mut self.rng, candidates.len());
                removed.push(candidates.swap_remove(k));
            }
        }
        // The products at random positions.
        let mut added = Vec::new();
        for (s, &n) in nu.iter().enumerate().filter(|&(_, &n)| n > 0) {
            for _ in 0..n {
                let position = self.random_position(b);
                added.push((s, position));
            }
        }

        self.ensure_list(b);
        let sys = &self.systems[b];
        let spacing = sys.particles.spacing();
        let pair = |si: usize, qi: [Fixed; 3], sj: usize, qj: [Fixed; 3]| {
            sys.pair_potentials
                .pair(si, sj)
                .virial_energy(fixed_distance2(qi, qj, spacing))
        };
        // The energy of the reactants: their probes, each pair among
        // them counted once.
        let (mut vir_old, mut u_old) = (0.0, 0.0);
        for (k, &i) in removed.iter().enumerate() {
            let p = sys.particles.get(i);
            let (v, u) = sys.epart_at(p.fixed(), Some(i), p.species(), WalkMode::Auto);
            vir_old += v;
            u_old += u;
            for &j in &removed[..k] {
                let q = sys.particles.get(j);
                let (v, u) = pair(p.species(), p.fixed(), q.species(), q.fixed());
                vir_old -= v;
                u_old -= u;
            }
        }
        // The energy of the products: their probes without the
        // reactants, plus the pairs among them.
        let (mut vir_new, mut u_new) = (0.0, 0.0);
        for (k, &(s, position)) in added.iter().enumerate() {
            let at = sys.particles.lattice_point(position);
            let (v, u) = sys.epart_at(at, None, s, WalkMode::Auto);
            vir_new += v;
            u_new += u;
            for &j in &removed {
                let q = sys.particles.get(j);
                let (v, u) = pair(s, at, q.species(), q.fixed());
                vir_new -= v;
                u_new -= u;
            }
            for &(t, other) in &added[..k] {
                let (v, u) = pair(s, at, t, sys.particles.lattice_point(other));
                vir_new += v;
                u_new += u;
            }
        }

        // The tail corrections of the changed counts.
        let (vt, ut) = sys.tail_change(&nu.iter().map(|&n| f64::from(n)).collect::<Vec<_>>());
        (vir_new, u_new) = (vir_new + vt, u_new + ut);

        let factor = reaction_factor(
            self.beta,
            &counts,
            &nu,
            sys.box_.volume(),
            &self.ln_q,
            u_new - u_old,
        );
        let accepted = accept(&mut self.rng, factor);
        self.reactions[r].trial.record(accepted);
        if accepted {
            // Highest index first: a removal moves the last particle
            // into the freed slot.
            removed.sort_unstable_by(|a, b| b.cmp(a));
            let sys = &mut self.systems[b];
            for i in removed {
                sys.remove_particle(i);
            }
            for (s, position) in added {
                sys.add_particle(self.components[s].make_particle(position, s));
            }
            sys.etotal += u_new - u_old;
            sys.vtotal += vir_new - vir_old;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{argon, check_running_state, ensemble, xenon};

    /// Argon and xenon with the reaction 2 Ar <-> Xe and `ln q` (Ar 0)
    /// of Xe `ln_q_xe`, one reaction move of weight 1.
    fn dimerizing(counts: &[&[usize]], box_len: f64, temp: f64, ln_q_xe: f64) -> Ensemble {
        let mut ens = ensemble(&[argon(), xenon()], counts, box_len, temp, 7);
        ens.ln_q = vec![0.0, ln_q_xe];
        ens.reactions = vec![Reaction {
            stoichiometry: vec![-2, 1],
            trial: TrialMove::new(1.0, 0.0),
        }];
        ens
    }

    #[test]
    fn the_rule_sums_counts_volume_and_partition_functions() {
        // 2 A -> B with N_A 5, N_B 3, V 100, ln q 1 and 4, dU -2, beta 1:
        // 5! / 3! * 3! / 4! * (100 e^4) / (100 e)^2 * e^2.
        let factor = reaction_factor(1.0, &[5, 3], &[-2, 1], 100.0, &[1.0, 4.0], -2.0);
        let expected = 20.0 / 4.0 * (4.0f64 - 2.0 + 2.0).exp() / 100.0;
        assert!((factor / expected - 1.0).abs() < 1e-12, "{factor}");
        // The reverse: B -> 2 A from N_A 3, N_B 4 undoes it.
        let reverse = reaction_factor(1.0, &[3, 4], &[2, -1], 100.0, &[1.0, 4.0], 2.0);
        assert!((factor * reverse - 1.0).abs() < 1e-12);
        // Huge ln q (N2O4: about 870) stays finite.
        let factor = reaction_factor(1.0, &[10, 10], &[-2, 1], 1.0e4, &[430.2, 875.44], 0.0);
        assert!(factor.is_finite() && factor > 0.0);
    }

    #[test]
    fn the_bookkeeping_conserves_the_atoms_and_the_running_state() {
        let mut ens = dimerizing(&[&[30, 10], &[10, 4]], 18.0, 300.0, 8.0);
        for sys in &mut ens.systems {
            sys.translation.max_step = 0.8;
        }
        for _ in 0..400 {
            for _ in 0..5 {
                ens.translation();
            }
            ens.reaction(0);
        }
        let m = ens.reactions[0].trial;
        assert!(m.accepted > 0 && m.accepted < m.attempted, "{m:?}");
        let atoms: usize = ens
            .systems
            .iter()
            .map(|s| s.npart_of_species(0) + 2 * s.npart_of_species(1))
            .sum();
        assert_eq!(atoms, 30 + 20 + 10 + 8);
        check_running_state(&ens, 1e-7, "reaction");
        // No reactants: a rejected trial.
        let mut empty = dimerizing(&[&[1, 0]], 14.0, 300.0, 8.0);
        for _ in 0..20 {
            empty.reaction(0);
        }
        assert_eq!(
            (empty.reactions[0].trial.accepted, empty.systems[0].npart()),
            (0, 1)
        );
    }

    #[test]
    fn reactions_sample_the_ideal_gas_equilibrium() {
        // Hot and dilute: P(N_B) of 2 A <-> B with N_A + 2 N_B = M is
        // (V q_A)^N_A / N_A! (V q_B)^N_B / N_B!.
        let (m, box_len, ln_q_b) = (20usize, 200.0, 10.0f64);
        let mut ens = dimerizing(&[&[m, 0]], box_len, 1.0e6, ln_q_b);
        let ln_v = 3.0 * box_len.ln();
        let weights: Vec<f64> = (0..=m / 2)
            .map(|nb| {
                let na = m - 2 * nb;
                let ln_fact = |n: usize| (1..=n).map(|k| (k as f64).ln()).sum::<f64>();
                (na as f64 * ln_v - ln_fact(na) + nb as f64 * (ln_v + ln_q_b) - ln_fact(nb)).exp()
            })
            .collect();
        let expected = weights
            .iter()
            .enumerate()
            .map(|(nb, w)| nb as f64 * w)
            .sum::<f64>()
            / weights.iter().sum::<f64>();
        let (mut sum, mut n) = (0.0, 0.0);
        for step in 0..200_000 {
            ens.reaction(0);
            if step >= 10_000 {
                sum += ens.systems[0].npart_of_species(1) as f64;
                n += 1.0;
            }
        }
        assert!(
            (sum / n - expected).abs() < 0.05 * expected,
            "<N_B> = {} vs {expected}",
            sum / n
        );
    }
}
