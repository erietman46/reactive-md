//! Tests of the CFC moves: the running state through every move, the
//! weights and the sampled distributions.

use super::*;
use crate::moves::reaction::Reaction;
use crate::system::testing::{argon, check_running_state, ensemble, with_tail, xenon};

/// Argon (and xenon) at `temp` in `boxes` boxes of edge 20 A with
/// the fractional groups `kinds` (box 0) and the reaction 2 Ar <->
/// Xe.
fn cfc_ensemble(counts: &[&[usize]], temp: f64, kinds: &[FractionalKind]) -> Ensemble {
    cfc_ensemble_of(&[argon(), xenon()], counts, temp, kinds)
}

fn cfc_ensemble_of(
    components: &[crate::system::Component],
    counts: &[&[usize]],
    temp: f64,
    kinds: &[FractionalKind],
) -> Ensemble {
    let mut ens = ensemble(components, counts, 20.0, temp, 7);
    ens.reactions = vec![Reaction {
        stoichiometry: vec![-2, 1],
        trial: TrialMove::new(0.0, 0.0),
    }];
    ens.ln_q = vec![0.0, 2.0];
    ens.cfc = Cfc {
        lambda_probability: 1.0,
        hybrid_probability: 1.0,
        swap_switch: 0.3,
        change_switch: 0.7,
        wang_landau: WangLandauState::Learning(WangLandau {
            reduction: 4.0,
            flatness: 0.2,
        }),
    };
    ens.fractionals = kinds
        .iter()
        .map(|&k| Fractional::new(k, 0, 10, 0.3, 0.1))
        .collect();
    ens.init_fractionals();
    for sys in &mut ens.systems {
        sys.translation.max_step = 0.8;
        sys.reset_energy();
    }
    ens
}

#[test]
fn lambda_lj_is_zero_in_the_first_bin_and_one_in_the_last() {
    let f = Fractional::new(FractionalKind::Nvt(0), 0, 10, 0.1, 0.0);
    assert_eq!((f.lambda_lj(0.05), f.lambda_lj(0.1)), (0.0, 0.0));
    assert_eq!(
        (f.lambda_lj(0.9), f.lambda_lj(0.95), f.lambda_lj(1.0)),
        (1.0, 1.0, 1.0)
    );
    assert!((f.lambda_lj(0.5) - 0.5).abs() < 1e-12);
    assert!((f.lambda_lj(0.3) - 0.25).abs() < 1e-12);
    assert_eq!((f.bin(0.0), f.bin(0.999), f.bin(1.0)), (0, 9, 9));
    assert_eq!(f.lambda_lj(f.lambda), 0.0, "starts without interaction");
}

#[test]
fn the_sites_energy_of_a_full_strength_fractional_is_a_whole_ones() {
    // A fractional argon at lambda_LJ = 1 sees the box as a whole
    // argon at its place would.
    let mut ens = cfc_ensemble(&[&[30, 0]], 120.0, &[FractionalKind::Nvt(0)]);
    ens.set_lambda(0, 0.99);
    let sys = &ens.systems[0];
    let site = ens.member_sites(0, 1.0)[0];
    let (v, u) = sites_energy(sys, &[site]);
    let (v_ref, u_ref) = sys.epart_wholes(
        sys.particles.lattice_point(site.position),
        None,
        0,
        WalkMode::FullScan,
    );
    assert!((u - u_ref).abs() < 1e-9 * (1.0 + u_ref.abs()));
    assert!((v - v_ref).abs() < 1e-9 * (1.0 + v_ref.abs()));
}

#[test]
fn every_cfc_move_keeps_the_running_state_and_the_atoms() {
    for tail in [false, true] {
        every_move_keeps_the_running_state(tail);
    }
}

/// The CFC moves, together with the plain swaps, reactions and
/// volume moves, with and without the tail corrections: the running
/// state (tails included) stays the full scan's.
fn every_move_keeps_the_running_state(tail: bool) {
    let kinds = [
        FractionalKind::Nvt(0),
        FractionalKind::Gibbs(0),
        FractionalKind::Reaction(0),
    ];
    let components = if tail {
        [with_tail(argon()), with_tail(xenon())]
    } else {
        [argon(), xenon()]
    };
    let mut ens = cfc_ensemble_of(&components, &[&[40, 10], &[20, 5]], 150.0, &kinds);
    assert_eq!(ens.systems[0].has_tail(), tail);
    ens.gibbs_volume_change.max_step = 30.0;
    ens.systems[0].volume_change.max_step = 30.0;
    ens.systems[0].external_pressure = 1.0e-3;
    let atoms = |ens: &Ensemble| -> usize {
        ens.systems
            .iter()
            .map(|s| s.npart_of_species(0) + 2 * s.npart_of_species(1))
            .sum::<usize>()
    };
    // Atoms (Ar 1, Xe 2) over the whole and the fractional molecules:
    // every CFC move keeps them.
    let frac_atoms = |ens: &Ensemble| -> usize {
        ens.systems
            .iter()
            .flat_map(|s| &s.fractional)
            .map(|f| 1 + f.particle.species)
            .sum::<usize>()
    };
    let total = atoms(&ens) + frac_atoms(&ens);
    for step in 0..6000 {
        let g = ens.select_fractional();
        match step % 12 {
            0 | 3 | 6 => ens.cfc_lambda(g),
            1 | 4 | 7 => ens.cfc_hybrid(g),
            9 => ens.gibbs_swap(),
            10 => ens.reaction(0),
            // The volume moves recompute the energies from full
            // scans: none in the second half, so the running state
            // there is the other moves' alone.
            11 if step >= 3000 => ens.translation(),
            11 if step % 24 == 11 => ens.gibbs_volume_change(),
            11 => ens.volume_change(0),
            _ => ens.translation(),
        }
        ens.wang_landau_update(g);
    }
    for f in &ens.fractionals {
        assert!(f.lambda_move.accepted > 0, "{:?}", f.kind);
        assert!(
            f.swap.accepted > 0 && f.change.accepted > 0,
            "{:?}: {:?} {:?}",
            f.kind,
            f.swap,
            f.change
        );
    }
    assert_eq!(atoms(&ens) + frac_atoms(&ens), total);
    check_running_state(&ens, 1e-7, if tail { "cfc, tail" } else { "cfc" });
}

#[test]
fn fractional_translations_follow_the_box_weights() {
    // Box 1 holds the fractional molecule and translates with weight 0:
    // neither its whole nor its fractional molecules move.
    let mut ens = cfc_ensemble(&[&[10, 0], &[10, 0]], 300.0, &[FractionalKind::Gibbs(0)]);
    ens.systems[0].translation.weight = 0.0;
    ens.systems[1].translation.weight = 1.0;
    for _ in 0..2000 {
        ens.translation();
    }
    assert_eq!(ens.systems[0].translation.attempted, 0);
    assert_eq!(ens.systems[1].translation.attempted, 2000);
}

#[test]
fn gibbs_identity_changes_sample_the_ideal_gas_split() {
    // Hot and dilute, the whole molecules moved only by the CFC
    // identity changes: each in box 1 with probability V1 / (V1 +
    // V2) = 8/35 (edges 20 and 30 A).
    let mut ens = cfc_ensemble(&[&[20, 0], &[0, 0]], 1.0e7, &[FractionalKind::Gibbs(0)]);
    ens.systems[1].set_box_length([30.0; 3]);
    ens.cfc.wang_landau = WangLandauState::Off;
    let (mut sum, mut n) = (0.0, 0.0);
    for step in 0..400_000 {
        let g = 0;
        if step % 2 == 0 {
            ens.cfc_lambda(g);
        } else {
            ens.cfc_hybrid(g);
        }
        if step >= 20_000 {
            sum += ens.systems[0].npart() as f64;
            n += 1.0;
        }
    }
    let expected = 20.0 * 8.0 / 35.0;
    assert!(
        (sum / n - expected).abs() < 0.3,
        "<N_1> = {} vs {expected}",
        sum / n
    );
}

#[test]
fn the_reaction_hybrid_moves_sample_the_ideal_gas_equilibrium() {
    // 2 Ar <-> Xe, hot and dilute, flat weights, moved only by the lambda
    // move and the reaction swap and change: 10 whole argon and the two
    // fractional ones, so N_Ar = 10 - 2 N_Xe at both steps. A state
    // weighs (V q_Ar)^N_Ar / N_Ar! (V q_Xe)^N_Xe / N_Xe! times the
    // fractional molecules', (V q_Ar)^2 at step 0 and V q_Xe at step 1;
    // q_Ar = 1 and V q_Xe = V^2 / 20 spread N_Xe over 0..5.
    let mut ens = cfc_ensemble(&[&[10, 0]], 1.0e9, &[FractionalKind::Reaction(0)]);
    let volume: f64 = 8000.0;
    ens.ln_q = vec![0.0, (volume / 20.0).ln()];
    ens.cfc.wang_landau = WangLandauState::Off;
    let ln_fact = |n: usize| (1..=n).map(|k| (k as f64).ln()).sum::<f64>();
    let (ln_ar, ln_xe) = (volume.ln(), 2.0 * volume.ln() - 20.0_f64.ln());
    let (mut num, mut den) = (0.0, 0.0);
    for n_xe in 0..=5 {
        let n_ar = 10 - 2 * n_xe;
        let whole = n_ar as f64 * ln_ar - ln_fact(n_ar) + n_xe as f64 * ln_xe - ln_fact(n_xe);
        for fractional in [2.0 * ln_ar, ln_xe] {
            let w = (whole + fractional).exp();
            num += n_xe as f64 * w;
            den += w;
        }
    }
    let expected = num / den;
    let (mut sum, mut n) = (0.0, 0.0);
    for step in 0..4_000_000 {
        if step % 2 == 0 {
            ens.cfc_lambda(0);
        } else {
            ens.cfc_hybrid(0);
        }
        if step >= 20_000 {
            sum += ens.systems[0].npart_of_species(1) as f64;
            n += 1.0;
        }
        assert_eq!(
            ens.systems[0].npart_of_species(0) + 2 * ens.systems[0].npart_of_species(1),
            10,
            "atoms conserved"
        );
    }
    assert!(
        (sum / n - expected).abs() < 0.05,
        "<N_Xe> = {} vs {expected}",
        sum / n
    );
}

#[test]
fn an_ideal_gas_nvt_fractional_has_a_flat_unbiased_lambda() {
    // Without interactions every lambda is as likely, and so is
    // every bin of the Wang-Landau histogram: the weights stay flat.
    let mut ens = cfc_ensemble(&[&[5, 0]], 1.0e7, &[FractionalKind::Nvt(0)]);
    for cycle in 0..400 {
        for _ in 0..100 {
            ens.cfc_lambda(0);
            ens.wang_landau_update(0);
        }
        if cycle % 10 == 0 {
            ens.wang_landau_check();
        }
    }
    let f = &ens.fractionals[0];
    assert!(f.modification < 0.1, "a flat histogram was reached");
    let w = &f.weight[..f.bins];
    let spread = w.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        - w.iter().copied().fold(f64::INFINITY, f64::min);
    assert!(spread < 0.5, "{w:?}");
}

#[test]
fn the_wang_landau_finish_keeps_the_last_flat_weights() {
    // An interacting fractional argon: the scheme learns a weight
    // function, and its end (the end of the equilibration) puts back the
    // weights of the last flat histogram, stops the updates and turns
    // on the reweighting of the samples by `exp(-W)`.
    let mut ens = cfc_ensemble(&[&[60, 0]], 120.0, &[FractionalKind::Nvt(0)]);
    assert_eq!(ens.sample_weight(), 1.0, "no reweighting while learning");
    for cycle in 0..1000 {
        for _ in 0..100 {
            ens.cfc_lambda(0);
            ens.wang_landau_update(0);
        }
        if cycle % 10 == 0 {
            ens.wang_landau_check();
        }
    }
    let flat = ens.fractionals[0].weight_prev.clone();
    assert!(
        flat.iter().any(|&w| w != 0.0),
        "a flat histogram was reached"
    );
    ens.wang_landau_finish();
    assert!(matches!(ens.cfc.wang_landau, WangLandauState::Done));
    assert_eq!(ens.fractionals[0].weight, flat);
    for _ in 0..100 {
        ens.cfc_lambda(0);
        ens.wang_landau_update(0);
    }
    assert_eq!(ens.fractionals[0].weight, flat, "the weights stay put");
    let f = &ens.fractionals[0];
    let w = f.w(f.box_, f.step, f.lambda);
    assert_eq!(ens.sample_weight(), (-w).exp());
}
