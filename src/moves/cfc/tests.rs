//! Tests of the CFC moves: the running state through every move, the
//! weights and the sampled distributions.

use super::*;
use crate::system::testing::{argon, check_running_state, ensemble, with_tail, xenon};

/// Argon (and xenon) at `temp` in a box of edge 20 A with one
/// fractional group per entry of `species`.
fn cfc_ensemble(counts: &[usize], temp: f64, species: &[usize]) -> Ensemble {
    cfc_ensemble_of(&[argon(), xenon()], counts, temp, species)
}

fn cfc_ensemble_of(
    components: &[crate::system::Component],
    counts: &[usize],
    temp: f64,
    species: &[usize],
) -> Ensemble {
    let mut ens = ensemble(components, &[counts], 20.0, temp, 7);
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
    ens.fractionals = species
        .iter()
        .map(|&s| Fractional::new(s, 0, 10, 0.3, 0.1))
        .collect();
    ens.init_fractionals();
    let sys = &mut ens.systems[0];
    sys.translation.max_step = 0.8;
    sys.reset_energy();
    ens
}

#[test]
fn lambda_lj_is_zero_in_the_first_bin_and_one_in_the_last() {
    let f = Fractional::new(0, 0, 10, 0.1, 0.0);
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
    let mut ens = cfc_ensemble(&[30, 0], 120.0, &[0]);
    ens.set_lambda(0, 0.99);
    let sys = &ens.systems[0];
    let site = ens.member_site(0, 1.0);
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
fn every_cfc_move_keeps_the_running_state_and_the_counts() {
    for tail in [false, true] {
        every_move_keeps_the_running_state(tail);
    }
}

/// The CFC moves of an argon and a xenon group, together with the
/// translations and volume changes, with and without the tail
/// corrections: the running state (tails included) stays the full
/// scan's, and the molecules of every species stay as many.
fn every_move_keeps_the_running_state(tail: bool) {
    let components = if tail {
        [with_tail(argon()), with_tail(xenon())]
    } else {
        [argon(), xenon()]
    };
    let mut ens = cfc_ensemble_of(&components, &[40, 10], 150.0, &[0, 1]);
    assert_eq!(ens.systems[0].has_tail(), tail);
    ens.systems[0].volume_change.max_step = 30.0;
    ens.systems[0].external_pressure = 1.0e-3;
    let counts = |ens: &Ensemble| -> [usize; 2] {
        let sys = &ens.systems[0];
        [0, 1].map(|s| {
            sys.npart_of_species(s)
                + sys
                    .fractional
                    .iter()
                    .filter(|f| f.particle.species == s)
                    .count()
        })
    };
    let start = counts(&ens);
    for step in 0..6000 {
        let g = ens.select_fractional();
        match step % 12 {
            0 | 3 | 6 => ens.cfc_lambda(g),
            1 | 4 | 7 => ens.cfc_hybrid(g),
            // The volume moves recompute the energies from full
            // scans: none in the second half, so the running state
            // there is the other moves' alone.
            11 if step < 3000 => ens.volume_change(0),
            _ => ens.translation(),
        }
        ens.wang_landau_update(g);
    }
    for f in &ens.fractionals {
        assert!(f.lambda_move.accepted > 0, "species {}", f.species);
        assert!(
            f.swap.accepted > 0 && f.change.accepted > 0,
            "species {}: {:?} {:?}",
            f.species,
            f.swap,
            f.change
        );
    }
    assert_eq!(counts(&ens), start);
    check_running_state(&ens, 1e-7, if tail { "cfc, tail" } else { "cfc" });
}

#[test]
fn an_ideal_gas_nvt_fractional_has_a_flat_unbiased_lambda() {
    // Without interactions every lambda is as likely, and so is
    // every bin of the Wang-Landau histogram: the weights stay flat.
    let mut ens = cfc_ensemble(&[5, 0], 1.0e7, &[0]);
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
    let w = &f.weight;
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
    let mut ens = cfc_ensemble(&[60, 0], 120.0, &[0]);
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
    let w = f.w(f.lambda);
    assert_eq!(ens.sample_weight(), (-w).exp());
}
