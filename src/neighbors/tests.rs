//! Tests of the neighbor list: exactness against the brute-force
//! references, the workflow events, and the ignored tuning experiments.

use crate::system::System;
use super::*;

/// The minimum-image distance squared between two positions in a
/// cubic box of edge `bl` - the brute-force reference of the tests
/// below (the production code uses the SoA variant).
fn image_distance2(a: [f64; 3], b: [f64; 3], bl: f64) -> f64 {
    let half = 0.5 * bl;
    let mut dx = b[0] - a[0];
    let mut dy = b[1] - a[1];
    let mut dz = b[2] - a[2];
    if dx > half {
        dx -= bl;
    } else if dx < -half {
        dx += bl;
    }
    if dy > half {
        dy -= bl;
    } else if dy < -half {
        dy += bl;
    }
    if dz > half {
        dz -= bl;
    } else if dz < -half {
        dz += bl;
    }
    dx * dx + dy * dy + dz * dz
}

use crate::system::testing::{argon, jitter, liquid_box, test_ensemble, test_mixture_ensemble};
use crate::potentials::ForceField;
use crate::system::{Component, Ensemble, Particle};
use rand::RngExt;
use rand_mt::Mt;

/// The brute-force neighbor set of particle `i` within `radius`
/// (minimum image), as a sorted vector.
fn brute_neighbors(sys: &System, i: usize, radius: f64) -> Vec<u32> {
    let mut out = Vec::new();
    for j in 0..sys.npart() {
        if j != i
            && image_distance2(sys.particles[i].position, sys.particles[j].position, sys.box_.length())
                < radius * radius
        {
            out.push(j as u32);
        }
    }
    out.sort_unstable();
    out
}

fn list_neighbors(sys: &System, i: usize) -> Vec<u32> {
    let mut v = sys.verlet.neighbors_of(i).to_vec();
    v.sort_unstable();
    v
}

#[test]
fn radius_covers_cutoff_and_skin() {
    let ens = argon(2, 60.0); // large box: the threshold is uncapped
    let sys = &ens.systems[0];
    assert_eq!(sys.max_pair_cutoff(), 8.5);
    // The exact skin bound: radius = rcut + 2*threshold + tmax.
    let (radius, threshold) = sys.verlet_policy(0.5);
    assert_eq!(threshold, VerletList::DEFAULT_SKIN_MOVES * SQRT_3 * 0.5);
    assert!((radius - (8.5 + 2.0 * threshold + SQRT_3 * 0.5)).abs() < 1e-12);
    // A small box caps the threshold at half the box (the list
    // radius never grows beyond it).
    let small = argon(2, 23.4);
    let (radius, threshold) = small.systems[0].verlet_policy(0.5);
    assert!((radius - 0.5 * 23.4).abs() < 1e-12, "radius {radius}");
    assert!((threshold - (0.5 * 23.4 - 8.5 - SQRT_3 * 0.5) / 2.0).abs() < 1e-12);
    // The mix takes the smaller cut-off, so no pair exceeds the max.
    let mixed = test_mixture_ensemble(&[(1, 1)], 20.0, 200.0, 1);
    assert_eq!(mixed.systems[0].max_pair_cutoff(), 8.5);
}

#[test]
fn rebuild_matches_the_bruteforce_neighbors() {
    // Both the degenerate grid (nc < 3, one pass over all pairs)
    // and the real 27-cell stencil (a 60 A box gives 4 cells per
    // dimension). Both boxes keep the list sphere under
    // MAX_LIST_FRACTION, so the list is active.
    for &(npart, box_len) in &[(256, 40.0), (1024, 60.0)] {
        let mut ens = argon(npart, box_len);
        jitter(&mut ens, &mut Mt::new(7), 2.0);
        let radius = ens.systems[0].verlet_radius(0.5);
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &ens.systems[0];
        let v = &sys.verlet;
        assert!(v.valid);
        assert_eq!(v.offsets.len(), npart + 1);
        // The CSR layout is consistent and self-excluding.
        assert_eq!(v.offsets[0], 0);
        for i in 0..npart {
            assert!(v.offsets[i] <= v.offsets[i + 1]);
            assert!(!v.neighbors_of(i).contains(&(i as u32)));
            for &k in v.neighbors_of(i) {
                assert!((k as usize) < npart);
            }
        }
        assert_eq!(v.offsets[npart] as usize, v.neighbors.len());
        // Every particle's list equals the brute-force set ...
        for i in 0..npart {
            assert_eq!(list_neighbors(sys, i), brute_neighbors(sys, i, radius), "{i}");
        }
        // ... and the list is symmetric.
        for i in 0..npart {
            for &k in v.neighbors_of(i) {
                assert!(v.neighbors_of(k as usize).contains(&(i as u32)));
            }
        }
    }
}

#[test]
fn periodic_pairs_across_the_boundary_are_found() {
    // The pure LJ component (rcut 2.5) in a 12 A box: the list
    // sphere stays under the cutoff, so the list is active.
    let mut ens = test_ensemble(2, 12.0, 1.0, 1);
    ens.systems[0].particles[0].position = [0.1, 0.0, 0.0];
    ens.systems[0].particles[1].position = [11.9, 0.0, 0.0]; // image distance 0.2
    ens.systems[0].ensure_neighbor_list(0.0);
    assert!(ens.systems[0].verlet.valid);
    let sys = &ens.systems[0];
    assert_eq!(list_neighbors(sys, 0), vec![1]);
    assert_eq!(list_neighbors(sys, 1), vec![0]);
}

#[test]
fn trial_moves_stay_valid_within_the_skin() {
    // The core property: while no particle has drifted more than the
    // threshold, a probe of any particle at any trial offset up to
    // sqrt(3)*delta must see exactly the pairs of the full scan -
    // with rebuilds only through the displacement counters.
    const DELTA: f64 = 0.5;
    // A 60 A box keeps the list sphere well under the cutoff and
    // gives a real 4x4x4 cell grid.
    let mut ens = argon(256, 60.0);
    jitter(&mut ens, &mut Mt::new(13), 2.0);
    let mut rng = Mt::new(99);
    let bl = ens.systems[0].box_.length();
    let threshold = ens.systems[0].verlet_policy(DELTA).1;

    for step in 0..4000 {
        let i = (rng.random::<f64>() * 256.0) as usize % 256;
        // Trial position: up to delta per axis (the displacement
        // itself, before the wrap back into the box, is what the
        // counters must track).
        let old = ens.systems[0].particles[i].position;
        let mut offsets = [0.0f64; 3];
        let mut trial = old;
        for (c, o) in trial.iter_mut().zip(&mut offsets) {
            *o = (2.0 * rng.random::<f64>() - 1.0) * DELTA;
            *c = (*c + *o).rem_euclid(bl);
        }
        let dist = (offsets[0] * offsets[0]
            + offsets[1] * offsets[1]
            + offsets[2] * offsets[2])
            .sqrt();

        ens.systems[0].ensure_neighbor_list(DELTA);
        assert!(ens.systems[0].verlet.displacement_max <= threshold);
        let sys = &ens.systems[0];
        let species = sys.particles[i].species;
        let (v_l, u_l) = sys.epart_list(i, trial, species);
        let (v_f, u_f) = sys.epart(trial, Some(i), species);
        assert!(
            (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
            "step {step}, particle {i}: list {u_l} vs full {u_f}"
        );
        assert!(
            (v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()),
            "step {step}, particle {i}: list {v_l} vs full {v_f}"
        );
        // "Accept" some moves; the counters must trigger rebuilds.
        if rng.random::<f64>() < 0.5 {
            ens.systems[0].particles[i].position = trial;
            ens.systems[0].note_accepted_move(i, dist);
            assert!(ens.systems[0].verlet.displacement_max >= dist - 1e-12);
        }
    }
    // The counters did their job: rebuilds happened, but not
    // every other move.
    assert!(
        ens.systems[0].verlet.rebuilds >= 1,
        "no rebuild in 4000 moves"
    );
    assert!(
        ens.systems[0].verlet.rebuilds < 100,
        "{} rebuilds in 4000 moves",
        ens.systems[0].verlet.rebuilds
    );
}

#[test]
fn the_list_disables_itself_when_the_skin_covers_half_the_box() {
    // 256 argon particles in the 23.4 A liquid box: the skin (the
    // box caps it) pushes the list sphere to half the box volume,
    // past MAX_LIST_FRACTION - the list must disable itself and the
    // probes must run at full-scan correctness.
    let mut ens = argon(256, 23.4);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert!(!ens.systems[0].verlet.valid, "the list must be off");
    assert_eq!(ens.systems[0].verlet.rebuilds, 0);
    let sys = &ens.systems[0];
    for i in 0..sys.npart() {
        let species = sys.particles[i].species;
        let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
        let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
        assert_eq!((u_l, v_l), (u_f, v_f), "the fallback must be exact");
    }
    let (v_c, u_c) = sys.epart_cells([3.0, 3.0, 3.0], 0);
    let (v_f, u_f) = sys.epart([3.0, 3.0, 3.0], None, 0);
    assert_eq!((u_c, v_c), (u_f, v_f));
}

#[test]
fn counters_accumulate_and_rebuild_resets() {
    let mut ens = argon(8, 40.0);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert_eq!(ens.systems[0].verlet.rebuilds, 1);
    assert_eq!(ens.systems[0].verlet.displacement_max, 0.0);

    // One accepted move accumulates; a fresh list is not rebuilt.
    let threshold = ens.systems[0].verlet_policy(0.5).1;
    ens.systems[0].note_accepted_move(3, 0.3);
    assert_eq!(ens.systems[0].verlet.displacement_since_rebuild[3], 0.3);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert_eq!(ens.systems[0].verlet.rebuilds, 1);
    // Reaching the threshold exactly is still fresh ...
    ens.systems[0].note_accepted_move(5, threshold - 0.3);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert_eq!(ens.systems[0].verlet.rebuilds, 1);
    // ... beyond it the next ensure rebuilds and resets.
    ens.systems[0].note_accepted_move(5, 0.4);
    assert!(ens.systems[0].verlet.displacement_max > threshold);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert_eq!(ens.systems[0].verlet.rebuilds, 2);
    assert_eq!(ens.systems[0].verlet.displacement_max, 0.0);
    assert!(ens.systems[0]
        .verlet
        .displacement_since_rebuild
        .iter()
        .all(|&d| d == 0.0));
}

#[test]
fn insertion_removal_and_volume_change_invalidate() {
    let mut ens = argon(16, 40.0);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert!(ens.systems[0].verlet.valid);
    assert!(ens.systems[0].verlet.grid_valid);

    // An insertion dirties the index-based list, but the grid folds
    // the new particle in O(1) - and every probe stays correct.
    ens.systems[0].add_particle(Particle::new(
        "Ar",
        [1.0, 1.0, 1.0],
        ForceField::lennard_jones(119.8, 3.405, 8.5),
        0,
    ));
    assert!(!ens.systems[0].verlet.valid);
    assert!(ens.systems[0].verlet.grid_valid);
    {
        let sys = &ens.systems[0];
        let n = sys.npart();
        assert_eq!(sys.verlet.cell_next.len(), n);
        for i in 0..n {
            let species = sys.particles[i].species;
            let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
            let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
            assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "after insert {i}");
            assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
        }
    }

    // The drift budget triggers the next rebuild, and it picks the
    // inserted particle up.
    let threshold = ens.systems[0].verlet_policy(0.5).1;
    ens.systems[0].note_accepted_move(0, threshold + 0.1);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert!(ens.systems[0].verlet.valid);
    assert!(ens.systems[0].verlet.grid_valid);
    assert_eq!(ens.systems[0].verlet.offsets.len(), 18);

    // A removal reorders the packed array: the list goes dirty, the
    // grid relinks in O(1), the probes stay correct.
    ens.systems[0].remove_particle(2);
    assert!(!ens.systems[0].verlet.valid);
    assert!(ens.systems[0].verlet.grid_valid);
    {
        let sys = &ens.systems[0];
        let n = sys.npart();
        assert_eq!(sys.verlet.cell_next.len(), n);
        // Every chain node is reachable and every index appears
        // exactly once (the relabel of the moved particle is the
        // tricky part).
        let mut seen = vec![false; n];
        for c in 0..sys.verlet.cell_head.len() {
            let mut k = sys.verlet.cell_head[c];
            while k >= 0 {
                let k_usize = k as usize;
                assert!(!seen[k_usize], "particle {k_usize} in two cells");
                seen[k_usize] = true;
                k = sys.verlet.cell_next[k_usize];
            }
        }
        assert!(seen.iter().all(|&s| s), "some particle left the grid");
        for i in 0..n {
            let species = sys.particles[i].species;
            let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
            let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
            assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "after remove {i}");
            assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
        }
    }
    ens.systems[0].ensure_neighbor_list(0.5);
    // A dirty list alone does not trigger a rebuild (the policy of
    // the swap-heavy ensembles) ...
    assert!(!ens.systems[0].verlet.valid);

    // A uniform rescale, as an accepted volume move applies it: it
    // folds into the drift budget instead of invalidating - the
    // list stays (here: still dirty from the removal, servable
    // through the grid), the grid stays live, and the bookkeeping
    // tracks the geometry.
    let sys = &mut ens.systems[0];
    for p in &mut sys.particles {
        for c in &mut p.position {
            *c *= 0.95;
        }
    }
    sys.box_.set_length(sys.box_.length() * 0.95);
    {
        // The total energy of the rescaled configuration, probed
        // at the move's scale (before the fold, as the volume move
        // does): through the grid tier (the list is dirty) it must
        // match the exact scan.
        let sys = &ens.systems[0];
        let (v_g, u_g) = sys.etot_list(0.95);
        let (v_f, u_f) = sys.etot();
        assert!((u_g - u_f).abs() < 1e-9 * (1.0 + u_f.abs()));
        assert!((v_g - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
    }
    // Accept the rescale: fold it into the drift budget.
    ens.systems[0].note_volume_accepted(0.95);
    assert!(!ens.systems[0].verlet.valid, "still dirty from the removal");
    assert!(ens.systems[0].verlet.grid_valid, "the rescale keeps the grid live");
    assert!((ens.systems[0].verlet.volume_scale_since_rebuild - 0.95).abs() < 1e-12);
    {
        // Probes stay exact through the rescaled grid.
        let sys = &ens.systems[0];
        for i in 0..sys.npart() {
            let species = sys.particles[i].species;
            let (v_l, u_l) = sys.epart_list(i, sys.particles[i].position, species);
            let (v_f, u_f) = sys.epart(sys.particles[i].position, Some(i), species);
            assert!((u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()), "after rescale {i}");
            assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
        }
    }
    // A drift-triggered rebuild picks the rescaled geometry up and
    // resets the volume bookkeeping.
    let threshold = ens.systems[0].verlet_policy(0.5).1;
    ens.systems[0].note_accepted_move(0, threshold + 0.1);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert!(ens.systems[0].verlet.valid);
    assert!(ens.systems[0].verlet.grid_valid);
    assert_eq!(ens.systems[0].verlet.volume_scale_since_rebuild, 1.0);
}

#[test]
fn a_muvt_style_insertion_removal_cycle_stays_correct_on_the_grid() {
    // The workload the live grid exists for: a long alternation of
    // accepted insertions and removals (as in muVT/Gibbs), with the
    // list staying dirty and every probe served from the grid. The
    // energies must match the full scan throughout.
    let mut ens = argon(32, 40.0);
    ens.systems[0].ensure_neighbor_list(0.5);

    let mut rng = Mt::new(5);
    let bl = ens.systems[0].box_.length();
    for step in 0..600 {
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &mut ens.systems[0];
        if step % 2 == 0 {
            let position = [
                rng.random::<f64>() * bl,
                rng.random::<f64>() * bl,
                rng.random::<f64>() * bl,
            ];
            sys.add_particle(Particle::new(
                "Ar",
                position,
                ForceField::lennard_jones(119.8, 3.405, 8.5),
                0,
            ));
            // The insertion probe must see the whole system
            // (grid + list dirty is fine).
            let (v_c, u_c) = sys.epart_cells(position, 0);
            let (v_f, u_f) = sys.epart(position, None, 0);
            // An overlap (the probe on top of a particle) is inf on
            // both paths - only finite values compare.
            if u_f.is_finite() {
                assert!(
                    (u_c - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                    "insert {step}: grid {u_c} vs full {u_f}"
                );
                assert!((v_c - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
            } else {
                assert_eq!(u_c, u_f, "insert {step}: the overlap must agree");
            }
        } else {
            let n = sys.npart();
            if n > 1 {
                let i = (rng.random::<f64>() * n as f64) as usize;
                let position = sys.particles[i].position;
                let species = sys.particles[i].species;
                // The removal probe (through the dirty list -> the
                // grid) must match the full scan.
                let (v_l, u_l) = sys.epart_list(i, position, species);
                let (v_f, u_f) = sys.epart(position, Some(i), species);
                assert!(
                    (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                    "remove {step}: grid {u_l} vs full {u_f}"
                );
                assert!((v_l - v_f).abs() < 1e-9 * (1.0 + v_f.abs()));
                sys.remove_particle(i);
            }
        }
        // Some displacement moves in between, so the drift budget
        // also triggers rebuilds across the cycle.
        let sys = &mut ens.systems[0];
        let n = sys.npart();
        if n > 1 {
            let i = (rng.random::<f64>() * n as f64) as usize;
            let old = sys.particles[i].position;
            let trial = [
                (old[0] + 0.1).rem_euclid(bl),
                old[1],
                (old[2] + 0.1).rem_euclid(bl),
            ];
            sys.ensure_neighbor_list(0.5);
            let species = sys.particles[i].species;
            let (_, u_l) = sys.epart_list(i, trial, species);
            let (_, u_f) = sys.epart(trial, Some(i), species);
            assert!(
                (u_l - u_f).abs() < 1e-9 * (1.0 + u_f.abs()),
                "move {step}: {u_l} vs {u_f}"
            );
            sys.particles[i].position = trial;
            sys.note_accepted_move(i, 0.1 * std::f64::consts::SQRT_2);
        }
    }
    // The insert/remove churn never forced a rebuild per acceptance:
    // rebuilds only from the drift budget.
    assert!(
        ens.systems[0].verlet.rebuilds < 60,
        "{} rebuilds in 600 steps",
        ens.systems[0].verlet.rebuilds
    );
}

#[test]
fn empty_and_single_particle_systems_build_cleanly() {
    // The pure LJ component (rcut 2.5) in a 40 A box: the list is
    // active even for zero and one particles.
    let mut ens = test_ensemble(0, 40.0, 1.0, 1);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert!(ens.systems[0].verlet.valid);
    assert_eq!(ens.systems[0].epart_cells([4.0, 4.0, 4.0], 0), (0.0, 0.0));

    let mut ens = test_ensemble(1, 40.0, 1.0, 1);
    ens.systems[0].ensure_neighbor_list(0.5);
    assert!(ens.systems[0].verlet.valid);
    assert_eq!(ens.systems[0].verlet.offsets, vec![0, 0]);
    let (v, u) = ens.systems[0].epart_list(0, ens.systems[0].particles[0].position, 0);
    assert_eq!((v, u), (0.0, 0.0));
}

#[test]
#[ignore] // tuning experiment: cargo test --release --lib -- --ignored --nocapture
fn skin_tuning_experiment() {
    use crate::moves::accept::accept;
    let mut report = String::new();
    for &npart in &[256usize, 1024, 2048] {
        let box_len = liquid_box(npart);
        // The full-scan reference: the same displacement sweep with
        // every epart over all particles (the pre-list code), on
        // the equilibrated configuration.
        let mut ens = argon(npart, box_len);
        let mut av = [0.0; 2];
        for _ in 0..(20 * npart) {
            ens.move_particle(&mut av, 0.5);
        }
        let full = {
            let mut rng = Mt::new(7);
            let t = std::time::Instant::now();
            for _ in 0..(10 * npart) {
                let i = crate::random::selectint(&mut rng, npart);
                let bl = box_len;
                let mut trial = ens.systems[0].particles[i].position;
                for c in &mut trial {
                    *c = (*c + (2.0 * rng.random::<f64>() - 1.0) * 0.5).rem_euclid(bl);
                }
                let old = ens.systems[0].particles[i].position;
                let (_, uo) = ens.systems[0].epart(old, Some(i), 0);
                let (_, un) = ens.systems[0].epart(trial, Some(i), 0);
                if accept(&mut rng, (-(un - uo) * 87.3).exp()) {
                    ens.systems[0].particles[i].position = trial;
                }
            }
            t.elapsed().as_secs_f64() / (10 * npart) as f64
        };
        for &k in &[2.0f64, 3.0, 4.0, 6.0, 9.0] {
            let mut ens = argon(npart, box_len);
            ens.systems[0].verlet.skin_moves = k;
            let mut av = [0.0; 2];
            for _ in 0..(20 * npart) {
                ens.move_particle(&mut av, 0.5);
            }
            let r0 = ens.systems[0].verlet.rebuilds;
            let t = std::time::Instant::now();
            for _ in 0..(10 * npart) {
                ens.move_particle(&mut av, 0.5);
            }
            let per = t.elapsed().as_secs_f64() / (10 * npart) as f64;
            let rebuilds = ens.systems[0].verlet.rebuilds - r0;
            let moves = 10 * npart;
            report.push_str(&format!(
                "{npart:>5} particles  skin {k:>3.0}: {per:>7.2} us/move  {rebuilds:>4} rebuilds/{moves}  ({:.2}x full scan)\n",
                full / per
            ));
        }
        report.push_str(&format!("{npart:>5} particles  FULL SCAN: {full:.2} us/move\n"));
    }
    println!("\n=== skin tuning, equilibrated (release) ===\n{report}");
}

#[test]
#[ignore] // tuning experiment: cargo test --release --lib -- --ignored --nocapture
fn list_fraction_tuning_experiment() {
    // The break-even of `MAX_LIST_FRACTION` (feature TODO 5): the
    // fraction of the box inside the list sphere is set by the skin
    // and the box size; the skin sweep below spans it from ~5% up to
    // the small-box cap (half the box, the largest sphere the
    // policy allows). For every geometry the displacement sweep
    // runs once with the list forced on (`max_list_fraction = 1`)
    // and once with it forced off (`0` - the probes fall back to
    // the full scan). The fraction where the two per-move times
    // cross is the optimal constant: below it the gather pays for
    // the rebuilds, above it the full scan wins. The report goes to
    // the maintainer, who updates `MAX_LIST_FRACTION`.
    let mut report = String::new();
    report.push_str(&format!(
        "{:>5} {:>4} {:>8} {:>9} {:>9} {:>7} {:>10}\n",
        "N", "skin", "sphere%", "list on", "list off", "on/off", "rebuilds"
    ));
    for &npart in &[256usize, 1024, 2048] {
        let box_len = liquid_box(npart);
        // One equilibrated configuration per size, restored per
        // candidate: every candidate starts from the same
        // configuration and draws the same random stream.
        let mut base = argon(npart, box_len);
        let mut av = [0.0; 2];
        for _ in 0..(20 * npart) {
            base.move_particle(&mut av, 0.5);
        }
        let positions: Vec<[f64; 3]> =
            base.systems[0].particles.iter().map(|p| p.position).collect();
        for &k in &[0.5f64, 1.0, 2.0, 3.0, 4.0, 6.0, 9.0] {
            // The fraction of the box the list sphere covers under
            // this skin (the quantity the constant compares
            // against).
            let mut scratch = argon(npart, box_len);
            scratch.systems[0].verlet.skin_moves = k;
            let (radius, _) = scratch.systems[0].verlet_policy(0.5);
            let fraction =
                (4.0 * std::f64::consts::PI / 3.0) * radius.powi(3) / box_len.powi(3);

            let sweep = |list_fraction: f64| -> (f64, u64) {
                let mut ens = argon(npart, box_len);
                for (p, &pos) in ens.systems[0].particles.iter_mut().zip(&positions) {
                    p.position = pos;
                }
                ens.systems[0].verlet.skin_moves = k;
                ens.systems[0].verlet.max_list_fraction = list_fraction;
                let moves = 10 * npart;
                let mut av = [0.0; 2];
                let r0 = ens.systems[0].verlet.rebuilds;
                let t = std::time::Instant::now();
                for _ in 0..moves {
                    ens.move_particle(&mut av, 0.5);
                }
                let per = t.elapsed().as_secs_f64() / moves as f64 * 1e6;
                (per, ens.systems[0].verlet.rebuilds - r0)
            };
            let (on, rebuilds) = sweep(1.0);
            let (off, _) = sweep(0.0);
            report.push_str(&format!(
                "{npart:>5} {k:>4.1} {:>6.1}% {on:>8.2} {off:>8.2} {:>6.2}x {rebuilds:>10}\n",
                fraction * 100.0,
                on / off
            ));
        }
    }
    println!(
        "\n=== MAX_LIST_FRACTION tuning: displacement sweep, list forced on vs off (release) ===\n{report}"
    );
    println!(
        "The optimal MAX_LIST_FRACTION is the break-even sphere%: the largest\n\
         fraction whose row still has on/off < 1 (the list paying for itself)."
    );
}

#[test]
#[ignore] // tuning experiment: cargo test --release --lib -- --ignored --nocapture
fn stencil_fraction_tuning_experiment() {
    // The break-even of `MAX_STENCIL_FRACTION` (feature TODO 5): the
    // fraction of the box covered by the `(2*reach+1)^3` cell
    // stencil is set by the skin and the box size; the skin sweep
    // below spans it. For every geometry, with the list on, both
    // stencil-driven paths are timed with the stencil forced on
    // (`max_stencil_fraction = 1`) and forced off (`0` - the
    // rebuild fill goes over all pairs contiguously, the probes
    // fall back to the full scan):
    // - the rebuild (invalidate + ensure, the list fill), and
    // - a batch of insertion probes (`epart_cells`, the Widom and
    //   swap path) at pre-drawn positions.
    // The coverage where the chain stencil stops paying is the
    // optimal constant. The report goes to the maintainer, who
    // updates `MAX_STENCIL_FRACTION`.
    let mut report = String::new();
    report.push_str(&format!(
        "{:>5} {:>4} {:>8} {:>15} {:>15} {:>7} {:>15} {:>15} {:>7}\n",
        "N",
        "skin",
        "cover%",
        "rebuild sten",
        "rebuild contig",
        "st/con",
        "probe sten",
        "probe full",
        "st/full"
    ));
    for &npart in &[1024usize, 2048] {
        let box_len = liquid_box(npart);
        // One equilibrated configuration per size, restored per
        // candidate (as in the list-fraction experiment).
        let mut base = argon(npart, box_len);
        let mut av = [0.0; 2];
        for _ in 0..(20 * npart) {
            base.move_particle(&mut av, 0.5);
        }
        let positions: Vec<[f64; 3]> =
            base.systems[0].particles.iter().map(|p| p.position).collect();
        // The insertion-probe positions: one per particle,
        // pre-drawn (the probes draw no random numbers).
        let mut rng = Mt::new(11);
        let probes: Vec<[f64; 3]> = (0..npart)
            .map(|_| {
                [
                    rng.random::<f64>() * box_len,
                    rng.random::<f64>() * box_len,
                    rng.random::<f64>() * box_len,
                ]
            })
            .collect();
        for &k in &[0.5f64, 1.0, 2.0, 3.0, 4.0, 6.0] {
            let mut coverage = 0.0;
            let mut times = [[0.0f64; 2]; 2]; // [rebuild, probe][stencil, contig]
            for (setting, &stencil_on) in [1.0f64, 0.0].iter().enumerate() {
                let mut ens = argon(npart, box_len);
                for (p, &pos) in ens.systems[0].particles.iter_mut().zip(&positions) {
                    p.position = pos;
                }
                ens.systems[0].verlet.skin_moves = k;
                // The list stays on in both settings: only the
                // stencil decisions (the rebuild fill and the
                // grid probes) change.
                ens.systems[0].verlet.max_list_fraction = 1.0;
                ens.systems[0].verlet.max_stencil_fraction = stencil_on;

                // The rebuild: invalidate + ensure, timed. One
                // warm-up first (the first build allocates the
                // reusable buffers).
                ens.systems[0].invalidate_neighbor_list();
                ens.systems[0].ensure_neighbor_list(0.5);
                let t = std::time::Instant::now();
                for _ in 0..5 {
                    ens.systems[0].invalidate_neighbor_list();
                    ens.systems[0].ensure_neighbor_list(0.5);
                }
                times[0][setting] = t.elapsed().as_secs_f64() / 5.0 * 1e3; // ms

                // The insertion probes over the live grid.
                let t = std::time::Instant::now();
                for &p in &probes {
                    ens.systems[0].epart_cells(p, 0);
                }
                times[1][setting] = t.elapsed().as_secs_f64() / probes.len() as f64 * 1e6; // us

                if setting == 0 {
                    // The stencil coverage of this geometry, from
                    // the built grid.
                    let nc = ens.systems[0].verlet.cell_nc;
                    let reach = ens.systems[0].verlet.cell_reach;
                    coverage = ((2 * reach + 1) as f64 / nc as f64).powi(3);
                }
            }
            report.push_str(&format!(
                "{npart:>5} {k:>4.1} {:>6.1}% {:>13.2} {:>13.2} {:>6.2}x {:>13.2} {:>13.2} {:>6.2}x\n",
                coverage * 100.0,
                times[0][0],
                times[0][1],
                times[0][0] / times[0][1],
                times[1][0],
                times[1][1],
                times[1][0] / times[1][1],
            ));
        }
    }
    println!(
        "\n=== MAX_STENCIL_FRACTION tuning: rebuild fill and insertion probes,\n\
         cell stencil forced on vs off (release) ===\n{report}"
    );
    println!(
        "The optimal MAX_STENCIL_FRACTION is the break-even cover%: the largest\n\
         coverage whose row still has st/con < 1 (and st/full < 1 for the probes)."
    );
}

#[test]
fn a_sweep_through_move_particle_stays_consistent_with_etot() {
    // The wired-in path: displacement sweeps update the incremental
    // energies through the list; a full etot recomputation must
    // agree (this is the e2e `Diff` check, at unit-test speed).
    let mut ens = argon(128, 40.0);
    let (v, e) = ens.systems[0].etot();
    ens.systems[0].vtotal = v;
    ens.systems[0].etotal = e;
    let mut av = [0.0; 2];
    for _ in 0..5000 {
        ens.move_particle(&mut av, 0.5);
    }
    assert!(av[0] > 0.0);
    assert!(ens.systems[0].verlet.valid);
    assert!(ens.systems[0].verlet.rebuilds >= 1);
    let (v, e) = ens.systems[0].etot();
    assert!(
        (e - ens.systems[0].etotal).abs() < 1e-6 * (1.0 + e.abs()),
        "etotal {} vs recomputed {e}",
        ens.systems[0].etotal
    );
    assert!(
        (v - ens.systems[0].vtotal).abs() < 1e-6 * (1.0 + v.abs()),
        "vtotal {} vs recomputed {v}",
        ens.systems[0].vtotal
    );
}

// The trajectory test of the whole invalidation workflow against a
// reference rebuild after every trial move
// (`a_checked_rebuild_after_every_move_matches_the_maintained_lists`
// and its helpers).

/// The maximum displacement per axis of the trajectory legs below
/// (the policy both the moves and the per-move check derive the
/// list radius from).
const CHECK_DELTA: f64 = 0.5;
/// The maximum volume change of the trajectory volume moves (A^3):
/// tiny against the 40 A box, so accepted rescales fold into the
/// skin budget instead of invalidating - exactly the workflow
/// under test.
const CHECK_DELTA_V: f64 = 600.0;
/// The box edge of the trajectory legs. The 8.5 A cut-off with the
/// default skin puts ~20% of this box in the list sphere, far
/// under `MAX_LIST_FRACTION`: the list stays active through the
/// volume moves.
const CHECK_BOX: f64 = 40.0;

/// A wall-clock seed (the `System_Clock` seeding of the driver):
/// the trajectory test mixes fixed, reproducible seeds with fresh
/// ones per run, so repeated runs keep exploring new trajectories.
/// Every assertion names its seed, so a find that only a clock-seed
/// run hits can be replayed deterministically by pinning that
/// seed.
fn clock_seed() -> u32 {
    let d = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default();
    (d.as_secs() as u32) ^ d.subsec_nanos()
}

/// An argon ensemble like [`argon`], but with per-run seeds and any
/// number of boxes: `counts[b]` particles on a jittered simple
/// cubic lattice in box `b`. The trajectory RNG is seeded `seed`,
/// the jitter draws from its own stream derived from it, so the
/// whole run - the start box and the trajectory - depends on the
/// seed alone.
fn argon_boxes(counts: &[usize], box_len: f64, seed: u32) -> Ensemble {
    let component = Component {
        name: "Ar".to_string(),
        mass: 39.948,
        force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
    };
    let lengths: Vec<f64> = counts.iter().map(|_| box_len).collect();
    let mut ens = Ensemble::new(&lengths, 87.3, seed, &[component.clone()]);
    let mut jitter = Mt::new(seed.rotate_left(13) | 1);
    for (b, &npart) in counts.iter().enumerate() {
        let n = (npart as f64).cbrt().ceil() as usize;
        let step = box_len / n as f64;
        let mut i = 0;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    if i < npart {
                        let mut position = [
                            (ix as f64 + 0.5) * step,
                            (iy as f64 + 0.5) * step,
                            (iz as f64 + 0.5) * step,
                        ];
                        for c in &mut position {
                            *c = (*c + (jitter.random::<f64>() - 0.5) * 2.0)
                                .rem_euclid(box_len);
                        }
                        ens.systems[b].add_particle(Particle::new(
                            "Ar",
                            position,
                            component.force_field.clone(),
                            0,
                        ));
                        i += 1;
                    }
                }
            }
        }
    }
    ens
}

/// The pre-move state of one system: what the event classification
/// of the move that follows compares against.
struct Before {
    npart: usize,
    bl: f64,
    valid: bool,
    scale: f64,
    rebuilds: u64,
}

fn before_of(sys: &System) -> Before {
    Before {
        npart: sys.npart(),
        bl: sys.box_.length(),
        valid: sys.verlet.valid,
        scale: sys.verlet.volume_scale_since_rebuild,
        rebuilds: sys.verlet.rebuilds,
    }
}

/// What one trajectory leg exercised: the per-move check counts its
/// tiers, so the test can assert the coverage it promised - a leg
/// that silently degrades to no rebuilds or no dirty windows fails
/// instead of testing nothing.
#[derive(Default)]
struct Trajectory {
    servable_checks: usize,
    dirty_checks: usize,
    rebuilds: u64,
    folds: usize,
}

/// The implemented invalidation workflow, asserted from the state
/// change one move produced in one system:
/// - an accepted swap dirties the index-based list (the packed
///   particle array reordered under it) and leaves the grid live;
/// - a drift-triggered rebuild leaves a valid list with zeroed
///   drift counters and a reset volume budget;
/// - an accepted volume move never invalidates: the rescale folds
///   into the drift budget (the net scale times the counters).
fn check_workflow_event(
    sys: &System,
    was: &Before,
    stats: &mut Trajectory,
    seed: u32,
    step: usize,
) {
    let v = &sys.verlet;
    assert!(
        v.grid_valid,
        "seed {seed}, step {step}: only init invalidates the grid wholesale"
    );
    let swapped = sys.npart() != was.npart;
    let rescaled = (sys.box_.length() - was.bl).abs() > 1e-12;
    let rebuilt = v.rebuilds != was.rebuilds;
    if swapped {
        // (A swap whose ensure rebuilt first and then accepted
        // counts here too: the acceptance re-dirtied the fresh
        // list.)
        assert!(
            !v.valid,
            "seed {seed}, step {step}: an accepted swap must dirty the list"
        );
    } else if rebuilt {
        assert!(
            v.valid,
            "seed {seed}, step {step}: a rebuild must leave a valid list"
        );
        // The rebuild ran at the move's own ensure, before the
        // probe: at most one accepted displacement's drift
        // (sqrt(3)*delta) can have accumulated since.
        assert!(
            v.displacement_max <= SQRT_3 * CHECK_DELTA + 1e-12,
            "seed {seed}, step {step}: {} since the in-move rebuild",
            v.displacement_max
        );
        assert_eq!(
            v.volume_scale_since_rebuild, 1.0,
            "seed {seed}, step {step}"
        );
        stats.rebuilds += 1;
    }
    if rescaled {
        assert_eq!(
            v.valid, was.valid,
            "seed {seed}, step {step}: a rescale folds into the budget, it never invalidates"
        );
        let df = sys.box_.length() / was.bl;
        assert!(
            (v.volume_scale_since_rebuild - was.scale * df).abs() < 1e-12,
            "seed {seed}, step {step}: the fold must scale the budget by {df}"
        );
        stats.folds += 1;
    }
}

/// The per-move "checking rebuild": a reference neighbor list
/// rebuilt from scratch after every trial move - the brute-force
/// pairs, the same reference the
/// `rebuild_matches_the_bruteforce_neighbors` test validates the
/// production rebuild against, and so the stronger, independent
/// checker - compared against what the system actually maintains.
///
/// While the list is servable (the freshness bound `epart_list`
/// debug-asserts), the two must agree on every pair a full-size
/// trial probe can reach: the maintained entries within
/// `radius - 2*threshold` are exactly the checked pairs within it.
/// (The raw arrays deliberately differ beyond that - the skin is
/// the amortization: extra entries the probe filters by its
/// cut-offs, a rebuild only when the budget is spent.) While the
/// list is dirty - an accepted swap reordered the particle array -
/// the live cell grid serves instead: its chains must hold every
/// particle exactly once, and its probes must match the full
/// scan. A valid-but-spent list (the acceptance just ate the last
/// of the budget; the next move's ensure rebuilds before any
/// probe) is the production contract, left alone here.
fn check_against_a_fresh_rebuild(
    sys: &System,
    stats: &mut Trajectory,
    rng: &mut Mt,
    seed: u32,
    step: usize,
) {
    let v = &sys.verlet;
    // This geometry keeps the list sphere far under
    // MAX_LIST_FRACTION: the disabled tier must never engage.
    assert!(
        v.grid_valid,
        "seed {seed}, step {step}: the list must stay active in this geometry"
    );
    let servable = v.valid
        && v.volume_scale_since_rebuild * v.radius - 2.0 * v.displacement_max
            >= v.radius - 2.0 * v.threshold;
    if servable {
        // Every pair a trial probe at a full displacement can
        // reach, against the maintained list.
        let reach = v.radius - 2.0 * v.threshold;
        let bl = sys.box_.length();
        for i in 0..sys.npart() {
            let pi = sys.particles[i].position;
            let mut served: Vec<u32> = v
                .neighbors_of(i)
                .iter()
                .filter(|&&k| {
                    image_distance2(pi, sys.particles[k as usize].position, bl)
                        < reach * reach
                })
                .copied()
                .collect();
            served.sort_unstable();
            assert_eq!(
                served,
                brute_neighbors(sys, i, reach),
                "seed {seed}, step {step}, particle {i}: the list must serve \
                 exactly the pairs of the checked rebuild"
            );
        }
        stats.servable_checks += 1;
    } else if !v.valid {
        // The dirty tier: the grid serves. Every particle sits in
        // exactly one cell ...
        let n = sys.npart();
        assert_eq!(v.cell_next.len(), n, "seed {seed}, step {step}");
        let mut seen = vec![false; n];
        for c in 0..v.cell_head.len() {
            let mut k = v.cell_head[c];
            while k >= 0 {
                let ku = k as usize;
                assert!(
                    !seen[ku],
                    "seed {seed}, step {step}: particle {ku} in two cells"
                );
                seen[ku] = true;
                k = v.cell_next[ku];
            }
        }
        assert!(
            seen.iter().all(|&s| s),
            "seed {seed}, step {step}: a particle left the grid"
        );
        // ... and its probes match the full scan (a sample per
        // move; the whole-box pair check runs in the servable
        // windows, which the swap acceptances keep short).
        for _ in 0..8 {
            if n == 0 {
                break;
            }
            let i = (rng.random::<f64>() * n as f64) as usize % n;
            let species = sys.particles[i].species;
            let position = sys.particles[i].position;
            let (vr, ur) = sys.epart_list(i, position, species); // dirty: the grid path
            let (vf, uf) = sys.epart(position, Some(i), species);
            assert!(
                (ur - uf).abs() < 1e-9 * (1.0 + uf.abs()),
                "seed {seed}, step {step}, probe {i}: grid {ur} vs full {uf}"
            );
            assert!(
                (vr - vf).abs() < 1e-9 * (1.0 + vf.abs()),
                "seed {seed}, step {step}, probe {i}: grid {vr} vs full {vf}"
            );
        }
        stats.dirty_checks += 1;
    }
}

/// The single-box leg: displacement and NpT volume moves - no
/// insertions or removals, so the list stays valid and the
/// per-move pair check runs on almost every step. 1200 steps
/// (600 displacements, 600 volume moves), 32 particles.
fn npt_trajectory(seed: u32) -> Trajectory {
    let mut ens = argon_boxes(&[32], CHECK_BOX, seed);
    ens.max_displacement = CHECK_DELTA;
    // The list building against the existing (jittered) box.
    for sys in &mut ens.systems {
        sys.ensure_neighbor_list(CHECK_DELTA);
        assert!(sys.verlet.valid, "seed {seed}: the list must be active");
    }
    let press = crate::units::pressure_pa_to_kelvin_per_a3(1.0e5);
    let mut av_move = [0.0; 2];
    let mut av_vol = [0.0; 2];
    let mut stats = Trajectory::default();
    let mut probe_rng = Mt::new(seed.rotate_left(7) | 1);
    let npart = ens.npart();
    for step in 0..1200 {
        let was: Vec<Before> = ens.systems.iter().map(before_of).collect();
        if step % 2 == 0 {
            ens.move_particle(&mut av_move, CHECK_DELTA);
        } else {
            ens.volume_npt(&mut av_vol, CHECK_DELTA_V, press);
        }
        assert_eq!(ens.npart(), npart, "seed {seed}, step {step}");
        for (b, sys) in ens.systems.iter().enumerate() {
            check_workflow_event(sys, &was[b], &mut stats, seed, step);
            check_against_a_fresh_rebuild(sys, &mut stats, &mut probe_rng, seed, step);
        }
    }
    // Every move option of the leg engaged.
    assert_eq!(av_move[1], 600.0, "seed {seed}");
    assert!(av_move[0] > 0.0, "seed {seed}: no displacement accepted");
    assert_eq!(av_vol[1], 600.0, "seed {seed}");
    assert!(av_vol[0] > 0.0, "seed {seed}: no volume move accepted");
    stats
}

/// The Gibbs leg: displacement, particle-swap and volume moves -
/// all the active move options - on a two-box ensemble, so the
/// swap acceptances dirty the list and the grid tier serves until
/// the drift budget triggers the next rebuild. 1500 steps (900
/// displacements, 300 swaps, 300 volume moves), 24 + 24 particles.
fn gibbs_trajectory(seed: u32) -> Trajectory {
    let mut ens = argon_boxes(&[24, 24], CHECK_BOX, seed);
    ens.max_displacement = CHECK_DELTA;
    // The list building against the existing (jittered) boxes.
    for sys in &mut ens.systems {
        sys.ensure_neighbor_list(CHECK_DELTA);
        assert!(sys.verlet.valid, "seed {seed}: the list must be active");
    }
    let mut av_move = [0.0; 2];
    let mut av_swap = [0.0; 2];
    let mut av_vol = [0.0; 2];
    let mut stats = Trajectory::default();
    let mut probe_rng = Mt::new(seed.rotate_left(11) | 1);
    let npart = ens.npart();
    for step in 0..1500 {
        let was: Vec<Before> = ens.systems.iter().map(before_of).collect();
        match step % 5 {
            0..=2 => ens.move_particle(&mut av_move, CHECK_DELTA),
            3 => ens.swap_gibbs(&mut av_swap),
            _ => ens.volume_gibbs(&mut av_vol, CHECK_DELTA_V),
        }
        assert_eq!(
            ens.npart(), npart,
            "seed {seed}, step {step}: swaps conserve particles"
        );
        for (b, sys) in ens.systems.iter().enumerate() {
            check_workflow_event(sys, &was[b], &mut stats, seed, step);
            check_against_a_fresh_rebuild(sys, &mut stats, &mut probe_rng, seed, step);
        }
    }
    // Every move option of the leg engaged. (An empty donor box
    // returns before the Metropolis test, so the swap attempts are
    // a floor, not an exact count.)
    assert_eq!(av_move[1], 900.0, "seed {seed}");
    assert!(av_move[0] > 0.0, "seed {seed}: no displacement accepted");
    assert!(av_swap[1] >= 250.0, "seed {seed}: the swaps barely ran");
    assert!(
        av_swap[0] > 0.0,
        "seed {seed}: no swap accepted - the dirty tier never engaged"
    );
    assert_eq!(av_vol[1], 300.0, "seed {seed}");
    assert!(
        av_vol[0] > 0.0,
        "seed {seed}: no volume move accepted - the fold never engaged"
    );
    stats
}

#[test]
fn a_checked_rebuild_after_every_move_matches_the_maintained_lists() {
    // Deterministic seeds first (a failure names its seed and can
    // be replayed exactly), then fresh wall-clock seeds: every run
    // explores new trajectories on top of the fixed coverage.
    let clock = clock_seed();
    let seeds = [3u32, 17, 987654321, clock, clock.rotate_left(16)];
    for &seed in &seeds {
        // The single-box leg: the list stays valid, so the
        // per-move pair check is dense.
        let npt = npt_trajectory(seed);
        assert!(
            npt.servable_checks > 900,
            "seed {seed}: the pair check ran on {} of 1200 steps",
            npt.servable_checks
        );
        assert!(
            npt.rebuilds >= 1,
            "seed {seed}: no drift-triggered rebuild in 600 displacement moves"
        );
        assert!(npt.folds > 0, "seed {seed}: no accepted volume move");
        assert_eq!(
            npt.dirty_checks, 0,
            "seed {seed}: no swaps here, the list must never go dirty"
        );

        // The Gibbs leg: all move options, the dirty tier and the
        // drift-triggered rebuilds alternating.
        let gibbs = gibbs_trajectory(seed);
        assert!(
            gibbs.servable_checks > 0,
            "seed {seed}: the pair check never ran on a servable list"
        );
        assert!(
            gibbs.dirty_checks > 0,
            "seed {seed}: no dirty window - the swap workflow never engaged"
        );
        assert!(gibbs.rebuilds >= 1, "seed {seed}: no rebuild");
        assert!(gibbs.folds > 0, "seed {seed}: no fold");

        println!(
            "seed {seed:>10}: npt {} servable / {} rebuilds / {} folds; \
             gibbs {} servable / {} dirty / {} rebuilds / {} folds",
            npt.servable_checks,
            npt.rebuilds,
            npt.folds,
            gibbs.servable_checks,
            gibbs.dirty_checks,
            gibbs.rebuilds,
            gibbs.folds
        );
    }
}
