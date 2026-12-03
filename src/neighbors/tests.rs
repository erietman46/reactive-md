//! Tests of the neighbor lists and walks: the lists against brute force,
//! the level selection, every level against the full scan, and the
//! maintenance through every move type.

use super::*;
use crate::system::testing::*;
use crate::system::{Ensemble, System, distance2, fixed_distance2};
use rand::RngExt;
use rand_mt::Mt;

/// The brute-force neighbors of particle `i` within `radius`, sorted.
fn brute_neighbors(sys: &System, i: usize, radius: f64) -> Vec<u32> {
    let pi = sys.particles.get(i).position();
    let bl = sys.box_.length();
    (0..sys.npart())
        .filter(|&j| j != i && distance2(pi, sys.particles.get(j).position(), bl) < radius * radius)
        .map(|j| j as u32)
        .collect()
}

/// Assert that the probe at `position` (`exclude`: the probed particle)
/// gives the full-scan energy and virial through the automatic walk.
#[track_caller]
fn assert_probe_exact(sys: &System, position: [f64; 3], exclude: Option<usize>, what: &str) {
    let species = exclude.map_or(0, |i| sys.particles.get(i).species());
    let (v, u) = sys.epart(position, exclude, species, WalkMode::Auto);
    let (vf, uf) = sys.epart(position, exclude, species, WalkMode::FullScan);
    if uf.is_finite() {
        assert!(
            (u - uf).abs() < 1e-9 * (1.0 + uf.abs()),
            "{what}: {u} vs full {uf}"
        );
        assert!(
            (v - vf).abs() < 1e-9 * (1.0 + vf.abs()),
            "{what}: {v} vs full {vf}"
        );
    } else {
        assert_eq!(u, uf, "{what}: the overlap must agree");
    }
}

/// Assert that every particle sits in exactly one cell chain.
#[track_caller]
fn assert_chains_hold_every_particle_once(v: &VerletList, n: usize, what: &str) {
    assert_eq!(v.cell_next.len(), n, "{what}");
    let mut visited = vec![false; n];
    for &head in &v.cell_head {
        let mut k = head;
        while k >= 0 {
            let ku = k as usize;
            assert!(!visited[ku], "{what}: particle {ku} in two cells");
            visited[ku] = true;
            k = v.cell_next[ku];
        }
    }
    assert!(
        visited.iter().all(|&s| s),
        "{what}: a particle left the grid"
    );
}

/// A 1024-particle argon box with a fresh list and a usable grid.
fn listed() -> Ensemble {
    let mut ens = ensemble(&[argon()], &[&[1024]], 60.0, 87.3, 42);
    jitter(&mut ens, &mut Mt::new(17), 2.0);
    ens.systems[0].ensure_neighbor_list(0.5);
    ens
}

#[test]
fn radius_covers_cutoff_and_skin() {
    let ens = ensemble(&[argon()], &[&[2]], 60.0, 87.3, 42); // large box: the threshold is uncapped
    let sys = &ens.systems[0];
    let (radius, threshold) = sys.verlet_policy(0.5);
    assert_eq!(threshold, SKIN_MOVES * SQRT_3 * 0.5);
    assert!((radius - (8.5 + 2.0 * threshold + SQRT_3 * 0.5)).abs() < 1e-12);
    // A small box caps the radius at half the box.
    let (radius, _) = ensemble(&[argon()], &[&[2]], 23.4, 87.3, 42).systems[0].verlet_policy(0.5);
    assert!((radius - 0.5 * 23.4).abs() < 1e-12, "radius {radius}");
}

#[test]
fn a_list_squeezed_below_one_move_leaves_the_walk_to_the_grid() {
    // Argon (cut-off 8.5 A), displacements of 0.5 A (sqrt(3) delta =
    // 0.87 A): an 18.8 A short edge caps the threshold at 0.017 A, so the
    // list is left unfilled and the grid serves; a 24 A edge leaves 1.3 A,
    // more than one move, and the list is filled.
    for (short, filled) in [(18.8, false), (24.0, true)] {
        let mut ens = ensemble(&[argon()], &[&[40]], 60.0, 87.3, 42);
        let sys = &mut ens.systems[0];
        sys.set_box_length([short, short, 60.0]);
        sys.ensure_neighbor_list(0.5);
        assert_eq!(sys.verlet.filled(), filled, "short edge {short}");
        assert_eq!(sys.verlet.valid, filled);
        assert!(sys.verlet.grid_valid, "short edge {short}");
    }
}

#[test]
fn the_input_skin_is_a_lower_bound_of_the_monte_carlo_skin() {
    // Argon (cut-off 8.5 A) in a 60 A box, displacements of 0.5 A: the
    // policy's own skin is 7 sqrt(3) 0.5 = 6.06 A. A smaller input skin
    // changes nothing, a larger one widens the list.
    let mut ens = ensemble(&[argon()], &[&[2]], 60.0, 87.3, 42);
    let sys = &mut ens.systems[0];
    let own = sys.verlet_policy(0.5);
    assert!((own.0 - 8.5 - 7.0 * SQRT_3 * 0.5).abs() < 1e-12);
    sys.neighbor_skin = Some(1.0);
    assert_eq!(sys.verlet_policy(0.5), own);
    sys.neighbor_skin = Some(9.0);
    let (radius, threshold) = sys.verlet_policy(0.5);
    assert!((radius - (8.5 + 9.0)).abs() < 1e-12, "radius {radius}");
    assert!(threshold > own.1);
    // Molecular dynamics takes the skin as it is.
    sys.md_skin = Some(1.0);
    assert_eq!(sys.verlet_policy(0.5), (9.5, 0.5));
}

#[test]
fn the_md_skin_rebuilds_on_the_net_displacement() {
    // Argon (cut-off 8.5 A) in a 60 A box with the molecular dynamics
    // skin: the radius is the cut-off plus the skin, the threshold half
    // the skin; a small box caps the skin at half the box.
    let mut ens = ensemble(&[argon()], &[&[1024]], 60.0, 87.3, 42);
    jitter(&mut ens, &mut Mt::new(17), 2.0);
    let sys = &mut ens.systems[0];
    sys.md_skin = Some(MD_SKIN);
    assert_eq!(sys.verlet_policy(0.5), (8.5 + MD_SKIN, 0.5 * MD_SKIN));
    assert_eq!(VerletList::md_policy(8.5, [20.0; 3], MD_SKIN), (10.0, 0.75));
    sys.ensure_neighbor_list(0.0);
    let rebuilds = sys.verlet.rebuilds;
    // A particle rattling 0.9 A back and forth: its path grows far past
    // the threshold of 1 A, its net displacement never does.
    for k in 0..50 {
        let shift = if k % 2 == 0 { 0.9 } else { -0.9 };
        let mut p = sys.particles.get_mut(0);
        let mut x = p.position();
        x[0] += shift;
        p.move_to(x);
        sys.note_net_drift();
        sys.ensure_neighbor_list(0.0);
        assert_eq!(sys.verlet.rebuilds, rebuilds, "rattle {k}");
    }
    // Back at the start, 1.1 A net away: the list rebuilds.
    let mut p = sys.particles.get_mut(0);
    let mut x = p.position();
    x[0] += 1.1;
    p.move_to(x);
    sys.note_net_drift();
    sys.ensure_neighbor_list(0.0);
    assert_eq!(sys.verlet.rebuilds, rebuilds + 1);
}

#[test]
fn the_net_drift_is_the_largest_displacement() {
    // Every particle of a molecular dynamics box shifted by up to 0.5 A
    // per axis (below the threshold of 1 A): the largest counter is the
    // largest net displacement, exactly, and the list stays. One
    // particle moved 2 A further (at least 1.13 A net) leaves the list
    // stale: the next ensure rebuilds.
    let mut ens = ensemble(&[argon()], &[&[1024]], 60.0, 87.3, 42);
    jitter(&mut ens, &mut Mt::new(17), 2.0);
    let sys = &mut ens.systems[0];
    sys.md_skin = Some(MD_SKIN);
    sys.ensure_neighbor_list(0.0);
    let rebuilds = sys.verlet.rebuilds;
    let start = sys.particles.fixed_positions().to_vec();
    let mut rng = Mt::new(5);
    for i in 0..sys.npart() {
        let mut p = sys.particles.get_mut(i);
        let x = p.position().map(|c| c + rng.random::<f64>() - 0.5);
        p.move_to(x);
    }
    sys.note_net_drift();
    let spacing = sys.particles.spacing();
    let largest = start
        .iter()
        .zip(sys.particles.fixed_positions())
        .map(|(&a, &b)| fixed_distance2(a, b, spacing).sqrt())
        .fold(0.0, f64::max);
    assert!(largest > 0.5 && largest < 1.0, "{largest}");
    assert_eq!(sys.verlet.displacement_max, largest);
    sys.ensure_neighbor_list(0.0);
    assert_eq!(sys.verlet.rebuilds, rebuilds);
    let mut p = sys.particles.get_mut(100);
    let mut x = p.position();
    x[1] += 2.0;
    p.move_to(x);
    sys.note_net_drift();
    assert!(!sys.verlet.is_fresh());
    sys.ensure_neighbor_list(0.0);
    assert_eq!(sys.verlet.rebuilds, rebuilds + 1);
}

#[test]
fn a_molecular_dynamics_box_keeps_a_half_list() {
    // With the MD skin the list holds every pair once, in the list of one
    // of the two (the half stencil: by their cells); the pair walk still
    // finds every pair, and a probe walks the grid. The cubic box has 11
    // cells per axis; the slab squeezed to 27 A in x has 5, as many as
    // the stencil is wide, where an offset and its opposite reach the
    // same cell row from both sides.
    for squeezed in [None, Some([27.0, 60.0, 60.0])] {
        let mut ens = ensemble(&[argon()], &[&[1024]], 60.0, 87.3, 42);
        jitter(&mut ens, &mut Mt::new(17), 2.0);
        let sys = &mut ens.systems[0];
        if let Some(length) = squeezed {
            sys.set_box_length(length);
        }
        sys.md_skin = Some(MD_SKIN);
        sys.ensure_neighbor_list(0.0);
        let radius = sys.verlet_policy(0.0).0;
        let list = &sys.verlet;
        assert!(
            list.valid && list.half && list.grid_usable(),
            "{squeezed:?}"
        );
        let full_width = list.cell_nc[0] == 2 * list.cell_reach[0] + 1;
        assert_eq!(full_width, squeezed.is_some(), "{:?}", list.cell_nc);
        let mut listed: Vec<(u32, u32)> = (0..sys.npart())
            .flat_map(|i| {
                let i = i as u32;
                list.neighbors_of(i as usize)
                    .iter()
                    .map(move |&j| (i.min(j), i.max(j)))
            })
            .collect();
        listed.sort_unstable();
        let mut pairs: Vec<(u32, u32)> = (0..sys.npart())
            .flat_map(|i| {
                brute_neighbors(sys, i, radius)
                    .into_iter()
                    .filter(move |&j| j as usize > i)
                    .map(move |j| (i as u32, j))
            })
            .collect();
        pairs.sort_unstable();
        // Equal sorted lists: every pair, none twice.
        assert_eq!(listed, pairs, "{squeezed:?}");
        // Both ways round: the cell order, not the index, picks the list.
        let below = |i: usize| list.neighbors_of(i).iter().any(|&j| (j as usize) < i);
        assert!((0..sys.npart()).any(below), "{squeezed:?}");
        assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::List);
        assert_eq!(sys.probe_level(Some(0), ListKind::Pair), WalkLevel::Grid);
        let (vir, upot) = sys.energy_full_scan();
        let (v, u) = sys.etot(1.0, WalkMode::Auto);
        assert!((u - upot).abs() < 1e-9 * upot.abs(), "{u} vs {upot}");
        assert!((v - vir).abs() < 1e-9 * vir.abs(), "{v} vs {vir}");
        assert_probe_exact(sys, sys.particles.get(3).position(), Some(3), "probe");
    }
}

#[test]
fn rebuild_matches_the_bruteforce_neighbors() {
    // The contiguous fill (256 in 40 A: the stencil covers most of the
    // box) and the stencil fill (1024 in 60 A).
    for (npart, box_len) in [(256, 40.0), (1024, 60.0)] {
        let mut ens = ensemble(&[argon()], &[&[npart]], box_len, 87.3, 42);
        jitter(&mut ens, &mut Mt::new(7), 2.0);
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &ens.systems[0];
        let radius = sys.verlet_policy(0.5).0;
        assert!(sys.verlet.valid);
        assert_eq!(sys.verlet.offsets.len(), npart + 1);
        for i in 0..npart {
            let mut listed = sys.verlet.neighbors_of(i).to_vec();
            listed.sort_unstable();
            assert_eq!(listed, brute_neighbors(sys, i, radius), "{npart}: {i}");
        }
        assert_chains_hold_every_particle_once(&sys.verlet, npart, "rebuild");
    }
}

#[test]
fn periodic_pairs_across_the_boundary_are_found() {
    let mut ens = ensemble(&[lj()], &[&[2]], 12.0, 1.0, 1);
    ens.systems[0]
        .particles
        .get_mut(0)
        .set_position([0.1, 0.0, 0.0]);
    ens.systems[0]
        .particles
        .get_mut(1)
        .set_position([11.9, 0.0, 0.0]); // image distance 0.2
    ens.systems[0].ensure_neighbor_list(0.0);
    let v = &ens.systems[0].verlet;
    assert!(v.valid);
    assert_eq!((v.neighbors_of(0), v.neighbors_of(1)), (&[1][..], &[0][..]));
}

#[test]
fn auto_picks_the_level_of_the_state() {
    let mut ens = listed();
    let sys = &mut ens.systems[0];
    // Fresh list: existing particles gather the list, an insertion the
    // grid.
    assert_eq!(sys.probe_level(Some(0), ListKind::Pair), WalkLevel::List);
    assert_eq!(sys.probe_level(None, ListKind::Pair), WalkLevel::Grid);
    assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::List);
    // A dirty list: the grid serves everything.
    sys.verlet.valid = false;
    assert_eq!(sys.probe_level(Some(0), ListKind::Pair), WalkLevel::Grid);
    assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::Grid);
    // A contraction beyond the skin budget: the full scan.
    assert_eq!(sys.pair_level(ListKind::Pair, 0.5), WalkLevel::FullScan);
    // Nothing built: the full scan.
    sys.verlet.grid_valid = false;
    assert_eq!(
        sys.probe_level(Some(0), ListKind::Pair),
        WalkLevel::FullScan
    );
}

#[test]
fn the_cap_limits_the_selection() {
    let mut ens = listed();
    let sys = &mut ens.systems[0];
    sys.max_walk_level = WalkLevel::Grid;
    assert_eq!(sys.probe_level(Some(0), ListKind::Pair), WalkLevel::Grid);
    assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::Grid);
    sys.max_walk_level = WalkLevel::FullScan;
    assert_eq!(sys.probe_level(None, ListKind::Pair), WalkLevel::FullScan);
    assert_eq!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::FullScan);
    // Under the FullScan cap nothing is built.
    let rebuilds = sys.verlet.rebuilds;
    sys.invalidate_neighbor_list();
    sys.ensure_neighbor_list(0.5);
    assert!(!sys.verlet.valid);
    assert_eq!(sys.verlet.rebuilds, rebuilds);
}

#[test]
fn the_grid_cap_builds_only_the_grid() {
    let mut ens = listed();
    let sys = &mut ens.systems[0];
    sys.max_walk_level = WalkLevel::Grid;
    sys.invalidate_neighbor_list();
    sys.ensure_neighbor_list(0.5);
    assert!(!sys.verlet.valid && sys.verlet.grid_usable());
    assert!(sys.verlet.neighbors.is_empty() && sys.verlet.offsets.is_empty());
    assert_chains_hold_every_particle_once(&sys.verlet, sys.npart(), "grid only");
    for i in (0..sys.npart()).step_by(97) {
        assert_probe_exact(sys, sys.particles.get(i).position(), Some(i), "grid only");
    }
    // Lifting the cap fills the list at the next ensure, with the skin
    // budget still unspent.
    let rebuilds = sys.verlet.rebuilds;
    sys.max_walk_level = WalkLevel::List;
    sys.ensure_neighbor_list(0.5);
    assert!(sys.verlet.valid);
    assert_eq!(sys.verlet.rebuilds, rebuilds + 1);
    assert_eq!(sys.probe_level(Some(0), ListKind::Pair), WalkLevel::List);
    let radius = sys.verlet_policy(0.5).0;
    let mut listed = sys.verlet.neighbors_of(0).to_vec();
    listed.sort_unstable();
    assert_eq!(listed, brute_neighbors(sys, 0, radius));
}

#[test]
fn every_level_walks_the_same_candidates() {
    // The accepted (within the cut-off) candidates of a probe and of the
    // whole box at every level equal the full scan's.
    let mut ens = listed();
    let rcut2 = 8.5 * 8.5;
    for (cap, level) in [
        (WalkLevel::List, WalkLevel::List),
        (WalkLevel::Grid, WalkLevel::Grid),
        (WalkLevel::FullScan, WalkLevel::FullScan),
    ] {
        let sys = &mut ens.systems[0];
        sys.max_walk_level = cap;
        assert_eq!(sys.probe_level(Some(0), ListKind::Pair), level);
        assert_eq!(sys.pair_level(ListKind::Pair, 1.0), level);
        let sys = &ens.systems[0];
        let bl = sys.box_.length();
        let at = |j: usize| sys.particles.get(j).position();
        let probe = |mode| {
            let mut found = Vec::new();
            sys.for_each_candidate(
                mode,
                Some(0),
                sys.particles.get(0).fixed(),
                ListKind::Pair,
                |j| {
                    if distance2(at(j), at(0), bl) < rcut2 {
                        found.push(j);
                    }
                },
            );
            found.sort_unstable();
            found
        };
        let pairs = |mode| {
            let mut found = Vec::new();
            sys.for_each_candidate_pair(mode, ListKind::Pair, 1.0, |i, j| {
                if distance2(at(i), at(j), bl) < rcut2 {
                    found.push((i, j));
                }
            });
            found.sort_unstable();
            found
        };
        assert_ne!(probe(WalkMode::FullScan), Vec::<usize>::new());
        assert_eq!(
            probe(WalkMode::Auto),
            probe(WalkMode::FullScan),
            "{level:?}"
        );
        assert_eq!(
            pairs(WalkMode::Auto),
            pairs(WalkMode::FullScan),
            "{level:?}"
        );
    }
}

#[test]
fn a_cuboid_box_walks_the_same_candidates_at_every_level() {
    // An elongated box (cells and stencil reach differ per axis): the
    // list matches brute force, and every level accepts the same pairs.
    let bl = [40.0, 50.0, 150.0];
    let mut ens = Ensemble::new(&[bl], 87.3, 42, &[argon()]);
    let mut rng = Mt::new(3);
    for _ in 0..1024 {
        let position = bl.map(|l| rng.random::<f64>() * l);
        let particle = ens.components[0].make_particle(position, 0);
        ens.systems[0].add_particle(particle);
    }
    ens.systems[0].ensure_neighbor_list(0.5);
    let v = &ens.systems[0].verlet;
    assert!(v.valid && v.grid_usable(), "the list and the grid are live");
    assert!(v.cell_nc[0] < v.cell_nc[2], "{:?}", v.cell_nc);
    let radius = ens.systems[0].verlet_policy(0.5).0;
    for i in 0..1024 {
        let mut listed = v.neighbors_of(i).to_vec();
        listed.sort_unstable();
        assert_eq!(listed, brute_neighbors(&ens.systems[0], i, radius), "{i}");
    }
    assert_chains_hold_every_particle_once(v, 1024, "cuboid");
    let rcut2 = 8.5 * 8.5;
    let pairs = |sys: &System, mode| {
        let at = |j: usize| sys.particles.get(j).position();
        let mut found = Vec::new();
        sys.for_each_candidate_pair(mode, ListKind::Pair, 1.0, |i, j| {
            if distance2(at(i), at(j), bl) < rcut2 {
                found.push((i, j));
            }
        });
        found.sort_unstable();
        found
    };
    let exact = pairs(&ens.systems[0], WalkMode::FullScan);
    assert_ne!(exact.len(), 0);
    for cap in [WalkLevel::List, WalkLevel::Grid] {
        let sys = &mut ens.systems[0];
        sys.max_walk_level = cap;
        assert_eq!(sys.pair_level(ListKind::Pair, 1.0), cap);
        assert_eq!(pairs(&ens.systems[0], WalkMode::Auto), exact, "{cap:?}");
        for i in (0..1024).step_by(97) {
            let position = ens.systems[0].particles.get(i).position();
            assert_probe_exact(&ens.systems[0], position, Some(i), &format!("{cap:?} {i}"));
        }
        // An insertion probe runs on the grid.
        let position = bl.map(|l| rng.random::<f64>() * l);
        assert_probe_exact(&ens.systems[0], position, None, &format!("{cap:?} insert"));
    }
}

#[test]
fn trial_moves_stay_valid_within_the_skin() {
    // While no particle has drifted more than the threshold, a probe at
    // any trial offset up to sqrt(3) delta sees the pairs of the full
    // scan; the drift counters trigger the rebuilds.
    const DELTA: f64 = 0.5;
    let mut ens = ensemble(&[argon()], &[&[256]], 60.0, 87.3, 42);
    jitter(&mut ens, &mut Mt::new(13), 2.0);
    let mut rng = Mt::new(99);
    let bl = ens.systems[0].box_.length();
    let threshold = ens.systems[0].verlet_policy(DELTA).1;
    for step in 0..4000 {
        let i = (rng.random::<f64>() * 256.0) as usize % 256;
        let offsets = [0; 3].map(|_| (2.0 * rng.random::<f64>() - 1.0) * DELTA);
        let old = ens.systems[0].particles.get(i).position();
        let trial = [0, 1, 2].map(|k| (old[k] + offsets[k]).rem_euclid(bl[k]));
        ens.systems[0].ensure_neighbor_list(DELTA);
        assert!(ens.systems[0].verlet.displacement_max <= threshold);
        assert_probe_exact(&ens.systems[0], trial, Some(i), &format!("step {step}"));
        if rng.random::<f64>() < 0.5 {
            ens.systems[0].particles.get_mut(i).set_position(trial);
            ens.systems[0].note_accepted_move(i);
        }
    }
    let rebuilds = ens.systems[0].verlet.rebuilds;
    assert!(
        (2..100).contains(&rebuilds),
        "{rebuilds} rebuilds in 4000 moves"
    );
}

#[test]
fn the_list_disables_itself_when_the_skin_covers_half_the_box() {
    let mut ens = ensemble(&[argon()], &[&[256]], 23.4, 87.3, 42);
    ens.systems[0].ensure_neighbor_list(0.5);
    let sys = &ens.systems[0];
    assert!(!sys.verlet.valid && !sys.verlet.grid_valid);
    assert_eq!(sys.verlet.rebuilds, 0);
    assert_eq!(
        sys.probe_level(Some(0), ListKind::Pair),
        WalkLevel::FullScan
    );
    assert_probe_exact(sys, sys.particles.get(0).position(), Some(0), "self-off");
}

/// Move particle `i` of `sys` by `dx` along x (wrapped) and tell the
/// lists.
fn shift_x(sys: &mut System, i: usize, dx: f64) {
    let bl = sys.box_.length();
    let mut p = sys.particles.get_mut(i);
    let mut x = p.position();
    x[0] = (x[0] + dx).rem_euclid(bl[0]);
    p.set_position(x);
    sys.note_accepted_move(i);
}

#[test]
fn the_threshold_follows_the_trial_step_at_a_fixed_radius() {
    // An input skin of 20 A sets the radius for both steps; the larger
    // step leaves less of it to the drift. A drift fresh for the small
    // step but beyond the large step's threshold rebuilds.
    let mut ens = ensemble(&[argon()], &[&[256]], 80.0, 87.3, 42);
    let sys = &mut ens.systems[0];
    sys.neighbor_skin = Some(20.0);
    let (small, large) = (sys.verlet_policy(0.5), sys.verlet_policy(1.0));
    assert!((small.0 - large.0).abs() < 1e-12 && large.1 < small.1);
    sys.ensure_neighbor_list(0.5);
    assert!(sys.verlet.valid);
    shift_x(sys, 5, f64::midpoint(small.1, large.1));
    sys.ensure_neighbor_list(0.5);
    assert_eq!(sys.verlet.rebuilds, 1);
    sys.ensure_neighbor_list(1.0);
    assert_eq!(sys.verlet.rebuilds, 2);
    assert_eq!(sys.verlet.threshold, large.1);
}

#[test]
fn counters_hold_the_net_displacement_and_rebuild_resets() {
    let mut ens = ensemble(&[argon()], &[&[8]], 40.0, 87.3, 42);
    let sys = &mut ens.systems[0];
    sys.ensure_neighbor_list(0.5);
    assert_eq!(sys.verlet.rebuilds, 1);
    let threshold = sys.verlet_policy(0.5).1;
    // The largest drift keeps the way out of a move there and back.
    shift_x(sys, 3, 0.3);
    assert!((sys.verlet.displacement_max - 0.3).abs() < 1e-12);
    shift_x(sys, 3, -0.3);
    assert!((sys.verlet.displacement_max - 0.3).abs() < 1e-12);
    // Short of the threshold the list stays ...
    shift_x(sys, 5, threshold - 0.01);
    sys.ensure_neighbor_list(0.5);
    assert_eq!(sys.verlet.rebuilds, 1);
    // ... beyond it the next ensure rebuilds and resets.
    shift_x(sys, 5, 0.02);
    sys.ensure_neighbor_list(0.5);
    assert_eq!(sys.verlet.rebuilds, 2);
    assert_eq!(sys.verlet.displacement_max, 0.0);
    // A rescale scales the counters and keeps list and grid.
    shift_x(sys, 5, 0.4);
    sys.note_volume_accepted(0.5);
    assert!(sys.verlet.valid && sys.verlet.grid_valid);
    assert!((sys.verlet.displacement_max - 0.2).abs() < 1e-12);
    assert_eq!(sys.verlet.volume_scale_since_rebuild, 0.5);
}

#[test]
fn references_follow_insertions_removals_relocations_and_rescales() {
    let mut ens = ensemble(&[argon()], &[&[8]], 40.0, 87.3, 42);
    let component = ens.components[0].clone();
    let sys = &mut ens.systems[0];
    sys.ensure_neighbor_list(0.5);
    // After a rescale, an inserted particle's reference is its position
    // at the current scale: unmoved, its net displacement is 0.
    sys.note_volume_accepted(0.9);
    sys.add_particle(component.make_particle([10.0, 11.0, 12.0], 0));
    let n = sys.npart();
    assert_eq!(sys.verlet.rebuild_positions.len(), n);
    sys.note_accepted_move(n - 1);
    assert!(sys.verlet.displacement_max < 1e-12);
    // A removal moves the last particle into the slot, with its
    // reference.
    sys.remove_particle(2);
    assert_eq!(sys.verlet.rebuild_positions.len(), n - 1);
    sys.note_accepted_move(2);
    assert!(sys.verlet.displacement_max < 1e-12);
    // A relocation makes the new position the reference.
    sys.particles.get_mut(0).set_position([30.0, 5.0, 7.0]);
    sys.note_relocated(0);
    sys.note_accepted_move(0);
    assert!(sys.verlet.displacement_max < 1e-12);
}

#[test]
fn an_insertion_removal_cycle_stays_exact_on_the_grid() {
    // Alternating insertions and removals (Gibbs swaps) keep the list
    // dirty; the live grid serves every probe until the drift budget
    // triggers a rebuild. The 60 A box has 8 cells per axis against a
    // stencil of 5, so the grid is walked.
    let mut ens = ensemble(&[argon()], &[&[32]], 60.0, 87.3, 42);
    let component = ens.components[0].clone();
    let mut rng = Mt::new(5);
    let bl = ens.systems[0].box_.length();
    for step in 0..600 {
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &mut ens.systems[0];
        assert!(sys.verlet.grid_usable(), "step {step}");
        if step % 2 == 0 {
            let position = bl.map(|l| rng.random::<f64>() * l);
            sys.add_particle(component.make_particle(position, 0));
            assert_probe_exact(sys, position, None, &format!("insert {step}"));
        } else if sys.npart() > 1 {
            let i = (rng.random::<f64>() * sys.npart() as f64) as usize;
            assert_probe_exact(
                sys,
                sys.particles.get(i).position(),
                Some(i),
                &format!("remove {step}"),
            );
            sys.remove_particle(i);
        }
        assert_chains_hold_every_particle_once(&sys.verlet, sys.npart(), "churn");
        // A displacement, so the drift budget runs out now and then.
        let i = (rng.random::<f64>() * sys.npart() as f64) as usize;
        shift_x(sys, i, 0.1);
    }
    let rebuilds = ens.systems[0].verlet.rebuilds;
    assert!(
        (1..60).contains(&rebuilds),
        "{rebuilds} rebuilds in 600 steps"
    );
}

#[test]
fn empty_and_single_particle_systems_build_cleanly() {
    for n in [0, 1] {
        let mut ens = ensemble(&[lj()], &[&[n]], 40.0, 1.0, 1);
        ens.systems[0].ensure_neighbor_list(0.5);
        let sys = &ens.systems[0];
        assert!(sys.verlet.valid);
        assert_eq!(sys.epart([4.0; 3], None, 0, WalkMode::Auto), (0.0, 0.0));
        assert_eq!(sys.etot(1.0, WalkMode::Auto), (0.0, 0.0));
    }
}

#[test]
fn a_sweep_through_translation_stays_consistent_with_etot() {
    let mut ens = ensemble(&[argon()], &[&[128]], 40.0, 87.3, 42);
    ens.systems[0].reset_energy();
    for _ in 0..5000 {
        ens.translation();
    }
    assert!(ens.systems[0].verlet.valid);
    assert!(ens.systems[0].verlet.rebuilds >= 2);
    check_running_state(&ens, 1e-6, "displacement sweep");
}

/// What one trajectory leg exercised.
#[derive(Default)]
struct Coverage {
    servable: usize,
    dirty: usize,
    rebuilds: usize,
    folds: usize,
}

/// Check one system after a move against its state before
/// (`npart, box length, valid, scale, rebuilds`): the maintenance event
/// the move caused, and the list or grid against brute force.
fn check_after_move(
    sys: &System,
    before: (usize, [f64; 3], bool, f64, usize),
    cov: &mut Coverage,
    rng: &mut Mt,
    what: &str,
) {
    let v = &sys.verlet;
    let (npart, bl, valid, scale, rebuilds) = before;
    assert!(v.grid_valid, "{what}: the grid stays live in this geometry");
    let rescaled = (sys.box_.length()[0] - bl[0]).abs() > 1e-12;
    if sys.npart() != npart {
        assert!(!v.valid, "{what}: an accepted swap dirties the list");
    } else if v.rebuilds != rebuilds {
        // A rebuild during the move (a regrow dirties the list again
        // after it; the grid check below covers that).
        assert!(v.volume_scale_since_rebuild == 1.0, "{what}");
        assert!(v.displacement_max <= SQRT_3 * 0.5 + 1e-12, "{what}");
        cov.rebuilds += 1;
    }
    if rescaled {
        assert_eq!(v.valid, valid, "{what}: a rescale never invalidates");
        let step_scale = sys.box_.length()[0] / bl[0];
        assert!(
            (v.volume_scale_since_rebuild - scale * step_scale).abs() < 1e-12,
            "{what}"
        );
        cov.folds += 1;
    }
    if v.valid && v.is_fresh() {
        // Every pair a full-size trial probe can reach is in the list.
        let reach = v.radius - 2.0 * v.threshold;
        let bl = sys.box_.length();
        for i in 0..sys.npart() {
            let pi = sys.particles.get(i).position();
            let mut served: Vec<u32> = v
                .neighbors_of(i)
                .iter()
                .filter(|&&k| {
                    distance2(pi, sys.particles.get(k as usize).position(), bl) < reach * reach
                })
                .copied()
                .collect();
            served.sort_unstable();
            assert_eq!(
                served,
                brute_neighbors(sys, i, reach),
                "{what}, particle {i}"
            );
        }
        cov.servable += 1;
    } else if !v.valid {
        assert_chains_hold_every_particle_once(v, sys.npart(), what);
        for _ in 0..8 {
            let i = (rng.random::<f64>() * sys.npart() as f64) as usize % sys.npart();
            assert_probe_exact(sys, sys.particles.get(i).position(), Some(i), what);
        }
        cov.dirty += 1;
    }
}

/// `steps` moves of `step(ens, k)` on jittered argon boxes of 40 A,
/// every system checked after every move.
fn trajectory(
    counts: &[usize],
    seed: u32,
    steps: usize,
    step: impl Fn(&mut Ensemble, usize),
) -> (Coverage, Ensemble) {
    let lengths = vec![[40.0; 3]; counts.len()];
    let mut ens = Ensemble::new(&lengths, 87.3, seed, &[argon()]);
    let mut jit = Mt::new(seed.rotate_left(13) | 1);
    for (b, &n) in counts.iter().enumerate() {
        for position in lattice(n, 40.0) {
            let position =
                position.map(|c| (c + (jit.random::<f64>() - 0.5) * 2.0).rem_euclid(40.0));
            let particle = ens.components[0].make_particle(position, 0);
            ens.systems[b].add_particle(particle);
        }
        ens.systems[b].reset_energy();
        ens.systems[b].ensure_neighbor_list(0.5);
    }
    ens.systems[0].volume_change.max_step = 600.0;
    ens.systems[0].external_pressure = crate::units::pressure_pa_to_kelvin_per_a3(1.0e5);
    ens.gibbs_volume_change.max_step = 600.0;
    let mut cov = Coverage::default();
    let mut rng = Mt::new(seed.rotate_left(7) | 1);
    for k in 0..steps {
        let before: Vec<_> = ens
            .systems
            .iter()
            .map(|s| {
                let v = &s.verlet;
                (
                    s.npart(),
                    s.box_.length(),
                    v.valid,
                    v.volume_scale_since_rebuild,
                    v.rebuilds,
                )
            })
            .collect();
        step(&mut ens, k);
        for (sys, &b) in ens.systems.iter().zip(&before) {
            check_after_move(
                sys,
                b,
                &mut cov,
                &mut rng,
                &format!("seed {seed}, step {k}"),
            );
        }
    }
    (cov, ens)
}

#[test]
fn the_maintained_lists_match_a_fresh_rebuild_after_every_move() {
    for seed in [4u32, 17, 987_654_321] {
        // Translations and volume changes: the list stays valid.
        let (npt, ens) = trajectory(&[32], seed, 1200, |ens, k| {
            if k % 2 == 0 {
                ens.translation();
            } else {
                ens.volume_change(0);
            }
        });
        let sys = &ens.systems[0];
        assert!(
            sys.translation.accepted > 0 && sys.volume_change.accepted > 0,
            "seed {seed}"
        );
        assert!(
            npt.servable > 900 && npt.rebuilds >= 1 && npt.folds > 0,
            "seed {seed}"
        );
        assert_eq!(npt.dirty, 0, "seed {seed}");

        // Gibbs: translations, swaps and volume changes.
        let (gibbs, ens) = trajectory(&[24, 24], seed, 1500, |ens, k| match k % 5 {
            0..=2 => ens.translation(),
            3 => ens.gibbs_swap(),
            _ => ens.gibbs_volume_change(),
        });
        assert!(
            ens.gibbs_swap.accepted > 0 && ens.gibbs_volume_change.accepted > 0,
            "seed {seed}"
        );
        assert!(gibbs.servable > 0 && gibbs.dirty > 0, "seed {seed}");
        assert!(gibbs.rebuilds >= 1 && gibbs.folds > 0, "seed {seed}");
    }
}

#[test]
fn hybrid_moves_and_regrows_keep_the_lists_exact() {
    for seed in [3u32, 17] {
        // Translations and hybrid moves (every time step updates the
        // counters of all particles): the list stays valid and rebuilds.
        // The rejection of a hybrid move is
        // `a_restore_without_notice_keeps_the_largest_counter_a_bound`.
        let (hybrid, ens) = trajectory(&[32], seed, 3000, |ens, k| {
            if k == 0 {
                let sys = &mut ens.systems[0];
                sys.hybrid_mc = crate::moves::TrialMove::new(1.0, 2.0);
                sys.hybrid_mc_length = crate::moves::hybrid_mc::TrajectoryLength::UpTo(5);
            }
            if k % 2 == 0 {
                ens.translation();
            } else {
                ens.hybrid_mc(0);
            }
        });
        assert!(ens.systems[0].hybrid_mc.accepted > 0, "seed {seed}");
        assert!(
            hybrid.servable > 1000 && hybrid.rebuilds >= 1 && hybrid.dirty == 0,
            "seed {seed}"
        );
        // Translations and regrows (relocations): the list is dirty after
        // a regrow and the grid serves.
        let (regrow, ens) = trajectory(&[32], seed, 1500, |ens, k| {
            if k == 0 {
                ens.systems[0].regrow = crate::moves::TrialMove::new(1.0, 0.0);
            }
            if k % 2 == 0 {
                ens.translation();
            } else {
                ens.regrow();
            }
        });
        assert!(ens.systems[0].regrow.accepted > 0, "seed {seed}");
        assert!(regrow.dirty > 1000, "seed {seed}");
    }
}

#[test]
fn positions_put_back_and_measured_anew_keep_the_list() {
    // A rejected hybrid move: a particle moved past the threshold and
    // was put back. Measured anew, the net drift is 0 again: no rebuild,
    // and the probes stay exact.
    let mut ens = ensemble(&[argon()], &[&[256]], 40.0, 87.3, 42);
    jitter(&mut ens, &mut Mt::new(9), 2.0);
    let sys = &mut ens.systems[0];
    sys.ensure_neighbor_list(0.5);
    assert!(sys.verlet.valid);
    let threshold = sys.verlet.threshold;
    let before = sys.particles.save_positions_images();
    shift_x(sys, 4, 2.0 * threshold);
    assert!(!sys.verlet.is_fresh());
    sys.particles.restore_positions_images(&before);
    sys.note_net_drift();
    assert_eq!(sys.verlet.displacement_max, 0.0);
    sys.ensure_neighbor_list(0.5);
    assert_eq!(sys.verlet.rebuilds, 1);
    let position = sys.particles.get(4).position();
    assert_probe_exact(sys, position, Some(4), "restored");
}

#[test]
fn a_restore_without_notice_keeps_the_largest_drift() {
    // A particle moved (the lists noted it) and put back without the
    // lists hearing of it: the largest drift keeps the way out, also
    // after a volume move.
    let mut ens = ensemble(&[argon()], &[&[8]], 40.0, 87.3, 42);
    let sys = &mut ens.systems[0];
    sys.ensure_neighbor_list(0.5);
    shift_x(sys, 4, 1.0);
    let before = sys.particles.get(4).position();
    shift_x(sys, 4, -1.0);
    sys.particles.get_mut(4).set_position(before);
    assert!((sys.verlet.displacement_max - 1.0).abs() < 1e-12);
    sys.note_volume_accepted(0.8);
    assert!((sys.verlet.displacement_max - 0.8).abs() < 1e-12);
}

#[test]
fn the_net_drift_takes_the_largest_displacement_past_a_stale_one() {
    // A rejected hybrid move puts the positions back and measures the
    // drift anew without a rebuild; the volume moves and the pair walks
    // after it trust the largest drift. Particle 3 just past the
    // threshold (stale alone, but the list would still cover the
    // cut-off), then particle 500 put 7.5 A from a particle it was more
    // than 20 A from: the largest drift is that of particle 500, the list
    // no longer covers the cut-off and the pair energy holds the new
    // pair.
    let mut ens = ensemble(&[argon()], &[&[1024]], 60.0, 87.3, 42);
    jitter(&mut ens, &mut Mt::new(17), 2.0);
    let sys = &mut ens.systems[0];
    sys.ensure_neighbor_list(0.5);
    assert!(sys.verlet.valid);
    let threshold = sys.verlet.threshold;
    let mut p = sys.particles.get_mut(3);
    let mut x = p.position();
    x[0] += 1.05 * threshold;
    p.move_to(x);
    let (bl, old) = (sys.box_.length(), sys.particles.get(500).position());
    let far = (0..sys.npart())
        .find(|&j| distance2(old, sys.particles.get(j).position(), bl) > 400.0)
        .unwrap();
    let mut new = sys.particles.get(far).position();
    new[0] = (new[0] + 7.5).rem_euclid(bl[0]);
    sys.particles.get_mut(500).move_to(new);
    sys.note_net_drift();
    let moved = distance2(old, new, bl).sqrt();
    assert!(
        (sys.verlet.displacement_max - moved).abs() < 1e-6,
        "{moved}"
    );
    assert_ne!(sys.pair_level(ListKind::Pair, 1.0), WalkLevel::List);
    let (auto, full) = (
        sys.etot(1.0, WalkMode::Auto),
        sys.etot(1.0, WalkMode::FullScan),
    );
    assert!(
        (auto.1 - full.1).abs() < 1e-9 * full.1.abs(),
        "{auto:?} vs {full:?}"
    );
}

#[test]
fn a_box_whose_short_edge_leaves_no_skin_keeps_no_list() {
    // Argon (cut-off 8.5 A) in an 18 x 18 x 120 A slab with trial steps
    // of 0.5 A: the cut-off plus one full step (9.37 A) passes half the
    // short edge (9 A), so no threshold fits and a list would rebuild
    // after every accepted move. The sphere covers 9% of the box, below
    // MAX_LIST_FRACTION: the half-edge cap alone turns the list off,
    // the probes take the full scan and stay exact. A 4 x 4 x 12 lattice
    // (no overlap whose energy the running sum would carry).
    let mut ens = Ensemble::new(&[[18.0, 18.0, 120.0]], 87.3, 42, &[argon()]);
    for k in 0..4 * 4 * 12 {
        let x = [
            4.5 * f64::from(k % 4),
            4.5 * f64::from(k / 4 % 4),
            10.0 * f64::from(k / 16),
        ];
        let particle = ens.components[0].make_particle(x.map(|c| c + 1.0), 0);
        ens.systems[0].add_particle(particle);
    }
    ens.systems[0].reset_energy();
    ens.systems[0].translation = crate::moves::TrialMove::new(1.0, 0.5);
    for _ in 0..2000 {
        ens.translation();
    }
    let sys = &ens.systems[0];
    assert!(sys.translation.accepted > 100);
    assert_eq!(sys.verlet.rebuilds, 0);
    assert!(!sys.verlet.valid && !sys.verlet.grid_valid);
    check_running_state(&ens, 1e-9, "slab");
}
