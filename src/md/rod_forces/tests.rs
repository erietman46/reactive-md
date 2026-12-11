//! The force pass against its definitions: a brute-force double loop
//! over the pairs, finite differences of the energy for the forces and
//! for the virials. Then the dynamics it drives: the energy and the
//! momentum of NVE RATTLE runs, and the temperatures of an NVT run.

use super::super::molecule_testing::{patchy_fluid, random, rod, rod_fluid};
use super::*;
use crate::system::displacement;

/// The energy, bead forces and virials of every pair by their
/// definitions, from the Cartesian centres (their own minimum image),
/// the orientations and the kernel of `forces`: `W_mol = sum R ⊗ (-f)`,
/// `W_LJ = -sum R ⊗ f_core`, `W_patch = sum [R ⊗ (-f_patch) +
/// e_i ⊗ t_i + e_j ⊗ t_j]` and `W_site` their sum; the forces on the
/// beads `f/2 +- t/2l`.
fn brute_force(store: &MoleculeStore, forces: &RodForces) -> (f64, SiteForces, Virials) {
    let kernel = forces.kernel();
    let n = store.len();
    let mut beads = SiteForces::default();
    beads.reset(n);
    let (mut energy, mut virials) = (0.0, Virials::default());
    for i in 0..n {
        for j in i + 1..n {
            let r = displacement(
                store.core_position(j),
                store.core_position(i),
                store.length(),
            );
            if norm2(r) >= kernel.cutoff() * kernel.cutoff() {
                continue;
            }
            let (e_i, e_j) = (store.orientation(i), store.orientation(j));
            let g = kernel.generalized_forces(r, e_i, e_j);
            energy += g.upot;
            for (m, sign, t) in [(i, 1.0, g.t_i), (j, -1.0, g.t_j.map(|x| -x))] {
                let inv = 1.0 / store.model(m).rod_length;
                let half = g.f.map(|x| 0.5 * x);
                beads.a[m] = add_scaled(beads.a[m], sign, add_scaled(half, inv, t));
                beads.b[m] = add_scaled(beads.b[m], sign, add_scaled(half, -inv, t));
            }
            let u_r_over_r = kernel.pair(r, e_i, e_j).u_r_over_r;
            let f_core = r.map(|x| u_r_over_r * x);
            let f_patch = add_scaled(g.f, -1.0, f_core);
            add_outer(&mut virials.molecular, r, g.f.map(|f| -f));
            add_outer(&mut virials.lennard_jones, r, f_core.map(|f| -f));
            let mut patch = Tensor::default();
            add_outer(&mut patch, r, f_patch.map(|f| -f));
            add_outer(&mut patch, e_i, g.t_i);
            add_outer(&mut patch, e_j, g.t_j);
            for (row, p) in virials.patch.iter_mut().zip(patch) {
                *row = add_scaled(*row, 1.0, p);
            }
        }
    }
    virials.site =
        std::array::from_fn(|a| add_scaled(virials.lennard_jones[a], 1.0, virials.patch[a]));
    (energy, beads, virials)
}

/// The largest absolute difference of two lists of vectors.
fn largest_difference(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    a.iter()
        .zip(b)
        .flat_map(|(x, y)| (0..3).map(move |k| (x[k] - y[k]).abs()))
        .fold(0.0, f64::max)
}

/// The largest absolute entry of a list of vectors.
fn largest(a: &[[f64; 3]]) -> f64 {
    a.iter().flatten().fold(0.0, |m: f64, x| m.max(x.abs()))
}

/// The largest absolute difference of two tensors, and the largest
/// absolute entry of the first.
fn tensor_difference(a: &Tensor, b: &Tensor) -> (f64, f64) {
    (largest_difference(a, b), largest(a))
}

/// Assert that the force pass of `store` (forces filled by `forces`)
/// is the brute force of its pairs.
#[track_caller]
fn assert_brute_force(store: &MoleculeStore, forces: &RodForces, energy: f64) {
    let (brute_energy, brute, brute_virials) = brute_force(store, forces);
    assert!(
        (energy - brute_energy).abs() < 1e-9 * brute_energy.abs(),
        "energy {energy} vs {brute_energy}"
    );
    let scale = largest(&brute.a).max(largest(&brute.b));
    for (pass, brute) in [(&store.forces().a, &brute.a), (&store.forces().b, &brute.b)] {
        let diff = largest_difference(pass, brute);
        assert!(diff < 1e-9 * scale, "forces off by {diff} of {scale}");
    }
    let virials = forces.virials(store);
    for (pass, brute) in [
        (&virials.molecular, &brute_virials.molecular),
        (&virials.site, &brute_virials.site),
        (&virials.lennard_jones, &brute_virials.lennard_jones),
        (&virials.patch, &brute_virials.patch),
    ] {
        let (diff, scale) = tensor_difference(brute, pass);
        assert!(diff <= 1e-9 * scale, "virial off by {diff} of {scale}");
    }
    // The pass over all pairs is the reference of the running values.
    let (full_energy, full_virials) = forces.full_scan(store);
    assert!((full_energy - brute_energy).abs() < 1e-9 * brute_energy.abs());
    let (diff, scale) = tensor_difference(&brute_virials.molecular, &full_virials.molecular);
    assert!(diff < 1e-9 * scale, "{diff} of {scale}");
    // The site virial is the LJ (core) plus the patch virial.
    let sum: Tensor =
        std::array::from_fn(|a| add_scaled(virials.lennard_jones[a], 1.0, virials.patch[a]));
    let (diff, scale) = tensor_difference(&virials.site, &sum);
    assert!(
        diff < 1e-9 * scale,
        "W_site - W_LJ - W_patch: {diff} of {scale}"
    );
}

#[test]
fn the_list_pass_is_the_brute_force_of_its_pairs_along_a_trajectory() {
    // 256 rods at rho* = 0.4, 300 K, the example's state: the list built
    // at the start, kept while the cores drift, rebuilt once they may
    // have left the skin.
    let (mut store, mut forces) = rod_fluid(256, 0.4, 300.0, 3);
    assert!(forces.list.valid, "a box of 32 A takes the list");
    let energy = store.compute_site_forces(&mut forces.force_field());
    assert_brute_force(&store, &forces, energy);
    let mut energy = energy;
    for _ in 0..200 {
        energy = store
            .rattle_step(2.0, &mut forces.force_field())
            .potential_energy;
    }
    assert!(forces.rebuilds() >= 2, "{} rebuilds", forces.rebuilds());
    assert_brute_force(&store, &forces, energy);
}

#[test]
fn pairs_across_the_box_faces_take_the_minimum_image_of_their_cores() {
    // Molecules in the corners and on the faces of a 20 A box, a bead
    // outside it: every pair meets across one, two or three faces, some
    // with the patch sites inside the bond reach.
    let mut store = MoleculeStore::new([20.0; 3], vec![rod()]);
    let a = rod().rod_length;
    for (core, n) in [
        ([0.3, 0.2, 0.1], [-1.0, 0.0, 0.0]),
        ([19.6, 19.9, 19.8], [1.0, 0.0, 0.0]),
        ([19.7, 0.4, 10.0], [0.0, -0.6, 0.8]),
        ([0.5, 19.5, 10.4], [0.0, 0.6, -0.8]),
        ([10.0, 19.8, 0.2], [0.0, 0.0, -1.0]),
        ([10.3, 0.3, 19.6], [0.0, 0.0, 1.0]),
        ([10.0, 10.0, 19.9], [0.0, 0.0, 1.0]),
        ([12.0, 9.0, 0.4], [0.6, 0.0, -0.8]),
    ] {
        store.push(core, n.map(|x| a * x), 0);
    }
    for skin in [2.0, 0.5] {
        let mut forces = RodForces::new(PatchyLj::toy(4.0, 3.0).unwrap(), skin);
        let energy = store.compute_site_forces(&mut forces.force_field());
        assert!(energy.abs() > 1.0, "the pairs interact: {energy}");
        assert_brute_force(&store, &forces, energy);
    }
}

/// The potential energy of the centres `cores` with the rod vectors
/// `bonds` (taken as given, not normalised) in a box of edges `length`,
/// from a pass over all pairs.
fn energy_of(length: [f64; 3], cores: &[[f64; 3]], bonds: &[[f64; 3]]) -> f64 {
    energy_under(&PatchyLj::toy(4.0, 3.0).unwrap(), length, cores, bonds)
}

/// [`energy_of`] under the pair potential `kernel`.
fn energy_under(
    kernel: &PatchyLj,
    length: [f64; 3],
    cores: &[[f64; 3]],
    bonds: &[[f64; 3]],
) -> f64 {
    let mut store = MoleculeStore::new(length, vec![rod()]);
    for (&core, &bond) in cores.iter().zip(bonds) {
        store.push(core, bond, 0);
    }
    RodForces::new(*kernel, 2.0).full_scan(&store).0
}

#[test]
fn the_bead_forces_are_minus_the_gradient_of_the_energy() {
    // Central differences of the total energy in every Cartesian
    // direction of both beads of a few molecules (a bead moves alone:
    // the centre by half of it, the rod vector by all of it), 128 rods at
    // rho* = 0.4 after a few steps.
    let (mut store, mut forces) = rod_fluid(128, 0.4, 300.0, 5);
    for _ in 0..20 {
        store.rattle_step(1.0, &mut forces.force_field());
    }
    let length = store.length();
    let cores: Vec<[f64; 3]> = (0..store.len()).map(|i| store.core_unwrapped(i)).collect();
    let bonds = store.bonds().to_vec();
    let h = 1e-5;
    let mut checked = 0.0;
    for i in [0, 17, 63, 127] {
        for (sign, analytic) in [(1.0, store.forces().a[i]), (-1.0, store.forces().b[i])] {
            for k in 0..3 {
                let energy = |x: f64| {
                    let (mut cores, mut bonds) = (cores.clone(), bonds.clone());
                    cores[i][k] += 0.5 * x;
                    bonds[i][k] += sign * x;
                    energy_of(length, &cores, &bonds)
                };
                let numeric = -(energy(h) - energy(-h)) / (2.0 * h);
                let scale = analytic[k].abs().max(1.0);
                assert!(
                    (numeric - analytic[k]).abs() < 1e-5 * scale,
                    "molecule {i} bead {} axis {k}: {numeric} vs {}",
                    if sign > 0.0 { "A" } else { "B" },
                    analytic[k]
                );
                checked += analytic[k].abs();
            }
        }
    }
    assert!(checked > 100.0, "the forces are not trivial: {checked}");
}

#[test]
fn the_virials_are_minus_the_strain_derivatives_of_the_energy() {
    // Stretch the box and the centres (= COMs) along one axis by `1 + e`:
    // the rod vectors fixed, `-dU/de` is the diagonal of the molecular
    // virial; the rod vectors stretched too (every bead moves
    // affinely), of the site virial `W_LJ + W_patch`.
    let (mut store, mut forces) = rod_fluid(128, 0.4, 300.0, 9);
    for _ in 0..20 {
        store.rattle_step(1.0, &mut forces.force_field());
    }
    store.compute_site_forces(&mut forces.force_field());
    let virials = forces.virials(&store);
    let bonds = store.bonds().to_vec();
    let e = 1e-6;
    for (beads, what) in [(false, "molecular"), (true, "site")] {
        for axis in 0..3 {
            let energy = |strain: f64| {
                let mut length = store.length();
                length[axis] *= 1.0 + strain;
                let cores: Vec<[f64; 3]> = (0..store.len())
                    .map(|i| {
                        let mut point = store.core_unwrapped(i);
                        point[axis] *= 1.0 + strain;
                        point
                    })
                    .collect();
                let mut bonds = bonds.clone();
                if beads {
                    for b in &mut bonds {
                        b[axis] *= 1.0 + strain;
                    }
                }
                energy_of(length, &cores, &bonds)
            };
            let numeric = -(energy(e) - energy(-e)) / (2.0 * e);
            let analytic = if beads {
                virials.site[axis][axis]
            } else {
                virials.molecular[axis][axis]
            };
            assert!(
                (numeric - analytic).abs() < 1e-5 * analytic.abs().max(100.0),
                "{what} virial, axis {axis}: {numeric} vs {analytic}"
            );
        }
    }
}

#[test]
fn a_box_too_small_for_the_list_takes_every_pair() {
    // 20 A is below the 2 (r_c + skin) of a 2 A skin: the pass falls
    // back to all pairs and still matches the brute force.
    let (mut store, mut forces) = rod_fluid(60, 0.4, 300.0, 11);
    assert!(store.length()[0] < 2.0 * (PatchyLj::toy(4.0, 3.0).unwrap().cutoff() + 2.0));
    let energy = store.compute_site_forces(&mut forces.force_field());
    assert!(!forces.list.valid);
    assert_brute_force(&store, &forces, energy);
}

/// The mean and the standard deviation of `x`.
fn mean_and_spread(x: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let mean = x.iter().sum::<f64>() / n;
    let variance = x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n;
    (mean, variance.sqrt())
}

/// The slope of the least-squares line through `y` at unit spacing.
fn slope(y: &[f64]) -> f64 {
    let n = y.len() as f64;
    let (x_mean, y_mean) = ((n - 1.0) / 2.0, y.iter().sum::<f64>() / n);
    let (mut sxy, mut sxx) = (0.0, 0.0);
    for (i, v) in y.iter().enumerate() {
        let dx = i as f64 - x_mean;
        sxy += dx * (v - y_mean);
        sxx += dx * dx;
    }
    sxy / sxx
}

/// The example's state: 256 rods at rho* = 0.4 brought to 300 K by 0.5
/// ps of SVR dynamics (0.5 fs steps, time constant 50 fs), with the
/// forces of its positions.
fn equilibrated_rods() -> (MoleculeStore, RodForces) {
    let (mut store, mut forces) = rod_fluid(256, 0.4, 300.0, 21);
    let mut rng = random(22);
    for _ in 0..1000 {
        store.rattle_step(0.5, &mut forces.force_field());
        store.svr_step(300.0, 50.0, 0.5, &mut rng);
    }
    (store, forces)
}

#[test]
fn nve_runs_of_the_example_conserve_energy_and_momentum() {
    // 2 ps of NVE from the same state at three time steps: the energy
    // per molecule scatters by O(dt^2) without a drift beyond that
    // scatter, and the momentum stays zero.
    let (start, start_forces) = equilibrated_rods();
    let n = start.len() as f64;
    let mut spreads = Vec::new();
    for dt in [0.25, 0.5, 1.0] {
        let (mut store, mut forces) = (start.clone(), start_forces.clone());
        let steps = (2000.0 / dt) as usize;
        let mut energies = Vec::with_capacity(steps);
        let mut momentum: f64 = 0.0;
        for _ in 0..steps {
            let step = store.rattle_step(dt, &mut forces.force_field());
            energies.push((step.potential_energy + store.kinetic_energy()) / n);
            let p = store.total_momentum();
            momentum = momentum.max(p.iter().map(|x| x.abs()).fold(0.0, f64::max));
        }
        let (_, spread) = mean_and_spread(&energies);
        // Per molecule over the whole 2 ps.
        let drift = slope(&energies) * steps as f64;
        eprintln!(
            "dt {dt} fs, 2 ps: energy std {spread:.3e} K/molecule, drift {drift:.3e} K/molecule, largest |P| {momentum:.1e} amu A/fs"
        );
        assert!(spread < 2e-3 * (dt / 0.25).powi(2), "dt {dt}: std {spread}");
        assert!(drift.abs() < 3.0 * spread + 1e-3, "dt {dt}: drift {drift}");
        assert!(momentum < 1e-9, "dt {dt}: momentum {momentum}");
        spreads.push(spread);
    }
    // Second order: each doubling of the step quadruples the scatter.
    for pair in spreads.windows(2) {
        let ratio = pair[1] / pair[0];
        assert!((2.8..5.5).contains(&ratio), "{spreads:?}");
    }
}

#[test]
fn nvt_dynamics_brings_the_temperature_to_the_target() {
    // The example's state heated to 450 K by the SVR thermostat (0.5 fs
    // steps, time constant 50 fs): over the second picosecond the
    // temperature of all 5N - 3 degrees of freedom averages to the
    // target. The translations and the rotations share it only over
    // tens of picoseconds (the rods are nearly spheres:
    // only the patch term turns them), see the ignored test below.
    let (mut store, mut forces) = equilibrated_rods();
    let mut rng = random(23);
    let target = 450.0;
    let (mut total, mut translational, mut rotational) = (Vec::new(), Vec::new(), Vec::new());
    for step in 0..4000 {
        store.rattle_step(0.5, &mut forces.force_field());
        store.svr_step(target, 50.0, 0.5, &mut rng);
        if step >= 2000 {
            total.push(store.temperature());
            translational.push(store.translational_temperature());
            rotational.push(store.rotational_temperature());
        }
    }
    let (mean, _) = mean_and_spread(&total);
    assert!((mean / target - 1.0).abs() < 0.01, "T: {mean}");
    for (what, samples) in [("T_trans", &translational), ("T_rot", &rotational)] {
        let (mean, _) = mean_and_spread(samples);
        eprintln!("NVT at {target} K: mean {what} {mean:.1} K");
        assert!((mean / target - 1.0).abs() < 0.3, "{what}: {mean}");
    }
}

#[test]
#[ignore = "slow (a minute in release): cargo test --release -- --ignored --nocapture translations_and_rotations_share"]
fn translations_and_rotations_share_the_temperature_after_tens_of_picoseconds() {
    // The example's state at 450 K: 50 ps of NVT to let the rotations
    // catch up (they start some 100 K below the translations), then
    // 100 ps over which both average to the target.
    let (mut store, mut forces) = equilibrated_rods();
    let mut rng = random(23);
    let target = 450.0;
    let (mut translational, mut rotational) = (Vec::new(), Vec::new());
    for step in 0..300_000 {
        store.rattle_step(0.5, &mut forces.force_field());
        store.svr_step(target, 500.0, 0.5, &mut rng);
        if step >= 100_000 && step % 10 == 0 {
            translational.push(store.translational_temperature());
            rotational.push(store.rotational_temperature());
        }
    }
    for (what, samples) in [("T_trans", &translational), ("T_rot", &rotational)] {
        let (mean, _) = mean_and_spread(samples);
        eprintln!("NVT at {target} K, 50-150 ps: mean {what} {mean:.1} K");
        assert!((mean / target - 1.0).abs() < 0.04, "{what}: {mean}");
    }
}

/// 128 rods at rho* = 0.4 under the PatchyLJ toy D = 4, B = 3 after a
/// few steps at its temperature (kT = epsilon): the first state from
/// the seeds `seed, seed + 1, ...` with a bonded pair.
fn patchy_state(seed: u32) -> (MoleculeStore, RodForces) {
    for seed in seed..seed + 50 {
        let (mut store, mut forces) = patchy_fluid(4.0, 3.0, 128, 0.4, 262.17, seed);
        for _ in 0..40 {
            store.rattle_step(0.5, &mut forces.force_field());
        }
        store.compute_site_forces(&mut forces.force_field());
        if patchy_bonds(&store, &forces) > 0 {
            return (store, forces);
        }
    }
    panic!("no bonded pair from 50 seeds");
}

/// The pairs of `store` with a positive bond weight under `forces`.
fn patchy_bonds(store: &MoleculeStore, forces: &RodForces) -> usize {
    let mut bonds = 0;
    for i in 0..store.len() {
        for j in i + 1..store.len() {
            if forces.pair_bond_weight(store, i, j) > 0.0 {
                bonds += 1;
            }
        }
    }
    bonds
}

#[test]
fn patchy_lj_bead_forces_are_minus_the_gradient_of_the_energy() {
    let (store, forces) = patchy_state(5);
    let kernel = *forces.kernel();
    let length = store.length();
    let cores: Vec<[f64; 3]> = (0..store.len()).map(|i| store.core_unwrapped(i)).collect();
    let bonds = store.bonds().to_vec();
    // Every molecule with a bond partner, and a few others.
    let mut checked_molecules: Vec<usize> = vec![0, 63, 127];
    for i in 0..store.len() {
        for j in 0..store.len() {
            if i != j && forces.pair_bond_weight(&store, i, j) > 0.0 {
                checked_molecules.push(i);
            }
        }
    }
    checked_molecules.dedup();
    checked_molecules.truncate(12);
    let h = 1e-6;
    let mut torque_like = 0.0;
    for &i in &checked_molecules {
        for (sign, analytic) in [(1.0, store.forces().a[i]), (-1.0, store.forces().b[i])] {
            for k in 0..3 {
                let energy = |x: f64| {
                    let (mut cores, mut bonds) = (cores.clone(), bonds.clone());
                    cores[i][k] += 0.5 * x;
                    bonds[i][k] += sign * x;
                    energy_under(&kernel, length, &cores, &bonds)
                };
                let numeric = -(energy(h) - energy(-h)) / (2.0 * h);
                let scale = analytic[k].abs().max(10.0);
                assert!(
                    (numeric - analytic[k]).abs() < 1e-5 * scale,
                    "molecule {i} bead {} axis {k}: {numeric} vs {}",
                    if sign > 0.0 { "A" } else { "B" },
                    analytic[k]
                );
            }
        }
        torque_like += norm2(add_scaled(store.forces().a[i], -1.0, store.forces().b[i]));
    }
    assert!(patchy_bonds(&store, &forces) > 0, "some rods are bonded");
    assert!(torque_like > 0.0);
}

#[test]
fn patchy_lj_virials_are_minus_the_strain_derivatives_of_the_energy() {
    let (store, forces) = patchy_state(9);
    assert!(patchy_bonds(&store, &forces) > 0, "some rods are bonded");
    let kernel = *forces.kernel();
    let virials = forces.virials(&store);
    let bonds = store.bonds().to_vec();
    let e = 1e-6;
    for (beads, what) in [(false, "molecular"), (true, "site")] {
        for axis in 0..3 {
            let energy = |strain: f64| {
                let mut length = store.length();
                length[axis] *= 1.0 + strain;
                let cores: Vec<[f64; 3]> = (0..store.len())
                    .map(|i| {
                        let mut point = store.core_unwrapped(i);
                        point[axis] *= 1.0 + strain;
                        point
                    })
                    .collect();
                let mut bonds = bonds.clone();
                if beads {
                    for b in &mut bonds {
                        b[axis] *= 1.0 + strain;
                    }
                }
                energy_under(&kernel, length, &cores, &bonds)
            };
            let numeric = -(energy(e) - energy(-e)) / (2.0 * e);
            let analytic = if beads {
                virials.site[axis][axis]
            } else {
                virials.molecular[axis][axis]
            };
            assert!(
                (numeric - analytic).abs() < 1e-5 * analytic.abs().max(100.0),
                "{what} virial, axis {axis}: {numeric} vs {analytic}"
            );
        }
    }
    // The site virial is the core plus the patch virial, and symmetric.
    let sum: Tensor =
        std::array::from_fn(|a| add_scaled(virials.lennard_jones[a], 1.0, virials.patch[a]));
    let (diff, scale) = tensor_difference(&virials.site, &sum);
    assert!(diff < 1e-9 * scale, "{diff} of {scale}");
}

#[test]
fn patchy_lj_list_pass_is_the_pass_over_all_pairs() {
    let (mut store, mut forces) = patchy_fluid(4.0, 3.0, 256, 0.4, 262.17, 3);
    assert!(forces.list.valid, "a box of 32 A takes the list");
    let mut energy = 0.0;
    for _ in 0..200 {
        energy = store
            .rattle_step(1.0, &mut forces.force_field())
            .potential_energy;
    }
    assert!(forces.rebuilds() >= 2, "{} rebuilds", forces.rebuilds());
    let (full_energy, full) = forces.full_scan(&store);
    assert!((energy - full_energy).abs() < 1e-9 * full_energy.abs());
    let pairs: f64 = (0..store.len())
        .flat_map(|i| (i + 1..store.len()).map(move |j| (i, j)))
        .map(|(i, j)| forces.pair_energy(&store, i, j))
        .sum();
    assert!((pairs - full_energy).abs() < 1e-9 * full_energy.abs());
    let virials = forces.virials(&store);
    for (pass, all) in [
        (&virials.molecular, &full.molecular),
        (&virials.site, &full.site),
        (&virials.lennard_jones, &full.lennard_jones),
        (&virials.patch, &full.patch),
    ] {
        let (diff, scale) = tensor_difference(all, pass);
        assert!(diff <= 1e-9 * scale, "virial off by {diff} of {scale}");
    }
}

#[test]
fn patchy_lj_nve_runs_conserve_energy_and_momentum() {
    // 1 ps of NVE of the bonding toy at two time steps: second-order
    // scatter, no drift, zero momentum.
    let (start, start_forces) = patchy_state(21);
    let n = start.len() as f64;
    let mut spreads = Vec::new();
    for dt in [0.25, 0.5] {
        let (mut store, mut forces) = (start.clone(), start_forces.clone());
        let steps = (1000.0 / dt) as usize;
        let mut energies = Vec::with_capacity(steps);
        let mut momentum: f64 = 0.0;
        for _ in 0..steps {
            let step = store.rattle_step(dt, &mut forces.force_field());
            energies.push((step.potential_energy + store.kinetic_energy()) / n);
            let p = store.total_momentum();
            momentum = momentum.max(p.iter().map(|x| x.abs()).fold(0.0, f64::max));
        }
        let (_, spread) = mean_and_spread(&energies);
        let drift = slope(&energies) * steps as f64;
        eprintln!("PatchyLJ dt {dt} fs: energy std {spread:.3e} K, drift {drift:.3e} K");
        assert!(spread < 5e-2 * (dt / 0.25).powi(2), "dt {dt}: std {spread}");
        assert!(drift.abs() < 3.0 * spread + 1e-3, "dt {dt}: drift {drift}");
        assert!(momentum < 1e-9, "dt {dt}: momentum {momentum}");
        spreads.push(spread);
    }
    let ratio = spreads[1] / spreads[0];
    assert!((2.8..5.5).contains(&ratio), "{spreads:?}");
}
