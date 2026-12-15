//! The force pass against its definitions: a brute-force double loop
//! over the pairs, finite differences of the energy for the forces, the
//! torques and the virials. Then the dynamics it drives: the energy and
//! the momentum of NVE runs, and the temperatures of an NVT run.

use super::super::integrator::rotate;
use super::super::molecule_testing::{model_fluid, patchy_fluid, random};
use super::*;
use crate::system::displacement;

/// The energy, the forces and the virials of every pair by their
/// definitions, from the Cartesian centres (their own minimum image),
/// the orientations and the kernel of `forces`: `W_mol = sum R ⊗ (-f)`,
/// `W_LJ = -sum R ⊗ f_core`, `W_patch = sum R ⊗ (-f_patch)`; the centre
/// forces `f` (`-f` on `j`) and the orientation forces `t_i`, `t_j`.
fn brute_force(store: &MoleculeStore, forces: &PatchyForces) -> (f64, MonomerForces, Virials) {
    let kernel = forces.kernel();
    let n = store.len();
    let mut monomers = MonomerForces::default();
    monomers.reset(n);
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
            let (n_i, n_j) = (store.orientation(i), store.orientation(j));
            let g = kernel.generalized_forces(r, n_i, n_j);
            energy += g.upot;
            monomers.centre[i] = add_scaled(monomers.centre[i], 1.0, g.f);
            monomers.centre[j] = add_scaled(monomers.centre[j], -1.0, g.f);
            monomers.orientation[i] = add_scaled(monomers.orientation[i], 1.0, g.t_i);
            monomers.orientation[j] = add_scaled(monomers.orientation[j], 1.0, g.t_j);
            let u_r_over_r = kernel.pair(r, n_i, n_j).u_r_over_r;
            let f_core = r.map(|x| u_r_over_r * x);
            let f_patch = add_scaled(g.f, -1.0, f_core);
            add_outer(&mut virials.molecular, r, g.f.map(|f| -f));
            add_outer(&mut virials.lennard_jones, r, f_core.map(|f| -f));
            add_outer(&mut virials.patch, r, f_patch.map(|f| -f));
        }
    }
    (energy, monomers, virials)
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
fn assert_brute_force(store: &MoleculeStore, forces: &PatchyForces, energy: f64) {
    let (brute_energy, brute, brute_virials) = brute_force(store, forces);
    assert!(
        (energy - brute_energy).abs() < 1e-9 * brute_energy.abs(),
        "energy {energy} vs {brute_energy}"
    );
    for (pass, brute, what) in [
        (&store.forces().centre, &brute.centre, "centre"),
        (
            &store.forces().orientation,
            &brute.orientation,
            "orientation",
        ),
    ] {
        let diff = largest_difference(pass, brute);
        assert!(
            diff <= 1e-9 * largest(brute),
            "{what} forces off by {diff} of {}",
            largest(brute)
        );
    }
    let virials = forces.virials(store);
    for (pass, brute) in [
        (&virials.molecular, &brute_virials.molecular),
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
    // The molecular virial is the LJ (core) plus the patch virial.
    let sum: Tensor =
        std::array::from_fn(|a| add_scaled(virials.lennard_jones[a], 1.0, virials.patch[a]));
    let (diff, scale) = tensor_difference(&virials.molecular, &sum);
    assert!(
        diff < 1e-9 * scale,
        "W_mol - W_LJ - W_patch: {diff} of {scale}"
    );
}

#[test]
fn the_list_pass_is_the_brute_force_of_its_pairs_along_a_trajectory() {
    // 256 monomers at rho* = 0.4, 300 K: the list built at the start,
    // kept while the centres drift, rebuilt once they may have left the
    // skin.
    let (mut store, mut forces) = model_fluid(256, 0.4, 300.0, 3);
    assert!(forces.list.valid, "a box of 32 A takes the list");
    let energy = store.compute_forces(&mut forces.force_field());
    assert_brute_force(&store, &forces, energy);
    let mut energy = energy;
    for _ in 0..200 {
        energy = store
            .md_step(2.0, &mut forces.force_field())
            .potential_energy;
    }
    assert!(forces.rebuilds() >= 2, "{} rebuilds", forces.rebuilds());
    assert_brute_force(&store, &forces, energy);
}

#[test]
fn pairs_across_the_box_faces_take_the_minimum_image_of_their_centres() {
    // Monomers in the corners and on the faces of a 20 A box: every pair
    // meets across one, two or three faces, some with facing patches
    // inside the bond reach.
    let mut store = MoleculeStore::new([20.0; 3], vec![crate::md::molecule_testing::monomer()]);
    for (core, n) in [
        ([0.3, 0.2, 0.1], [-1.0, 0.0, 0.0]),
        ([18.3, 19.3, 19.6], [1.0, 0.0, 0.0]),
        ([19.7, 0.4, 10.0], [0.0, -0.6, 0.8]),
        ([0.5, 19.5, 10.4], [0.0, 0.6, -0.8]),
        ([10.0, 19.8, 0.2], [0.0, 0.0, -1.0]),
        ([10.3, 0.3, 19.6], [0.0, 0.0, 1.0]),
        ([10.0, 10.0, 19.9], [0.0, 0.0, 1.0]),
        ([12.0, 9.0, 0.4], [0.6, 0.0, -0.8]),
    ] {
        store.push(core, n, 0);
    }
    for skin in [2.0, 0.5] {
        let mut forces = PatchyForces::new(PatchyLj::model(-3.0, 7.0).unwrap(), skin);
        let energy = store.compute_forces(&mut forces.force_field());
        assert!(energy.abs() > 1.0, "the pairs interact: {energy}");
        assert_brute_force(&store, &forces, energy);
        assert!(
            largest(&store.forces().orientation) > 0.0,
            "some patches face each other"
        );
    }
}

/// The potential energy under `kernel` of the centres `cores` (unwrapped)
/// with the orientations `orientations` taken as given (not normalised)
/// in a box of edges `length`: a double loop over the minimum images.
fn energy_under(
    kernel: &PatchyLj,
    length: [f64; 3],
    cores: &[[f64; 3]],
    orientations: &[[f64; 3]],
) -> f64 {
    let rc2 = kernel.cutoff() * kernel.cutoff();
    let mut energy = 0.0;
    for i in 0..cores.len() {
        for j in i + 1..cores.len() {
            let r = displacement(cores[j], cores[i], length);
            if norm2(r) < rc2 {
                energy += kernel.energy(r, orientations[i], orientations[j]);
            }
        }
    }
    energy
}

/// Assert that the centre forces, the orientation forces and the torques
/// of the monomers `checked` of `store` (forces filled) are minus the
/// gradients of the energy under `kernel`: central differences of the
/// centre positions, of the orientation components (unconstrained) and
/// of small rotations of the orientations about the axes. The sum of
/// the absolute torques.
#[track_caller]
fn assert_gradients(store: &MoleculeStore, kernel: &PatchyLj, checked: &[usize]) -> f64 {
    let length = store.length();
    let cores: Vec<[f64; 3]> = (0..store.len()).map(|i| store.core_unwrapped(i)).collect();
    let orientations = store.orientations().to_vec();
    let h = 1e-6;
    let mut torques = 0.0;
    for &i in checked {
        let torque = store.torque(i);
        for k in 0..3 {
            let centre = |x: f64| {
                let mut cores = cores.clone();
                cores[i][k] += x;
                energy_under(kernel, length, &cores, &orientations)
            };
            let along = |x: f64| {
                let mut orientations = orientations.clone();
                orientations[i][k] += x;
                energy_under(kernel, length, &cores, &orientations)
            };
            let turned = |x: f64| {
                let mut orientations = orientations.clone();
                let mut angle = [0.0; 3];
                angle[k] = x;
                orientations[i] = rotate(orientations[i], angle);
                energy_under(kernel, length, &cores, &orientations)
            };
            for (energy, analytic, what) in [
                (
                    &centre as &dyn Fn(f64) -> f64,
                    store.forces().centre[i][k],
                    "force",
                ),
                (
                    &along,
                    store.forces().orientation[i][k],
                    "orientation force",
                ),
                (&turned, torque[k], "torque"),
            ] {
                let numeric = -(energy(h) - energy(-h)) / (2.0 * h);
                let scale = analytic.abs().max(10.0);
                assert!(
                    (numeric - analytic).abs() < 1e-5 * scale,
                    "monomer {i} {what} axis {k}: {numeric} vs {analytic}"
                );
            }
            torques += torque[k].abs();
        }
    }
    torques
}

#[test]
fn the_forces_and_torques_are_minus_the_gradient_of_the_energy() {
    // 128 monomers at rho* = 0.4 after a few steps.
    let (mut store, mut forces) = model_fluid(128, 0.4, 300.0, 5);
    for _ in 0..20 {
        store.md_step(1.0, &mut forces.force_field());
    }
    let kernel = *forces.kernel();
    assert_gradients(&store, &kernel, &[0, 17, 63, 127]);
    let checked = largest(&store.forces().centre);
    assert!(checked > 10.0, "the forces are not trivial: {checked}");
}

/// The diagonal of the molecular virial of `store` against `-dU/de` of a
/// stretch of the box and the centres (= COMs) along one axis by `1 +
/// e`, the orientations fixed.
#[track_caller]
fn assert_strain_derivatives(store: &MoleculeStore, kernel: &PatchyLj, virials: &Virials) {
    let orientations = store.orientations().to_vec();
    let e = 1e-6;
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
            energy_under(kernel, length, &cores, &orientations)
        };
        let numeric = -(energy(e) - energy(-e)) / (2.0 * e);
        let analytic = virials.molecular[axis][axis];
        assert!(
            (numeric - analytic).abs() < 1e-5 * analytic.abs().max(100.0),
            "molecular virial, axis {axis}: {numeric} vs {analytic}"
        );
    }
}

#[test]
fn the_virial_is_minus_the_strain_derivative_of_the_energy() {
    let (mut store, mut forces) = model_fluid(128, 0.4, 300.0, 9);
    for _ in 0..20 {
        store.md_step(1.0, &mut forces.force_field());
    }
    store.compute_forces(&mut forces.force_field());
    let virials = forces.virials(&store);
    assert_strain_derivatives(&store, forces.kernel(), &virials);
}

#[test]
fn a_box_too_small_for_the_list_takes_every_pair() {
    // 20 A is below the 2 (r_c + skin) of a 2 A skin: the pass falls
    // back to all pairs and still matches the brute force.
    let (mut store, mut forces) = model_fluid(60, 0.4, 300.0, 11);
    assert!(store.length()[0] < 2.0 * (PatchyLj::model(-3.0, 7.0).unwrap().cutoff() + 2.0));
    let energy = store.compute_forces(&mut forces.force_field());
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

/// 256 model monomers at rho* = 0.4 brought to 300 K by 0.4 ps of SVR
/// dynamics (0.4 fs steps, time constant 50 fs), with the forces of
/// their positions.
fn equilibrated_monomers() -> (MoleculeStore, PatchyForces) {
    let (mut store, mut forces) = model_fluid(256, 0.4, 300.0, 21);
    let mut rng = random(22);
    for _ in 0..1000 {
        store.md_step(0.4, &mut forces.force_field());
        store.svr_step(300.0, 50.0, 0.4, &mut rng);
    }
    (store, forces)
}

/// NVE runs of `duration` fs from `start` at the time steps `steps`:
/// the standard deviation of the total energy per monomer of each, after
/// asserting no drift beyond that scatter and a conserved momentum.
fn nve_spreads(
    start: &(MoleculeStore, PatchyForces),
    duration: f64,
    time_steps: &[f64],
) -> Vec<f64> {
    let n = start.0.len() as f64;
    let mut spreads = Vec::new();
    for &dt in time_steps {
        let (mut store, mut forces) = start.clone();
        let steps = (duration / dt) as usize;
        let mut energies = Vec::with_capacity(steps);
        let mut momentum: f64 = 0.0;
        for _ in 0..steps {
            let step = store.md_step(dt, &mut forces.force_field());
            energies.push((step.potential_energy + store.kinetic_energy()) / n);
            let p = store.total_momentum();
            momentum = momentum.max(p.iter().map(|x| x.abs()).fold(0.0, f64::max));
        }
        let (_, spread) = mean_and_spread(&energies);
        let drift = slope(&energies) * steps as f64;
        eprintln!(
            "dt {dt} fs, {duration} fs: energy std {spread:.3e} K/monomer, drift {drift:.3e} K/monomer, largest |P| {momentum:.1e} amu A/fs"
        );
        assert!(drift.abs() < 3.0 * spread + 1e-3, "dt {dt}: drift {drift}");
        assert!(momentum < 1e-9, "dt {dt}: momentum {momentum}");
        assert!(store.orientation_residual() < 1e-12);
        spreads.push(spread);
    }
    // Second order: each doubling of the step quadruples the scatter.
    for pair in spreads.windows(2) {
        let ratio = pair[1] / pair[0];
        assert!((2.8..5.5).contains(&ratio), "{spreads:?}");
    }
    spreads
}

#[test]
fn nve_runs_conserve_energy_and_momentum() {
    // 2 ps of NVE from the same state at three time steps: the energy
    // per monomer scatters by O(dt^2) without a drift beyond that
    // scatter, and the momentum stays zero.
    let spreads = nve_spreads(&equilibrated_monomers(), 2000.0, &[0.25, 0.5, 1.0]);
    assert!(spreads[0] < 5e-3, "{spreads:?}");
}

#[test]
fn nvt_dynamics_brings_the_temperature_to_the_target() {
    // The state heated to 450 K by the SVR thermostat (0.4 fs steps,
    // time constant 50 fs): over the second picosecond the temperature
    // of all 5N - 3 degrees of freedom averages to the target. The
    // translations and the rotations share it only over hundreds of
    // picoseconds (only the patch switch turns the monomers), see the
    // ignored test below; the separate thermostats of the two bring each
    // to the target.
    for separate in [false, true] {
        let (mut store, mut forces) = equilibrated_monomers();
        let mut rng = random(23);
        let target = 450.0;
        let (mut total, mut translational, mut rotational) = (Vec::new(), Vec::new(), Vec::new());
        for step in 0..5000 {
            store.md_step(0.4, &mut forces.force_field());
            if separate {
                store.svr_step_separate(target, 50.0, 0.4, &mut rng);
            } else {
                store.svr_step(target, 50.0, 0.4, &mut rng);
            }
            if step >= 2500 {
                total.push(store.temperature());
                translational.push(store.translational_temperature());
                rotational.push(store.rotational_temperature());
            }
        }
        // Over about 20 thermostat times: some 1% of statistical error.
        let (mean, _) = mean_and_spread(&total);
        eprintln!("NVT at {target} K (separate {separate}): mean T {mean:.1} K");
        assert!((mean / target - 1.0).abs() < 0.025, "T: {mean}");
        for (what, samples) in [("T_trans", &translational), ("T_rot", &rotational)] {
            let (mean, _) = mean_and_spread(samples);
            eprintln!("NVT at {target} K (separate {separate}): mean {what} {mean:.1} K");
            let band = if separate { 0.04 } else { 0.5 };
            assert!((mean / target - 1.0).abs() < band, "{what}: {mean}");
        }
    }
}

#[test]
#[ignore = "slow (a minute in release): cargo test --release -- --ignored --nocapture translations_and_rotations_exchange"]
fn translations_and_rotations_exchange_energy_slowly() {
    // The random start heated to 450 K: over 50 to 150 ps of NVT the
    // temperature of all 5N - 3 degrees of freedom sits at the target,
    // but the translations stay hotter than the rotations. Only a pair
    // within the bond reach 2^(1/6) sigma with a patch angle in the
    // switch of g (24 to 30 degrees for the models) feels a torque: a
    // free monomer, and a bonded one inside the 24-degree cone where g =
    // 1, turns freely, so rotation and translation exchange
    // energy over hundreds of picoseconds; meanwhile the association of
    // the random start releases its bond energy into the translations,
    // and the thermostat drains the rotations with them. The old
    // two-bead rods under the same potential showed the same (518 K).
    // The thermostat and the time step themselves share the energy
    // correctly (the soft-patch equipartition test of nvt_svr.rs).
    let (mut store, mut forces) = equilibrated_monomers();
    let mut rng = random(23);
    let target = 450.0;
    let (mut total, mut translational, mut rotational) = (Vec::new(), Vec::new(), Vec::new());
    for step in 0..300_000 {
        store.md_step(0.5, &mut forces.force_field());
        store.svr_step(target, 500.0, 0.5, &mut rng);
        if step >= 100_000 && step % 10 == 0 {
            total.push(store.temperature());
            translational.push(store.translational_temperature());
            rotational.push(store.rotational_temperature());
        }
    }
    let (t, _) = mean_and_spread(&total);
    let (t_trans, _) = mean_and_spread(&translational);
    let (t_rot, _) = mean_and_spread(&rotational);
    eprintln!(
        "NVT at {target} K, 50-150 ps: T {t:.1} K, T_trans {t_trans:.1} K, T_rot {t_rot:.1} K"
    );
    assert!((t / target - 1.0).abs() < 0.01, "T: {t}");
    assert!(t_trans > target && t_rot < target, "{t_trans} {t_rot}");
}

/// 128 monomers at rho* = 0.4 under the PatchyLJ model `w_1 = -3`,
/// `Delta W = 7` after a few steps at its temperature (kT = epsilon):
/// the first state from the seeds `seed, seed + 1, ...` with a bonded
/// pair that feels a torque (a patch in the switch of `g`).
fn patchy_state(seed: u32) -> (MoleculeStore, PatchyForces) {
    for seed in seed..seed + 50 {
        let (mut store, mut forces) = patchy_fluid(-3.0, 7.0, 128, 0.4, 262.17, seed);
        for _ in 0..40 {
            store.md_step(0.5, &mut forces.force_field());
        }
        store.compute_forces(&mut forces.force_field());
        if !bonded_monomers(&store, &forces).is_empty()
            && largest(&store.forces().orientation) > 0.0
        {
            return (store, forces);
        }
    }
    panic!("no bonded pair from 50 seeds");
}

/// The monomers of `store` with a positive bond weight to another under
/// `forces`.
fn bonded_monomers(store: &MoleculeStore, forces: &PatchyForces) -> Vec<usize> {
    let mut bonded = Vec::new();
    for i in 0..store.len() {
        for j in i + 1..store.len() {
            if forces.pair_bond_weight(store, i, j) > 0.0 {
                bonded.extend([i, j]);
            }
        }
    }
    bonded.sort_unstable();
    bonded.dedup();
    bonded
}

#[test]
fn patchy_lj_forces_and_torques_are_minus_the_gradient_of_the_energy() {
    let (store, forces) = patchy_state(5);
    let mut checked = bonded_monomers(&store, &forces);
    checked.truncate(10);
    checked.extend([0, 63, 127]);
    let torques = assert_gradients(&store, forces.kernel(), &checked);
    assert!(torques > 1.0, "the bonded monomers feel torques: {torques}");
}

#[test]
fn patchy_lj_virial_is_minus_the_strain_derivative_of_the_energy() {
    let (store, forces) = patchy_state(9);
    let virials = forces.virials(&store);
    assert!(largest(&virials.patch) > 0.0, "some monomers are bonded");
    assert_strain_derivatives(&store, forces.kernel(), &virials);
    // The torques of the pairs make the patch virial asymmetric; with
    // the orientation forces it is symmetric (rotational invariance):
    // W_patch + sum_i n_i ⊗ t_i.
    let mut symmetric = virials.patch;
    for i in 0..store.len() {
        add_outer(
            &mut symmetric,
            store.orientation(i),
            store.forces().orientation[i],
        );
    }
    for a in 0..3 {
        for b in 0..3 {
            let scale = largest(&symmetric).max(1.0);
            assert!(
                (symmetric[a][b] - symmetric[b][a]).abs() < 1e-9 * scale,
                "{a}{b}: {symmetric:?}"
            );
        }
    }
}

#[test]
fn patchy_lj_list_pass_is_the_pass_over_all_pairs() {
    let (mut store, mut forces) = patchy_fluid(-3.0, 7.0, 256, 0.4, 262.17, 3);
    assert!(forces.list.valid, "a box of 32 A takes the list");
    let mut energy = 0.0;
    for _ in 0..200 {
        energy = store
            .md_step(1.0, &mut forces.force_field())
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
        (&virials.lennard_jones, &full.lennard_jones),
        (&virials.patch, &full.patch),
    ] {
        let (diff, scale) = tensor_difference(all, pass);
        assert!(diff <= 1e-9 * scale, "virial off by {diff} of {scale}");
    }
}

#[test]
fn patchy_lj_nve_runs_conserve_energy_and_momentum() {
    // 1 ps of NVE of the bonding model at three time steps: second-order
    // scatter, no drift, zero momentum (the stiff bond, k_b = 200
    // epsilon_b / sigma^2, and the narrow patch switch keep the steps at
    // 0.4 fs and below in the second-order regime).
    let spreads = nve_spreads(&patchy_state(21), 1000.0, &[0.1, 0.2, 0.4]);
    assert!(spreads[0] < 5e-2, "{spreads:?}");
}
