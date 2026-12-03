//! The force pass against its definitions: a brute-force double loop
//! over the Cartesian sites, finite differences of the energy for the
//! forces and for the virials. Then the dynamics it drives: the energy
//! and the momentum of NVE RATTLE runs of the example's state, and the
//! temperatures of an NVT run.

use super::super::molecule_testing::{no2, no2_fluid, random};
use super::*;
use crate::system::displacement;

/// The energy, site forces and virials of every pair by their
/// definitions, from the Cartesian cores (their own minimum image) and
/// the kernel of `forces`: `W_mol = sum R_com ⊗ F_j`, `W_site = sum`
/// of the site virials of the kernel.
fn brute_force(store: &MoleculeStore, forces: &AnchorForces) -> (f64, SiteForces, Virials) {
    let kernel = forces.kernel();
    let n = store.len();
    let mut sites = SiteForces::default();
    sites.reset(n);
    let (mut energy, mut virials) = (0.0, Virials::default());
    let com = |i: usize| {
        let model = store.model(i);
        store.bonds()[i].map(|x| x * model.patch_mass / model.mass())
    };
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
            let (d_i, d_j) = (store.bonds()[i], store.bonds()[j]);
            let s = add_scaled(add_scaled(r, 1.0, d_j), -1.0, d_i);
            let pair = kernel.forces_virial_energy_sites(r, s);
            energy += pair.upot;
            sites.core[i] = add_scaled(sites.core[i], 1.0, pair.f_core);
            sites.patch[i] = add_scaled(sites.patch[i], 1.0, pair.f_patch);
            sites.core[j] = add_scaled(sites.core[j], -1.0, pair.f_core);
            sites.patch[j] = add_scaled(sites.patch[j], -1.0, pair.f_patch);
            let on_j = add_scaled(pair.f_core, 1.0, pair.f_patch).map(|f| -f);
            let r_com = add_scaled(add_scaled(r, 1.0, com(j)), -1.0, com(i));
            add_outer(&mut virials.molecular, r_com, on_j);
            for (row, pair_row) in virials.site.iter_mut().zip(pair.virial) {
                *row = add_scaled(*row, 1.0, pair_row);
            }
        }
    }
    (energy, sites, virials)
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
fn assert_brute_force(store: &MoleculeStore, forces: &AnchorForces, energy: f64) {
    let (brute_energy, brute, brute_virials) = brute_force(store, forces);
    assert!(
        (energy - brute_energy).abs() < 1e-9 * brute_energy.abs(),
        "energy {energy} vs {brute_energy}"
    );
    let scale = largest(&brute.core).max(largest(&brute.patch));
    for (pass, brute) in [
        (&store.forces().core, &brute.core),
        (&store.forces().patch, &brute.patch),
    ] {
        let diff = largest_difference(pass, brute);
        assert!(diff < 1e-9 * scale, "forces off by {diff} of {scale}");
    }
    let virials = forces.virials(store);
    for (pass, brute) in [
        (&virials.molecular, &brute_virials.molecular),
        (&virials.site, &brute_virials.site),
    ] {
        let (diff, scale) = tensor_difference(brute, pass);
        assert!(diff < 1e-9 * scale, "virial off by {diff} of {scale}");
    }
    // The pass over all pairs is the reference of the running values.
    let (full_energy, full_virials) = forces.full_scan(store);
    assert!((full_energy - brute_energy).abs() < 1e-9 * brute_energy.abs());
    let (diff, scale) = tensor_difference(&brute_virials.molecular, &full_virials.molecular);
    assert!(diff < 1e-9 * scale, "{diff} of {scale}");
}

#[test]
fn the_list_pass_is_the_brute_force_of_its_pairs_along_a_trajectory() {
    // 256 NO2 at rho* = 0.4, 300 K, the example's state: the list built
    // at the start, kept while the cores drift, rebuilt once they may
    // have left the skin.
    let (mut store, mut forces) = no2_fluid(256, 0.4, 300.0, 3);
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
    // Molecules in the corners and on the faces of a 20 A box, their
    // patches outside it: every pair meets across one, two or three
    // faces, some with the patches overlapping (the switch region).
    let mut store = MoleculeStore::new([20.0; 3], vec![no2()]);
    let a = no2().bond_length;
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
        let mut forces = AnchorForces::new(Anchor::no2_baseline(), skin);
        let energy = store.compute_site_forces(&mut forces.force_field());
        assert!(energy.abs() > 1.0, "the pairs interact: {energy}");
        assert_brute_force(&store, &forces, energy);
    }
}

/// The potential energy of the cores `cores` with the bonds `bonds` in
/// a box of edges `length`, from a pass over all pairs.
fn energy_of(length: [f64; 3], cores: &[[f64; 3]], bonds: &[[f64; 3]]) -> f64 {
    let mut store = MoleculeStore::new(length, vec![no2()]);
    for (&core, &bond) in cores.iter().zip(bonds) {
        store.push(core, bond, 0);
    }
    AnchorForces::new(Anchor::no2_baseline(), 2.0)
        .full_scan(&store)
        .0
}

#[test]
fn the_site_forces_are_minus_the_gradient_of_the_energy() {
    // Central differences of the total energy in every Cartesian
    // direction of both sites of a few molecules (a site moves alone:
    // the bond follows the patch), 128 NO2 at rho* = 0.4 after a few
    // steps.
    let (mut store, mut forces) = no2_fluid(128, 0.4, 300.0, 5);
    for _ in 0..20 {
        store.rattle_step(1.0, &mut forces.force_field());
    }
    let length = store.length();
    let cores: Vec<[f64; 3]> = (0..store.len()).map(|i| store.core_unwrapped(i)).collect();
    let bonds = store.bonds().to_vec();
    let h = 1e-5;
    let mut checked = 0.0;
    for i in [0, 17, 63, 127] {
        for (site, analytic) in [(0, store.forces().core[i]), (1, store.forces().patch[i])] {
            for k in 0..3 {
                let energy = |x: f64| {
                    let (mut cores, mut bonds) = (cores.clone(), bonds.clone());
                    // The core moves with the bond held back; the patch
                    // moves with the bond.
                    if site == 0 {
                        cores[i][k] += x;
                        bonds[i][k] -= x;
                    } else {
                        bonds[i][k] += x;
                    }
                    energy_of(length, &cores, &bonds)
                };
                let numeric = -(energy(h) - energy(-h)) / (2.0 * h);
                let scale = analytic[k].abs().max(1.0);
                assert!(
                    (numeric - analytic[k]).abs() < 1e-5 * scale,
                    "molecule {i} site {site} axis {k}: {numeric} vs {}",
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
    // Stretch the box and the reference points of the molecules along
    // one axis by `1 + e`, the bonds fixed: with the COMs the reference,
    // `-dU/de` is the diagonal of the molecular virial; with the cores,
    // of the core virial `W_mol - sum e_i ⊗ F_i`.
    let (mut store, mut forces) = no2_fluid(128, 0.4, 300.0, 9);
    for _ in 0..20 {
        store.rattle_step(1.0, &mut forces.force_field());
    }
    store.compute_site_forces(&mut forces.force_field());
    let virials = forces.virials(&store);
    let bonds = store.bonds().to_vec();
    let patch_fraction = no2().patch_mass / no2().mass();
    let mut com_terms = Tensor::default();
    for (i, &d) in bonds.iter().enumerate() {
        let total = add_scaled(store.forces().core[i], 1.0, store.forces().patch[i]);
        add_outer(&mut com_terms, d.map(|x| x * patch_fraction), total);
    }
    let e = 1e-6;
    for (fraction, what) in [(patch_fraction, "molecular"), (0.0, "core")] {
        for axis in 0..3 {
            let energy = |strain: f64| {
                let mut length = store.length();
                length[axis] *= 1.0 + strain;
                let cores: Vec<[f64; 3]> = (0..store.len())
                    .map(|i| {
                        let mut point = add_scaled(store.core_unwrapped(i), fraction, bonds[i]);
                        point[axis] *= 1.0 + strain;
                        add_scaled(point, -fraction, bonds[i])
                    })
                    .collect();
                energy_of(length, &cores, &bonds)
            };
            let numeric = -(energy(e) - energy(-e)) / (2.0 * e);
            let analytic = if fraction > 0.0 {
                virials.molecular[axis][axis]
            } else {
                virials.molecular[axis][axis] - com_terms[axis][axis]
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
    let (mut store, mut forces) = no2_fluid(60, 0.4, 300.0, 11);
    assert!(store.length()[0] < 2.0 * (Anchor::no2_baseline().cutoff() + 2.0));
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

/// The example's state: 256 NO2 at rho* = 0.4 brought to 300 K by 0.5
/// ps of SVR dynamics (0.5 fs steps, time constant 50 fs), with the
/// forces of its positions.
fn equilibrated_no2() -> (MoleculeStore, AnchorForces) {
    let (mut store, mut forces) = no2_fluid(256, 0.4, 300.0, 21);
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
    let (start, start_forces) = equilibrated_no2();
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
fn nvt_dynamics_brings_translations_and_rotations_to_the_target() {
    // The example's state heated to 450 K by the SVR thermostat (0.5 fs
    // steps, time constant 50 fs): over the second picosecond the
    // translational (3N - 3) and the rotational (2N) temperatures both
    // average to the target, as the thermostat acts on all 5N - 3
    // degrees of freedom and the dynamics shares them.
    let (mut store, mut forces) = equilibrated_no2();
    let mut rng = random(23);
    let target = 450.0;
    let (mut translational, mut rotational) = (Vec::new(), Vec::new());
    for step in 0..4000 {
        store.rattle_step(0.5, &mut forces.force_field());
        store.svr_step(target, 50.0, 0.5, &mut rng);
        if step >= 2000 {
            translational.push(store.translational_temperature());
            rotational.push(store.rotational_temperature());
        }
    }
    for (what, samples) in [("T_trans", &translational), ("T_rot", &rotational)] {
        let (mean, _) = mean_and_spread(samples);
        eprintln!("NVT at {target} K: mean {what} {mean:.1} K");
        assert!((mean / target - 1.0).abs() < 0.04, "{what}: {mean}");
    }
}
