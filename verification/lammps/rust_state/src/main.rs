//! Print the `final_state` of an `output.h5` of rigid molecules as the
//! `mc` library computes it, as JSON on stdout:
//!
//! ```sh
//! rust_state input.json output.h5 > state.json
//! ```
//!
//! The rods are read as a restart reads them (the centres, their images
//! and COM velocities, the rod vectors and the relative bead
//! velocities), then one force pass of the KickAnchored potential of
//! `input.json` gives the bead forces, the potential energy and the
//! virials. Every number is
//! printed at full precision (shortest round trip). Units: Angstrom, fs,
//! amu, Kelvin (energies, virials), Kelvin/Angstrom (forces), Kelvin /
//! Angstrom^3 (pressures).

use mc::input::SimulationInput;
use mc::io::h5::{read_box_vectors, read_final_state};
use mc::md::{AnchorForces, MolecularPressure, MoleculeStore};
use mc::neighbors::MD_SKIN;
use serde_json::{Value, json};

/// The datasets of `final_state/box1` that a state of rigid rods adds
/// to its centres (`mc::io::output`).
const BONDS: [&str; 3] = ["bond_x_A", "bond_y_A", "bond_z_A"];
const RELATIVE_VELOCITIES: [&str; 3] = [
    "relative_vx_A_per_fs",
    "relative_vy_A_per_fs",
    "relative_vz_A_per_fs",
];

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [input, h5] = args.as_slice() else {
        panic!("usage: rust_state input.json output.h5");
    };
    let text = std::fs::read_to_string(input).expect("read the input");
    let input: SimulationInput = serde_json::from_str(&text).expect("parse the input");
    let settings = input.into_settings().expect("a valid input");
    let molecules = settings.molecules.expect("an input of rigid molecules");

    let read = read_final_state(h5, 1).expect("read final_state").remove(0);
    let n = read.names.len();
    let bonds = read_box_vectors(h5, 1, BONDS, n, "bonds")
        .expect("read the bonds")
        .expect("a state of rigid molecules");
    let relative = read_box_vectors(h5, 1, RELATIVE_VELOCITIES, n, "relative velocities")
        .expect("read the relative bead velocities")
        .expect("a state of rigid molecules");
    let centre_velocities = read.velocities.expect("a state of molecular dynamics");
    let images = read.images.expect("the core images");

    let mut store = MoleculeStore::new(read.length, vec![molecules.sites]);
    for i in 0..n {
        store.push(read.positions[i], bonds[i], 0);
        store.set_core_image(i, images[i]);
        let (v, u) = (centre_velocities[i], relative[i]);
        store.set_velocities(
            i,
            std::array::from_fn(|k| v[k] + 0.5 * u[k]),
            std::array::from_fn(|k| v[k] - 0.5 * u[k]),
        );
    }
    let mut forces = AnchorForces::new(molecules.potential, MD_SKIN);
    let energy = store.compute_site_forces(&mut forces.force_field());
    let virials = forces.virials(&store);
    let pressure = MolecularPressure::of(&store, &virials);

    let per_molecule = |f: &dyn Fn(usize) -> [f64; 3]| -> Value { (0..n).map(f).collect() };
    let state = json!({
        "box_length_A": store.length(),
        "bead_mass_amu": molecules.sites.bead_mass,
        "rod_length_A": molecules.sites.rod_length,
        "centres_A": per_molecule(&|i| store.core_position(i)),
        "centre_images": (0..n).map(|i| store.core_image(i)).collect::<Vec<_>>(),
        "rods_A": store.bonds(),
        "bead_a_velocities_A_per_fs": per_molecule(&|i| store.velocity_a(i)),
        "bead_b_velocities_A_per_fs": per_molecule(&|i| store.velocity_b(i)),
        "bead_a_forces_K_per_A": store.forces().a,
        "bead_b_forces_K_per_A": store.forces().b,
        "potential_energy_K": energy,
        "kinetic_energy_K": store.kinetic_energy(),
        "translational_kinetic_energy_K": store.translational_kinetic_energy(),
        "rotational_kinetic_energy_K": store.rotational_kinetic_energy(),
        "kinetic_dof": store.kinetic_dof(),
        "temperature_K": store.temperature(),
        "virial_molecular_K": virials.molecular,
        "virial_site_K": virials.site,
        "virial_lennard_jones_K": virials.lennard_jones,
        "virial_anchor_K": virials.anchor,
        "virial_constraint_K": store.constraint_virial(),
        "pressure_molecular_K_per_A3": pressure.molecular,
        "pressure_site_K_per_A3": pressure.site,
    });
    println!("{state}");
}
