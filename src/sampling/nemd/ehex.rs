//! The enhanced heat exchange (eHEX) of Wirnsberger, Frenkel and
//! Dellago (J. Chem. Phys. 143, 124104, 2015; arXiv:1507.07081) in its
//! two versions, one velocity-Verlet step each:
//!
//! | | paper eHEX (Eq. 19) | paper eHEX/a | LAMMPS `fix ehex` | ours `eHEX` | ours `eHEX/a` |
//! |---|---|---|---|---|---|
//! | heat before the integration (19a) | `dQ / 2` | none | none | `dQ / 2` | none |
//! | heat after the integration (19f) | `dQ / 2` | `dQ` | `dQ` (`end_of_step`) | `dQ / 2` | `dQ` |
//! | position correction (19g, Eq. 20, full rate F) | with 19f | with 19f | with the rescale | with 19f | with 19f |
//! | kinetic energy the rescale scales | `K_rel` | `K_rel` | `K_rel` (`Kr`) | `K_rel` | `K_rel` |
//! | slab temperature | Eq. 7: `2 K_rel / (3n - 3)` | Eq. 7 | none (the user's `compute`) | Eq. 7 | `2 K / (3n)`, as `ke/atom` averaged by `ave/chunk` |
//! | box temperature | - | - | `3N - 3` (`thermo temp`) | `3N - 3` | `3N - 3` |
//!
//! `K_rel` is the kinetic energy relative to the slab's centre of mass
//! (`3n - 3` degrees of freedom). Every version rescales it, LAMMPS
//! included; the `3n - 3` of Eq. 7 enters only the measured profile,
//! which `fix ehex` leaves to the user's `compute`.
//!
//! LAMMPS `fix ehex` (its header: "the asymmetric version ... eHEX/a")
//! is eHEX/a; `fix heat` is HEX/a, the same rescale without the
//! correction. Every rescale scales the velocities of a slab about its
//! centre of mass, `v -> v_cm + xi (v - v_cm)` with `xi^2 = 1 + dQ /
//! K_rel` (Eqs. 2-3); the correction evaluates Eq. (20) with the
//! velocities before the rescale after the integration (the state
//! `x^{n+1}` with a bar), as `fix ehex` does. Two half rescales with no
//! integration between them are one full rescale, so over a run eHEX and
//! eHEX/a differ only in where the step ends: a sample of eHEX/a sees
//! the source after the full `dQ`, of eHEX after half of it.
//!
//! The kinetic energy is carried in amu Angstrom^2 / fs^2 (`m v^2 / 2`
//! with the velocities in Angstrom / fs); the heat rate and the forces
//! arrive in Kelvin / fs and Kelvin / Angstrom and are converted.

use crate::system::{System, dot, norm2};
use crate::units;

/// The column of the profile eHEX samples: the slab temperature.
pub const PROFILE: &str = "temperature_K";

/// The fewest particles of a slab eHEX exchanges heat with: the scaling
/// about the centre of mass leaves a single particle no kinetic energy to
/// scale (`K_rel = 0`).
pub const MIN_SLAB_PARTICLES: usize = 2;

/// The first half of the heat of an `eHEX` step (the paper's Eq. 19a),
/// before the integration of the time step `dt` fs: `heat_rate dt / 2`
/// (K/fs) into slab 0 and out of slab `sink` (`slabs`: the slab of every
/// particle at the step's start), no position correction. `eHEX/a`
/// (LAMMPS `fix ehex`) has no such half.
///
/// # Panics
///
/// As [`exchange`].
pub fn start_step(sys: &mut System, slabs: &[usize], sink: usize, heat_rate: f64, dt: f64) {
    let heat = 0.5 * heat_rate * dt;
    exchange(sys, slabs, 0, heat, None, dt);
    exchange(sys, slabs, sink, -heat, None, dt);
}

/// The heat after the integration of the time step `dt` fs (the
/// paper's Eq. 19f) into slab 0 and out of slab `sink`: `eHEX`
/// (`symmetric`) the second half, `eHEX/a` all of `heat_rate dt`; both
/// with the position correction at the full rate (Eqs. 19g, 20).
///
/// # Panics
///
/// As [`exchange`].
pub fn end_step(
    sys: &mut System,
    slabs: &[usize],
    sink: usize,
    heat_rate: f64,
    symmetric: bool,
    dt: f64,
) {
    let heat = if symmetric { 0.5 } else { 1.0 } * heat_rate * dt;
    exchange(sys, slabs, 0, heat, Some(heat_rate), dt);
    exchange(sys, slabs, sink, -heat, Some(-heat_rate), dt);
}

/// The terms of one slab at one step of the temperature profile, summed
/// over the steps into `2 sum K / sum dof`: `n` particles of kinetic
/// energy `kinetic` (Kelvin), mass `mass` and momentum `momentum`.
/// `eHEX` (`symmetric`): the paper's Eq. 7, twice the kinetic energy
/// relative to the slab's centre of mass and its `3 n - 3` degrees of
/// freedom, exact also with the total momentum fixed. `eHEX/a`: twice
/// all of it and `3 n`, the slab's centre-of-mass motion kept, as LAMMPS
/// `ke/atom / (1.5 kB)` averaged by `fix ave/chunk` (a factor `1 - 1/N`
/// below the box temperature, the total momentum being fixed).
pub fn profile_terms(
    n: f64,
    kinetic: f64,
    mass: f64,
    momentum: [f64; 3],
    symmetric: bool,
) -> (f64, f64) {
    if symmetric {
        let vcm = momentum.map(|p| p / mass);
        (
            2.0 * (kinetic - units::kinetic_kelvin(mass, vcm)),
            3.0 * n - 3.0,
        )
    } else {
        (2.0 * kinetic, 3.0 * n)
    }
}

/// The heat flux `heat_rate / (2 A)` through the area `area` (A^2), the
/// temperature gradients of the two halves `slopes` (K/A: the first
/// falls from the hot source, the second rises to it) and the thermal
/// conductivity `J / |dT/dz|` in W/(m K), with their column names.
pub fn result(heat_rate: f64, area: f64, slopes: (f64, f64)) -> (Vec<&'static str>, Vec<f64>) {
    let (fall, rise) = slopes;
    let gradient = 0.5 * (rise - fall);
    let flux = heat_rate / (2.0 * area);
    // Kelvin / (fs Angstrom^2) over Kelvin / Angstrom is kB / (fs
    // Angstrom) in W / (m K).
    let kappa = flux / gradient * units::KB / (units::FS * units::ANGSTROM);
    (
        vec![
            "heat_flux_K_per_A2_fs",
            "gradient_first_half_K_per_A",
            "gradient_second_half_K_per_A",
            "thermal_conductivity_W_per_m_K",
        ],
        vec![flux, fall, rise, kappa],
    )
}

/// Bring the running energy of `sys` to its positions at an observed
/// cycle: the correction moved them after the step's force pass (the
/// next step keeps those forces, as LAMMPS `fix ehex`), so the running
/// energy, virial and coordination are recounted, the forces left alone.
pub fn observe(sys: &mut System) {
    sys.recount_energy();
}

/// Close the run: the position correction follows the force pass of
/// every step, so one more pass (on lists fresh for the corrected
/// positions) makes the forces and the running energy of the final state
/// match its positions.
pub fn finish(sys: &mut System) {
    sys.ensure_neighbor_list(sys.list_delta());
    sys.compute_forces();
}

/// Check that slab `slab`, holding `n` particles, can exchange heat.
///
/// # Panics
///
/// When `n` is below [`MIN_SLAB_PARTICLES`].
pub fn check_slab(slab: usize, n: usize) {
    assert!(
        n >= MIN_SLAB_PARTICLES,
        "Error eHEX !!! Slab {slab} holds {n} particle(s): the heat exchange scales the velocities about the slab's centre of mass, which needs at least {MIN_SLAB_PARTICLES}; use fewer slabs (NumberOfSlabs) or more particles"
    );
}

/// Add `heat` (Kelvin; negative removes) to the kinetic energy of slab
/// `slab` (`slabs`: the slab of every particle) relative to its centre
/// of mass: every velocity becomes `v_cm + xi (v - v_cm)` with `xi^2 =
/// 1 + heat / K_rel`, so the momentum of the slab is kept. With
/// `Some(heat_rate)` (K/fs, the full rate F of the step, also when
/// `heat` is half of it) every position first moves by `-dt^3 eps_i`,
/// the correction of Eq. (20) of the paper (with the forces of the
/// step's end), which removes the energy drift of plain HEX; `None` (the
/// rescale before the integration, Eq. 19a) moves no position.
///
/// # Panics
///
/// When the slab holds fewer than [`MIN_SLAB_PARTICLES`], or the heat to
/// remove exceeds its kinetic energy relative to the centre of mass
/// (`xi^2 < 0`), or the scaling is out of hand (`xi^2 > 100`) - as `fix
/// ehex` stops.
pub fn exchange(
    sys: &mut System,
    slabs: &[usize],
    slab: usize,
    heat: f64,
    heat_rate: Option<f64>,
    dt: f64,
) {
    // One Kelvin in amu Angstrom^2 / fs^2.
    let c = 1.0 / units::AMU_A2_PER_FS2_IN_K;
    let members: Vec<usize> = (0..sys.npart()).filter(|&i| slabs[i] == slab).collect();
    check_slab(slab, members.len());
    let mut mass = 0.0;
    let mut momentum = [0.0; 3];
    let mut kinetic = 0.0;
    let mut force = [0.0; 3];
    let mut force_velocity = 0.0;
    for &i in &members {
        let p = sys.particles.get(i);
        let f = p.force();
        mass += p.mass();
        for k in 0..3 {
            momentum[k] += p.mass() * p.velocity()[k];
            force[k] += f[k];
            force_velocity += f[k] * p.velocity()[k];
            kinetic += 0.5 * p.mass() * p.velocity()[k] * p.velocity()[k];
        }
    }
    let vcm = momentum.map(|p| p / mass);
    let kinetic_rel = kinetic - 0.5 * mass * norm2(vcm);
    // sum_i f_i . (v_i - v_cm), in amu Angstrom^2 / fs^3.
    let sfv = c * (force_velocity - dot(vcm, force));
    let escale = 1.0 + c * heat / kinetic_rel;
    assert!(
        (0.0..=100.0).contains(&escale),
        "Error eHEX !!! The kinetic energy scale {escale} of slab {slab} is out of range (0 to 100): lower the heat rate (eHEX.HeatRate) or use fewer slabs"
    );
    let xi = escale.sqrt();
    // The acceleration of the slab's centre of mass.
    let a_cm = force.map(|f| units::acceleration(f, mass));
    let dt3 = dt * dt * dt;
    for &i in &members {
        let mut p = sys.particles.get_mut(i);
        let f = p.force();
        let (mut x, mut v) = (p.position(), p.velocity());
        for k in 0..3 {
            if let Some(heat_rate) = heat_rate {
                let rate = c * heat_rate;
                let a = units::acceleration(f[k], p.mass());
                let eps = rate / (2.0 * kinetic_rel * kinetic_rel)
                    * (v[k] - vcm[k])
                    * (rate / 48.0 + sfv / 6.0)
                    - rate / (12.0 * kinetic_rel) * (a - a_cm[k]);
                x[k] += -dt3 * eps;
            }
            v[k] = vcm[k] + xi * (v[k] - vcm[k]);
        }
        p.set_velocity(v);
        if heat_rate.is_some() {
            p.move_to(x);
            sys.note_accepted_move(i);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{argon, ensemble, jitter};
    use rand_mt::Mt;

    #[test]
    fn the_slab_gains_the_heat_and_keeps_its_momentum() {
        let mut ens = ensemble(&[argon()], &[&[64]], 20.0, 87.3, 7);
        jitter(&mut ens, &mut Mt::new(3), 1.0);
        ens.init_velocities();
        let sys = &mut ens.systems[0];
        sys.compute_forces();
        // Two slabs along z: the lower and the upper half.
        let slabs: Vec<usize> = sys
            .particles
            .iter()
            .map(|p| usize::from(p.position()[2] >= 10.0))
            .collect();
        let of_slab = |sys: &System, s: usize| {
            let mut momentum = [0.0; 3];
            let mut kinetic = 0.0;
            for (p, _) in sys.particles.iter().zip(&slabs).filter(|(_, x)| **x == s) {
                for (m, v) in momentum.iter_mut().zip(p.velocity()) {
                    *m += p.mass() * v;
                }
                kinetic += units::kinetic_kelvin(p.mass(), p.velocity());
            }
            (momentum, kinetic)
        };
        let (p0, k0) = of_slab(sys, 0);
        let (q0, l0) = of_slab(sys, 1);
        let (heat, dt) = (0.05, 4.0);
        exchange(sys, &slabs, 0, heat * dt, Some(heat), dt);
        exchange(sys, &slabs, 1, -heat * dt, Some(-heat), dt);
        let (p1, k1) = of_slab(sys, 0);
        let (q1, l1) = of_slab(sys, 1);
        // The kinetic energy relative to the centre of mass gains exactly
        // heat dt (the centre-of-mass part is kept), the other slab loses it.
        assert!((k1 - k0 - heat * dt).abs() < 1e-9 * k0, "{k0} -> {k1}");
        assert!((l1 - l0 + heat * dt).abs() < 1e-9 * l0, "{l0} -> {l1}");
        for k in 0..3 {
            assert!((p1[k] - p0[k]).abs() < 1e-15 && (q1[k] - q0[k]).abs() < 1e-15);
        }
        // The rescale before the integration (eHEX, Eq. 19a): the heat
        // and the momentum as above, no position moved.
        let positions: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.position()).collect();
        exchange(sys, &slabs, 0, 0.5 * heat * dt, None, dt);
        let (p2, k2) = of_slab(sys, 0);
        assert!(
            (k2 - k1 - 0.5 * heat * dt).abs() < 1e-9 * k1,
            "{k1} -> {k2}"
        );
        for k in 0..3 {
            assert!((p2[k] - p1[k]).abs() < 1e-15);
        }
        let after: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.position()).collect();
        assert_eq!(positions, after);
    }

    #[test]
    fn removing_more_than_the_slab_holds_stops() {
        let mut ens = ensemble(&[argon()], &[&[8]], 20.0, 87.3, 7);
        ens.init_velocities();
        let sys = &mut ens.systems[0];
        sys.compute_forces();
        let kinetic: f64 = sys
            .particles
            .iter()
            .map(|p| units::kinetic_kelvin(p.mass(), p.velocity()))
            .sum();
        let slabs = vec![0; 8];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            exchange(sys, &slabs, 0, -2.0 * kinetic, Some(-2.0 * kinetic), 1.0);
        }));
        let message = result.unwrap_err();
        let message = message.downcast_ref::<String>().unwrap();
        assert!(message.starts_with("Error eHEX !!!"), "{message}");
        // An empty slab and a slab of one particle (nothing to scale about
        // its centre of mass) stop as well, with the count.
        let mut slabs = slabs;
        slabs[0] = 2;
        for (slab, n) in [(1, 0), (2, 1)] {
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                exchange(sys, &slabs, slab, 1.0, Some(1.0), 1.0);
            }));
            let message = result.unwrap_err();
            let message = message.downcast_ref::<String>().unwrap();
            assert!(
                message.starts_with(&format!("Error eHEX !!! Slab {slab} holds {n} particle(s)")),
                "{message}"
            );
        }
    }
}
