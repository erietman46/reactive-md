//! The exchanges of Müller-Plathe: momentum for the shear viscosity
//! (Phys. Rev. E 59, 4894, 1999, in the unequal-mass form of LAMMPS `fix
//! viscosity`) and kinetic energy for the thermal conductivity (J. Chem.
//! Phys. 106, 6082, 1997, in the unequal-mass form of LAMMPS `fix
//! thermal/conductivity`), each with the change of velocity Verlet's
//! shadow energy it makes and its correction ([`give_back`]).

use crate::potentials::PairRef;
use crate::system::{System, dot, fixed_displacement, norm2};
use crate::units;

/// The column of the profile Müller-Plathe samples per exchanged
/// component (x, y, z): the slab's velocity along it.
pub const PROFILE: [&str; 3] = [
    "velocity_x_A_per_fs",
    "velocity_y_A_per_fs",
    "velocity_z_A_per_fs",
];

/// The terms of one slab at one step of the velocity profile, summed
/// over the steps into the mass-weighted (barycentric) velocity of the
/// exchanged component: its momentum `momentum` (amu A/fs) over the mass
/// `mass` (amu).
pub fn profile_terms(mass: f64, momentum: f64) -> (f64, f64) {
    (momentum, mass)
}

/// The momentum flux `P / (2 A t)` of the momentum `exchanged` (amu
/// A/fs; the exchanged component) moved in `time` fs through the area
/// `area` (A^2, across the gradient), the velocity gradients of the two
/// halves `slopes` (1/fs: the exchange drives the velocity up towards the
/// sink in the first half, down in the second), the shear viscosity
/// `J / |dv/dz|` in mPa s and `shadow`, the summed shadow-energy change of
/// the swaps per particle in K (see [`exchange`]), with their column names.
pub fn result(
    exchanged: f64,
    time: f64,
    area: f64,
    slopes: (f64, f64),
    shadow: f64,
) -> (Vec<&'static str>, Vec<f64>) {
    let (rise, fall) = slopes;
    let gradient = 0.5 * (rise - fall);
    let flux = exchanged / (2.0 * area * time);
    // amu / (Angstrom fs) in Pa s, reported in mPa s.
    let eta = flux / gradient * units::AMU / (units::ANGSTROM * units::FS) * 1.0e3;
    (
        vec![
            "momentum_flux_amu_per_A_fs2",
            "gradient_first_half_per_fs",
            "gradient_second_half_per_fs",
            "viscosity_mPa_s",
            "swap_shadow_energy_change_K_per_particle",
        ],
        vec![flux, rise, fall, eta, shadow],
    )
}

/// Exchange the momentum component `c` (0, 1, 2: x, y, z) between the
/// particle of slab `source` with the largest positive velocity along it
/// and the particle of slab `sink` with the most negative (`slabs`: the
/// slab of every particle), as an elastic collision along `c`: `v' = 2
/// v_cm - v` for both, which keeps the total momentum and kinetic energy
/// for any two masses. Returns the momentum moved into the sink in amu
/// Angstrom / fs and the change of `Q` (K/fs^2, [`curvature_change`]):
/// velocity Verlet conserves the shadow energy `H + h^2/12 Q - h^2/24
/// sum F^2/m`, which the swap moves by `h^2/12` of it while it keeps `H`.
/// `(0, 0)`: a slab had no candidate.
pub fn exchange(
    sys: &mut System,
    slabs: &[usize],
    source: usize,
    sink: usize,
    c: usize,
) -> (f64, f64) {
    let mut fast: Option<usize> = None;
    let mut slow: Option<usize> = None;
    for (i, (p, &s)) in sys.particles.iter().zip(slabs).enumerate() {
        let v = p.velocity()[c];
        if s == source && v > 0.0 && fast.is_none_or(|j| v > sys.particles.get(j).velocity()[c]) {
            fast = Some(i);
        }
        if s == sink && v < 0.0 && slow.is_none_or(|j| v < sys.particles.get(j).velocity()[c]) {
            slow = Some(i);
        }
    }
    let (Some(i), Some(j)) = (fast, slow) else {
        return (0.0, 0.0);
    };
    let (mi, vi) = (
        sys.particles.get(i).mass(),
        sys.particles.get(i).velocity()[c],
    );
    let (mj, vj) = (
        sys.particles.get(j).mass(),
        sys.particles.get(j).velocity()[c],
    );
    let vcm = (mi * vi + mj * vj) / (mi + mj);
    let (mut new_i, mut new_j) = (
        sys.particles.get(i).velocity(),
        sys.particles.get(j).velocity(),
    );
    new_i[c] = 2.0 * vcm - vi;
    new_j[c] = 2.0 * vcm - vj;
    let dq = curvature_change(sys, [(i, new_i), (j, new_j)]);
    *sys.particles.get_mut(i).velocity_mut() = new_i;
    *sys.particles.get_mut(j).velocity_mut() = new_j;
    // What the source particle lost, the sink particle gained.
    (2.0 * mi * (vi - vcm), dq)
}

/// Exchange kinetic energy (the thermal conductivity): the particle of
/// slab `cold` with the largest kinetic energy and the particle of slab
/// `hot` with the smallest collide elastically, `v' = 2 v_cm - v` for both
/// (all three components), which keeps the total momentum and kinetic
/// energy for any two masses and swaps the two velocities for equal ones.
/// Returns the kinetic energy moved into `hot` in K and the change of `Q`
/// (K/fs^2, as [`exchange`]); `(0, 0)`: a slab had no particle.
pub fn exchange_heat(sys: &mut System, slabs: &[usize], hot: usize, cold: usize) -> (f64, f64) {
    let mut fast: Option<(usize, f64)> = None;
    let mut slow: Option<(usize, f64)> = None;
    for (i, (p, &s)) in sys.particles.iter().zip(slabs).enumerate() {
        let k = units::kinetic_kelvin(p.mass(), p.velocity());
        if s == cold && fast.is_none_or(|(_, kf)| k > kf) {
            fast = Some((i, k));
        }
        if s == hot && slow.is_none_or(|(_, ks)| k < ks) {
            slow = Some((i, k));
        }
    }
    let (Some((i, _)), Some((j, kj))) = (fast, slow) else {
        return (0.0, 0.0);
    };
    let (pi, pj) = (sys.particles.get(i), sys.particles.get(j));
    let (mi, mj, vi, vj) = (pi.mass(), pj.mass(), pi.velocity(), pj.velocity());
    let vcm: [f64; 3] = std::array::from_fn(|k| (mi * vi[k] + mj * vj[k]) / (mi + mj));
    let new_i: [f64; 3] = std::array::from_fn(|k| 2.0 * vcm[k] - vi[k]);
    let new_j: [f64; 3] = std::array::from_fn(|k| 2.0 * vcm[k] - vj[k]);
    let dq = curvature_change(sys, [(i, new_i), (j, new_j)]);
    *sys.particles.get_mut(i).velocity_mut() = new_i;
    *sys.particles.get_mut(j).velocity_mut() = new_j;
    // What the particle of the hot slab gained.
    (units::kinetic_kelvin(mj, new_j) - kj, dq)
}

/// Add `energy` (K) to the kinetic energy of `sys` by scaling the
/// velocity of every particle relative to the mean (mass-weighted)
/// velocity of its slab (`slabs`, `nslab` of them) by one factor `lambda =
/// sqrt(1 + energy / K_th)`, `K_th` the kinetic energy relative to the
/// slab means: every slab keeps its momentum, so the total momentum and
/// the velocity profile stay. The correction of a swap gives back minus
/// its shadow-energy change ([`exchange`]); the scaling moves `Q` by a
/// fraction of order `(h Omega_E)^2` of that.
///
/// # Panics
///
/// When `energy` removes more than the thermal kinetic energy.
pub fn give_back(sys: &mut System, slabs: &[usize], nslab: usize, energy: f64) {
    let mut sums = vec![[0.0; 4]; nslab];
    for (p, &s) in sys.particles.iter().zip(slabs) {
        let (m, v) = (p.mass(), p.velocity());
        let sum = &mut sums[s];
        sum[0] += m;
        for k in 0..3 {
            sum[k + 1] += m * v[k];
        }
    }
    let mean: Vec<[f64; 3]> = sums
        .iter()
        .map(|&[m, px, py, pz]| {
            if m > 0.0 {
                [px / m, py / m, pz / m]
            } else {
                [0.0; 3]
            }
        })
        .collect();
    let relative = |v: [f64; 3], u: [f64; 3]| [v[0] - u[0], v[1] - u[1], v[2] - u[2]];
    let thermal: f64 = sys
        .particles
        .iter()
        .zip(slabs)
        .map(|(p, &s)| units::kinetic_kelvin(p.mass(), relative(p.velocity(), mean[s])))
        .sum();
    let lambda = (1.0 + energy / thermal).sqrt();
    assert!(
        lambda.is_finite(),
        "Error MullerPlathe !!! The correction takes {energy} K of a thermal kinetic energy of {thermal} K"
    );
    for (i, &s) in slabs.iter().enumerate() {
        let mut p = sys.particles.get_mut(i);
        for (v, u) in p.velocity_mut().iter_mut().zip(mean[s]) {
            *v = u + lambda * (*v - u);
        }
    }
}

/// The change of `Q = sum over pairs (v_a - v_b) . W_ab . (v_a - v_b)`
/// (K/fs^2; `W_ab` the pair stiffness, [`stiffness`]) when the two
/// particles of `moved` take their new velocities: every pair of a moved
/// particle within its cut-off, the pair of the two once. `Q` is
/// `sum_ik v_i . grad_i grad_k U . v_k` of a pair potential (a
/// coordination penalty is left out).
fn curvature_change(sys: &System, moved: [(usize, [f64; 3]); 2]) -> f64 {
    let spacing = sys.particles.spacing();
    let velocity = |k: usize, new: bool| match moved.iter().find(|m| m.0 == k) {
        Some(&(_, v)) if new => v,
        _ => sys.particles.get(k).velocity(),
    };
    let mut dq = 0.0;
    for (n, &(a, _)) in moved.iter().enumerate() {
        let pa = sys.particles.get(a);
        for (b, pb) in sys.particles.iter().enumerate() {
            if b == a || (n == 1 && b == moved[0].0) {
                continue;
            }
            let pair = sys.pair_potentials.pair(pa.species(), pb.species());
            let d = fixed_displacement(pa.fixed(), pb.fixed(), spacing);
            let r2 = norm2(d);
            if r2 >= pair.cutoff() * pair.cutoff() {
                continue;
            }
            let (along, across) = stiffness(pair, r2);
            let form = |new: bool| {
                let (va, vb) = (velocity(a, new), velocity(b, new));
                let x = [va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]];
                let xd = dot(x, d);
                let xn2 = xd * xd / r2;
                along * xn2 + across * (dot(x, x) - xn2)
            };
            dq += form(true) - form(false);
        }
    }
    dq
}

/// The stiffness of a pair at the squared distance `r2` (A^2), in K/A^2:
/// `W = U'' n n + U'/r (1 - n n)`, returned as `(U'', U'/r)`. `U'` from
/// the pair virial, `U''` its central difference (one-sided at the
/// cut-off, where a shifted potential's force jumps), so any pair
/// potential serves.
fn stiffness(pair: PairRef<'_>, r2: f64) -> (f64, f64) {
    let r = r2.sqrt();
    let slope = |x: f64| -pair.virial_energy(x * x).0 / x;
    let h = 1e-5 * r;
    let curvature = if r + h < pair.cutoff() {
        (slope(r + h) - slope(r - h)) / (2.0 * h)
    } else {
        (slope(r) - slope(r - h)) / h
    };
    (curvature, slope(r) / r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{argon, ensemble};
    use crate::units::kinetic_kelvin;

    #[test]
    fn the_exchange_keeps_momentum_and_energy_for_unequal_masses() {
        let mut ens = ensemble(&[argon()], &[&[4]], 20.0, 87.3, 1);
        let sys = &mut ens.systems[0];
        // Slab 0: a fast and a slower argon; slab 1: a heavy particle
        // moving backwards and one moving forwards.
        let setup = [
            (39.948, [0.004, 0.001, 0.0]),
            (39.948, [0.002, 0.0, 0.0]),
            (131.29, [-0.003, 0.0, 0.002]),
            (131.29, [0.001, 0.0, 0.0]),
        ];
        let mut owned = sys.particles.to_vec();
        for (p, (m, v)) in owned.iter_mut().zip(setup) {
            (p.mass, p.velocity) = (m, v);
        }
        sys.particles = crate::system::ParticleStore::from_particles(owned, sys.box_.length());
        let momentum = |sys: &System| -> f64 {
            sys.particles
                .iter()
                .map(|p| p.mass() * p.velocity()[0])
                .sum()
        };
        let energy = |sys: &System| -> f64 {
            sys.particles
                .iter()
                .map(|p| kinetic_kelvin(p.mass(), p.velocity()))
                .sum()
        };
        let (p0, e0) = (momentum(sys), energy(sys));
        let (moved, _) = exchange(sys, &[0, 0, 1, 1], 0, 1, 0);
        assert!((momentum(sys) - p0).abs() < 1e-15);
        assert!((energy(sys) - e0).abs() < 1e-12 * e0);
        // The fastest of slab 0 and the most negative of slab 1 swapped;
        // the other two and the y, z components are untouched.
        let vcm = (39.948 * 0.004 - 131.29 * 0.003) / (39.948 + 131.29);
        assert!((sys.particles.get(0).velocity()[0] - (2.0 * vcm - 0.004)).abs() < 1e-15);
        assert!((sys.particles.get(2).velocity()[0] - (2.0 * vcm + 0.003)).abs() < 1e-15);
        assert_eq!(sys.particles.get(0).velocity()[1..], [0.001, 0.0]);
        assert_eq!(sys.particles.get(1).velocity(), [0.002, 0.0, 0.0]);
        assert_eq!(sys.particles.get(3).velocity(), [0.001, 0.0, 0.0]);
        let gained = 131.29 * (sys.particles.get(2).velocity()[0] + 0.003);
        assert!(moved > 0.0 && (moved - gained).abs() < 1e-15);
        // No forward particle in the source: nothing to exchange.
        assert_eq!(exchange(sys, &[1, 1, 0, 0], 1, 0, 0), (0.0, 0.0));
    }

    /// An argon-xenon Wang-Frenkel liquid (unequal masses, three pair
    /// kernels) off its lattice, with thermal velocities.
    fn wf_mixture() -> crate::system::Ensemble {
        use crate::potentials::ForceField;
        use crate::system::testing::{component, jitter, liquid_box};
        use rand_mt::Mt;
        let ar = component("Ar", 39.948, ForceField::wang_frenkel(119.8, 3.405, 6.81));
        let xe = component("Xe", 131.29, ForceField::wang_frenkel(229.0, 4.1, 8.2));
        let mut ens = ensemble(&[ar, xe], &[&[90, 18]], liquid_box(108), 100.0, 7);
        jitter(&mut ens, &mut Mt::new(3), 1.0);
        ens.init_velocities();
        ens
    }

    /// `Q` of box 1 of `ens` summed over every pair, with the exact
    /// curvature of the Wang-Frenkel potential.
    fn q_every_pair(ens: &crate::system::Ensemble) -> f64 {
        use crate::potentials::ForceField;
        use crate::system::displacement;
        let sys = &ens.systems[0];
        let mut q = 0.0;
        for a in 0..sys.particles.len() {
            for b in a + 1..sys.particles.len() {
                let (pa, pb) = (sys.particles.get(a), sys.particles.get(b));
                let ForceField::WangFrenkel(wf) = ForceField::combine(
                    &ens.components[pa.species()].force_field,
                    &ens.components[pb.species()].force_field,
                ) else {
                    unreachable!()
                };
                let d = displacement(pa.position(), pb.position(), sys.box_.length());
                let r = norm2(d).sqrt();
                if r >= wf.cutoff {
                    continue;
                }
                let slope = -wf.kernel().virial_energy(r * r).0 / r;
                let (va, vb) = (pa.velocity(), pb.velocity());
                let x = [va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]];
                let xn = dot(x, d) / r;
                q += wf.curvature(r) * xn * xn + slope / r * (dot(x, x) - xn * xn);
            }
        }
        q
    }

    fn kinetic(sys: &System) -> f64 {
        sys.particles
            .iter()
            .map(|p| kinetic_kelvin(p.mass(), p.velocity()))
            .sum()
    }

    #[test]
    fn the_swap_reports_the_change_of_q_over_every_pair() {
        // The two "slabs" interleave, so the swapped pair may be
        // neighbours. The change of Q the swap reports matches Q summed
        // over every pair before and after it.
        let mut ens = wf_mixture();
        let slabs: Vec<usize> = (0..ens.systems[0].particles.len()).map(|i| i % 2).collect();
        for _ in 0..3 {
            let before = q_every_pair(&ens);
            let (moved, dq) = exchange(&mut ens.systems[0], &slabs, 0, 1, 0);
            let exact = q_every_pair(&ens) - before;
            assert!(moved > 0.0 && exact.abs() > 0.0);
            assert!(
                (dq - exact).abs() < 1e-6 * exact.abs(),
                "reported {dq}, every pair {exact}"
            );
        }
    }

    #[test]
    fn the_correction_keeps_the_shadow_energy_through_a_swap() {
        // The shadow energy K + U + h^2/12 Q - h^2/24 sum F^2/m of velocity
        // Verlet: the swap keeps K, U and the forces but moves Q; giving
        // back h^2/12 of the change restores it up to the rescale's own
        // change of Q, a fraction (h Omega_E)^2 / 6 of it (2.5e-3 at 10 fs
        // in this stiff jittered lattice, 1e-4 at 2 fs).
        let h = 2.0;
        let mut ens = wf_mixture();
        let slabs: Vec<usize> = (0..ens.systems[0].particles.len()).map(|i| i % 3).collect();
        let shadow = |ens: &crate::system::Ensemble| {
            kinetic(&ens.systems[0]) + h * h / 12.0 * q_every_pair(ens)
        };
        for _ in 0..3 {
            let before = shadow(&ens);
            let (_, dq) = exchange(&mut ens.systems[0], &slabs, 0, 1, 0);
            let change = h * h / 12.0 * dq;
            assert!(change.abs() > 0.0);
            give_back(&mut ens.systems[0], &slabs, 3, -change);
            let left = shadow(&ens) - before;
            assert!(
                left.abs() < 1e-3 * change.abs(),
                "{change} K moved, {left} K left"
            );
        }
    }

    #[test]
    fn the_heat_exchange_keeps_momentum_and_energy_and_reports_q() {
        // Unequal masses (argon-xenon): the hottest particle of the cold
        // slab and the coldest of the hot slab collide elastically; the
        // energy moved into the hot slab is what its particle gained, and
        // the change of Q matches every pair. Interleaved slabs, so the
        // two may be neighbours.
        let mut ens = wf_mixture();
        let n = ens.systems[0].particles.len();
        let slabs: Vec<usize> = (0..n).map(|i| i % 2).collect();
        let momentum = |sys: &System| -> [f64; 3] {
            let mut p = [0.0; 3];
            for q in sys.particles.iter() {
                for (pk, v) in p.iter_mut().zip(q.velocity()) {
                    *pk += q.mass() * v;
                }
            }
            p
        };
        let slab_kinetic = |sys: &System, slab: usize| -> f64 {
            sys.particles
                .iter()
                .zip(&slabs)
                .filter(|&(_, &s)| s == slab)
                .map(|(p, _)| kinetic_kelvin(p.mass(), p.velocity()))
                .sum()
        };
        for _ in 0..3 {
            let sys = &ens.systems[0];
            let (p0, k0, hot0) = (momentum(sys), kinetic(sys), slab_kinetic(sys, 0));
            let q0 = q_every_pair(&ens);
            let (moved, dq) = exchange_heat(&mut ens.systems[0], &slabs, 0, 1);
            let sys = &ens.systems[0];
            assert!(moved > 0.0);
            assert!((kinetic(sys) - k0).abs() < 1e-9 * k0);
            assert!((slab_kinetic(sys, 0) - hot0 - moved).abs() < 1e-9 * k0);
            for (a, b) in momentum(sys).iter().zip(p0) {
                assert!((a - b).abs() < 1e-12, "{a} {b}");
            }
            let exact = q_every_pair(&ens) - q0;
            assert!((dq - exact).abs() < 1e-6 * exact.abs(), "{dq} {exact}");
        }
        // Equal masses: the two velocities swap.
        let mut ens = ensemble(&[argon()], &[&[4]], 20.0, 87.3, 1);
        let sys = &mut ens.systems[0];
        let setup = [
            [0.004, 0.001, 0.0],
            [0.001, 0.0, 0.0],
            [-0.003, 0.0, 0.002],
            [0.0005, 0.0, 0.0],
        ];
        let mut owned = sys.particles.to_vec();
        for (p, v) in owned.iter_mut().zip(setup) {
            p.velocity = v;
        }
        sys.particles = crate::system::ParticleStore::from_particles(owned, sys.box_.length());
        exchange_heat(sys, &[1, 1, 0, 0], 0, 1);
        for (i, j) in [(0, 3), (3, 0)] {
            for (a, b) in sys.particles.get(i).velocity().iter().zip(setup[j]) {
                assert!((a - b).abs() < 1e-18, "{i}: {a} {b}");
            }
        }
    }

    #[test]
    fn giving_back_keeps_every_slab_momentum() {
        let mut ens = wf_mixture();
        let sys = &mut ens.systems[0];
        let slabs: Vec<usize> = (0..sys.particles.len()).map(|i| i % 4).collect();
        let momenta = |sys: &System| {
            let mut p = [[0.0; 3]; 4];
            for (q, &s) in sys.particles.iter().zip(&slabs) {
                for (pk, v) in p[s].iter_mut().zip(q.velocity()) {
                    *pk += q.mass() * v;
                }
            }
            p
        };
        let (k0, p0) = (kinetic(sys), momenta(sys));
        give_back(sys, &slabs, 4, 2.5);
        assert!((kinetic(sys) - k0 - 2.5).abs() < 1e-9 * k0);
        for (a, b) in momenta(sys).iter().flatten().zip(p0.iter().flatten()) {
            assert!((a - b).abs() < 1e-12, "{a} {b}");
        }
        give_back(sys, &slabs, 4, -2.5);
        assert!((kinetic(sys) - k0).abs() < 1e-9 * k0);
    }
}
