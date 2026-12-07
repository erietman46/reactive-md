//! The tests of the moves together: the fixtures, the sampled pair
//! distribution against the exact one, AVBMC against the local moves
//! alone, and the running energy.

use super::*;
use crate::md::SiteModel;
use crate::md::molecule_testing::{no2, random};
use crate::md::molecules::random_orientation;
use crate::potentials::{KickAnchoredParams, NO2_EPSILON};
use crate::random::uniform;
use crate::system::norm2;
use std::f64::consts::PI;

/// The NO2 baseline cut at 1.5 sigma (plain Lennard-Jones from 1.2
/// sigma on), so that a box of 12 Angstrom holds every interacting
/// pair in the minimum image.
fn short_params() -> KickAnchoredParams {
    KickAnchoredParams {
        cutoff: 1.5 * NO2_SIGMA,
        ..KickAnchoredParams::no2_baseline()
    }
}

/// A weak toy bond: the NO2 geometry 10 epsilon deep, its barrier node
/// 0.1 epsilon above the lowest admissible one, so the moves make and
/// break it. The bond is narrow in the orientations of both molecules
/// (misaligned at the bond distance, the pair is some 200 epsilon up):
/// two molecules in a 12 A box are bonded 84% of the time at 100 K, 9%
/// at 125 K and 1% at 150 K (`exact_distance_bins`).
fn weak_params() -> KickAnchoredParams {
    let mut p = KickAnchoredParams {
        bond_depth: 10.0 * NO2_EPSILON,
        ..short_params()
    };
    p.barrier_energy = p.barrier_energy_min() + 0.1 * NO2_EPSILON;
    p
}

/// `n` NO2 molecules uniform in a cubic box of edge `box_len`, random
/// orientations.
pub(super) fn random_store(n: usize, box_len: f64, seed: u32) -> MoleculeStore {
    random_store_of(no2(), n, box_len, seed)
}

/// [`random_store`] of NO2 rods, for the hybrid move.
fn production_store(n: usize, box_len: f64, seed: u32) -> MoleculeStore {
    random_store_of(no2(), n, box_len, seed)
}

/// `n` molecules of `model` uniform in a cubic box of edge `box_len`,
/// random orientations.
fn random_store_of(model: SiteModel, n: usize, box_len: f64, seed: u32) -> MoleculeStore {
    let mut store = MoleculeStore::new([box_len; 3], vec![model]);
    store.insert_random(n, 0, &mut random(seed));
    store
}

/// The moves of `store` with the kernel `params` at `temperature`
/// with the orientation bias `kappa`.
fn moves_with(
    params: KickAnchoredParams,
    temperature: f64,
    kappa: f64,
    store: &MoleculeStore,
) -> MoleculeMc {
    let settings = MoleculeMcSettings {
        concentration: kappa,
        ..MoleculeMcSettings::no2(temperature)
    };
    MoleculeMc::new(KickAnchored::new(params).unwrap(), settings, store).unwrap()
}

/// The NO2 moves of `store` at `temperature` with the short kernel.
pub(super) fn no2_mc(store: &MoleculeStore, temperature: f64) -> MoleculeMc {
    moves_with(short_params(), temperature, 100.0, store)
}

/// The Gauss-Legendre rule of `n` points on (-1, 1): the nodes by Newton
/// iteration on the Legendre polynomial `P_n`, the weights `2 / ((1 -
/// x^2) P_n'(x)^2)`.
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    // P_n and P_n' at x by the three-term recurrence.
    let legendre = |x: f64| {
        let (mut p, mut previous) = (x, 1.0);
        for k in 1..n {
            let k = k as f64;
            (p, previous) = (((2.0 * k + 1.0) * x * p - k * previous) / (k + 1.0), p);
        }
        (p, n as f64 * (x * p - previous) / (x * x - 1.0))
    };
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            for _ in 0..100 {
                let (p, dp) = legendre(x);
                x -= p / dp;
                if (p / dp).abs() < 1e-15 {
                    break;
                }
            }
            let dp = legendre(x).1;
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The composite rule of `rule` on each panel between neighbouring
/// `edges`: the nodes and weights.
fn composite(edges: &[f64], rule: &[(f64, f64)]) -> Vec<(f64, f64)> {
    edges
        .windows(2)
        .flat_map(|w| {
            let (mid, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
            rule.iter().map(move |&(x, wt)| (mid + half * x, half * wt))
        })
        .collect()
}

/// `n` equal panels from `lo` to `hi`, both edges included.
fn even_edges(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|k| lo + (hi - lo) * k as f64 / n as f64)
        .collect()
}

/// The orientational average `g(R)` of `exp(-beta U)` of a pair at the
/// core distance `r`: with `R` along z, `n_i` at the polar angle
/// `theta_i` in the xz plane and `n_j` at `theta_j` and the azimuth
/// `phi`, `g = 1/(4 pi) int sin theta_i sin theta_j exp(-beta U)` over
/// `[0, pi]^3` (the azimuth of `n_i` and the mirror `phi -> -phi`
/// integrated out). The panels crowd where the anchors face (`theta_i
/// = 0`, `theta_j = pi`, `phi = 0`), where the bond is narrow.
struct OrientationalAverage {
    theta_i: Vec<(f64, f64)>,
    theta_j: Vec<(f64, f64)>,
    phi: Vec<(f64, f64)>,
}

impl OrientationalAverage {
    fn new() -> OrientationalAverage {
        let near_zero = [
            0.0, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.45, 0.7, 1.1, 1.7, 2.4, PI,
        ];
        let rule = gauss_legendre(6);
        let theta_i = composite(&near_zero, &rule);
        // The same panels mirrored about pi / 2: crowded at pi.
        let theta_j = theta_i.iter().map(|&(x, w)| (PI - x, w)).collect();
        let phi = composite(&[0.0, 0.1, 0.2, 0.4, 0.7, 1.1, 1.7, 2.4, PI], &rule);
        OrientationalAverage {
            theta_i,
            theta_j,
            phi,
        }
    }

    fn at(&self, kernel: &KickAnchored, beta: f64, r: f64) -> f64 {
        let a = kernel.anchor_offset();
        let mut sum = 0.0;
        for &(ti, wi) in &self.theta_i {
            let (si, ci) = ti.sin_cos();
            for &(tj, wj) in &self.theta_j {
                let (sj, cj) = tj.sin_cos();
                let mut inner = 0.0;
                for &(phi, wp) in &self.phi {
                    let (sp, cp) = phi.sin_cos();
                    let s = [a * (sj * cp - si), a * sj * sp, r + a * (cj - ci)];
                    inner += wp * (-beta * kernel.energy_sites([0.0, 0.0, r], s)).exp();
                }
                sum += wi * si * wj * sj * inner;
            }
        }
        sum / (4.0 * PI)
    }
}

/// The exact probabilities that the core-core distance of two molecules
/// in a cubic box of edge `box_len` lies between neighbouring `edges`
/// (from 0 to the cut-off), and beyond the cut-off (the last entry):
/// `P(bin) = int_bin 4 pi R^2 g(R) dR / Z`, `Z = V - 4 pi r_c^3 / 3 +
/// int_0^r_c 4 pi R^2 g(R) dR`. From `plain_lj` on `g` is the plain
/// Lennard-Jones Boltzmann factor.
fn exact_distance_bins(
    params: KickAnchoredParams,
    temperature: f64,
    box_len: f64,
    edges: &[f64],
) -> Vec<f64> {
    let kernel = KickAnchored::new(params).unwrap();
    let beta = 1.0 / temperature;
    let average = OrientationalAverage::new();
    let rule = gauss_legendre(8);
    let plain_lj = params.plain_lj_distance();
    let g = |r: f64| {
        if r >= plain_lj {
            (-beta * kernel.energy_rs(r, r)).exp()
        } else {
            average.at(&kernel, beta, r)
        }
    };
    let mut bins: Vec<f64> = edges
        .windows(2)
        .map(|w| {
            // Panels of at most 0.02 sigma: the bonded well is narrow in R.
            let panels = ((w[1] - w[0]) / (0.02 * NO2_SIGMA)).ceil() as usize;
            composite(&even_edges(w[0], w[1], panels), &rule)
                .into_iter()
                .map(|(r, wt)| wt * 4.0 * PI * r * r * g(r))
                .sum()
        })
        .collect();
    let rc = *edges.last().unwrap();
    bins.push(box_len.powi(3) - 4.0 / 3.0 * PI * rc.powi(3));
    let z: f64 = bins.iter().sum();
    bins.iter().map(|b| b / z).collect()
}

/// Per-trial averages in 20 consecutive blocks: their mean and its
/// standard error from the spread of the blocks.
struct BlockMeans {
    blocks: Vec<Vec<f64>>,
}

impl BlockMeans {
    const BLOCKS: usize = 20;

    fn mean_and_error(&self) -> (Vec<f64>, Vec<f64>) {
        let n = self.blocks.len() as f64;
        let bins = self.blocks[0].len();
        (0..bins)
            .map(|b| {
                let mean = self.blocks.iter().map(|v| v[b]).sum::<f64>() / n;
                let var = self
                    .blocks
                    .iter()
                    .map(|v| (v[b] - mean).powi(2))
                    .sum::<f64>()
                    / (n - 1.0);
                (mean, (var / n).sqrt())
            })
            .unzip()
    }
}

/// Run `trials` moves of `mc` on `store` after `burn_in` and average
/// the observable after every trial: `observe` gives the index (below
/// `len`) of the average it adds to and the value it adds (1 for a
/// histogram bin).
fn sample_means(
    mc: &mut MoleculeMc,
    store: &mut MoleculeStore,
    seed: u32,
    (burn_in, trials): (usize, usize),
    len: usize,
    observe: impl Fn(&MoleculeMc, &MoleculeStore) -> (usize, f64),
) -> BlockMeans {
    let mut rng = random(seed);
    for _ in 0..burn_in {
        mc.step(store, &mut rng);
    }
    let per_block = trials / BlockMeans::BLOCKS;
    let blocks = (0..BlockMeans::BLOCKS)
        .map(|_| {
            let mut sums = vec![0.0; len];
            for _ in 0..per_block {
                mc.step(store, &mut rng);
                let (k, value) = observe(mc, store);
                sums[k] += value / per_block as f64;
            }
            sums
        })
        .collect();
    BlockMeans { blocks }
}

/// Asserts that every sampled mean lies within four standard errors
/// (plus `slack`) of its expected value.
#[track_caller]
fn assert_within_errors(sampled: &BlockMeans, expected: &[f64], slack: f64, what: &str) {
    let (mean, error) = sampled.mean_and_error();
    for ((m, e), x) in mean.iter().zip(&error).zip(expected) {
        assert!(
            (m - x).abs() <= 4.0 * e + slack,
            "{what}: sampled {mean:?} +- {error:?}, expected {expected:?}"
        );
    }
}

#[test]
fn two_molecules_sample_the_exact_distance_distribution() {
    // The bins of the centre-centre distance: bonded (below R_in = 0.73
    // sigma), four shells up to the cut-off, and beyond it.
    let box_len = 12.0;
    let edges = [0.0, BONDED_RADIUS_SIGMA, 0.9, 1.1, 1.3, 1.5].map(|x| x * NO2_SIGMA);
    let bin = |_: &MoleculeMc, s: &MoleculeStore| {
        let r = norm2(s.core_displacement(0, 1)).sqrt();
        (edges.iter().take_while(|&&e| e <= r).count() - 1, 1.0)
    };
    // The NO2 bond with the biased in-move and the weak bond with the
    // uniform one, each at a temperature where the pair is bonded a good
    // part of the time; the AVBMC moves make and break the bond.
    for (params, temperature, kappa, what) in [
        (short_params(), 390.0, 100.0, "NO2, kappa 100"),
        (weak_params(), 100.0, 0.0, "weak bond, kappa 0"),
    ] {
        let exact = exact_distance_bins(params, temperature, box_len, &edges);
        assert!(
            (0.1..0.9).contains(&exact[0]),
            "{what}: bonded {}",
            exact[0]
        );
        let mut store = random_store(2, box_len, 1);
        let mut mc = moves_with(params, temperature, kappa, &store);
        mc.translation.max_step = 1.5;
        let sampled = sample_means(
            &mut mc,
            &mut store,
            7,
            (100_000, 4_000_000),
            exact.len(),
            bin,
        );
        // The slack covers the quadrature error.
        assert_within_errors(&sampled, &exact, 1e-3, what);
    }
}

#[test]
fn avbmc_and_the_local_moves_alone_agree_on_a_weak_bond() {
    // Six molecules with the weak bond, which the translations and the
    // axis rotations make and break by themselves: the dimer fraction
    // with these alone and with every move (AVBMC biased) from the same
    // start. (Twelve molecules need some 1e8 trials of the local moves
    // alone to agree: a slow cluster mode.)
    let mut start = random_store(6, 12.0, 2);
    let mut warm = moves_with(weak_params(), 125.0, 100.0, &start);
    let mut rng = random(5);
    for _ in 0..200_000 {
        warm.step(&mut start, &mut rng);
    }
    let fraction = |other_weight: f64, seed: u32| {
        let mut store = start.clone();
        let mut mc = moves_with(weak_params(), 125.0, 100.0, &store);
        mc.translation.max_step = 1.0;
        mc.reorientation.weight = other_weight;
        mc.avbmc_in.weight = other_weight;
        mc.avbmc_out.weight = other_weight;
        let sampled = sample_means(&mut mc, &mut store, seed, (0, 20_000_000), 1, |m, s| {
            (0, m.bonded_fraction(s))
        });
        if other_weight > 0.0 {
            assert!(mc.avbmc_in.accepted > 1000 && mc.avbmc_out.accepted > 1000);
        }
        sampled.mean_and_error()
    };
    let ((local, local_error), (avbmc, avbmc_error)) = (fraction(0.0, 11), fraction(0.25, 12));
    let error = local_error[0].hypot(avbmc_error[0]);
    assert!(local[0] > 0.03, "the test needs dimers: {local:?}");
    assert!(
        (local[0] - avbmc[0]).abs() <= 4.0 * error,
        "local {local:?} +- {local_error:?}, AVBMC {avbmc:?} +- {avbmc_error:?}"
    );
}

#[test]
fn avbmc_keeps_an_ideal_gas_uniform() {
    // At a temperature where every Boltzmann factor is 1 (but for core
    // overlaps of no measure) the molecules are independent and
    // uniform: each other molecule lies in the bonded region of
    // molecule 0 with the probability V_in / V, whatever the bias. The
    // AVBMC moves are as frequent as the local ones, which mix where the
    // biased in-moves are rarely accepted.
    let (n, box_len) = (12, 12.0_f64);
    let v_in = 4.0 / 3.0 * PI * (BONDED_RADIUS_SIGMA * NO2_SIGMA).powi(3);
    let exact = (n - 1) as f64 * v_in / box_len.powi(3);
    for kappa in [0.0, 10.0, 100.0] {
        let mut store = random_store(n, box_len, 3);
        let mut mc = moves_with(short_params(), 1e15, kappa, &store);
        (mc.avbmc_in.weight, mc.avbmc_out.weight) = (1.0, 1.0);
        let sampled = sample_means(&mut mc, &mut store, 4, (0, 4_000_000), 1, |m, s| {
            (0, m.bonded_count(s, 0) as f64)
        });
        assert_within_errors(&sampled, &[exact], 0.0, &format!("kappa {kappa}"));
    }
}

#[test]
fn the_running_energy_stays_the_full_recomputation() {
    let mut store = random_store(64, 20.0, 4);
    let mut mc = moves_with(weak_params(), 125.0, 100.0, &store);
    let mut rng = random(6);
    // Away from the overlaps of the random start, whose energies would
    // swamp the rounding of the running sum.
    for _ in 0..50_000 {
        mc.step(&mut store, &mut rng);
    }
    mc.refresh(&store);
    mc.reset_move_counts();
    for _ in 0..300_000 {
        mc.step(&mut store, &mut rng);
    }
    for m in [
        mc.translation,
        mc.rotation,
        mc.reorientation,
        mc.avbmc_in,
        mc.avbmc_out,
    ] {
        // The AVBMC moves are rarely accepted: the bond is narrow in the
        // orientations of both molecules.
        assert!(m.accepted > 20, "{m:?}");
    }
    let full = mc.total_energy(&store);
    assert!(
        (mc.energy() - full).abs() <= 1e-9 * full.abs(),
        "running {} full {full}",
        mc.energy()
    );
}

#[test]
fn the_selection_follows_the_weights() {
    let store = random_store(4, 12.0, 1);
    let mut mc = no2_mc(&store, 300.0);
    (mc.translation.weight, mc.rotation.weight) = (2.0, 1.0);
    mc.reorientation.weight = 0.5;
    (mc.avbmc_in.weight, mc.avbmc_out.weight) = (0.25, 0.25);
    mc.hybrid.weight = 0.5;
    let mut rng = random(8);
    let mut counts = [0.0; 6];
    let draws = 100_000;
    for _ in 0..draws {
        let k = match mc.select_move(&mut rng).unwrap() {
            MoleculeMove::Translation => 0,
            MoleculeMove::Rotation => 1,
            MoleculeMove::Reorientation => 2,
            MoleculeMove::AvbmcIn => 3,
            MoleculeMove::AvbmcOut => 4,
            MoleculeMove::Hybrid => 5,
        };
        counts[k] += 1.0 / f64::from(draws);
    }
    let weights = [2.0, 1.0, 0.5, 0.25, 0.25, 0.5];
    for (c, w) in counts.iter().zip(weights) {
        let want = w / 4.5;
        assert!((c - want).abs() < 0.005, "{counts:?}");
    }
    for m in [
        &mut mc.translation,
        &mut mc.rotation,
        &mut mc.reorientation,
        &mut mc.avbmc_in,
        &mut mc.avbmc_out,
        &mut mc.hybrid,
    ] {
        m.weight = 0.0;
    }
    assert_eq!(mc.select_move(&mut rng), None);
}

#[test]
fn avbmc_needs_a_partner_and_counts_a_move_without_a_candidate() {
    // One molecule: no target with a partner, nothing counted.
    let mut store = random_store(1, 12.0, 1);
    let mut mc = no2_mc(&store, 300.0);
    let mut rng = random(2);
    mc.move_in(&mut store, &mut rng);
    mc.move_out(&mut store, &mut rng);
    assert_eq!(mc.avbmc_in.attempted + mc.avbmc_out.attempted, 0);
    // Two molecules far apart: an out-move has no candidate and is
    // rejected; an in-move has one.
    let mut store = MoleculeStore::new([12.0; 3], vec![no2()]);
    let a = no2().rod_length;
    store.push([1.0; 3], [a, 0.0, 0.0], 0);
    store.push([7.0; 3], [0.0, a, 0.0], 0);
    let mut mc = no2_mc(&store, 300.0);
    mc.move_out(&mut store, &mut rng);
    assert_eq!((mc.avbmc_out.attempted, mc.avbmc_out.accepted), (1, 0));
    assert_eq!(mc.bonded_fraction(&store), 0.0);
}

#[test]
fn the_settings_are_checked() {
    let store = random_store(4, 12.0, 1);
    let kernel = KickAnchored::new(short_params()).unwrap();
    let good = MoleculeMcSettings::no2(300.0);
    let rejected = |settings: MoleculeMcSettings, store: &MoleculeStore, kernel: KickAnchored| {
        MoleculeMc::new(kernel, settings, store).unwrap_err()
    };
    for (settings, what) in [
        (
            MoleculeMcSettings {
                temperature: 0.0,
                ..good
            },
            "temperature",
        ),
        (
            MoleculeMcSettings {
                bonded_radius: f64::NAN,
                ..good
            },
            "bonded radius",
        ),
        (
            MoleculeMcSettings {
                concentration: -1.0,
                ..good
            },
            "concentration",
        ),
        (
            MoleculeMcSettings {
                target_acceptance: 1.0,
                ..good
            },
            "target acceptance",
        ),
        (
            MoleculeMcSettings {
                bonded_radius: 6.0,
                ..good
            },
            "half the box",
        ),
    ] {
        let message = rejected(settings, &store, kernel);
        assert!(
            message.starts_with("Error MoleculeMc !!!") && message.contains(what),
            "{message}"
        );
    }
    // The full NO2 cut-off of 2.5 sigma does not fit a 12 A box.
    assert!(rejected(good, &store, KickAnchored::no2_baseline()).contains("twice the cutoff"));
    let mut mixed = MoleculeStore::new([12.0; 3], vec![no2(), SiteModel::rod(46.0, 0.65)]);
    mixed.push([1.0; 3], [no2().rod_length, 0.0, 0.0], 0);
    mixed.push([6.0; 3], [1.3, 0.0, 0.0], 1);
    assert!(rejected(good, &mixed, kernel).contains("another species"));
}

/// The points of `cells^3` cubic unit cells with the `basis` (in cell
/// edges) filling a box of edge `box_len`.
fn lattice(cells: usize, basis: &[[f64; 3]], box_len: f64) -> Vec<[f64; 3]> {
    let edge = box_len / cells as f64;
    (0..cells.pow(3))
        .flat_map(|c| {
            let cell = [c / (cells * cells), c / cells % cells, c % cells].map(|x| x as f64);
            basis
                .iter()
                .map(move |b| std::array::from_fn(|k| (cell[k] + b[k] + 0.25) * edge))
        })
        .collect()
}

/// 256 NO2 molecules at `rho sigma^3 = 0.4`: all monomers on an fcc
/// lattice, or 128 dimers on a bcc lattice, their anchors facing at the
/// on-axis bond minimum `r_b` along a random axis. Random orientations.
fn no2_fluid(dimers: bool, seed: u32) -> MoleculeStore {
    let box_len = (256.0 / 0.4_f64).cbrt() * NO2_SIGMA;
    let mut store = MoleculeStore::new([box_len; 3], vec![no2()]);
    let mut rng = random(seed);
    let a = no2().rod_length;
    if dimers {
        let bond = KickAnchoredParams::no2_baseline().bond_length;
        for centre in lattice(4, &[[0.0; 3], [0.5; 3]], box_len) {
            let n = random_orientation(&mut rng);
            for sign in [-1.0, 1.0] {
                let core = std::array::from_fn(|k| centre[k] + sign * 0.5 * bond * n[k]);
                store.push(core, n.map(|x| -sign * a * x), 0);
            }
        }
    } else {
        let fcc = [[0.0; 3], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]];
        for core in lattice(4, &fcc, box_len) {
            store.push(core, random_orientation(&mut rng).map(|x| a * x), 0);
        }
    }
    store
}

#[test]
#[ignore = "the NO2 study (a minute in release): cargo test --release -- --ignored --nocapture no2_dimer"]
fn no2_dimer_fraction_converges_from_monomers_and_dimers() {
    use std::time::Instant;
    let temperature = 300.0;
    let (equilibration, production) = (5_000, 10_000);
    let mut finals = Vec::new();
    for (dimers, what) in [(false, "all monomers"), (true, "all dimers")] {
        let mut store = no2_fluid(dimers, 3);
        let mut mc = MoleculeMc::new(
            KickAnchored::no2_baseline(),
            MoleculeMcSettings::no2(temperature),
            &store,
        )
        .unwrap();
        let mut rng = random(17);
        let n = store.len();
        let started = Instant::now();
        let mut trace = Vec::new();
        let mut sum = (0.0, 0.0);
        for cycle in 0..equilibration + production {
            for _ in 0..n {
                mc.step(&mut store, &mut rng);
            }
            if cycle < equilibration {
                mc.adjust_steps();
            } else if cycle == equilibration {
                mc.reset_move_counts();
            }
            let fraction = mc.bonded_fraction(&store);
            if cycle % 100 == 0 || cycle < 100 && cycle % 10 == 0 {
                trace.push((cycle, fraction, mc.energy() / n as f64));
            }
            if cycle >= equilibration + production / 2 {
                sum = (sum.0 + fraction, sum.1 + 1.0);
            }
        }
        let per_trial = started.elapsed().as_secs_f64() / ((equilibration + production) * n) as f64;
        eprintln!("{what}: (cycle, dimer fraction, U/N K) {trace:?}");
        eprintln!(
            "{what}: acceptance translation {:.3} (step {:.3} A) rotation {:.3} (step {:.3} rad) reorientation {:.2e} in {:.2e} out {:.2e}; {:.2} us per trial",
            mc.translation.acceptance(),
            mc.translation.max_step,
            mc.rotation.acceptance(),
            mc.rotation.max_step,
            mc.reorientation.acceptance(),
            mc.avbmc_in.acceptance(),
            mc.avbmc_out.acceptance(),
            per_trial * 1e6
        );
        for mv in [
            MoleculeMove::Translation,
            MoleculeMove::Rotation,
            MoleculeMove::Reorientation,
            MoleculeMove::AvbmcIn,
            MoleculeMove::AvbmcOut,
        ] {
            let started = Instant::now();
            for _ in 0..100_000 {
                mc.attempt(mv, &mut store, &mut rng);
            }
            eprintln!("{mv:?}: {:.2} us", started.elapsed().as_secs_f64() * 10.0);
        }
        let full = mc.total_energy(&store);
        assert!((mc.energy() - full).abs() <= 1e-9 * full.abs());
        finals.push(sum.0 / sum.1);
    }
    eprintln!("dimer fraction, second half of the production: {finals:?}");
    assert!((finals[0] - finals[1]).abs() < 0.03, "{finals:?}");
}

#[test]
fn the_cells_and_the_loop_over_all_molecules_agree() {
    // A box of four cells per axis: the stencil covers 42% of it.
    // The energies of trial places and the bonded counts first, then the
    // same run with and without the cells: the same moves accepted, as
    // the energies differ only in the order of their sums.
    let mut store = random_store(400, 24.0, 7);
    let mut cells = moves_with(weak_params(), 150.0, 10.0, &store);
    assert!(cells.cells.is_some());
    let mut all = cells.clone();
    all.cells = None;
    let mut rng = random(9);
    for i in 0..store.len() {
        let core = store.lattice_point(store.length().map(|l| uniform(&mut rng) * l));
        let bond = store.bonds()[(i + 1) % store.len()];
        let (a, b) = (
            cells.energy_at(&store, i, core, bond),
            all.energy_at(&store, i, core, bond),
        );
        assert!((a - b).abs() <= 1e-12 * a.abs().max(1.0), "{i}: {a} vs {b}");
        assert_eq!(cells.bonded_count(&store, i), all.bonded_count(&store, i));
    }
    let mut other = store.clone();
    let (mut rng_cells, mut rng_all) = (random(10), random(10));
    for _ in 0..200_000 {
        cells.step(&mut store, &mut rng_cells);
        all.step(&mut other, &mut rng_all);
    }
    assert_eq!(store.cores(), other.cores());
    assert_eq!(store.bonds(), other.bonds());
    // Some dozens of AVBMC moves accepted, with the partners from the
    // cells.
    for m in [
        cells.translation,
        cells.rotation,
        cells.avbmc_in,
        cells.avbmc_out,
    ] {
        assert!(m.accepted > 20, "{m:?}");
    }
    assert_eq!(
        [cells.avbmc_in.accepted, cells.avbmc_out.accepted],
        [all.avbmc_in.accepted, all.avbmc_out.accepted]
    );
    // The cells followed the moves: a rebuild finds the same partners.
    let mut rebuilt = cells.clone();
    rebuilt.refresh(&store);
    assert_eq!(rebuilt.cells, cells.cells);
}

#[test]
#[ignore = "timing (a minute in release): cargo test --release -- --ignored --nocapture per_move_cost"]
fn per_move_cost() {
    // The cost of each move on NO2 at rho* = 0.4 and 300 K after a short
    // warm-up from the random start, with the cell list and with the
    // loop over all molecules; rough on a busy machine.
    use crate::md::molecule_testing::no2_fluid;
    use std::time::Instant;
    for n in [256, 2048] {
        let (mut store, _) = no2_fluid(n, 0.4, 300.0, 3);
        let mut mc = MoleculeMc::new(
            KickAnchored::no2_baseline(),
            MoleculeMcSettings::no2(300.0),
            &store,
        )
        .unwrap();
        let mut rng = random(5);
        for _ in 0..20 * n {
            mc.step(&mut store, &mut rng);
        }
        for with_cells in [true, false] {
            let mut mc = mc.clone();
            if !with_cells {
                mc.cells = None;
            }
            let mut store = store.clone();
            let trials = 5_000;
            let mut costs = Vec::new();
            for mv in [
                MoleculeMove::Translation,
                MoleculeMove::Rotation,
                MoleculeMove::Reorientation,
                MoleculeMove::AvbmcIn,
                MoleculeMove::AvbmcOut,
            ] {
                let started = Instant::now();
                for _ in 0..trials {
                    mc.attempt(mv, &mut store, &mut rng);
                }
                let us = started.elapsed().as_secs_f64() * 1e6 / f64::from(trials);
                costs.push(format!("{mv:?} {us:.2} us"));
            }
            let started = Instant::now();
            let fraction = mc.bonded_fraction(&store);
            let fraction_ms = started.elapsed().as_secs_f64() * 1e3;
            eprintln!(
                "N = {n}, cells {with_cells}: {}; bonded fraction {fraction:.3} in {fraction_ms:.2} ms",
                costs.join(", ")
            );
        }
    }
}

/// `mc` with every move off but the hybrid one, of `steps` time steps
/// of `dt` fs.
fn hybrid_only(mc: &mut MoleculeMc, dt: f64, steps: usize) {
    for m in [
        &mut mc.translation,
        &mut mc.rotation,
        &mut mc.reorientation,
        &mut mc.avbmc_in,
        &mut mc.avbmc_out,
    ] {
        m.weight = 0.0;
    }
    mc.hybrid.weight = 1.0;
    mc.hybrid.max_step = dt;
    mc.hybrid_length = TrajectoryLength::Fixed(steps);
}

#[test]
fn hybrid_velocities_are_boltzmann_on_the_constrained_degrees_of_freedom() {
    // No rescaling: the mean kinetic energy is (5 N - 3) T / 2, every
    // relative site velocity is perpendicular to its bond and the total
    // momentum is zero.
    let (n, temperature, draws) = (8, 300.0, 4000);
    let mut store = production_store(n, 12.0, 2);
    let mut rng = random(3);
    let mut sum = 0.0;
    for _ in 0..draws {
        store.draw_velocities(temperature, &mut rng);
        sum += store.kinetic_energy() / f64::from(draws);
        for i in 0..n {
            let u: [f64; 3] =
                std::array::from_fn(|k| store.velocity_a(i)[k] - store.velocity_b(i)[k]);
            let d = store.bonds()[i];
            assert!((u[0] * d[0] + u[1] * d[1] + u[2] * d[2]).abs() < 1e-12);
        }
        assert!(norm2(store.total_momentum()) < 1e-20);
    }
    let want = 0.5 * (5 * n - 3) as f64 * temperature;
    // The kinetic energy has the spread sqrt((5 N - 3) / 2) T.
    let error = (0.5 * (5 * n - 3) as f64).sqrt() * temperature / f64::from(draws).sqrt();
    assert!(
        (sum - want).abs() < 4.0 * error,
        "{sum} vs {want} +- {error}"
    );
}

#[test]
fn a_rejected_hybrid_trial_puts_the_store_back_and_leaves_no_velocity() {
    // A time step far too long: every trial fails (the constraint or the
    // energy) and the store stays as it was.
    let mut store = production_store(16, 14.0, 4);
    let mut mc = moves_with(weak_params(), 150.0, 0.0, &store);
    let mut rng = random(5);
    for _ in 0..2000 {
        mc.step(&mut store, &mut rng);
    }
    hybrid_only(&mut mc, 5000.0, 10);
    mc.refresh(&store);
    let (before, energy) = (store.clone(), mc.energy());
    for _ in 0..20 {
        mc.step(&mut store, &mut rng);
    }
    assert_eq!((mc.hybrid.attempted, mc.hybrid.accepted), (20, 0));
    assert_eq!(store.cores(), before.cores());
    assert_eq!(store.bonds(), before.bonds());
    assert_eq!(mc.energy(), energy);
    assert!(
        (0..store.len())
            .all(|i| store.velocity_a(i) == [0.0; 3] && store.velocity_b(i) == [0.0; 3])
    );
}

#[test]
fn hybrid_trials_keep_the_running_energy_and_the_cells_exact() {
    // Hybrid trials mixed with the other moves: some accepted, some not,
    // and after them the running energy is the full recomputation and
    // the cells those of a rebuild.
    let mut store = production_store(64, 20.0, 4);
    let mut mc = moves_with(weak_params(), 125.0, 100.0, &store);
    let mut rng = random(6);
    for _ in 0..20_000 {
        mc.step(&mut store, &mut rng);
    }
    mc.refresh(&store);
    mc.hybrid.weight = 0.03;
    // Steps long enough for some trajectories to fail the energy test.
    mc.hybrid.max_step = 12.0;
    mc.hybrid_length = TrajectoryLength::Fixed(20);
    for _ in 0..20_000 {
        mc.step(&mut store, &mut rng);
    }
    let m = mc.hybrid;
    assert!(
        m.attempted > 100 && m.accepted > 20 && m.accepted < m.attempted,
        "{m:?}"
    );
    let full = mc.total_energy(&store);
    assert!(
        (mc.energy() - full).abs() <= 1e-9 * full.abs(),
        "running {} full {full}",
        mc.energy()
    );
    let mut rebuilt = mc.clone();
    rebuilt.refresh(&store);
    assert_eq!(rebuilt.cells, mc.cells);
}

#[test]
fn the_hybrid_step_stops_at_the_thermal_turn() {
    // One molecule alone: every trial is accepted, so the step grows
    // until the cap, where a thermal rotor turns 0.25 rad per step.
    let mut store = production_store(1, 12.0, 1);
    let mut mc = moves_with(short_params(), 300.0, 0.0, &store);
    hybrid_only(&mut mc, 1.0, 1);
    let mut rng = random(2);
    for _ in 0..30 {
        for _ in 0..=crate::moves::hybrid_mc::HYBRID_MIN_TRIALS {
            mc.step(&mut store, &mut rng);
        }
        mc.adjust_steps();
    }
    let model = no2();
    let omega = std::f64::consts::SQRT_2
        * crate::units::thermal_velocity(300.0, model.reduced_mass())
        / model.rod_length;
    let cap = MAX_THERMAL_TURN / omega;
    assert_eq!(mc.hybrid.max_step, cap);
    // About 71 fs for the NO2 rod (I = m l^2, l = sigma / 4).
    assert!((65.0..77.0).contains(&cap), "{cap}");
}

#[test]
#[ignore = "statistical (5 s in release): cargo test --release -- --ignored hybrid_moves_alone_sample"]
fn hybrid_moves_alone_sample_the_exact_distance_distribution() {
    // The hybrid move alone on two molecules with the weak bond at 200 K,
    // where the pair is not bonded (the bond, narrow in both
    // orientations, is too rare to find and, once found, too deep to
    // leave in 200 000 trials: the AVBMC moves do that), but samples the
    // barrier, the outer well and the anisotropic LJ shell.
    let box_len = 12.0;
    let edges = [0.0, BONDED_RADIUS_SIGMA, 0.9, 1.1, 1.3, 1.5].map(|x| x * NO2_SIGMA);
    let bin = |_: &MoleculeMc, s: &MoleculeStore| {
        let r = norm2(s.core_displacement(0, 1)).sqrt();
        (edges.iter().take_while(|&&e| e <= r).count() - 1, 1.0)
    };
    let temperature = 200.0;
    let exact = exact_distance_bins(weak_params(), temperature, box_len, &edges);
    let mut store = production_store(2, box_len, 1);
    let mut mc = moves_with(weak_params(), temperature, 0.0, &store);
    hybrid_only(&mut mc, 20.0, 100);
    let sampled = sample_means(&mut mc, &mut store, 7, (2_000, 200_000), exact.len(), bin);
    assert!(mc.hybrid.acceptance() < 1.0);
    assert_within_errors(&sampled, &exact, 1e-3, "hybrid alone, weak bond");
}

#[test]
#[ignore = "statistical (15 s in release): cargo test --release -- --ignored hybrid_and_avbmc_sample"]
fn hybrid_and_avbmc_sample_the_exact_distance_distribution() {
    // The NO2 bond at 390 K with every move: the AVBMC moves make and
    // break the bond, the hybrid trajectories move the pair.
    let box_len = 12.0;
    let edges = [0.0, BONDED_RADIUS_SIGMA, 0.9, 1.1, 1.3, 1.5].map(|x| x * NO2_SIGMA);
    let bin = |_: &MoleculeMc, s: &MoleculeStore| {
        let r = norm2(s.core_displacement(0, 1)).sqrt();
        (edges.iter().take_while(|&&e| e <= r).count() - 1, 1.0)
    };
    let temperature = 390.0;
    let exact = exact_distance_bins(short_params(), temperature, box_len, &edges);
    let mut store = production_store(2, box_len, 1);
    let mut mc = moves_with(short_params(), temperature, 100.0, &store);
    mc.translation.max_step = 1.5;
    mc.hybrid.weight = 0.25;
    mc.hybrid.max_step = 5.0;
    mc.hybrid_length = TrajectoryLength::Fixed(20);
    let sampled = sample_means(
        &mut mc,
        &mut store,
        7,
        (100_000, 2_000_000),
        exact.len(),
        bin,
    );
    let m = mc.hybrid;
    assert!(m.accepted > 1000 && m.accepted < m.attempted, "{m:?}");
    assert_within_errors(&sampled, &exact, 1e-3, "hybrid with AVBMC, NO2");
}
