//! The tests of the moves together: the fixtures, the sampled pair
//! distribution against the exact one, AVBMC against the local moves
//! alone, and the running energy.

use super::*;
use crate::md::MonomerModel;
use crate::md::molecule_testing::{monomer, random};
use crate::md::molecules::random_orientation;
use crate::potentials::{MODEL_EPSILON, MODEL_SIGMA, PatchyLjParams};
use crate::random::uniform;
use crate::system::norm2;
use std::f64::consts::PI;

/// The PatchyLJ model `w_1 = -3`, `Delta W = 7` cut at 1.5 sigma (plain
/// Lennard-Jones from its bond reach, 2^(1/6) sigma, on), so that a box
/// of 12 Angstrom holds every interacting pair in the minimum image.
fn short_params() -> PatchyLjParams {
    PatchyLjParams {
        cutoff: 1.5 * MODEL_SIGMA,
        ..PatchyLjParams::model(-3.0, 7.0).unwrap()
    }
}

/// The temperature in K at which two molecules of [`short_params`] in a
/// 12 A box are bonded about 14% of the time (`k_B T = epsilon`, the
/// design temperature: `K` = 2.69 sigma^3).
const SHORT_T: f64 = MODEL_EPSILON;

/// A weaker bond of a wide patch (`theta_max` = 65 degrees, `dtheta` =
/// 10, `epsilon_b` = 4 epsilon, `u_h` = -0.4 epsilon, 0.28 epsilon above
/// the core minimum of the cut at 1.5 sigma) cut at 1.5 sigma
/// like [`short_params`], at [`WEAK_T`]: the PMF barrier is 3.3 `k_B T`
/// (the narrow patches of the models cost 6 `k_B T` of orientational
/// entropy alone), two molecules in a 12 A box are bonded about 14% of
/// the time, and the local moves make and break the bond.
fn weak_params() -> PatchyLjParams {
    PatchyLjParams {
        cutoff: 1.5 * MODEL_SIGMA,
        patch_angle: 65.0,
        patch_width: 10.0,
        bond_epsilon: 4.0 * MODEL_EPSILON,
        barrier_energy: -0.4 * MODEL_EPSILON,
        ..PatchyLjParams::model(-3.0, 7.0).unwrap()
    }
}

/// The temperature of [`weak_params`] in K (`k_B T = 0.7 epsilon`).
const WEAK_T: f64 = 0.7 * MODEL_EPSILON;

/// `n` model monomers uniform in a cubic box of edge `box_len`, random
/// orientations.
pub(super) fn random_store(n: usize, box_len: f64, seed: u32) -> MoleculeStore {
    random_store_of(monomer(), n, box_len, seed)
}

/// `n` monomers of `model` uniform in a cubic box of edge `box_len`,
/// random orientations.
fn random_store_of(model: MonomerModel, n: usize, box_len: f64, seed: u32) -> MoleculeStore {
    let mut store = MoleculeStore::new([box_len; 3], vec![model]);
    store.insert_random(n, 0, &mut random(seed));
    store
}

/// The moves of `store` with the kernel `params` at `temperature`
/// with the orientation bias `kappa`.
fn moves_with(
    params: PatchyLjParams,
    temperature: f64,
    kappa: f64,
    store: &MoleculeStore,
) -> MoleculeMc {
    let kernel = PatchyLj::new(params).unwrap();
    let settings = MoleculeMcSettings {
        concentration: kappa,
        ..MoleculeMcSettings::of(&kernel, temperature)
    };
    MoleculeMc::new(kernel, settings, store).unwrap()
}

/// The moves of `store` at `temperature` with the short kernel.
pub(super) fn monomer_mc(store: &MoleculeStore, temperature: f64) -> MoleculeMc {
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
/// core distance `r`. The PatchyLJ energy depends on the orientations
/// through the cosines `c_i = e_i . R^` and `c_j = -e_j . R^` alone, each
/// uniform on `[-1, 1]` for uniform orientations: `g = 1/4 int int
/// exp(-beta U) dc_i dc_j`. The panels split at the ends `c_out`, `c_in`
/// of the angular switch, where the integrand has its kinks.
struct OrientationalAverage {
    cosines: Vec<(f64, f64)>,
}

impl OrientationalAverage {
    fn new(kernel: &PatchyLj) -> OrientationalAverage {
        let p = kernel.params();
        let deg = PI / 180.0;
        let c_out = ((p.patch_angle + p.patch_width) * deg).cos();
        let c_in = ((p.patch_angle - p.patch_width).max(0.0) * deg).cos();
        let mut edges = vec![-1.0, c_out];
        edges.extend(even_edges(c_out, c_in, 8).into_iter().skip(1));
        edges.push(1.0);
        OrientationalAverage {
            cosines: composite(&edges, &gauss_legendre(6)),
        }
    }

    fn at(&self, kernel: &PatchyLj, beta: f64, r: f64) -> f64 {
        let mut sum = 0.0;
        for &(ci, wi) in &self.cosines {
            let e_i = [(1.0 - ci * ci).sqrt(), 0.0, ci];
            for &(cj, wj) in &self.cosines {
                let e_j = [0.0, (1.0 - cj * cj).sqrt(), -cj];
                sum += wi * wj * (-beta * kernel.energy([0.0, 0.0, r], e_i, e_j)).exp();
            }
        }
        sum / 4.0
    }
}

/// The exact probabilities that the core-core distance of two molecules
/// in a cubic box of edge `box_len` lies between neighbouring `edges`
/// (from 0 to the cut-off), and beyond the cut-off (the last entry):
/// `P(bin) = int_bin 4 pi R^2 g(R) dR / Z`, `Z = V - 4 pi r_c^3 / 3 +
/// int_0^r_c 4 pi R^2 g(R) dR`. From the bond reach on `g` is the plain
/// Lennard-Jones Boltzmann factor.
fn exact_distance_bins(
    params: PatchyLjParams,
    temperature: f64,
    box_len: f64,
    edges: &[f64],
) -> Vec<f64> {
    let kernel = PatchyLj::new(params).unwrap();
    let beta = 1.0 / temperature;
    let average = OrientationalAverage::new(&kernel);
    let rule = gauss_legendre(8);
    let plain_lj = params.bond_reach();
    let g = |r: f64| {
        if r >= plain_lj {
            // Patches turned away: the core alone.
            (-beta * kernel.energy([0.0, 0.0, r], [0.0, 0.0, -1.0], [0.0, 0.0, 1.0])).exp()
        } else {
            average.at(&kernel, beta, r)
        }
    };
    let mut bins: Vec<f64> = edges
        .windows(2)
        .map(|w| {
            // Panels of at most 0.02 sigma: the bonded well is narrow in R.
            let panels = ((w[1] - w[0]) / (0.02 * MODEL_SIGMA)).ceil() as usize;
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
    // The bins of the centre-centre distance: bonded (below R_in, the
    // bond criterion), four shells up to the cut-off, and beyond it.
    let box_len = 12.0;
    // The model bond with the biased in-move and the weak bond
    // with the uniform one, each at a temperature where the pair is
    // bonded a good part of the time; the AVBMC moves make and break the
    // bond.
    for (params, temperature, kappa, what) in [
        (
            short_params(),
            SHORT_T,
            100.0,
            "model W1=-3,DW=7, kappa 100",
        ),
        (weak_params(), WEAK_T, 0.0, "weak bond, kappa 0"),
    ] {
        let edges =
            [params.bond_cutoff / MODEL_SIGMA, 1.1, 1.2, 1.35, 1.5].map(|x| x * MODEL_SIGMA);
        let edges = [&[0.0][..], &edges].concat();
        let bin = |_: &MoleculeMc, s: &MoleculeStore| {
            let r = norm2(s.core_displacement(0, 1)).sqrt();
            (edges.iter().take_while(|&&e| e <= r).count() - 1, 1.0)
        };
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
    let mut warm = moves_with(weak_params(), WEAK_T, 100.0, &start);
    let mut rng = random(5);
    for _ in 0..200_000 {
        warm.step(&mut start, &mut rng);
    }
    let fraction = |other_weight: f64, seed: u32| {
        let mut store = start.clone();
        let mut mc = moves_with(weak_params(), WEAK_T, 100.0, &store);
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
    let v_in = 4.0 / 3.0 * PI * short_params().bond_cutoff.powi(3);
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
    let mut mc = moves_with(weak_params(), WEAK_T, 100.0, &store);
    let mut rng = random(6);
    // Away from the overlaps of the random start, whose energies would
    // swamp the rounding of the running sum.
    for _ in 0..50_000 {
        mc.step(&mut store, &mut rng);
    }
    mc.refresh(&store);
    mc.reset_move_counts();
    for _ in 0..800_000 {
        mc.step(&mut store, &mut rng);
    }
    for m in [
        mc.translation,
        mc.rotation,
        mc.reorientation,
        mc.avbmc_in,
        mc.avbmc_out,
    ] {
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
    let mut mc = monomer_mc(&store, 300.0);
    (mc.translation.weight, mc.rotation.weight) = (2.0, 1.0);
    mc.reorientation.weight = 0.5;
    (mc.avbmc_in.weight, mc.avbmc_out.weight) = (0.25, 0.25);
    let mut rng = random(8);
    let mut counts = [0.0; 5];
    let draws = 100_000;
    for _ in 0..draws {
        let k = match mc.select_move(&mut rng).unwrap() {
            MoleculeMove::Translation => 0,
            MoleculeMove::Rotation => 1,
            MoleculeMove::Reorientation => 2,
            MoleculeMove::AvbmcIn => 3,
            MoleculeMove::AvbmcOut => 4,
        };
        counts[k] += 1.0 / f64::from(draws);
    }
    let weights = [2.0, 1.0, 0.5, 0.25, 0.25];
    for (c, w) in counts.iter().zip(weights) {
        let want = w / 4.0;
        assert!((c - want).abs() < 0.005, "{counts:?}");
    }
    for m in [
        &mut mc.translation,
        &mut mc.rotation,
        &mut mc.reorientation,
        &mut mc.avbmc_in,
        &mut mc.avbmc_out,
    ] {
        m.weight = 0.0;
    }
    assert_eq!(mc.select_move(&mut rng), None);
}

#[test]
fn avbmc_needs_a_partner_and_counts_a_move_without_a_candidate() {
    // One molecule: no target with a partner, nothing counted.
    let mut store = random_store(1, 12.0, 1);
    let mut mc = monomer_mc(&store, 300.0);
    let mut rng = random(2);
    mc.move_in(&mut store, &mut rng);
    mc.move_out(&mut store, &mut rng);
    assert_eq!(mc.avbmc_in.attempted + mc.avbmc_out.attempted, 0);
    // Two molecules far apart: an out-move has no candidate and is
    // rejected; an in-move has one.
    let mut store = MoleculeStore::new([12.0; 3], vec![monomer()]);
    store.push([1.0; 3], [1.0, 0.0, 0.0], 0);
    store.push([7.0; 3], [0.0, 1.0, 0.0], 0);
    let mut mc = monomer_mc(&store, 300.0);
    mc.move_out(&mut store, &mut rng);
    assert_eq!((mc.avbmc_out.attempted, mc.avbmc_out.accepted), (1, 0));
    assert_eq!(mc.bonded_fraction(&store), 0.0);
}

#[test]
fn the_settings_are_checked() {
    let store = random_store(4, 12.0, 1);
    let kernel = PatchyLj::new(short_params()).unwrap();
    let good = MoleculeMcSettings::of(&kernel, 300.0);
    let rejected = |settings: MoleculeMcSettings, store: &MoleculeStore, kernel: PatchyLj| {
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
    // The full cut-off of 2.5 sigma does not fit a 12 A box.
    assert!(
        rejected(good, &store, PatchyLj::model(-3.0, 7.0).unwrap()).contains("twice the cutoff")
    );
    let mut mixed = MoleculeStore::new([12.0; 3], vec![monomer(), MonomerModel::new(46.0, 80.0)]);
    mixed.push([1.0; 3], [1.0, 0.0, 0.0], 0);
    mixed.push([6.0; 3], [1.0, 0.0, 0.0], 1);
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

/// 256 monomers at `rho sigma^3 = 0.4`: all free on an fcc lattice
/// (random orientations), or 128 dimers on a bcc lattice, their patches
/// facing at the bond length `r_b` of the model W1=-3, DW=7 along a
/// random axis.
fn lattice_fluid(dimers: bool, seed: u32) -> MoleculeStore {
    let box_len = (256.0 / 0.4_f64).cbrt() * MODEL_SIGMA;
    let mut store = MoleculeStore::new([box_len; 3], vec![monomer()]);
    let mut rng = random(seed);
    if dimers {
        let bond = PatchyLj::model(-3.0, 7.0).unwrap().params().bond_distance;
        for centre in lattice(4, &[[0.0; 3], [0.5; 3]], box_len) {
            let n = random_orientation(&mut rng);
            for sign in [-1.0, 1.0] {
                let core = std::array::from_fn(|k| centre[k] + sign * 0.5 * bond * n[k]);
                store.push(core, n.map(|x| -sign * x), 0);
            }
        }
    } else {
        let fcc = [[0.0; 3], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]];
        for core in lattice(4, &fcc, box_len) {
            store.push(core, random_orientation(&mut rng), 0);
        }
    }
    store
}

#[test]
#[ignore = "the dimer study (a minute in release): cargo test --release -- --ignored --nocapture dimer_fraction_converges"]
fn dimer_fraction_converges_from_monomers_and_dimers() {
    use std::time::Instant;
    // Where the model W1=-3, DW=7 is partly bonded at rho* = 0.4.
    let temperature = MODEL_EPSILON;
    let (equilibration, production) = (5_000, 10_000);
    let mut finals = Vec::new();
    for (dimers, what) in [(false, "all monomers"), (true, "all dimers")] {
        let mut store = lattice_fluid(dimers, 3);
        let kernel = PatchyLj::model(-3.0, 7.0).unwrap();
        let settings = MoleculeMcSettings::of(&kernel, temperature);
        let mut mc = MoleculeMc::new(kernel, settings, &store).unwrap();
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
    let mut cells = moves_with(weak_params(), WEAK_T, 10.0, &store);
    assert!(cells.cells.is_some());
    let mut all = cells.clone();
    all.cells = None;
    let mut rng = random(9);
    for i in 0..store.len() {
        let core = store.lattice_point(store.length().map(|l| uniform(&mut rng) * l));
        let n = store.orientation((i + 1) % store.len());
        let (a, b) = (
            cells.energy_at(&store, i, core, n),
            all.energy_at(&store, i, core, n),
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
    assert_eq!(store.orientations(), other.orientations());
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
    // The cost of each move on monomers at rho* = 0.4 and 300 K after a short
    // warm-up from the random start, with the cell list and with the
    // loop over all molecules; rough on a busy machine.
    use crate::md::molecule_testing::model_fluid;
    use std::time::Instant;
    for n in [256, 2048] {
        let (mut store, _) = model_fluid(n, 0.4, 300.0, 3);
        let kernel = PatchyLj::model(-3.0, 7.0).unwrap();
        let settings = MoleculeMcSettings::of(&kernel, 300.0);
        let mut mc = MoleculeMc::new(kernel, settings, &store).unwrap();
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

/// The moves of `store` under the PatchyLJ model W1=-3, DW=7 at its
/// design temperature, the bonded radius at its bond criterion.
fn patchy_mc(store: &MoleculeStore) -> MoleculeMc {
    let kernel = PatchyLj::model(-3.0, 7.0).unwrap();
    let settings = MoleculeMcSettings::of(&kernel, MODEL_EPSILON);
    MoleculeMc::new(kernel, settings, store).unwrap()
}

#[test]
fn patchy_lj_moves_keep_the_energy_of_the_force_pass() {
    // The energy of the moves is the energy of the MD force pass, and
    // the running sum stays the full recomputation over a run that
    // makes and breaks bonds.
    let mut store = random_store(64, 20.0, 4);
    let mut mc = patchy_mc(&store);
    let mut rng = random(6);
    for _ in 0..50_000 {
        mc.step(&mut store, &mut rng);
    }
    mc.refresh(&store);
    mc.reset_move_counts();
    for _ in 0..200_000 {
        mc.step(&mut store, &mut rng);
    }
    for m in [mc.translation, mc.rotation] {
        assert!(m.accepted > 20, "{m:?}");
    }
    // The narrow patches take few of the AVBMC insertions, but some.
    assert!(mc.avbmc_in.accepted + mc.avbmc_out.accepted > 0);
    let full = mc.total_energy(&store);
    assert!(
        (mc.energy() - full).abs() <= 1e-9 * full.abs(),
        "running {} full {full}",
        mc.energy()
    );
    let forces = crate::md::PatchyForces::new(*mc.kernel(), 2.0);
    let (md, _) = forces.full_scan(&store);
    assert!((md - full).abs() <= 1e-9 * full.abs(), "MD {md} MC {full}");
    // Bonds: some pairs sit in the patch well.
    let bonded = (0..store.len())
        .flat_map(|i| (i + 1..store.len()).map(move |j| (i, j)))
        .filter(|&(i, j)| forces.pair_bond_weight(&store, i, j) >= 0.5)
        .count();
    assert!(bonded > 0, "no bonds");
}
