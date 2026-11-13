//! The Kick bond–barrier–dispersion pair potential ("Potential 1" of the
//! pair potential explorer): a chemical bond well and a long-range
//! dispersion well joined through an energy barrier by two C² quintic
//! segments, plus a coordination penalty (the many-body part, see
//! `crate::coordination`) that lets every particle form one bond but not
//! more.
//!
//! | Region            | `u(r)` |
//! |-------------------|--------|
//! | `r <= r_b`        | the bond well: Morse (KickMorse) or Wang-Frenkel (KickWF), minimum `-eps_b` at `r_b`; KickQuintic: the core `-eps_b + A ((r_b/r)^6 - 1)^2` |
//! | `r_b < r < r_h`   | quintic from `(r_b, -eps_b)` to `(r_h, E_h)` |
//! | `r_h <= r < r_f`  | quintic from `(r_h, E_h)` to `(r_f, -eps_f)` |
//! | `r >= r_f`        | the dispersion well: Wang-Frenkel (`eps_f`, `sigma_f`, cut-off `r_c`), minimum `-eps_f` at `r_f` |
//!
//! Each segment matches value, slope (zero: all four points are extrema)
//! and curvature at both ends, so `u` is C² up to the cut-off. KickMorse
//! and KickWF use quintic Hermite segments in `r` with the curvatures
//! `k_b`, `-k_h`, `k_f` of the wells and the barrier (`BarrierCurvature`,
//! by default the middle of the range that keeps both segments
//! monotonic). KickQuintic uses quintics in `r^2` and its core is a
//! function of `r^2` too, so its kernel takes no square root; its
//! curvatures in `r^2`, `kappa = d^2u/d(r^2)^2`, follow from the energies:
//!
//! ```text
//! kappa_b = 10 |eps_b + E_h| / (r_h^2 - r_b^2)^2,  kappa_f = u_WF''(r_f) / (4 r_f^2),
//! kappa_h = min(4 kappa_f / 9, kappa_b),            A = kappa_b r_b^4 / 18
//! ```
//!
//! A segment's slope is `t (1 - t) Q(t)` with `Q` quadratic, Bernstein
//! coefficients `q0`, `15 |dE| - 3/4 (q0 + q2)`, `q2` (the end
//! curvatures times the squared segment length): monotone when the
//! middle one exceeds `-sqrt(q0 q2)`. With these curvatures the first
//! KickQuintic segment always is, the second when `E_h + eps_f` is
//! large enough.
//!
//! Energies are in Kelvin, distances in Angstrom, the curvatures in
//! Kelvin / Angstrom^2. [`Kick::new`] refuses only what cannot be built;
//! a potential with more extrema than the three, a barrier below a well
//! or a bond the switch does not count fully is legal and reported by
//! [`Kick::warnings`]. The two wells are the kernels of the pair
//! potentials of their own (the unshifted [`Morse`], a [`WangFrenkel`] or
//! the [`QuinticWell`] bond, the [`WangFrenkel`] dispersion); the Kick
//! kernel adds the two segments.

use super::{Morse, MorseKernel, QuinticWell, QuinticWellKernel, WangFrenkel, WfKernel};
use crate::coordination::CoordinationPenalty;

/// The bond-well function of a Kick potential, which also picks the
/// segments.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum KickBond {
    /// Morse, `D (e^{-2 beta (r - r_b)} - 2 e^{-beta (r - r_b)})`: finite at
    /// `r = 0` (KickMorse). `beta` in 1/Angstrom.
    Morse {
        /// The well width `beta` in 1/Angstrom.
        beta: f64,
    },
    /// Wang-Frenkel with its minimum at `r_b` and `r_c / sigma =
    /// cutoff_ratio` (KickWF); diverges at `r = 0`.
    WangFrenkel {
        /// The cut-off over the size, `r_c / sigma`.
        cutoff_ratio: f64,
    },
    /// The [`QuinticWell`] `-eps_b + A ((r_b/r)^6 - 1)^2` (diverges as
    /// `r^-12`) and both segments quintics in `r^2` (KickQuintic): no
    /// square root, the curvatures follow from the energies.
    Quintic,
}

/// The parameters of a Kick potential with its coordination penalty,
/// validated by [`Kick::new`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Kick {
    /// The bond-well function.
    pub bond: KickBond,
    /// `r_b`: the bond length (position of the bond minimum).
    pub bond_distance: f64,
    /// `eps_b`: the bond-well depth.
    pub bond_depth: f64,
    /// `r_h`: the position of the barrier top.
    pub barrier_distance: f64,
    /// `E_h`: the barrier height.
    pub barrier_height: f64,
    /// `k_h = -u''(r_h)`: the curvature at the barrier top (KickQuintic:
    /// `4 r_h^2 kappa_h`).
    pub barrier_curvature: f64,
    /// The dispersion well: its depth is `eps_f`, its minimum `r_f`, its
    /// cut-off the cut-off of `u`.
    pub dispersion: WangFrenkel,
    /// The coordination penalty of the many-body term.
    pub coordination: CoordinationPenalty,
}

/// Kelvin per kJ/mol, the unit of the explorer page.
const KELVIN_PER_KJ_PER_MOL: f64 = 120.2722;

/// The decades of the automatic barrier curvature search in kJ/mol/A^2
/// (`10^LO .. 10^HI`, the explorer page's grid).
const AUTO_KH_LOG10: (f64, f64) = (-3.0, 7.0);

impl Kick {
    /// A Kick potential. `barrier_curvature: None` picks `k_h` like the
    /// explorer page: the middle of the range that keeps both Hermite
    /// segments monotonic (searched on the page's grid in kJ/mol, so the
    /// value matches the page), or the smallest curvature of the search
    /// when none does. KickQuintic takes none: its curvatures follow from
    /// the energies.
    ///
    /// # Errors
    ///
    /// `Error Kick !!! ...`: what cannot be built - a non-finite or
    /// non-positive parameter, a cut-off not beyond sigma, the extrema
    /// out of order (`BondDistance < BarrierSigma <` the dispersion
    /// minimum), a coordination switch reaching beyond the cut-off, or a
    /// `BarrierCurvature` for KickQuintic. Everything else is legal; see
    /// [`Kick::warnings`].
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        bond: KickBond,
        bond_distance: f64,
        bond_depth: f64,
        barrier_distance: f64,
        barrier_height: f64,
        barrier_curvature: Option<f64>,
        dispersion: WangFrenkel,
        coordination: CoordinationPenalty,
    ) -> Result<Kick, String> {
        let err = |msg: String| Err(format!("Error Kick !!! {msg}"));
        let bond_shape = match bond {
            KickBond::Morse { beta } => Some(("BondBeta", beta)),
            KickBond::WangFrenkel { cutoff_ratio } => Some(("BondCutoffRatio", cutoff_ratio)),
            KickBond::Quintic => None,
        };
        // Every input a number first: the checks below are then plain
        // comparisons (NaN passes every `<=`).
        for (name, value) in [
            ("BondDistance", bond_distance),
            ("BondDepth", bond_depth),
            ("BarrierSigma", barrier_distance),
            ("BarrierHeight", barrier_height),
            ("BarrierCurvature", barrier_curvature.unwrap_or(1.0)),
            ("Epsilon", dispersion.epsilon),
            ("Sigma", dispersion.sigma),
            ("Cutoff", dispersion.cutoff),
            ("CoordinationStrength", coordination.strength),
            ("SwitchCutoff", coordination.switch_cutoff),
            ("SwitchWidth", coordination.switch_width),
            ("PenaltyWidth", coordination.penalty_width),
        ]
        .into_iter()
        .chain(bond_shape)
        {
            if !value.is_finite() {
                return err(format!("{name} must be a finite number, not {value}"));
            }
        }
        for (name, value) in [
            ("BondDistance", bond_distance),
            ("BondDepth", bond_depth),
            ("Epsilon", dispersion.epsilon),
            ("Sigma", dispersion.sigma),
            ("SwitchWidth", coordination.switch_width),
            ("PenaltyWidth", coordination.penalty_width),
        ] {
            if value <= 0.0 {
                return err(format!("{name} must be positive"));
            }
        }
        match bond {
            KickBond::Morse { beta } if beta <= 0.0 => {
                return err("BondBeta must be positive".to_string());
            }
            KickBond::WangFrenkel { cutoff_ratio } if cutoff_ratio <= 1.0 => {
                return err("BondCutoffRatio must be larger than 1".to_string());
            }
            KickBond::Quintic if barrier_curvature.is_some() => {
                return err(
                    "KickQuintic takes no BarrierCurvature: its curvatures follow from the energies"
                        .to_string(),
                );
            }
            _ => {}
        }
        if coordination.strength < 0.0 {
            return err("CoordinationStrength must not be negative".to_string());
        }
        if let Err(e) = WangFrenkel::check_cutoff(dispersion.sigma, dispersion.cutoff) {
            return err(e);
        }
        let r_f = dispersion.r_min();
        if bond_distance >= barrier_distance || barrier_distance >= r_f {
            return err(format!(
                "Need BondDistance < BarrierSigma < {r_f} A (the dispersion minimum, from Sigma and Cutoff)"
            ));
        }
        if coordination.switch_cutoff > dispersion.cutoff {
            return err(format!(
                "SwitchCutoff {} A lies beyond the Cutoff {} A",
                coordination.switch_cutoff, dispersion.cutoff
            ));
        }
        let mut kick = Kick {
            bond,
            bond_distance,
            bond_depth,
            barrier_distance,
            barrier_height,
            barrier_curvature: 0.0,
            dispersion,
            coordination,
        };
        kick.barrier_curvature = match (bond, barrier_curvature) {
            (KickBond::Quintic, _) => {
                4.0 * barrier_distance * barrier_distance * kick.quintic_curvatures()[1]
            }
            (_, Some(kh)) => kh,
            (_, None) => kick
                .auto_barrier_curvature()
                .unwrap_or(10f64.powf(AUTO_KH_LOG10.0) * KELVIN_PER_KJ_PER_MOL),
        };
        Ok(kick)
    }

    /// The warnings of a legal Kick potential that may not be what was
    /// meant: extra extrema of `u` (beyond the bond minimum, the barrier
    /// top and the dispersion minimum), the reasons for them, and a bond
    /// the switch does not count fully. Empty for a well-formed potential.
    pub fn warnings(&self) -> Vec<String> {
        let mut out = Vec::new();
        let mut warn = |msg: String| out.push(format!("Warning Kick !!! {msg}"));
        if self.barrier_height <= -self.bond_depth
            || self.barrier_height <= -self.dispersion.epsilon
        {
            warn(format!(
                "BarrierHeight {} K does not lie above both wells (-BondDepth and -Epsilon): BarrierSigma is no barrier top",
                self.barrier_height
            ));
        }
        match self.bond {
            KickBond::Quintic => {
                let min = self.quintic_min_barrier();
                if self.barrier_height <= min {
                    warn(format!(
                        "BarrierHeight {} K is too close above the dispersion well: KickQuintic falls monotonically from the barrier into it only above {min} K",
                        self.barrier_height
                    ));
                }
            }
            KickBond::Morse { .. } | KickBond::WangFrenkel { .. } => {
                if !self.monotonic(self.barrier_curvature) {
                    let none = if self.auto_barrier_curvature().is_none() {
                        " (no curvature of the automatic search keeps them monotonic)"
                    } else {
                        ""
                    };
                    warn(format!(
                        "BarrierCurvature {} K/A^2 leaves a Hermite segment non-monotonic{none}",
                        self.barrier_curvature
                    ));
                }
            }
        }
        for r in self.extra_extrema() {
            warn(format!(
                "u has an extra extremum or saddle near r = {r:.4} A (allowed only at BondDistance, BarrierSigma and the dispersion minimum)"
            ));
        }
        let pen = &self.coordination;
        if pen.start() < self.bond_distance {
            warn(format!(
                "SwitchCutoff - SwitchWidth = {} A lies inside the BondDistance {} A: a bonded pair counts s(r_b) = {} < 1",
                pen.start(),
                self.bond_distance,
                pen.switch(self.bond_distance * self.bond_distance).0
            ));
        }
        out
    }

    /// The start of every run of a wrong-signed slope of `u` on a log
    /// grid from `r_b / 20` to the cut-off: `u'` must be negative below
    /// `r_b`, positive up to `r_h`, negative up to `r_f` and positive up
    /// to the cut-off. The tolerance `1e-7 eps_b / r_b` ignores the
    /// rounding at the extrema.
    pub fn extra_extrema(&self) -> Vec<f64> {
        const N: usize = 20_000;
        let kernel = self.kernel();
        let (rb, rh, rf) = (
            self.bond_distance,
            self.barrier_distance,
            self.dispersion.r_min(),
        );
        let (lo, hi) = (0.05 * rb, self.cutoff());
        let tol = 1e-7 * self.bond_depth / rb;
        let mut found = Vec::new();
        let mut in_run = false;
        for i in 0..N {
            let r = lo * (hi / lo).powf(i as f64 / N as f64);
            let want = if r < rb || (rh..rf).contains(&r) {
                -1.0
            } else {
                1.0
            };
            // u' = -vir / r.
            let du = -kernel.virial_energy(r * r).0 / r;
            let wrong = du * want < -tol;
            if wrong && !in_run {
                found.push(r);
            }
            in_run = wrong;
        }
        found
    }

    /// The cut-off radius: where the dispersion well reaches zero.
    pub fn cutoff(&self) -> f64 {
        self.dispersion.cutoff
    }

    /// The Wang-Frenkel bond well of KickWF.
    fn wf_bond_well(&self, cutoff_ratio: f64) -> WangFrenkel {
        WangFrenkel::with_minimum_at(self.bond_depth, self.bond_distance, cutoff_ratio)
    }

    /// The unshifted Morse bond well of KickMorse.
    fn morse_well(&self, beta: f64) -> Morse {
        Morse::unshifted(self.bond_depth, self.bond_distance, beta)
    }

    /// The bond well of KickQuintic: the curvature in `r^2` at `r_b` is
    /// `kappa_b`, so `A = kappa_b r_b^4 / 18`.
    fn quintic_well(&self) -> QuinticWell {
        let kappa_b = self.quintic_curvatures()[0];
        QuinticWell::new(
            self.bond_depth,
            self.bond_distance,
            kappa_b * self.bond_distance.powi(4) / 18.0,
        )
    }

    /// `k_b = u''(r_b)`.
    fn bond_curvature(&self) -> f64 {
        match self.bond {
            KickBond::Morse { beta } => self.morse_well(beta).curvature_at_minimum(),
            KickBond::WangFrenkel { cutoff_ratio } => self
                .wf_bond_well(cutoff_ratio)
                .curvature(self.bond_distance),
            KickBond::Quintic => self.quintic_well().curvature_at_minimum(),
        }
    }

    /// KickQuintic's curvatures in `r^2`, `[kappa_b, kappa_h, kappa_f]`
    /// (see the module docs).
    fn quintic_curvatures(&self) -> [f64; 3] {
        let r_f = self.dispersion.r_min();
        let (rb2, rh2) = (
            self.bond_distance * self.bond_distance,
            self.barrier_distance * self.barrier_distance,
        );
        let kappa_b = 10.0 * (self.bond_depth + self.barrier_height).abs() / (rh2 - rb2).powi(2);
        let kappa_f = self.dispersion.curvature(r_f) / (4.0 * r_f * r_f);
        [kappa_b, (4.0 / 9.0 * kappa_f).min(kappa_b), kappa_f]
    }

    /// The barrier height above which KickQuintic's second segment is
    /// monotonic: the middle Bernstein coefficient
    /// `15 (E_h + eps_f) - 3/4 (q0 + q2)` must exceed `-sqrt(q0 q2)`.
    fn quintic_min_barrier(&self) -> f64 {
        let r_f = self.dispersion.r_min();
        let l = r_f * r_f - self.barrier_distance * self.barrier_distance;
        let [_, kappa_h, kappa_f] = self.quintic_curvatures();
        let (q0, q2) = (kappa_h * l * l, kappa_f * l * l);
        (0.75 * (q0 + q2) - (q0 * q2).sqrt()) / 15.0 - self.dispersion.epsilon
    }

    /// The segments, rising (bond to barrier) and falling (barrier to
    /// dispersion), in `r` for the barrier curvature `kh` (KickMorse,
    /// KickWF), in `r^2` for KickQuintic.
    fn segments(&self, kh: f64) -> [Quintic; 2] {
        let r_f = self.dispersion.r_min();
        let (rb, rh) = (self.bond_distance, self.barrier_distance);
        let (eb, eh, ef) = (
            -self.bond_depth,
            self.barrier_height,
            -self.dispersion.epsilon,
        );
        if self.bond == KickBond::Quintic {
            let [kb, kh, kf] = self.quintic_curvatures();
            let (rb2, rh2, rf2) = (rb * rb, rh * rh, r_f * r_f);
            return [
                Quintic::new((rb2, eb, kb), (rh2, eh, -kh)),
                Quintic::new((rh2, eh, -kh), (rf2, ef, kf)),
            ];
        }
        let kf = self.dispersion.curvature(r_f);
        [
            Quintic::new((rb, eb, self.bond_curvature()), (rh, eh, -kh)),
            Quintic::new((rh, eh, -kh), (r_f, ef, kf)),
        ]
    }

    /// Whether both Hermite segments are monotonic for the barrier
    /// curvature `kh` (the page's check: 400 points, rising then falling).
    fn monotonic(&self, kh: f64) -> bool {
        const N: usize = 400;
        self.segments(kh)
            .iter()
            .zip([1.0, -1.0])
            .all(|(seg, sign)| {
                let scale = seg.span().abs() * seg.inv_l;
                (1..N).all(|i| {
                    let r = seg.x1 + i as f64 / (N as f64 * seg.inv_l);
                    seg.eval(r).1 * sign >= -1e-9 * scale
                })
            })
    }

    /// The page's automatic `k_h`: scan `10^-3 .. 10^7` kJ/mol/A^2 on a
    /// 300-step log grid, take the first contiguous monotonic block and
    /// return its middle (in K/A^2); `None` when no curvature is monotonic.
    fn auto_barrier_curvature(&self) -> Option<f64> {
        const N: usize = 300;
        let (lo_exp, hi_exp) = AUTO_KH_LOG10;
        let (mut lo, mut hi) = (None, None);
        for i in 0..=N {
            let k = 10f64.powf(lo_exp + (hi_exp - lo_exp) * i as f64 / N as f64)
                * KELVIN_PER_KJ_PER_MOL;
            if self.monotonic(k) {
                if lo.is_none() {
                    lo = Some(k);
                }
                hi = Some(k);
            } else if lo.is_some() {
                break;
            }
        }
        Some(f64::midpoint(lo?, hi?))
    }

    /// The precomputed pair kernel of this potential, typed by its bond
    /// well.
    pub fn kernel(&self) -> AnyKickKernel {
        match self.bond {
            KickBond::Morse { beta } => {
                AnyKickKernel::Morse(self.kernel_with(self.morse_well(beta).kernel()))
            }
            KickBond::WangFrenkel { cutoff_ratio } => AnyKickKernel::WangFrenkel(
                self.kernel_with(self.wf_bond_well(cutoff_ratio).kernel()),
            ),
            KickBond::Quintic => {
                AnyKickKernel::Quintic(self.kernel_with(self.quintic_well().kernel()))
            }
        }
    }

    /// The kernel with the bond well `well`.
    fn kernel_with<W: KickWell>(&self, well: W) -> KickKernel<W> {
        let r_f = self.dispersion.r_min();
        KickKernel {
            well,
            rb2: self.bond_distance * self.bond_distance,
            rh2: self.barrier_distance * self.barrier_distance,
            rf2: r_f * r_f,
            segments: self.segments(self.barrier_curvature),
            dispersion: self.dispersion.kernel(),
        }
    }
}

/// A quintic Hermite segment from `(x1, E1)` to `(x2, E2)` with zero
/// slope and the curvatures `c1`, `c2` at its ends, stored as the
/// polynomial `u(t) = sum_k coef[k] t^k` in `t = (x - x1) / (x2 - x1)`;
/// `x` is `r` (KickMorse, KickWF) or `r^2` (KickQuintic).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Quintic {
    x1: f64,
    /// `1 / (x2 - x1)`.
    inv_l: f64,
    coef: [f64; 6],
}

impl Quintic {
    /// The segment between the end points `(x, E, d^2u/dx^2)`.
    fn new((x1, e1, c1): (f64, f64, f64), (x2, e2, c2): (f64, f64, f64)) -> Quintic {
        let l = x2 - x1;
        let (de, h1, h2) = (e2 - e1, 0.5 * c1 * l * l, 0.5 * c2 * l * l);
        Quintic {
            x1,
            inv_l: 1.0 / l,
            coef: [
                e1,
                0.0,
                h1,
                10.0 * de - 3.0 * h1 + h2,
                -15.0 * de + 3.0 * h1 - 2.0 * h2,
                6.0 * de - h1 + h2,
            ],
        }
    }

    /// `E2 - E1`.
    fn span(&self) -> f64 {
        self.coef[1..].iter().sum()
    }

    /// `u(x)` and `du/dx`.
    #[inline]
    fn eval(&self, x: f64) -> (f64, f64) {
        let t = (x - self.x1) * self.inv_l;
        let c = &self.coef;
        let u = c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * (c[4] + t * c[5]))));
        let du = c[1] + t * (2.0 * c[2] + t * (3.0 * c[3] + t * (4.0 * c[4] + t * 5.0 * c[5])));
        (u, du * self.inv_l)
    }
}

/// The bond well of a [`KickKernel`]: its own pair kernel, and the
/// variable of the segments next to it.
pub trait KickWell: Copy {
    /// Whether the segments are quintics in `r^2` (KickQuintic) rather
    /// than Hermite segments in `r`.
    const SEGMENTS_IN_R2: bool;

    /// The well's `(c, vir, upot)` at the squared distance `r2`.
    fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64);
}

impl KickWell for MorseKernel {
    const SEGMENTS_IN_R2: bool = false;

    #[inline]
    fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        MorseKernel::forces_virial_energy(self, r2)
    }
}

impl KickWell for WfKernel {
    const SEGMENTS_IN_R2: bool = false;

    #[inline]
    fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        WfKernel::forces_virial_energy(self, r2)
    }
}

impl KickWell for QuinticWellKernel {
    const SEGMENTS_IN_R2: bool = true;

    #[inline]
    fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        QuinticWellKernel::forces_virial_energy(self, r2)
    }
}

/// The precomputed Kick pair kernel with the bond well `W` (the pair
/// part; the coordination penalty is `crate::coordination`). Typed by its
/// well, so a pair loop picks the well once ([`super::Kernels`],
/// `dispatch_kernels!`) and tests no kernel constant per pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KickKernel<W> {
    well: W,
    /// The squared region bounds `r_b^2`, `r_h^2`, `r_f^2`.
    rb2: f64,
    rh2: f64,
    rf2: f64,
    /// The rising and the falling segment.
    segments: [Quintic; 2],
    dispersion: WfKernel,
}

impl<W: KickWell> KickKernel<W> {
    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2`; the virial is `-r du/dr`. `(0, 0)` at and beyond
    /// the cut-off. Inlined, the unused force coefficient of
    /// [`KickKernel::forces_virial_energy`] is not computed.
    // Always inlined, as forces_virial_energy (whose body it then holds).
    #[allow(clippy::inline_always)]
    #[inline(always)]
    pub fn virial_energy(&self, r2: f64) -> (f64, f64) {
        let (_, vir, upot) = self.forces_virial_energy(r2);
        (vir, upot)
    }

    /// The pair force coefficient, virial and energy `(c, vir, upot)`
    /// in Kelvin at the squared distance `r2`: `c = -du/dr / r` in
    /// K/Angstrom^2, so the force on one particle of the pair is `c
    /// (r_i - r_j)` and its partner's the mirror; `vir = c r^2`. `(0, 0,
    /// 0)` at and beyond the cut-off. The region is picked on `r^2`; the
    /// Hermite segments of KickMorse and KickWF (and the Morse well) take
    /// one square root, the Wang-Frenkel wells and every part of
    /// KickQuintic none (`c = -2 du/d(r^2)`).
    // Always inlined: LLVM does not inline this kernel on its own (it is
    // larger than the others), and as a call the pair loops pay a call per
    // pair and the virial path the unused force term (checked in the
    // release LLVM IR).
    #[allow(clippy::inline_always)]
    #[inline(always)]
    pub fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        if r2 >= self.rf2 {
            return self.dispersion.forces_virial_energy(r2);
        }
        if r2 <= self.rb2 {
            return self.well.forces_virial_energy(r2);
        }
        // Rising below r_h, falling from it: an index, not a branch.
        let segment = &self.segments[usize::from(r2 >= self.rh2)];
        // A constant of the well type: compiled away.
        if W::SEGMENTS_IN_R2 {
            let (u, du) = segment.eval(r2);
            let c = -2.0 * du;
            (c, c * r2, u)
        } else {
            let r = r2.sqrt();
            let (u, du) = segment.eval(r);
            (-du / r, -r * du, u)
        }
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        self.dispersion.cutoff()
    }
}

/// A Kick pair kernel of any bond well, as [`Kick::kernel`] builds it.
/// The pair loops take the typed kernels; this serves the rest.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AnyKickKernel {
    /// KickMorse.
    Morse(KickKernel<MorseKernel>),
    /// KickWF.
    WangFrenkel(KickKernel<WfKernel>),
    /// KickQuintic.
    Quintic(KickKernel<QuinticWellKernel>),
}

impl AnyKickKernel {
    /// See [`KickKernel::virial_energy`].
    pub fn virial_energy(&self, r2: f64) -> (f64, f64) {
        match self {
            AnyKickKernel::Morse(k) => k.virial_energy(r2),
            AnyKickKernel::WangFrenkel(k) => k.virial_energy(r2),
            AnyKickKernel::Quintic(k) => k.virial_energy(r2),
        }
    }

    /// See [`KickKernel::forces_virial_energy`].
    #[cfg(test)]
    pub fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64) {
        match self {
            AnyKickKernel::Morse(k) => k.forces_virial_energy(r2),
            AnyKickKernel::WangFrenkel(k) => k.forces_virial_energy(r2),
            AnyKickKernel::Quintic(k) => k.forces_virial_energy(r2),
        }
    }

    /// The cut-off radius in Angstrom.
    #[cfg(test)]
    pub fn cutoff(&self) -> f64 {
        match self {
            AnyKickKernel::Morse(k) => k.cutoff(),
            AnyKickKernel::WangFrenkel(k) => k.cutoff(),
            AnyKickKernel::Quintic(k) => k.cutoff(),
        }
    }
}

#[cfg(test)]
// The reference values (r, u, du/dr) are copied verbatim from the
// explorer page's JavaScript.
#[allow(clippy::unreadable_literal)]
pub(crate) mod tests {
    use super::*;
    use crate::coordination::{PenaltyGate, SwitchVariable};

    /// The explorer page's defaults (kJ/mol there) in Kelvin: the
    /// dispersion minimum at 3.5 A with r_c / sigma = 2. The switch runs
    /// from 1.8 A (beyond the bond length) to 2.8 A, delta = 0.05.
    pub(crate) fn page_kick(bond: KickBond, kh: Option<f64>) -> Kick {
        let k = KELVIN_PER_KJ_PER_MOL;
        Kick::new(
            bond,
            1.7,
            100.0 * k,
            2.6,
            10.0 * k,
            kh,
            WangFrenkel::with_minimum_at(1.0 * k, 3.5, 2.0),
            CoordinationPenalty {
                strength: 50.0 * k,
                switch_cutoff: 2.8,
                switch_width: 1.0,
                penalty_width: 0.05,
                gate: PenaltyGate::Tanh,
                switch_variable: SwitchVariable::R,
            },
        )
        .unwrap()
    }

    /// `u(r)` and `du/dr` through the kernel.
    fn u_du(kick: &Kick, r: f64) -> (f64, f64) {
        let (vir, u) = kick.kernel().virial_energy(r * r);
        (u, -vir / r)
    }

    /// `(r, u, du/dr)` in kJ/mol from the page's JavaScript (`U`, `dU`)
    /// at its defaults with k_h = 150 kJ/mol/A^2.
    const PAGE_MORSE: [(f64, f64, f64); 9] = [
        (0.9, 3982.003783528292, -23604.546967106784),
        (1.5, -57.91607129412113, -534.7802788794584),
        (1.7, -100.0, 0.0),
        (1.9, -80.23538078544938, 171.85439211502307),
        (2.2, -21.975816694609506, 173.4745719656554),
        (2.6, 10.0, 0.0),
        (3.0, 3.6271992717221027, -20.127390569091524),
        (3.8, -0.8682876460434714, 0.7062010614684361),
        (4.9, -0.17381363207507072, 0.36532050282394823),
    ];
    const PAGE_WF: [(f64, f64, f64); 6] = [
        (0.9, 15780.83117410964, -133358.2617825873),
        (1.5, -29.85220740740746, -938.2267259259262),
        (1.7, -100.00000000000001, 0.0),
        (1.9, -74.41508849520962, 205.11320520210748),
        (2.2, -15.188303819694312, 149.71827690345225),
        (3.3, -0.5212884214804533, -6.293532489965979),
    ];

    #[test]
    fn energies_match_the_explorer_page() {
        let k = KELVIN_PER_KJ_PER_MOL;
        for (bond, table) in [
            (KickBond::Morse { beta: 2.5 }, &PAGE_MORSE[..]),
            (KickBond::WangFrenkel { cutoff_ratio: 2.0 }, &PAGE_WF[..]),
        ] {
            let kick = page_kick(bond, Some(150.0 * k));
            for &(r, u, du) in table {
                let (ur, dur) = u_du(&kick, r);
                assert!(
                    (ur - u * k).abs() < 1e-10 * (1.0 + u.abs()) * k,
                    "{bond:?} u({r}) = {ur}, page {}",
                    u * k
                );
                assert!(
                    (dur - du * k).abs() < 1e-9 * (1.0 + du.abs()) * k,
                    "{bond:?} du({r})"
                );
            }
            // The page's curvatures and cut-off.
            let r_f = kick.dispersion.r_min();
            assert!((kick.dispersion.curvature(r_f) - 4.408163265306127 * k).abs() < 1e-9 * k);
            assert!((kick.cutoff() - 6.062177826491071).abs() < 1e-12);
        }
        assert_eq!(
            page_kick(KickBond::Morse { beta: 2.5 }, Some(1.0)).bond_curvature(),
            1250.0 * k
        );
        let wf = page_kick(KickBond::WangFrenkel { cutoff_ratio: 2.0 }, Some(150.0 * k));
        assert!((wf.bond_curvature() - 1868.5121107266455 * k).abs() < 1e-9 * k);
    }

    #[test]
    fn automatic_barrier_curvature_matches_the_explorer_page() {
        // The page's monotonic range at its defaults: 0.001 .. 316.2278 kJ/mol/A^2.
        let kick = page_kick(KickBond::Morse { beta: 2.5 }, None);
        let expected = f64::midpoint(0.001, 316.22776601683796) * KELVIN_PER_KJ_PER_MOL;
        assert!((kick.barrier_curvature / expected - 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_potential_is_c2_and_has_the_requested_extrema() {
        for bond in [
            KickBond::Morse { beta: 2.5 },
            KickBond::WangFrenkel { cutoff_ratio: 2.0 },
            KickBond::Quintic,
        ] {
            let kick = page_kick(bond, None);
            let r_f = kick.dispersion.r_min();
            // Extrema: value and zero slope.
            for (r, u) in [
                (kick.bond_distance, -kick.bond_depth),
                (kick.barrier_distance, kick.barrier_height),
                (r_f, -kick.dispersion.epsilon),
            ] {
                let (ur, dur) = u_du(&kick, r);
                assert!((ur - u).abs() < 1e-9 * u.abs(), "{bond:?} u({r})");
                assert!(
                    dur.abs() < 1e-8 * kick.bond_depth,
                    "{bond:?} u'({r}) = {dur}"
                );
            }
            // Continuity of u, u' and u'' across the three joints: over a
            // step 2h, u' changes by at most ~2h |u''|, and u'' itself is
            // continuous (compared by central differences on both sides).
            let h = 1e-6;
            let kmax = kick.bond_curvature().max(kick.barrier_curvature);
            let du = |r: f64| u_du(&kick, r).1;
            for r in [kick.bond_distance, kick.barrier_distance, r_f] {
                let (a, da) = u_du(&kick, r - h);
                let (b, db) = u_du(&kick, r + h);
                assert!(
                    (a - b).abs() < 1e-6 * kick.bond_depth,
                    "{bond:?} u jumps at {r}"
                );
                assert!((da - db).abs() < 4.0 * h * kmax, "{bond:?} u' jumps at {r}");
                let left = (du(r - h) - du(r - 3.0 * h)) / (2.0 * h);
                let right = (du(r + 3.0 * h) - du(r + h)) / (2.0 * h);
                assert!(
                    (left - right).abs() < 1e-3 * kmax,
                    "{bond:?} u'' jumps at {r}: {left} vs {right}"
                );
            }
            // Zero at the cut-off; the virial is -r du/dr.
            let kernel = kick.kernel();
            assert_eq!(kernel.virial_energy(kick.cutoff().powi(2)), (0.0, 0.0));
            assert_eq!(kernel.cutoff(), kick.cutoff());
            for r in [1.0, 1.8, 2.4, 3.1, 4.0, 5.5] {
                let fd = -r * (u_du(&kick, r + h).0 - u_du(&kick, r - h).0) / (2.0 * h);
                let (vir, _) = kernel.virial_energy(r * r);
                assert!(
                    (vir - fd).abs() < 1e-5 * (1.0 + fd.abs()),
                    "{bond:?} virial at {r}"
                );
            }
        }
    }

    /// The NO2 values of the page in Kelvin and Angstrom with KickQuintic:
    /// the dispersion well of Polat et al. (`Cutoff` = 2 sigma).
    fn quintic_kick(bond_depth: f64, barrier_height: f64, rb: f64, rh: f64) -> Kick {
        Kick::new(
            KickBond::Quintic,
            rb,
            bond_depth,
            rh,
            barrier_height,
            None,
            WangFrenkel::new(262.17, 3.727, 7.454),
            CoordinationPenalty {
                strength: 2900.0,
                switch_cutoff: 4.0,
                switch_width: 2.25,
                penalty_width: 0.05,
                gate: PenaltyGate::Smoothstep,
                switch_variable: SwitchVariable::R2,
            },
        )
        .unwrap()
    }

    #[test]
    fn kick_quintic_matches_the_explorer_page() {
        // The page's curvatures u'' at r_b, r_h, r_f (K/A^2, four figures)
        // for the NO2 depths and for its shallow defaults (3 eps, eps).
        for (kick, kb, kh) in [
            (quintic_kick(12027.22, 1202.722, 1.7, 2.6), 1.021e5, 124.0),
            (
                quintic_kick(786.51, 262.17, 1.67715, 2.930283),
                3539.0,
                157.5,
            ),
        ] {
            let close = |a: f64, b: f64| (a / b - 1.0).abs() < 5e-4;
            assert!(
                close(kick.bond_curvature(), kb),
                "k_b {}",
                kick.bond_curvature()
            );
            assert!(
                close(kick.barrier_curvature, kh),
                "k_h {}",
                kick.barrier_curvature
            );
            let r_f = kick.dispersion.r_min();
            assert!(close(kick.dispersion.curvature(r_f), 764.4));
            // The Wang-Frenkel well itself from r_f, the cut-off at 2 sigma.
            let (kernel, wf) = (kick.kernel(), kick.dispersion.kernel());
            for r in [r_f, 5.0, 6.5, 7.454, 8.0] {
                assert_eq!(
                    kernel.virial_energy(r * r),
                    wf.virial_energy(r * r),
                    "r = {r}"
                );
            }
            assert!(kick.warnings().is_empty(), "{:?}", kick.warnings());
        }
    }

    #[test]
    fn the_force_kernel_is_minus_the_derivative_of_the_energy() {
        // For every bond kind: c r^2 is the virial, the virial is -r du/dr
        // (central differences of u), and virial_energy is the same pair.
        for kick in [
            page_kick(KickBond::Morse { beta: 2.5 }, None),
            page_kick(KickBond::WangFrenkel { cutoff_ratio: 2.0 }, None),
            page_kick(KickBond::Quintic, None),
        ] {
            let kernel = kick.kernel();
            let u = |r: f64| kernel.virial_energy(r * r).1;
            let h = 1e-6;
            // Between the nodes: the third derivative jumps at them.
            for r in [0.9, 1.4, 1.65, 1.9, 2.3, 2.55, 2.9, 3.3, 3.6, 4.5, 5.9] {
                let (c, vir, upot) = kernel.forces_virial_energy(r * r);
                assert_eq!(
                    kernel.virial_energy(r * r),
                    (vir, upot),
                    "{:?} at {r}",
                    kick.bond
                );
                assert!(
                    (c * r * r - vir).abs() <= 1e-12 * vir.abs(),
                    "{:?} c at {r}",
                    kick.bond
                );
                let fd = -r * (u(r + h) - u(r - h)) / (2.0 * h);
                assert!(
                    (vir - fd).abs() < 1e-5 * (1.0 + fd.abs()),
                    "{:?} virial at {r}: {vir} vs {fd}",
                    kick.bond
                );
            }
            assert_eq!(
                kernel.forces_virial_energy(kick.cutoff().powi(2)),
                (0.0, 0.0, 0.0)
            );
        }
    }

    #[test]
    fn only_what_cannot_be_built_is_rejected_and_the_rest_warns() {
        let pen = CoordinationPenalty {
            strength: 1.0,
            switch_cutoff: 2.8,
            switch_width: 1.0,
            penalty_width: 0.05,
            gate: PenaltyGate::Tanh,
            switch_variable: SwitchVariable::R,
        };
        let morse = KickBond::Morse { beta: 2.5 };
        // The page's dispersion well: minimum at 3.5 A, cut-off 6.06 A.
        let wf = WangFrenkel::with_minimum_at(1.0, 3.5, 2.0);
        let new = |bond, rb: f64, eb: f64, rh: f64, eh: f64, kh: Option<f64>, wf, pen| {
            Kick::new(bond, rb, eb, rh, eh, kh, wf, pen)
        };
        let warnings = |kick: Result<Kick, String>| kick.unwrap().warnings().join("\n");
        assert_eq!(
            warnings(new(morse, 1.7, 100.0, 2.6, 10.0, None, wf, pen)),
            ""
        );
        // Refused: the extrema out of order, a cut-off below sigma, a
        // switch beyond the cut-off, not a number anywhere, a curvature
        // for KickQuintic.
        assert!(new(morse, 1.7, 100.0, 3.6, 10.0, None, wf, pen).is_err());
        let short = WangFrenkel::new(1.0, wf.sigma, 0.9 * wf.sigma);
        assert!(new(morse, 1.7, 100.0, 2.6, 10.0, None, short, pen).is_err());
        assert!(new(morse, f64::NAN, 100.0, 2.6, 10.0, None, wf, pen).is_err());
        assert!(new(morse, 1.7, 100.0, 2.6, f64::NAN, None, wf, pen).is_err());
        assert!(new(morse, 1.7, 100.0, 2.6, 10.0, Some(f64::INFINITY), wf, pen).is_err());
        let nan = CoordinationPenalty {
            penalty_width: f64::NAN,
            ..pen
        };
        assert!(new(morse, 1.7, 100.0, 2.6, 10.0, None, wf, nan).is_err());
        assert!(new(KickBond::Quintic, 1.7, 100.0, 2.6, 10.0, Some(5.0), wf, pen).is_err());
        // Legal, with warnings: a barrier below the bond well (no
        // monotonic curvature exists, the smallest of the search is used),
        // a curvature that bends a segment back, a switch starting inside
        // the bond length.
        let below = warnings(new(morse, 1.7, 100.0, 2.6, -200.0, None, wf, pen));
        assert!(below.contains("does not lie above both wells"), "{below}");
        assert!(
            below.contains("no curvature of the automatic search"),
            "{below}"
        );
        assert!(below.contains("extra extremum"), "{below}");
        let bent = warnings(new(morse, 1.7, 100.0, 2.6, 10.0, Some(1.0e6), wf, pen));
        assert!(
            bent.contains("non-monotonic") && bent.contains("extra extremum"),
            "{bent}"
        );
        let early = CoordinationPenalty {
            switch_width: 1.2,
            ..pen
        };
        let early = warnings(new(morse, 1.7, 100.0, 2.6, 10.0, None, wf, early));
        assert!(early.contains("a bonded pair counts s(r_b)"), "{early}");
        let wide = CoordinationPenalty {
            switch_cutoff: 7.0,
            ..pen
        };
        assert!(new(morse, 1.7, 100.0, 2.6, 10.0, None, wf, wide).is_err());
        // KickQuintic with a barrier just above its dispersion well.
        let low = warnings(new(
            KickBond::Quintic,
            1.7,
            100.0,
            2.6,
            -0.99,
            None,
            wf,
            pen,
        ));
        assert!(low.contains("too close above the dispersion well"), "{low}");
    }
}
