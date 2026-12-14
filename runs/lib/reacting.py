"""The analysis of one molecular dynamics run of the reacting PatchyLJ gas
(stages 2 and 3): energy and temperatures, composition, kinetics, and the
transport coefficients with their convergence diagnostics.

Kinetic conventions (number densities; the rate law of
docs/cluster-sampling.md, d[D]/dt = k_a [M]^2 - k_d [D]):

  K_hard       [D]/[M]^2 of the hard clusters of the chemical criterion
               (dimers = clusters of two, monomers = clusters of one), sigma^3
  K_committed  [D]/[M]^2 of the committed (stable-state) pairs and the free
               molecules: the populations the rate constants use
  K_kin        k_a / k_d. Detailed balance makes K_kin = K_committed (up to
               the imbalance of the association and dissociation counts),
               so the consistent kinetic test is K_kin against K_committed;
               K_committed / K_hard is the effect of the state definition,
               and K_hard is the K of the Monte Carlo (stage 1)
  recrossing   tau_stable / tau_hard_continuous: the integral of the stable-
               state survival over that of the continuous hard survival, the
               hard bond breaks per committed dissociation (rapid barrier
               recrossings are hard breaks, not reactions)
  kappa        k_d / k_d(TST): the transmission coefficient against the PMF
               transition-state estimate (stage 1, dilute.py)

Transient crossings. In the dilute gas most committed events are not
reactions: a colliding pair crosses the barrier, reaches the bottom of the
well, bounces off the inner wall and leaves within one bond vibration
(about 0.2-0.4 ps), or stays a few ps as an energized complex until it
redissociates. A dimer is stabilized only when collisions take its excess
energy (the low-pressure, Lindemann regime: a collision every ~25 ps at
rho* = 0.01). Such a transient adds one association and one dissociation
and almost no pair time, so it inflates k_a and k_d alike (K_kin is
unchanged) and shortens 1 / (k_d + 4 k_a [M]) far below the time on which
the composition relaxes. The reactive events drop, pair by pair, the
pairs formed and broken within t_c (from the completed-lifetime histogram,
cluster_waiting_times): k_d(t_c) and k_a(t_c) for t_c = 1, 10, 100 and
1000 ps; their plateau is the phenomenological rate constant. The primary
t_c is T_C_PS (100 ps): several collision times, and short against the
stabilized lifetime (k_d t_c is flagged above 0.1). Detailed balance holds
for every t_c, since each dropped pair is one event of each kind.

  k_d, k_a          the reactive (filtered, t_c = T_C_PS) rate constants
  k_d_cross ...     every committed event (all crossings)
  tau_rate          1 / (k_d + 4 k_a [M]) with the reactive constants: the
                    chemical relaxation time (tau_cross with all crossings)
  k_d_stable_corr   the long-lag slope of the stable-state survival
                    correlation (lags from t_c), an independent k_d of the
                    stabilized dimers

Transport (Einstein-Helfand slopes over a fit window, by default from 5 to
50 velocity correlation times tau_v = D m / k_B T, within the lags with at
least 50 time origins and a tenth of the run):

  D_E, D_VACF  self-diffusion of the centres from the MSD slope and from the
               VACF plateau; their consistency
  D_YH         D_E + 2.837297 k_B T / (6 pi eta L) (Yeh-Hummer)
  eta          shear viscosity (the five symmetric traceless components of
               the molecular pressure tensor)
  eta_V        bulk viscosity (the scalar pressure about its mean, NVE); its
               rotational and chemical parts relax with tau_rot and tau_rate,
               so its window starts at 5 times the slower
  lambda       thermal conductivity (the molecular heat current with the
               rotational energy and the torque term)
  lambda_R     reactive part from the Onsager coefficients of the heat and
               dimer currents, (k_B / 2 V T^2) s_ed^2 / s_dd; lambda_0 =
               lambda - lambda_R (zero dimer current, "frozen")
  h_eff        -s_ed / s_dd: the energy carried per unit dimer current (k_B T)
  D_MS         Maxwell-Stefan mutual diffusivity of monomers and dimers
  lambda_BB    Butler-Brokaw with the dissociation enthalpy of the pair
               integrals (with h_eff in its place it equals lambda_R)
  ell, Da      reaction-diffusion length sqrt(D_MS tau_rate) and (L / ell)^2

Relaxation times: tau_rate = 1 / (k_d + 4 k_a [M]) of the committed events
(the chemical relaxation near equilibrium); tau_r of C_f, the hard dimer
fraction, decays first with the fast hard flickers and is a lower bound;
tau_rot, the integrated autocorrelation time of T_rot - T_trans, the
exchange of energy between the rotations and the translation.

The convergence of a slope: the slope over the second half (in log time) of
the window over that of the first half.

Needs numpy.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np

import analysis as an

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

KB = 1.380649e-23
AMU = 1.66053906660e-27
ANGSTROM = 1e-10
FS = 1e-15
A2_PER_FS = 1e-5  # m^2/s
YEH_HUMMER = 2.837297


def first_row(path):
    t = an.table(path)
    if t is None or not len(next(iter(t.values()))):
        return None
    return {k: float(v[0]) for k, v in t.items()}


def window(t, ncorr, lo_fs, hi_fs, min_corr=50):
    """The lags in [lo_fs, hi_fs] with at least `min_corr` time origins; for a
    run too short for that, the upper half of the lags it resolves (with at
    least 5 origins), so that short runs still give rough numbers."""
    ok = ncorr >= min_corr
    m = ok & (t >= lo_fs) & (t <= hi_fs)
    if m.sum() < 4:
        ok = ncorr >= min(min_corr, 5)
        good = t[ok]
        if good.size < 4:
            return np.zeros_like(t, bool)
        m = ok & (t >= np.quantile(good, 0.5))
    return m


def slope(t, y, mask):
    if mask.sum() < 2:
        return float("nan")
    return float(np.polyfit(t[mask], y[mask], 1)[0])


def half_slopes(t, y, mask):
    """The slopes over the first and the second half of the window."""
    idx = np.nonzero(mask)[0]
    if idx.size < 4:
        return float("nan"), float("nan")
    mid = idx[len(idx) // 2]
    a, b = mask.copy(), mask.copy()
    a[mid:] = False
    b[:mid] = False
    return slope(t, y, a), slope(t, y, b)


#: The dwell times of the transient scan (ps) and the primary one.
TC_SCAN_PS = (1.0, 10.0, 100.0, 1000.0)
T_C_PS = 100.0


def short_lifetimes(wt, tc_fs):
    """(count, total duration in fs) of the completed dimer lifetimes shorter
    than tc_fs, from the binned histogram (the bin that straddles tc_fs by
    linear share)."""
    lo, hi, cnt = wt["lower_fs"], wt["upper_fs"], wt["dimer_lifetimes"]
    share = np.clip((tc_fs - lo) / np.where(hi > lo, hi - lo, 1.0), 0.0, 1.0)
    n = float(np.sum(cnt * share))
    dur = float(np.sum(cnt * share * 0.5 * (lo + np.minimum(hi, np.maximum(lo, tc_fs)))))
    return n, dur


def reactive_rates(a, b, pair_ns, exposure, n_short, short_pair_ns, free_sigma3, K_ref=float("nan")):
    """The rate constants of the events left after dropping n_short pairs
    formed and broken within t_c (short_pair_ns their pair time): k_d (1/ns)
    with its 95 % Poisson interval, k_a (sigma^3/ns), K_kin, and the
    chemical relaxation time 1 / (k_d + 4 k_a [M]) (ns; [M] in sigma^-3).
    Without reactions k_d is 0 and the time has a lower bound from the
    upper Poisson limit of k_d and the equilibrium constant K_ref."""
    ar, br = max(a - n_short, 0.0), max(b - n_short, 0.0)
    pair = pair_ns - short_pair_ns
    lo, hi = poisson_interval(int(round(br)))
    k_d = br / pair if pair > 0 else float("nan")
    k_a = ar / exposure if exposure and np.isfinite(exposure) else float("nan")
    k_d_hi = hi / pair if pair > 0 else float("nan")
    rate = k_d + 4 * k_a * free_sigma3 if br > 0 else float("nan")   # no reaction: only the bound
    K = k_a / k_d if k_d else float("nan")
    return {"reactive_associations": ar, "reactive_dissociations": br, "reactive_pair_ns": pair,
            "k_d_per_ns": k_d, "k_d_r_lo_per_ns": lo / pair if pair > 0 else float("nan"), "k_d_r_hi_per_ns": k_d_hi,
            "k_a_sigma3_per_ns": k_a, "K_kin": K,
            "tau_rate_ns": 1.0 / rate if rate > 0 else float("nan"),
            # with no reaction seen: at least this long (the upper k_d, K_kin = K)
            "tau_rate_lower_ns": 1.0 / (k_d_hi * (1 + 4 * K_ref * free_sigma3)) if br == 0 and k_d_hi
            and np.isfinite(K_ref) else float("nan")}


def ratio(x, y):
    return x / y if y and np.isfinite(y) else float("nan")


def lifetime_integral(t, c):
    """int c dt with c(0) = 1 (trapezoid over the logarithmic lags), up to the
    first lag where c < 0.01; (integral, decayed)."""
    t = np.concatenate([[0.0], t])
    c = np.concatenate([[1.0], c])
    ok = np.isfinite(c)
    t, c = t[ok], c[ok]
    below = np.nonzero(c < 0.01)[0]
    end = below[0] + 1 if below.size else len(t)
    trapezoid = getattr(np, "trapezoid", None) or np.trapz
    return float(trapezoid(c[:end], t[:end])), bool(below.size)


# --- Poisson bounds of the event counts ---

def chi2_quantile(p, nu):
    """The p quantile of chi^2 with nu degrees of freedom (Wilson-Hilferty;
    within 1% for nu >= 2, which is all a Poisson interval needs)."""
    z = normal_quantile(p)
    h = 2.0 / (9.0 * nu)
    return nu * max(0.0, 1.0 - h + z * math.sqrt(h)) ** 3


def normal_quantile(p):
    """The standard normal quantile (Acklam's rational approximation)."""
    a = [-3.969683028665376e01, 2.209460984245205e02, -2.759285104469687e02, 1.383577518672690e02,
         -3.066479806614716e01, 2.506628277459239e00]
    b = [-5.447609879822406e01, 1.615858368580409e02, -1.556989798598866e02, 6.680131188771972e01,
         -1.328068155288572e01]
    cc = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e00, -2.549732539343734e00,
          4.374664141464968e00, 2.938163982698783e00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e00, 3.754408661907416e00]
    lo = 0.02425
    if p < lo:
        q = math.sqrt(-2 * math.log(p))
        return (((((cc[0] * q + cc[1]) * q + cc[2]) * q + cc[3]) * q + cc[4]) * q + cc[5]) / \
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    if p > 1 - lo:
        return -normal_quantile(1 - p)
    q = p - 0.5
    r = q * q
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / \
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)


def poisson_interval(n, level=0.95):
    """The exact (Garwood) two-sided interval of the mean of a Poisson count n."""
    alpha = 1.0 - level
    lower = 0.0 if n == 0 else 0.5 * chi2_quantile(alpha / 2, 2 * n)
    upper = -math.log(alpha / 2) if n == 0 else 0.5 * chi2_quantile(1 - alpha / 2, 2 * n + 2)
    return lower, upper


# --- one run ---

def energy_conservation(run_dir, temperature_k):
    """The drift of the conserved energy (linear fit, k_B T per molecule per
    ns), its RMS about the fit (k_B T per molecule), the temperatures and the
    pressure series of the production."""
    s = an.table(Path(run_dir) / "samples.production.csv")
    inp = json.loads((Path(run_dir) / "input.json").read_text())
    dt = inp["MolecularDynamics"]["TimeStep"]
    if s is None or len(s["cycle"]) < 3:
        return {}
    t_ns = s["cycle"] * dt * 1e-6
    e = s["conserved_energy_per_particle_box1_K"]
    fit = np.polyfit(t_ns, e, 1)
    resid = e - np.polyval(fit, t_ns)
    tt, tr = s["translational_temperature_box1_K"], s["rotational_temperature_box1_K"]
    half = len(tt) // 2
    # The exchange of energy between translation and rotation: the
    # integrated autocorrelation time of T_rot - T_trans (NVE: the energy is
    # fixed, so the split is what relaxes); a lower bound when it reaches the
    # length of the run.
    step_ns = float(np.median(np.diff(t_ns))) if len(t_ns) > 1 else float("nan")
    tau_split, _ = an.integrated_time(tr - tt)
    return {"drift_kT_per_ns": float(fit[0] / temperature_k), "energy_rms_kT": float(resid.std() / temperature_k),
            "T_K": float(s["temperature_box1_K"].mean()), "T_trans_K": float(tt.mean()),
            "T_rot_K": float(tr.mean()), "T_target_K": temperature_k, "dt_fs": dt,
            "T_rot_first_half_K": float(tr[:half].mean()) if half else float("nan"),
            "T_rot_second_half_K": float(tr[half:].mean()) if half else float("nan"),
            "tau_rot_ns": tau_split * step_ns, "tau_rot_bound": float(2 * tau_split >= 0.1 * len(tt)),
            "length_ns": float(t_ns[-1] - t_ns[0])}


def wall_time(run_dir):
    """The wall time of the run in s (the Timesteps sections of the log)."""
    for name in ("output.txt", "log", "stdout.txt", "run.log"):
        p = Path(run_dir) / name
        if p.exists():
            total = 0.0
            for line in p.read_text(errors="replace").splitlines():
                if line.strip().startswith("wall_time_s"):
                    try:
                        total += float(line.split(":")[1])
                    except ValueError:
                        pass
            if total:
                return total
    return float("nan")


def relaxation_fit(t, f, f_eq, blocks=100, floor=0.15):
    """The chemical relaxation time from a trace f_d(t) that relaxes to f_eq:
    block averages, then the slope of ln((f - f_eq) / (f_0 - f_eq)) over the
    blocks while the ratio is above `floor` (the noise of the energy-based
    trace); (tau in the units of t, the initial excess f_0 - f_eq, the blocks
    used). nan without enough decay."""
    if t is None or len(t) < 2 * blocks or not np.isfinite(f_eq):
        return float("nan"), float("nan"), 0
    m = len(t) // blocks
    tb = t[:m * blocks].reshape(blocks, m).mean(axis=1)
    fb = f[:m * blocks].reshape(blocks, m).mean(axis=1)
    y0 = fb[0] - f_eq
    if y0 == 0:
        return float("nan"), y0, 0
    ratio_ = (fb - f_eq) / y0
    # up to the first block below the floor
    below = np.nonzero(ratio_ < floor)[0]
    end = below[0] if below.size else blocks
    if end < 4:
        return float("nan"), y0, int(end)
    slope = np.polyfit(tb[:end] - tb[0], np.log(np.clip(ratio_[:end], 1e-12, None)), 1)[0]
    return (-1.0 / slope if slope < 0 else float("inf")), float(y0), int(end)


def rate_law_trace(t, f0, k_a, k_d, rho, steps=20000):
    """f_d(t) of the rate law d[D]/dt = k_a [M]^2 - k_d [D] from f_d = f0,
    with number densities at the molecule density rho (sigma^-3):
    df/dt = 2 k_a rho (1 - f)^2 - k_d f (t in ns, k_a in sigma^3/ns, k_d
    in 1/ns); explicit Euler on a fine grid, interpolated at t."""
    t = np.asarray(t, dtype=float)
    grid = np.linspace(t.min(), t.max(), steps + 1)
    h = grid[1] - grid[0]
    y = np.empty_like(grid)
    y[0] = f0
    for i in range(steps):
        y[i + 1] = y[i] + h * (2 * k_a * rho * (1 - y[i]) ** 2 - k_d * y[i])
    return np.interp(t, grid, y)


def rate_law_deviation(t, f, k_a, k_d, rho, blocks=60):
    """The largest deviation of the block-averaged trace f(t) from the rate
    law started at its first block, over the initial excess |f_0 - f_eq|
    of the rate law (0: the trace is the rate law). nan without rates."""
    if t is None or len(t) < 2 * blocks or not (np.isfinite(k_a) and np.isfinite(k_d)) or k_d <= 0:
        return float("nan")
    m = len(t) // blocks
    tb = t[:m * blocks].reshape(blocks, m).mean(axis=1)
    fb = f[:m * blocks].reshape(blocks, m).mean(axis=1)
    law = rate_law_trace(tb, fb[0], k_a, k_d, rho)
    a, b = 2 * k_a * rho, k_d     # f_eq of the rate law: a (1 - f)^2 = b f
    f_eq = ((2 * a + b) - math.sqrt((2 * a + b) ** 2 - 4 * a * a)) / (2 * a)
    excess = abs(fb[0] - f_eq)
    return float(np.max(np.abs(fb - law)) / excess) if excess > 0 else float("nan")


def composition_trace(run_dir, u_bond_k):
    """f_d(t) from the potential energy every sample: f_d + 2 (U(t) - <U>) /
    U_bond, anchored at the run's production f_d (a bond carries U_bond, the
    Boltzmann-weighted pair energy inside R_c; the nonbonded energy of the
    dilute gas is small). (t_ns, f_d(t)) of the equilibration and the
    production."""
    d = Path(run_dir)
    cl = first_row(d / "clusters.production.csv")
    out = []
    inp = json.loads((d / "input.json").read_text())
    dt = inp["MolecularDynamics"]["TimeStep"]
    prod = an.table(d / "samples.production.csv")
    if cl is None or prod is None:
        return None
    u_mean = float(prod["potential_energy_per_particle_box1_K"].mean())
    for stage in ("equilibration", "production"):
        s = an.table(d / f"samples.{stage}.csv")
        if s is None:
            continue
        offset = 0 if stage == "equilibration" else inp.get("NumberOfEquilibrationCycles", 0)
        t = (s["cycle"] + offset) * dt * 1e-6
        f = cl["dimer_fraction"] + 2.0 * (s["potential_energy_per_particle_box1_K"] - u_mean) / u_bond_k
        out.append((t, f))
    if not out:
        return None
    return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out])


def md_run(run_dir, meta, fit_ps=None, dh_diss_kt=None, tst_per_ns=None):
    """Everything of one MD run (see the module); fit_ps = (lo, hi) to fix the
    transport window, else 5-50 tau_v."""
    d = Path(run_dir)
    inp = json.loads((d / "input.json").read_text())
    out = {}
    temperature = meta["temperature_K"]
    out.update(energy_conservation(d, temperature))
    out["wall_s"] = wall_time(d)
    av = first_row(d / "averages.production.csv")
    cl = first_row(d / "clusters.production.csv")
    if av is None or cl is None:
        return out
    n = cl["molecules"]
    T = av["temperature_K"]
    sigma = an.SIGMA_A
    volume_a3 = n / meta["rho"] * sigma ** 3
    L_m = volume_a3 ** (1.0 / 3.0) * ANGSTROM
    tau_ps = an.tau_fs() / 1000.0 if hasattr(an, "tau_fs") else 1.7122
    sizes = [cl.get(f"clusters_of_{k}", 0.0) for k in (1, 2, 3, 4)] + [cl.get("clusters_of_5_or_more", 0.0)]
    n1, n2 = sizes[0], sizes[1]
    out.update({"f_d": cl["dimer_fraction"], "x_agg": (3 * sizes[2] + 4 * sizes[3] + 5 * sizes[4]) / n,
                "x_D": n2 / (n1 + n2) if n1 + n2 else float("nan"), "n_species": sum(sizes),
                "overbonded": cl.get("overbonded_molecules", 0.0),
                "volume_A3": volume_a3, "L_sigma": volume_a3 ** (1 / 3) / sigma,
                "p_star": av["pressure_Pa"] * (sigma * ANGSTROM) ** 3 / (an.EPSILON_K * KB),
                "u_eps": av["potential_energy_per_particle_K"] / an.EPSILON_K})
    out["x_M"] = 1.0 - out["x_D"]
    out["rho_species"] = out["n_species"] / volume_a3 * sigma ** 3
    out["Z_species"] = out["p_star"] / (out["rho_species"] * T / an.EPSILON_K)
    out["K_hard"] = (n2 / volume_a3) / (n1 / volume_a3) ** 2 / sigma ** 3 if n1 else float("nan")
    ev = first_row(d / "cluster_events.production.csv")
    if ev:
        a, b = ev["associations"], ev["dissociations"]
        free = ev["free_molecule_density_per_A3"]
        pair_ns = ev["committed_dimers"] * ev["time_fs"] * 1e-6      # committed pair time, ns
        lo, hi = poisson_interval(int(b))
        k_d = ev["dissociation_rate_constant_per_ps"] * 1000.0      # 1/ns
        out.update({"associations": a, "dissociations": b, "events": a + b,
                    "balance_z": (a - b) / math.sqrt(a + b) if a + b else float("nan"),
                    "k_d_cross_per_ns": k_d, "k_d_cross_lo_per_ns": lo / pair_ns if pair_ns else float("nan"),
                    "k_d_cross_hi_per_ns": hi / pair_ns if pair_ns else float("nan"), "pair_time_ns": pair_ns,
                    "k_d_cross_per_tau": k_d * tau_ps / 1000.0,
                    "k_a_cross_sigma3_per_ns": ev["association_rate_constant_A3_per_ps"] * 1000.0 / sigma ** 3,
                    "free_density_sigma3": free * sigma ** 3,
                    "k_a_cross_L_per_mol_s": ev["association_rate_constant_L_per_mol_s"],
                    "K_kin_cross": ev["kinetic_equilibrium_constant_A3"] / sigma ** 3,
                    "K_committed": (ev["committed_dimers"] / volume_a3) / free ** 2 / sigma ** 3 if free
                    else float("nan"),
                    "tau_cross_ns": ev["rate_relaxation_time_fs"] * 1e-6,
                    "dimer_lifetime_ns": ev["dimer_lifetime_fs"] * 1e-6,
                    "completed_lifetimes": ev["completed_lifetimes"], "open_pairs": ev["open_pairs"],
                    "mean_completed_lifetime_ns": ev["mean_completed_lifetime_fs"] * 1e-6,
                    "mean_monomer_wait_ns": ev["mean_monomer_wait_fs"] * 1e-6})
        # The reactive events: drop the pairs formed and broken within t_c.
        # The exposure of k_a (int N_free^2 / V dt) is a / k_a.
        k_a_cross = out["k_a_cross_sigma3_per_ns"]
        out["free_exposure"] = a / k_a_cross if a and k_a_cross else float("nan")
        wt = an.table(d / "cluster_waiting_times.production.csv")
        for tc in TC_SCAN_PS:
            n_short, dur = short_lifetimes(wt, tc * 1000.0) if wt is not None and len(wt.get("lower_fs", [])) \
                else (0.0, 0.0)
            out[f"short_{tc:g}ps"] = n_short
            out[f"short_pair_ns_{tc:g}ps"] = dur * 1e-6
        out.update(reactive_rates(a, b, pair_ns, out["free_exposure"], out[f"short_{T_C_PS:g}ps"],
                                  out[f"short_pair_ns_{T_C_PS:g}ps"], out["free_density_sigma3"],
                                  out["K_committed"]))
        out["k_a_L_per_mol_s"] = out["k_a_cross_L_per_mol_s"] * ratio(out["k_a_sigma3_per_ns"], k_a_cross)
        out["k_d_per_tau"] = out["k_d_per_ns"] * tau_ps / 1000.0
        out["k_a_sigma3_per_tau"] = out["k_a_sigma3_per_ns"] * tau_ps / 1000.0
        out["transient_fraction"] = ratio(out[f"short_{T_C_PS:g}ps"], b)
        out["K_kin_over_K_committed"] = ratio(out["K_kin"], out["K_committed"])
        out["K_committed_over_K_hard"] = ratio(out["K_committed"], out["K_hard"])
        out["K_kin_over_K_hard"] = ratio(out["K_kin"], out["K_hard"])
        if tst_per_ns:
            out["k_d_TST_per_ns"] = tst_per_ns
            out["kappa_cross"] = k_d / tst_per_ns
            out["kappa"] = out["k_d_per_ns"] / tst_per_ns
    rel = first_row(d / "cluster_relaxation.production.csv")
    if rel:
        out["tau_r_ns"] = rel["relaxation_time_fs"] * 1e-6
        out["tau_r_decayed"] = rel["decayed"]
        out["run_over_tau_r"] = rel["stage_over_relaxation_time"]
    lt = an.table(d / "cluster_lifetime.production.csv")
    if lt is not None and len(lt["time_fs"]):
        hc, hc_ok = lifetime_integral(lt["time_fs"], lt["hard_continuous"])
        hi_, hi_ok = lifetime_integral(lt["time_fs"], lt["hard_intermittent"])
        st, st_ok = lifetime_integral(lt["time_fs"], lt["stable_states"])
        out.update({"tau_hard_continuous_ns": hc * 1e-6, "tau_hard_intermittent_ns": hi_ * 1e-6,
                    "tau_stable_ns": st * 1e-6, "recrossing": st / hc if hc > 0 else float("nan"),
                    "lifetimes_decayed": float(hc_ok and st_ok)})
        # The stabilized dimers: the slope of ln C_stable over the lags from
        # t_c to half the run (the longest lags have few origins).
        tl, cs = lt["time_fs"], lt["stable_states"]
        ok = (tl >= T_C_PS * 1000.0) & (tl <= 0.5 * tl.max()) & np.isfinite(cs) & (cs > 0.02)
        if ok.sum() >= 3:
            out["k_d_stable_corr_per_ns"] = float(-np.polyfit(tl[ok], np.log(cs[ok]), 1)[0] * 1e6)
    # Self-diffusion: the VACF first (it sets tau_v and the window).
    m_amu = inp["Components"][0]["Mass"]
    kT_over_m = KB * T / (m_amu * AMU) / (ANGSTROM / FS) ** 2  # A^2/fs^2
    va = an.table(d / "velocity_autocorrelation.production.csv")
    df = an.table(d / "diffusion.production.csv")
    tau_v = float("nan")
    if va is not None and len(va["time_fs"]) > 3:
        tv, cv, dv = va["time_fs"], va["vacf_N_A2_per_fs2"], va["diffusion_N_A2_per_fs"]
        tail = tv >= 0.8 * tv.max()
        out["D_VACF_end"] = float(dv[tail].mean()) * A2_PER_FS
        out["vacf_end_over_start"] = float(abs(cv[tail].mean()) / cv[0]) if cv[0] else float("nan")
        out["vacf_range_ps"] = float(tv.max() / 1000)
        tau_v = float(dv[tail].mean() / kT_over_m)
    out["tau_v_ps"] = tau_v / 1000.0
    run_fs = out.get("length_ns", meta.get("ns", 1.0)) * 1e6
    if fit_ps:
        lo, hi = fit_ps[0] * 1000.0, fit_ps[1] * 1000.0
    elif np.isfinite(tau_v) and tau_v > 0:
        lo, hi = 5.0 * tau_v, min(50.0 * tau_v, 0.1 * run_fs)
    else:
        lo, hi = 0.01 * run_fs, 0.1 * run_fs
    out["fit_window_short"] = float(hi < 2.0 * lo)
    if hi < 2.0 * lo:
        lo = 0.5 * hi
    out["fit_lo_ps"], out["fit_hi_ps"] = lo / 1000, hi / 1000
    if df is not None:
        t, nc, msd = df["time_fs"], df["correlations"], df["msd_N_A2"]
        m = window(t, nc, lo, hi)
        out["D_E"] = slope(t, msd, m) / 6.0 * A2_PER_FS
        a_, b_ = half_slopes(t, msd, m)
        out["D_halves_ratio"] = ratio(b_, a_)
        if va is not None:
            inwin = (va["time_fs"] >= lo) & (va["time_fs"] <= hi)
            out["D_VACF"] = (float(va["diffusion_N_A2_per_fs"][inwin].mean()) * A2_PER_FS if inwin.any()
                             else out.get("D_VACF_end", float("nan")))
            out["D_E_over_D_VACF"] = ratio(out["D_E"], out["D_VACF"])
    cd = an.table(d / "cluster_diffusion.production.csv")
    if cd is not None and len(cd["time_fs"]):
        m = window(cd["time_fs"], cd["correlations"], lo, hi)
        out["D_monomer"] = slope(cd["time_fs"], cd["stable_msd_monomer_A2"], m) / 6.0 * A2_PER_FS
        md_ = m & (cd["stable_dimers"] > 0)
        out["D_dimer"] = slope(cd["time_fs"], cd["stable_msd_dimer_A2"], md_) / 6.0 * A2_PER_FS
    vi = an.table(d / "viscosity.production.csv")
    if vi is not None and len(vi["time_fs"]):
        t = vi["time_fs"]
        m = window(t, vi["correlations"], lo, hi)
        out["eta_mPa_s"] = slope(t, vi["einstein_mPa_s_fs"], m)
        a_, b_ = half_slopes(t, vi["einstein_mPa_s_fs"], m)
        out["eta_halves_ratio"] = ratio(b_, a_)
        if "bulk_einstein_mPa_s_fs" in vi:
            # The bulk viscosity collects the slow exchanges of energy: the
            # rotations (tau_rot) and the reaction (tau_rate): its window
            # starts at 5 times the slower one (when the run allows).
            slow = [out.get("tau_rate_ns", float("nan")), out.get("tau_rot_ns", float("nan"))]
            slow = [x for x in slow if np.isfinite(x)]
            tr = max(slow) * 1e6 if slow else float("nan")
            blo = max(lo, 5.0 * tr) if np.isfinite(tr) else lo
            bhi = max(hi, min(10.0 * blo, 0.1 * run_fs))
            mb = window(t, vi["correlations"], blo, bhi)
            out["eta_V_mPa_s"] = slope(t, vi["bulk_einstein_mPa_s_fs"], mb)
            out["eta_V_fast_mPa_s"] = slope(t, vi["bulk_einstein_mPa_s_fs"], m)
            a_, b_ = half_slopes(t, vi["bulk_einstein_mPa_s_fs"], mb)
            out["eta_V_halves_ratio"] = ratio(b_, a_)
            out["eta_V_window_ps"] = (blo / 1000, bhi / 1000)
            out["eta_V_resolved"] = float(np.isfinite(tr) and 5.0 * tr <= 0.1 * run_fs)
    tc = an.table(d / "thermal_conductivity.production.csv")
    if tc is not None and len(tc["time_fs"]):
        t = tc["time_fs"]
        m = window(t, tc["correlations"], lo, hi)
        lam = slope(t, tc["einstein_W_per_m_K_fs"], m)
        a_, b_ = half_slopes(t, tc["einstein_W_per_m_K_fs"], m)
        out["lambda_W_m_K"] = lam
        out["lambda_halves_ratio"] = ratio(b_, a_)
        if "dimer_moment_A2" in tc:
            s_dd = slope(t, tc["dimer_moment_A2"], m)          # A^2 / fs, per component
            s_ed = slope(t, tc["cross_moment_K_A2"], m)        # K A^2 / fs
            scale = KB / (ANGSTROM * FS) / (2.0 * volume_a3 * T * T)
            lam_r = scale * s_ed ** 2 / s_dd if s_dd > 0 else float("nan")
            n_pair = n1 + n2
            x_d = n2 / n_pair if n_pair else float("nan")
            x_m = 1.0 - x_d
            d_ms = ((1 + x_d) ** 2 * s_dd / (2.0 * n_pair * x_d * x_m) * A2_PER_FS if x_d > 0 and x_m > 0
                    else float("nan"))
            out.update({"s_dd": s_dd, "s_ed": s_ed, "lambda_R": lam_r, "lambda_0": lam - lam_r,
                        "lambda_R_fraction": ratio(lam_r, lam), "h_eff_kT": -s_ed / s_dd / T if s_dd else float("nan"),
                        "D_MS": d_ms})
            n_species_m3 = n_pair / (volume_a3 * ANGSTROM ** 3)
            if dh_diss_kt is not None and np.isfinite(d_ms):
                out["dH_diss_kT"] = dh_diss_kt
                out["lambda_BB"] = KB * n_species_m3 * d_ms * dh_diss_kt ** 2 * x_d * x_m / (1 + x_d) ** 2
                out["lambda_R_over_BB"] = ratio(lam_r, out["lambda_BB"])
            if np.isfinite(d_ms) and out.get("tau_rate_ns", float("nan")) > 0:
                ell = math.sqrt(d_ms * out["tau_rate_ns"] * 1e-9)
                out["ell_sigma"] = ell / (sigma * ANGSTROM)
                out["Damkohler"] = (L_m / ell) ** 2
    if "D_E" in out and out.get("eta_mPa_s", 0) > 0:
        out["D_YH"] = out["D_E"] + YEH_HUMMER * KB * T / (6 * math.pi * out["eta_mPa_s"] * 1e-3 * L_m)
    return out


# --- reference values of the dilute gas ---

def omega11(t):
    """The Lennard-Jones collision integral Omega(1,1)* (Neufeld et al. 1972)."""
    return 1.06036 / t ** 0.15610 + 0.19300 * math.exp(-0.47635 * t) + 1.03587 * math.exp(-1.52996 * t) \
        + 1.76474 * math.exp(-3.89411 * t)


def omega22(t):
    """The Lennard-Jones collision integral Omega(2,2)* (Neufeld et al. 1972)."""
    return 1.16145 / t ** 0.14874 + 0.52487 * math.exp(-0.77320 * t) + 2.16178 * math.exp(-2.43787 * t) \
        - 6.435e-4 * t ** 0.14874 * math.sin(18.0323 * t ** -0.76830 - 7.27371)


def chapman_enskog(t_star, rho, mass_amu, sigma_a, eps_k):
    """First-order Chapman-Enskog transport of the Lennard-Jones monomer gas
    (no bond), SI: a reference of the order of magnitude, not a prediction
    (the patch attraction and the reaction change the cross-sections, the
    rotations add an Eucken term n D k to lambda)."""
    m = mass_amu * AMU
    s = sigma_a * ANGSTROM
    kT = KB * eps_k * t_star
    eta = 5.0 / 16.0 * math.sqrt(math.pi * m * kT) / (math.pi * s * s * omega22(t_star))
    lam_t = 15.0 / 4.0 * KB / m * eta
    n = rho / s ** 3
    d = 3.0 / 8.0 * math.sqrt(math.pi * kT / m) / (n * math.pi * s * s * omega11(t_star))
    return {"eta_CE_mPa_s": eta * 1e3, "lambda_CE_trans_W_m_K": lam_t, "D_CE_m2_s": d,
            "lambda_CE_eucken_W_m_K": lam_t + n * d * KB,
            "mean_free_path_sigma": 1.0 / (math.sqrt(2.0) * math.pi * rho)}


# --- the family's pair thermodynamics ---

def family_thermo(k=5.0, t_star=1.0):
    """Per barrier: the table of the family (eps_b, w_b, the PMF extrema) and
    the pair thermodynamics of K(T) at T* (models/patchy_lj/K5)."""
    import csv
    base = ROOT / "models" / "patchy_lj" / f"K{k:g}"
    out = {}
    for r in csv.DictReader(open(base / f"patchyLJ_K{k:g}_family.csv")):
        out[float(r["B"])] = {key: float(r[key]) for key in r if r[key] not in ("", None) and _num(r[key])}
    path = base / "temperature" / "K_of_T.csv"
    if path.exists():
        for r in csv.DictReader(open(path)):
            if abs(float(r["T_star"]) - t_star) < 1e-9 and float(r["B"]) in out:
                out[float(r["B"])].update({f"T_{key}": float(r[key]) for key in r if _num(r[key])})
    return out


def _num(x):
    try:
        float(x)
        return True
    except ValueError:
        return False


_TST = {}


def tst_per_ns(spec, tau_ps):
    """The PMF transition-state k_d of a model in 1/ns (stage 1 dilute.py)."""
    if spec not in _TST:
        import patchylj_family as fam
        import patchylj_model as plm
        model = plm.load(spec)
        res = fam.analyse(model["patch"], model["T_star"], full=True)
        R, W = res["_R"], res["_W"]
        inside = R <= res["r_top"]
        trapezoid = getattr(np, "trapezoid", None) or np.trapz
        integral = float(trapezoid(R[inside] ** 2 * np.exp(-W[inside]), R[inside]))
        flux = math.sqrt(model["T_star"] / (2.0 * math.pi * 0.5))  # mu = m / 2, m = 1
        per_tau = flux * res["r_top"] ** 2 * math.exp(-res["w_top"]) / integral
        _TST[spec] = per_tau / (tau_ps / 1000.0)
    return _TST[spec]


# --- replicas and durations ---

def replica_stats(values):
    v = np.array([x for x in values if x is not None and np.isfinite(x)], float)
    if v.size == 0:
        return float("nan"), float("nan"), 0
    return float(v.mean()), (float(v.std(ddof=1) / math.sqrt(v.size)) if v.size > 1 else float("nan")), int(v.size)


def required_ns(mean, sem, total_ns, target):
    """The total simulated time (ns, all replicas) for a relative standard
    error `target`, from the error `sem` of `mean` measured over `total_ns`:
    the error falls as 1 / sqrt(total time)."""
    if not (np.isfinite(sem) and mean) or sem <= 0:
        return float("nan")
    return total_ns * (abs(sem / mean) / target) ** 2
