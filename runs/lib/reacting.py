"""The analysis of one molecular dynamics run of a reacting toy fluid
(stages 2 and 3): composition, kinetics, energy conservation and the
transport coefficients with their convergence diagnostics.

Conventions (number densities, the rate law d[D]/dt = k_a [M]^2 - k_d [D]
of docs/cluster-sampling.md):

  K_hard       [D]/[M]^2 of the hard clusters of the chemical criterion
               (dimers = clusters of two, monomers = clusters of one), sigma^3
  K_committed  [D]/[M]^2 of the committed (stable-state) pairs and free
               molecules: the populations the rate constants use
  K_kin        k_a / k_d; detailed balance makes K_kin = K_committed up to the
               imbalance of the association and dissociation counts, so the
               consistent kinetic test is K_kin against K_committed, and
               K_committed / K_hard is the effect of the state definition
  recrossing   tau_stable / tau_hard_continuous: the integral of the stable-
               state survival over that of the continuous hard survival
               (how many hard bond breaks one dissociation takes)

Transport (Einstein-Helfand slopes over a fit window, by default from 5 to
50 velocity correlation times tau_v = D m / k_B T, within the lags with at
least 50 time origins and a tenth of the run):

  D_E, D_VACF  self-diffusion of the centres of mass from the MSD slope and
               from the VACF plateau (its running integral averaged over the
               window), and their consistency: the local MSD slope at the
               VACF lags (d MSD / dt / 6 = int_0^t VACF exactly)
  D_YH         D_E + 2.837297 k_B T / (6 pi eta L) (Yeh-Hummer)
  eta, lambda  shear viscosity and thermal conductivity (heat current) from
               the Helfand moments; their convergence: the slope of the
               second half of the window over that of the first half
  lambda_R     reactive part, from the Onsager coefficients of the heat and
               dimer currents: (k_B / 2 V T^2) s_ed^2 / s_dd; lambda_0 =
               lambda - lambda_R (zero dimer current, "frozen")
  h_eff        -s_ed / s_dd: the energy carried per unit dimer current (k_B T)
  D_MS         Maxwell-Stefan mutual diffusivity of monomers and dimers
               (barycentric frame, ideal mixture): (1 + x_D)^2 s_dd / (2
               N_species x_D x_M), s_dd the slope of the dimer moment per
               component
  lambda_BB    Butler-Brokaw: k_B n_species D_MS (dH / k_B T)^2 x_D x_M /
               (1 + x_D)^2, with dH the dissociation enthalpy of the pair
               integrals (with h_eff in place of dH it equals lambda_R
               identically)
  ell, Da      reaction-diffusion length sqrt(D_MS tau_r) and the Damkohler
               number (L / ell)^2 of the box

Needs numpy.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np

import analysis as an

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))  # pair_integrals

KB = 1.380649e-23
ANGSTROM = 1e-10
FS = 1e-15
A2_PER_FS = 1e-5  # m^2/s
YEH_HUMMER = 2.837297


def first_row(path):
    t = an.table(path)
    if t is None:
        return None
    return {k: float(v[0]) for k, v in t.items()}


def last_row(path):
    t = an.table(path)
    if t is None or not len(next(iter(t.values()))):
        return None
    return {k: float(v[-1]) for k, v in t.items()}


def window(t, ncorr, lo_fs, hi_fs, min_corr=50):
    """The lags in [lo_fs, hi_fs] with at least `min_corr` time origins; for a
    run too short for that, the upper half of the lags it resolves (with
    at least 5 origins), so that pilots still give rough numbers."""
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
    """The slopes over the first and second half (in log time) of the window."""
    idx = np.nonzero(mask)[0]
    if idx.size < 4:
        return float("nan"), float("nan")
    mid = idx[len(idx) // 2]
    a, b = mask.copy(), mask.copy()
    a[mid:] = False
    b[:mid] = False
    return slope(t, y, a), slope(t, y, b)


def lifetime_integral(t, c):
    """int c dt with c(0) = 1, trapezoidal over the logarithmic lags, up to the
    first lag where c < 0.01 (`decayed`) or the last lag (a lower bound)."""
    t = np.concatenate([[0.0], t])
    c = np.concatenate([[1.0], c])
    ok = np.isfinite(c)
    t, c = t[ok], c[ok]
    below = np.nonzero(c < 0.01)[0]
    end = below[0] + 1 if below.size else len(t)
    trapezoid = getattr(np, "trapezoid", None) or np.trapz
    return float(trapezoid(c[:end], t[:end])), bool(below.size)


def energy_conservation(run_dir, temperature_k):
    """The drift of the conserved energy (linear fit, k_B T per molecule per
    ns), its RMS about the fit (k_B T per molecule) and the temperatures."""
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
    return {"drift_kT_per_ns": float(fit[0] / temperature_k), "energy_rms_kT": float(resid.std() / temperature_k),
            "T_mean_K": float(s["temperature_box1_K"].mean()), "T_trans_K": float(tt.mean()),
            "T_rot_K": float(tr.mean()), "T_target_K": temperature_k, "dt_fs": dt,
            "length_ns": float(t_ns[-1] - t_ns[0])}


def md_run(run_dir, meta, fit_ps=None, dh_diss_kt=None):
    """Everything of one MD run (see the module); fit_ps = (lo, hi) to fix the
    window, else 5-50 tau_v."""
    d = Path(run_dir)
    inp = json.loads((d / "input.json").read_text())
    out = {}
    temperature = meta["temperature_K"]
    out.update(energy_conservation(d, temperature))
    av = first_row(d / "averages.production.csv")
    cl = first_row(d / "clusters.production.csv")
    if av is None or cl is None:
        return out
    n = cl["molecules"]
    T = av["temperature_K"]
    sigma = an.SIGMA_A
    volume_a3 = n / meta["rho"] * sigma ** 3
    L_m = volume_a3 ** (1.0 / 3.0) * ANGSTROM
    sizes = [cl.get(f"clusters_of_{k}", 0.0) for k in (1, 2, 3, 4)] + [cl.get("clusters_of_5_or_more", 0.0)]
    n1, n2 = sizes[0], sizes[1]
    species = sum(sizes)
    out.update({"T_K": T, "f_d": cl["dimer_fraction"], "x_agg": (3 * sizes[2] + 4 * sizes[3] + 5 * sizes[4]) / n,
                "x_D": n2 / (n1 + n2) if n1 + n2 else float("nan"), "n_species": species,
                "volume_A3": volume_a3, "L_sigma": volume_a3 ** (1 / 3) / sigma,
                "p_star": av["pressure_Pa"] * (sigma * ANGSTROM) ** 3 / (an.EPSILON_K * KB),
                "u_eps": av["potential_energy_per_particle_K"] / an.EPSILON_K})
    out["x_M"] = 1.0 - out["x_D"]
    out["K_hard"] = (n2 / volume_a3) / (n1 / volume_a3) ** 2 / sigma ** 3 if n1 else float("nan")
    ev = last_row(d / "cluster_events.production.csv")
    if ev:
        a, b = ev["associations"], ev["dissociations"]
        free = ev["free_molecule_density_per_A3"]
        out.update({"associations": a, "dissociations": b,
                    "balance_z": (a - b) / math.sqrt(a + b) if a + b else float("nan"),
                    "k_d_per_ps": ev["dissociation_rate_constant_per_ps"],
                    "k_a_sigma3_per_ps": ev["association_rate_constant_A3_per_ps"] / sigma ** 3,
                    "K_kin": ev["kinetic_equilibrium_constant_A3"] / sigma ** 3,
                    "K_committed": (ev["committed_dimers"] / volume_a3) / free ** 2 / sigma ** 3 if free else float("nan"),
                    "tau_rate_ps": ev["rate_relaxation_time_fs"] / 1000.0,
                    "dimer_lifetime_ps": ev["dimer_lifetime_fs"] / 1000.0})
        def ratio(x, y):  # nan when a run has no (committed) dimer
            return x / y if y else float("nan")
        out["K_kin_over_K_committed"] = ratio(out["K_kin"], out["K_committed"])
        out["K_committed_over_K_hard"] = ratio(out["K_committed"], out["K_hard"])
        out["K_kin_over_K_hard"] = ratio(out["K_kin"], out["K_hard"])
    rel = first_row(d / "cluster_relaxation.production.csv")
    if rel:
        out["tau_r_ps"] = rel["relaxation_time_fs"] / 1000.0
        out["tau_r_decayed"] = rel["decayed"]
        out["run_over_tau_r"] = rel["stage_over_relaxation_time"]
    lt = an.table(d / "cluster_lifetime.production.csv")
    if lt is not None and len(lt["time_fs"]):
        hc, hc_ok = lifetime_integral(lt["time_fs"], lt["hard_continuous"])
        st, st_ok = lifetime_integral(lt["time_fs"], lt["stable_states"])
        out.update({"tau_hard_continuous_ps": hc / 1000, "tau_stable_ps": st / 1000,
                    "recrossing": st / hc if hc > 0 else float("nan"), "lifetimes_decayed": float(hc_ok and st_ok)})
    # Self-diffusion: the VACF first (it sets tau_v and the window).
    m_amu = inp["Components"][0]["Mass"]
    kT_over_m = KB * T / (m_amu * 1.66053906660e-27) / (ANGSTROM / FS) ** 2  # A^2/fs^2
    va = an.table(d / "velocity_autocorrelation.production.csv")
    df = an.table(d / "diffusion.production.csv")
    if va is not None and len(va["time_fs"]) > 3:
        tv, cv, dv = va["time_fs"], va["vacf_N_A2_per_fs2"], va["diffusion_N_A2_per_fs"]
        tail = tv >= 0.8 * tv.max()
        out["D_VACF_end"] = float(dv[tail].mean()) * A2_PER_FS
        out["vacf_end_over_start"] = float(abs(cv[tail].mean()) / cv[0]) if cv[0] else float("nan")
        out["vacf_range_ps"] = float(tv.max() / 1000)
        tau_v = float(dv[tail].mean() / kT_over_m)
    elif df is not None:
        tau_v = float("nan")
    else:
        return out
    out["tau_v_ps"] = tau_v / 1000.0 if np.isfinite(tau_v) else float("nan")
    run_fs = out.get("length_ns", meta.get("ns", 1.0)) * 1e6
    if fit_ps:
        lo, hi = fit_ps[0] * 1000.0, fit_ps[1] * 1000.0
    elif np.isfinite(tau_v) and tau_v > 0:
        lo, hi = 5.0 * tau_v, min(50.0 * tau_v, 0.1 * run_fs)
    else:
        lo, hi = 0.01 * run_fs, 0.1 * run_fs
    out["fit_window_short"] = float(hi < 2.0 * lo)  # the run is too short for 5-50 tau_v
    if hi < 2.0 * lo:
        lo = 0.5 * hi
    out["fit_lo_ps"], out["fit_hi_ps"] = lo / 1000, hi / 1000
    if df is not None:
        t, nc, msd = df["time_fs"], df["correlations"], df["msd_N_A2"]
        m = window(t, nc, lo, hi)
        out["D_E"] = slope(t, msd, m) / 6.0 * A2_PER_FS
        if va is not None:
            inwin = (va["time_fs"] >= lo) & (va["time_fs"] <= hi)
            out["D_VACF"] = float(va["diffusion_N_A2_per_fs"][inwin].mean()) * A2_PER_FS if inwin.any() else out.get("D_VACF_end")
            out["D_E_over_D_VACF"] = out["D_E"] / out["D_VACF"] if out.get("D_VACF") else float("nan")
            # Local MSD slope at the VACF lags inside the MSD range.
            local = np.gradient(msd, t) / 6.0
            common = (va["time_fs"] > t[1]) & (va["time_fs"] < t[-1]) & (va["time_fs"] > 0)
            if common.any():
                lt_ = np.interp(va["time_fs"][common], t, local)
                rel_ = np.abs(lt_ / va["diffusion_N_A2_per_fs"][common] - 1.0)
                late = va["time_fs"][common] >= lo
                out["local_slope_vs_vacf_max"] = float(rel_[late].max()) if late.any() else float("nan")
    cd = an.table(d / "cluster_diffusion.production.csv")
    if cd is not None and len(cd["time_fs"]):
        m = window(cd["time_fs"], cd["correlations"], lo, hi)
        out["D_monomer"] = slope(cd["time_fs"], cd["stable_msd_monomer_A2"], m) / 6.0 * A2_PER_FS
        out["D_dimer"] = slope(cd["time_fs"], cd["stable_msd_dimer_A2"], m) / 6.0 * A2_PER_FS
    vi = an.table(d / "viscosity.production.csv")
    if vi is not None and len(vi["time_fs"]):
        m = window(vi["time_fs"], vi["correlations"], lo, hi)
        out["eta_mPa_s"] = slope(vi["time_fs"], vi["einstein_mPa_s_fs"], m)
        a, b = half_slopes(vi["time_fs"], vi["einstein_mPa_s_fs"], m)
        out["eta_halves_ratio"] = b / a if a else float("nan")
    tc = an.table(d / "thermal_conductivity.production.csv")
    if tc is not None and len(tc["time_fs"]):
        t = tc["time_fs"]
        m = window(t, tc["correlations"], lo, hi)
        lam = slope(t, tc["einstein_W_per_m_K_fs"], m)
        a, b = half_slopes(t, tc["einstein_W_per_m_K_fs"], m)
        out["lambda_W_m_K"] = lam
        out["lambda_halves_ratio"] = b / a if a else float("nan")
        if "dimer_moment_A2" in tc:
            s_dd = slope(t, tc["dimer_moment_A2"], m)          # A^2 / fs, per component
            s_ed = slope(t, tc["cross_moment_K_A2"], m)        # K A^2 / fs
            scale = KB / (ANGSTROM * FS) / (2.0 * volume_a3 * T * T)
            lam_r = scale * s_ed ** 2 / s_dd if s_dd > 0 else float("nan")
            n_pair = n1 + n2
            x_d = n2 / n_pair if n_pair else float("nan")
            x_m = 1.0 - x_d
            d_ms = (1 + x_d) ** 2 * s_dd / (2.0 * n_pair * x_d * x_m) * A2_PER_FS if x_d > 0 and x_m > 0 else float("nan")
            out.update({"s_dd": s_dd, "s_ed": s_ed, "lambda_R": lam_r, "lambda_0": lam - lam_r,
                        "lambda_R_fraction": lam_r / lam if lam else float("nan"),
                        "h_eff_kT": -s_ed / s_dd / T if s_dd else float("nan"), "D_MS": d_ms})
            n_species_m3 = n_pair / (volume_a3 * ANGSTROM ** 3)
            if dh_diss_kt is not None and np.isfinite(d_ms):
                out["dH_diss_kT"] = dh_diss_kt
                out["lambda_BB"] = KB * n_species_m3 * d_ms * dh_diss_kt ** 2 * x_d * x_m / (1 + x_d) ** 2
                out["lambda_R_over_BB"] = lam_r / out["lambda_BB"] if out["lambda_BB"] else float("nan")
            if np.isfinite(d_ms) and out.get("tau_r_ps", float("nan")) > 0:
                ell = math.sqrt(d_ms * out["tau_r_ps"] * 1e-12)
                out["ell_sigma"] = ell / (sigma * ANGSTROM)
                out["Damkohler"] = (L_m / ell) ** 2
    if "D_E" in out and out.get("eta_mPa_s", 0) > 0:
        out["D_YH"] = out["D_E"] + YEH_HUMMER * KB * T / (6 * math.pi * out["eta_mPa_s"] * 1e-3 * L_m)
    return out


_PAIR = {}


def pair_prediction(spec, t_star):
    """The two-body (dilute) predictions of scripts/pair_integrals.py for
    the model `spec` at T* (shifted-force tail): K, B2, B2_nb, dH_diss_kT,
    the PMF depth and barrier; {} when numpy or the model is missing."""
    key = (spec, round(t_star, 6))
    if key not in _PAIR:
        try:
            import pair_integrals as pi
            _PAIR[key] = pi.describe(spec, t_star, "shifted-force")
        except (ImportError, SystemExit, ValueError, KeyError, OSError) as e:
            print(f"pair integrals of {spec}: {e}", file=sys.stderr)
            _PAIR[key] = {}
    return _PAIR[key]


def spec_of(meta):
    """The model spec of a run's metadata (toy:D=..,B=.. or knots:...)."""
    return meta.get("spec") or f"toy:D={meta['D']:g},B={meta['B']:g}"


#: Observables of the duration estimate and their default relative targets.
TARGETS = {"D_E": 0.02, "eta_mPa_s": 0.05, "lambda_W_m_K": 0.05, "lambda_R": 0.10, "D_MS": 0.05,
           "k_d_per_ps": 0.05, "f_d": 0.01}


def replica_stats(values):
    v = np.array([x for x in values if x is not None and np.isfinite(x)], float)
    if v.size == 0:
        return float("nan"), float("nan"), 0
    return float(v.mean()), (float(v.std(ddof=1) / math.sqrt(v.size)) if v.size > 1 else float("nan")), int(v.size)


def required_ns(mean, sem, replicas, ns_per_replica, target, production_replicas):
    """The production length per replica for a relative standard error
    `target` with `production_replicas` replicas, from the error of this
    group (sem over `replicas` runs of ns_per_replica each): the error
    falls as 1 / sqrt(total time)."""
    if not (np.isfinite(sem) and mean) or replicas < 2:
        return float("nan")
    rel = abs(sem / mean)
    return ns_per_replica * replicas * (rel / target) ** 2 / production_replicas
