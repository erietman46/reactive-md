#!/usr/bin/env python3
"""Collect stage 2: reaction kinetics, MD equilibrium validation and the
transport pilots of the reacting PatchyLJ gas.

    python3 collect.py CAMPAIGN [CAMPAIGN ...] --states STATES [STATES ...] \\
        [--results-dir DIR] [--plots] [--stage1 dilute_database.json]

CAMPAIGN: the md, size and relax campaigns of make_inputs.py and their
extensions (stage2-md-ext1, ...); the runs of one point (B, rho*, N, series)
are pooled over every campaign. STATES: the Monte Carlo start states (the
MC composition at the same N).

Per point (the replicas: mean, standard error; the events pooled):

  monitoring   energy drift (k_B T per molecule per ns) and RMS, T, T_trans
               and T_rot against the target, x_agg, overbonded molecules,
               S(k_min), cell dispersion and their drift over the frames
  composition  f_d and K_hard of MD (NVE) and MC at the same N, their z;
               K against the pair K_chem; the relax series from both sides
  kinetics     every committed crossing and the reactive events (the pairs
               formed and broken within t_c dropped, lib/reacting.py: the
               transients of the low-pressure regime), the t_c scan of k_d
               (its plateau), the reactive k_d with its Poisson 95 %
               interval, k_a, K_kin against K_committed (detailed balance)
               and K_hard, kappa = k_d / k_d(TST), k_d from the long-lag
               stable-state survival, the lifetimes, the chemical relaxation
               time 1 / (k_d + 4 k_a [M]) (a lower bound without reactions)
               and the run length in it; the PMF association and
               dissociation barriers
  transport    D (MSD and VACF), D_YH, eta, eta_V (bulk), lambda, lambda_0,
               lambda_R, D_MS, lambda_BB, the convergence of the slopes; the
               Chapman-Enskog references of the monomer gas
  durations    the total ns for each target (k_d 2 % and 5 %, f_d 1 %, D 2 %,
               eta and lambda 5 %, lambda_R and eta_V 10 %); points with
               fewer than --min-events reactive dissociations give bounds,
               not values
  finite size  every observable against N (the size series)

Writes (--results-dir, default: only stdout and CAMPAIGN/stage2.json):
RESULTS.md (blocks stage2-*), kinetics_database.json, kinetics.csv,
transport.csv, stage3_recommendation.json and plots/ (--plots).
"""

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
sys.path.insert(0, str(HERE.parents[2] / "scripts"))
import analysis as an  # noqa: E402
import reacting as rx  # noqa: E402
import results  # noqa: E402
import structure  # noqa: E402

STAGE1 = HERE.parents[1] / "patchylj-k5" / "stage1-dilute" / "dilute_database.json"
TAU_PS = an.tau_fs() / 1000.0
#: The relative targets of the durations.
TARGETS = {"k_d_per_ns": 0.02, "f_d": 0.01, "D_E": 0.02, "eta_mPa_s": 0.05, "lambda_W_m_K": 0.05,
           "lambda_R": 0.10, "eta_V_mPa_s": 0.10}
#: The observables averaged over the replicas.
KEYS = ["f_d", "x_agg", "overbonded", "K_hard", "Z_species", "p_star", "u_eps", "drift_kT_per_ns", "energy_rms_kT",
        "T_K", "T_trans_K", "T_rot_K", "T_rot_first_half_K", "T_rot_second_half_K", "k_d_per_ns", "k_a_sigma3_per_ns",
        "k_d_cross_per_ns", "k_a_cross_sigma3_per_ns", "K_kin_cross", "tau_cross_ns", "transient_fraction",
        "kappa_cross", "free_density_sigma3",
        "K_kin", "K_committed", "K_kin_over_K_committed", "K_committed_over_K_hard", "K_kin_over_K_hard",
        "tau_r_ns", "tau_rate_ns", "run_over_tau_r", "tau_rot_ns", "dimer_lifetime_ns", "mean_completed_lifetime_ns",
        "mean_monomer_wait_ns", "k_d_stable_corr_per_ns", "tau_hard_continuous_ns", "tau_hard_intermittent_ns",
        "tau_stable_ns", "recrossing", "kappa", "tau_v_ps", "D_E", "D_VACF", "D_E_over_D_VACF", "D_halves_ratio",
        "D_YH", "D_monomer", "D_dimer", "vacf_end_over_start", "eta_mPa_s", "eta_halves_ratio", "eta_V_mPa_s",
        "eta_V_fast_mPa_s", "eta_V_halves_ratio", "lambda_W_m_K", "lambda_halves_ratio", "lambda_0", "lambda_R",
        "lambda_R_fraction", "h_eff_kT", "D_MS", "lambda_BB", "lambda_R_over_BB", "ell_sigma", "Damkohler",
        "S_k1", "dispersion", "S_k1_drift", "largest_group"]


def load(campaign):
    m = an.manifest(campaign)
    return m["runs"] if m else {}


def finished(run_dir):
    return (Path(run_dir) / "averages.production.csv").exists()


def key_of(meta):
    return (meta.get("series", "md"), meta["B"], meta["rho"], meta["n"], meta.get("side"))


def label(key):
    series, b, rho, n, side = key
    return f"B={b:g} rho*={rho:g} N={n}" + (f" {series}" if series not in ("md",) else "") + \
        (f" from {side}" if side else "")


def mc_states(campaigns):
    """Per (B, rho, N): the f_d, K_hard and x_agg of the MC states over seeds."""
    out = defaultdict(lambda: defaultdict(list))
    for camp in campaigns:
        for run, meta in load(camp).items():
            d = Path(camp) / run
            cl = rx.first_row(d / "clusters.production.csv")
            if cl is None:
                continue
            n = cl["molecules"]
            v = n / meta["rho"]  # sigma^3
            n1, n2 = cl["clusters_of_1"], cl["clusters_of_2"]
            agg = sum(k * cl.get(f"clusters_of_{k}", 0.0) for k in (3, 4, 5)) + 6 * cl.get("clusters_of_6_or_more", 0.0)
            g = out[(meta["B"], meta["rho"], meta["n"])]
            g["f_d"].append(cl["dimer_fraction"])
            g["K_hard"].append((n2 / v) / (n1 / v) ** 2 if n1 else float("nan"))
            g["x_agg"].append(agg / n)
    return {k: {q: rx.replica_stats(v) for q, v in g.items()} for k, g in out.items()}


def stage1_points(path):
    if not path or not Path(path).exists():
        return {}
    db = json.loads(Path(path).read_text())
    return {(p["B"], p["rho"], p["n"]): p for p in db["points"]}


def homogeneity(run_dir, frames_max=50):
    frames = structure.production_frames(run_dir)
    if len(frames) > frames_max:
        step = len(frames) // frames_max
        frames = frames[::step]
    h, _ = structure.homogeneity(frames)
    return h


def collect(campaigns, args, thermo):
    """The runs grouped per point: {key: [(run_dir, meta, values)]}."""
    groups = defaultdict(list)
    for camp in campaigns:
        for run, meta in load(camp).items():
            d = Path(camp) / run
            if not finished(d):
                continue
            t = thermo.get(meta["B"], {})
            dh = -t["T_dH_assoc"] if "T_dH_assoc" in t else None
            tst = rx.tst_per_ns(meta["spec"], TAU_PS) if meta.get("spec") else None
            vals = rx.md_run(d, meta, args.fit, dh, tst)
            if not args.no_frames:
                vals.update(homogeneity(d))
            groups[key_of(meta)].append((d, meta, vals))
    return groups


def pooled_events(items):
    """The events of every replica of a point together. Every committed
    crossing: k_d_cross over the committed pair time. The reactive events
    (the pairs formed and broken within t_c dropped, t_c = rx.T_C_PS and the
    scan rx.TC_SCAN_PS): k_d and its Poisson interval, k_a over the exposure
    (a / k_a per run), K_kin and its relative error, the chemical relaxation
    time 1 / (k_d + 4 k_a [M]) (with no reaction: its lower bound)."""
    def total(key):
        return sum(v.get(key, 0) or 0 for _, _, v in items)
    a, b, pair = total("associations"), total("dissociations"), total("pair_time_ns")
    expo = sum(v["free_exposure"] for _, _, v in items if np.isfinite(v.get("free_exposure", float("nan"))))
    free = [v["free_density_sigma3"] for _, _, v in items if "free_density_sigma3" in v]
    free = float(np.mean(free)) if free else float("nan")
    kc = [v["K_committed"] for _, _, v in items if np.isfinite(v.get("K_committed", float("nan")))]
    out = {"associations": a, "dissociations": b, "pair_time_ns": pair,
           "balance_z": (a - b) / math.sqrt(a + b) if a + b else float("nan"),
           "k_d_cross_per_ns": b / pair if pair else float("nan"),
           "k_a_cross_sigma3_per_ns": a / expo if expo else float("nan")}
    out["tau_cross_ns"] = 1.0 / (out["k_d_cross_per_ns"] + 4 * out["k_a_cross_sigma3_per_ns"] * free) \
        if pair and expo else float("nan")
    scan = {}
    for tc in rx.TC_SCAN_PS:
        r = rx.reactive_rates(a, b, pair, expo, total(f"short_{tc:g}ps"), total(f"short_pair_ns_{tc:g}ps"), free,
                              float(np.mean(kc)) if kc else float("nan"))
        scan[f"{tc:g}"] = r
    main = scan[f"{rx.T_C_PS:g}"]
    out.update(main)
    out["t_c_ps"] = rx.T_C_PS
    out["scan"] = {tc: {k: r[k] for k in ("reactive_dissociations", "k_d_per_ns", "k_a_sigma3_per_ns", "K_kin",
                                          "tau_rate_ns")} for tc, r in scan.items()}
    br, ar = main["reactive_dissociations"], main["reactive_associations"]
    out["k_d_lo_per_ns"], out["k_d_hi_per_ns"] = main["k_d_r_lo_per_ns"], main["k_d_r_hi_per_ns"]
    out["transient_fraction"] = 1.0 - br / b if b else float("nan")
    out["k_d_rel_err"] = 1.0 / math.sqrt(br) if br else float("inf")
    out["K_kin_rel_err"] = math.sqrt(1.0 / ar + 1.0 / br) if ar and br else float("inf")
    # The plateau: k_d at t_c against k_d at 10 t_c (when that has events).
    hi_tc = f"{10 * rx.T_C_PS:g}"
    out["plateau_ratio"] = (scan[hi_tc]["k_d_per_ns"] / main["k_d_per_ns"]
                            if hi_tc in scan and main["k_d_per_ns"] and scan[hi_tc]["reactive_dissociations"] >= 10
                            else float("nan"))
    return out


def replica_chi2(items, k_d):
    """chi^2 / dof of the reactive dissociations of each replica against the pooled
    k_d times its pair time (Poisson): about 1 when the replicas differ by
    their counts alone; above, they differ (in this gas, the split of the
    kinetic energy between translation and rotation, drawn per replica and
    exchanged slowly, shifts each replica's rates)."""
    obs = [(v["reactive_dissociations"], k_d * v["reactive_pair_ns"]) for _, _, v in items
           if "reactive_dissociations" in v and v.get("reactive_pair_ns")]
    obs = [(o, e) for o, e in obs if e > 0]
    if len(obs) < 2 or not np.isfinite(k_d):
        return float("nan")
    return float(sum((o - e) ** 2 / e for o, e in obs) / (len(obs) - 1))


def summarize(groups, states, stage1, thermo, args):
    rows = []
    for key, items in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][2], kv[0][1], kv[0][3])):
        series, b, rho, n, side = key
        meta = items[0][1]
        r = {"series": series, "B": b, "rho": rho, "n": n, "side": side, "replicas": len(items),
             "ns_per_replica": float(np.mean([v.get("length_ns", 0) for _, _, v in items])),
             "total_ns": float(sum(v.get("length_ns", 0) for _, _, v in items)), "dt_fs": meta.get("dt_fs"),
             "ensemble": meta.get("ensemble"), "T_target_K": meta["temperature_K"]}
        for k in KEYS:
            m, e, cnt = rx.replica_stats([v.get(k) for _, _, v in items])
            r[k], r[k + "_err"] = m, e
        r["events"] = pooled_events(items)
        r["replica_k_d_chi2"] = replica_chi2(items, r["events"]["k_d_per_ns"])
        # The chemical relaxation time of the point: from the pooled reactive
        # rates (each replica alone has few reactions), else its lower bound.
        r["tau_rate_ns"] = r["events"]["tau_rate_ns"]
        r["tau_rate_ns_err"] = r["tau_rate_ns"] * r["events"]["k_d_rel_err"] if np.isfinite(r["tau_rate_ns"]) \
            else float("nan")
        r["tau_rate_lower_ns"] = r["events"].get("tau_rate_lower_ns", float("nan"))
        r["k_d_per_ns"], r["k_a_sigma3_per_ns"], r["K_kin"] = (r["events"][k] for k in
                                                               ("k_d_per_ns", "k_a_sigma3_per_ns", "K_kin"))
        # The error of the MD f_d: the replicas, but at least the canonical
        # fluctuation of the dimer count (2 sqrt(N_D) / N per configuration)
        # over the independent stretches of the replicas (one per 2 tau_rate;
        # a replica shorter than that holds its start composition).
        tau = r["tau_rate_ns"] if np.isfinite(r["tau_rate_ns"]) else r["tau_rate_lower_ns"]
        per = r["ns_per_replica"]
        nd = r["f_d"] * n / 2
        single = 2 * math.sqrt(max(nd, 1.0)) / n * math.sqrt(min(1.0, 2 * tau / per)) if np.isfinite(tau) and per \
            else float("nan")
        r["f_d_err_canonical"] = single / math.sqrt(len(items)) if np.isfinite(single) else float("nan")
        r["f_d_err"] = float(np.nanmax([r["f_d_err"], r["f_d_err_canonical"]]))
        walls = [v["wall_s"] / (v["length_ns"] * n) for _, _, v in items
                 if np.isfinite(v.get("wall_s", float("nan"))) and v.get("length_ns")]
        r["core_s_per_ns_per_molecule"] = float(np.median(walls)) if walls else float("nan")
        # Theory of the pair (family table at T*) and the PMF barriers.
        t = thermo.get(b, {})
        r["K_chem_pair"] = t.get("K_chem", float("nan"))
        r["pmf"] = {"w1_kT": t.get("w1"), "w_top_kT": t.get("w_top"), "w_out_kT": t.get("w_out"),
                    "association_barrier_kT": t.get("dW"),
                    "association_barrier_from_infinity_kT": t.get("w_top"),
                    "dissociation_barrier_kT": t.get("break_barrier"),
                    "r_top_sigma": t.get("r_top"), "r1_sigma": t.get("r1"), "r_out_sigma": t.get("r_out")}
        r["thermo"] = {"eps_b": t.get("eps_b"), "w_b": t.get("w_b"), "well_width_1kT_sigma": t.get("well_width_1kT"),
                       "bond_stiffness": t.get("bond_stiffness"), "vibration_period_fs": t.get("vibration_period_fs"),
                       "dU_assoc_eps": t.get("T_dU_assoc"), "dH_assoc_eps": t.get("T_dH_assoc"),
                       "dS_assoc_k": t.get("T_dS_assoc"), "U_bond_eps": t.get("T_U_bond"),
                       "dCv_assoc_k": t.get("T_dCv_assoc"), "barrier_energy_eps": t.get("T_dW_energy"),
                       "break_energy_eps": t.get("T_break_energy")}
        if meta.get("spec"):
            r["k_d_TST_per_ns"] = rx.tst_per_ns(meta["spec"], TAU_PS)
        # MC at the same N and the stage 1 database.
        mc = states.get((b, rho, n))
        if mc:
            r["mc_f_d"], r["mc_f_d_err"], r["mc_seeds"] = mc["f_d"]
            r["mc_K_hard"], r["mc_K_hard_err"], _ = mc["K_hard"]
            r["mc_x_agg"] = mc["x_agg"][0]
            e = math.hypot(r["f_d_err"] if np.isfinite(r["f_d_err"]) else 0.0,
                           r["mc_f_d_err"] if np.isfinite(r["mc_f_d_err"]) else 0.0)
            r["fd_md_minus_mc"] = r["f_d"] - r["mc_f_d"]
            r["fd_z"] = r["fd_md_minus_mc"] / e if e > 0 else float("nan")
        s1 = stage1.get((b, rho, n)) or stage1.get((b, rho, 256))
        if s1:
            r["stage1_f_d"], r["stage1_f_d_err"], r["stage1_n"] = s1["f_d"], s1["f_d_err"], s1["n"]
            r["stage1_K_N"] = s1.get("K_N", s1.get("K"))
        # Reference transport of the monomer gas.
        ce = rx.chapman_enskog(meta["T_star"], rho, an.MASS_AMU, an.SIGMA_A, an.EPSILON_K)
        r.update(ce)
        # Flags.
        r["flags"] = flags(r, args)
        if series == "relax":   # NVT away from equilibrium: only the monitoring flags
            r["flags"] = [x for x in r["flags"] if x.startswith(("energy", "T", "aggregates", "not homogeneous"))]
        r["durations"] = durations(r, args)
        rows.append(r)
    return rows


def flags(r, args):
    f = []
    ev = r["events"]
    if abs(r.get("drift_kT_per_ns", 0) or 0) > args.drift_tol:
        f.append(f"energy drift {r['drift_kT_per_ns']:.2g} kT per molecule per ns > {args.drift_tol:g}")
    # The temperatures against the target: beyond --t-tol and beyond 3 times
    # their error, at least the canonical fluctuation of a replica (2 / dof)^(1/2)
    # over sqrt(replicas): with the slow exchange, a replica keeps the split of
    # its kinetic energy (T_trans, T_rot) for tau_rot.
    dof = {"T_K": 5 * r["n"] - 3, "T_trans_K": 3 * r["n"] - 3, "T_rot_K": 2 * r["n"]}
    for k, nf in dof.items():
        x = r.get(k, float("nan"))
        if not np.isfinite(x):
            continue
        err = max(r.get(k + "_err", 0.0) if np.isfinite(r.get(k + "_err", float("nan"))) else 0.0,
                  r["T_target_K"] * math.sqrt(2.0 / nf) / math.sqrt(r["replicas"]))
        if abs(x / r["T_target_K"] - 1) > args.t_tol and abs(x - r["T_target_K"]) > 3 * err:
            f.append(f"{k[:-2]} {x:.1f} K off the target {r['T_target_K']:.1f} K (> {100 * args.t_tol:g} % and 3 errors)")
    chi = r.get("replica_k_d_chi2", float("nan"))
    if np.isfinite(chi) and chi > 3:
        f.append(f"the replicas' k_d scatter beyond Poisson: chi^2/dof = {chi:.1f}")
    if r.get("x_agg", 0) > 0.01:
        f.append(f"aggregates: x_agg = {r['x_agg']:.3f}")
    if np.isfinite(r.get("S_k1", float("nan"))) and not structure.is_homogeneous(
            {"S_k1": r["S_k1"], "dispersion": r["dispersion"], "S_k1_drift": r["S_k1_drift"]}):
        f.append("not homogeneous")
    if "fd_z" in r and r.get("ensemble") == "NVE" and np.isfinite(r["fd_z"]) and abs(r["fd_z"]) > 3 \
            and abs(r["fd_md_minus_mc"]) > args.fd_tol * r["mc_f_d"]:
        f.append(f"MD f_d differs from MC: z = {r['fd_z']:.1f}")
    if ev["reactive_dissociations"] < args.min_events:
        f.append(f"{ev['reactive_dissociations']:.0f} reactive dissociations < {args.min_events}: k_d is a bound")
    pr = ev.get("plateau_ratio", float("nan"))
    if np.isfinite(pr) and abs(pr - 1) > max(0.1, 3 * ev["k_d_rel_err"]):
        f.append(f"no plateau of k_d(t_c): k_d({10 * rx.T_C_PS:g} ps) / k_d({rx.T_C_PS:g} ps) = {pr:.2f}")
    if np.isfinite(ev["k_d_per_ns"]) and ev["k_d_per_ns"] * rx.T_C_PS * 1e-3 > 0.1:
        f.append(f"k_d t_c = {ev['k_d_per_ns'] * rx.T_C_PS * 1e-3:.2f} > 0.1: t_c drops stabilized dimers")
    if np.isfinite(ev["balance_z"]) and abs(ev["balance_z"]) > 3:
        f.append(f"associations and dissociations unbalanced: z = {ev['balance_z']:.1f}")
    kk = r.get("K_kin_over_K_committed", float("nan"))
    if np.isfinite(kk) and abs(kk - 1) > max(0.05, 3 * ev["K_kin_rel_err"]):
        f.append(f"K_kin / K_committed = {kk:.3f}: detailed balance off")
    tau = r["tau_rate_ns"] if np.isfinite(r["tau_rate_ns"]) else r.get("tau_rate_lower_ns", float("nan"))
    if np.isfinite(tau) and r["ns_per_replica"] < 20 * tau:
        f.append(f"replicas only {r['ns_per_replica'] / tau:.1f} tau_rate long: the replica mean, not each replica, "
                 "samples the composition")
    if np.isfinite(r.get("D_E_over_D_VACF", float("nan"))) and abs(r["D_E_over_D_VACF"] - 1) > 0.05:
        f.append(f"D_E / D_VACF = {r['D_E_over_D_VACF']:.3f}")
    for k in ("eta_halves_ratio", "lambda_halves_ratio"):
        if np.isfinite(r.get(k, float("nan"))) and abs(r[k] - 1) > 0.15:
            f.append(f"{k.split('_')[0]} not converged: halves {r[k]:.2f}")
    return f


def durations(r, args):
    """The total simulated ns (all replicas) for each target, from the errors
    of this point; for k_d from the pooled reactive dissociations (Poisson;
    with none, from the upper limit of their rate)."""
    out = {}
    total = r["total_ns"]
    ev = r["events"]
    br = ev["reactive_dissociations"]
    rate = (br if br else rx.poisson_interval(0)[1]) / total if total else 0.0
    out["reactive_dissociations_per_ns"] = br / total if total else float("nan")
    for target in (0.05, 0.02):
        need = 1.0 / target ** 2
        out[f"k_d_{100 * target:g}pc_ns"] = need / rate if rate > 0 else float("inf")
    for k, target in TARGETS.items():
        if k == "k_d_per_ns":
            continue
        if k in ("f_d", "lambda_R", "eta_V_mPa_s") and not br:   # no reaction: not a measurable target yet
            out[f"{k}_{100 * target:g}pc_ns"] = float("nan")
            continue
        out[f"{k}_{100 * target:g}pc_ns"] = rx.required_ns(r.get(k, float("nan")), r.get(k + "_err", float("nan")),
                                                         total, target)
    tau = r["tau_rate_ns"] if np.isfinite(r["tau_rate_ns"]) else r.get("tau_rate_lower_ns", float("nan"))
    out["20_tau_r_ns_per_replica"] = 20 * tau if np.isfinite(tau) else float("nan")
    return out


def recommend(rows, args):
    """Stage 3: per (rho, B) at N = 1024 the replicas, ns per replica and
    core-hours for the targets (k_d 2 % from the reactions, eta and lambda
    5 %, D 2 %, lambda_R 10 %), 20 tau_chem per replica where that fits
    --max-ns-per-replica, else more replicas from independent MC states."""
    out = []
    cost = [r["core_s_per_ns_per_molecule"] for r in rows if np.isfinite(r["core_s_per_ns_per_molecule"])]
    per_ns_mol = float(np.median(cost)) if cost else 2.336e6 * 2.5e-7  # s per ns per molecule
    for r in rows:
        if r["series"] != "md":
            continue
        d = r["durations"]
        # f_d to 1 % is a stage 2 check (MD against MC), not a stage 3 target:
        # the composition comes from Monte Carlo.
        need = [d.get(k) for k in ("k_d_2pc_ns", "D_E_2pc_ns", "eta_mPa_s_5pc_ns", "lambda_W_m_K_5pc_ns",
                                   "lambda_R_10pc_ns")]
        need = [x for x in need if x is not None and np.isfinite(x)]
        total = max(need) if need else float("nan")
        reps = max(args.stage3_replicas, r["replicas"])
        per = total / reps if np.isfinite(total) else float("nan")
        tau20 = d.get("20_tau_r_ns_per_replica", float("nan"))
        if np.isfinite(tau20) and np.isfinite(per) and tau20 > per and tau20 <= args.max_ns_per_replica:
            per = tau20
        if np.isfinite(per) and per > args.max_ns_per_replica:  # more replicas instead of longer ones
            reps = int(math.ceil(total / args.max_ns_per_replica))
            per = total / reps
        per = max(per, args.min_ns_per_replica) if np.isfinite(per) else per
        hours = reps * per * r["n"] * per_ns_mol / 3600.0 if np.isfinite(per) else float("nan")
        out.append({"B": r["B"], "rho": r["rho"], "n": r["n"], "replicas": reps, "ns_per_replica": per,
                    "total_ns": reps * per if np.isfinite(per) else float("nan"), "core_hours": hours,
                    "limited_by": max(((k, v) for k, v in d.items() if np.isfinite(v) and k not in
                                       ("20_tau_r_ns_per_replica", "f_d_1pc_ns", "reactive_dissociations_per_ns",
                                        "eta_V_mPa_s_10pc_ns", "k_d_5pc_ns")),
                                      key=lambda kv: kv[1], default=("none", 0))[0],
                    "dt_fs": r["dt_fs"],
                    "statistics_sufficient": r["events"]["reactive_dissociations"] >= args.min_events,
                    "core_s_per_ns_per_molecule": per_ns_mol})
    return out


# --- relax (both sides) ---

def relax_rows(groups, states, thermo, md_rows=()):
    """The relax series per side: f_d at the start and over the last quarter
    against MC, and tau_relax, the exponential fit of the energy-based f_d(t)
    trace towards the MC f_d (rx.relaxation_fit), against tau_chem of the
    reactive events of the NVE runs at the same point; and the largest
    deviation of the trace from the rate law integrated with the NVE k_a
    and k_d, over the initial excess (rx.rate_law_deviation)."""
    out = []
    for key, items in groups.items():
        series, b, rho, n, side = key
        if series != "relax":
            continue
        fd = rx.replica_stats([v.get("f_d") for _, _, v in items])
        mc = states.get((b, rho, n), {}).get("f_d", (float("nan"), float("nan"), 0))
        u_bond = thermo.get(b, {}).get("T_U_bond", float("nan")) * an.EPSILON_K
        ev = next((r for r in md_rows if (r["B"], r["rho"], r["n"]) == (b, rho, n)), None)
        k_a, k_d = (ev["events"]["k_a_sigma3_per_ns"], ev["events"]["k_d_per_ns"]) if ev else (float("nan"),) * 2
        drift, taus, start, last, law = [], [], [], [], []
        for d, meta, v in items:
            tr = rx.composition_trace(d, u_bond) if np.isfinite(u_bond) else None
            if tr is None:
                continue
            t, f = tr
            q = len(f) // 4
            drift.append(float(f[-q:].mean() - f[-2 * q:-q].mean()) if q else float("nan"))
            last.append(float(f[-q:].mean()) if q else float("nan"))
            tau, y0, _ = rx.relaxation_fit(t, f, mc[0])
            taus.append(tau)
            start.append(y0 + mc[0] if np.isfinite(y0) else float("nan"))
            law.append(rx.rate_law_deviation(t, f, k_a, k_d, rho))
        out.append({"B": b, "rho": rho, "n": n, "side": side, "f_d": fd[0], "f_d_err": fd[1], "replicas": fd[2],
                    "mc_f_d": mc[0], "mc_f_d_err": mc[1],
                    "last_quarter_drift": float(np.nanmean(drift)) if drift else float("nan"),
                    "last_quarter_f_d": float(np.nanmean(last)) if last else float("nan"),
                    "start_f_d": float(np.nanmean(start)) if start else float("nan"),
                    "tau_relax_ns": float(np.nanmean(taus)) if taus and np.isfinite(taus).any() else float("nan"),
                    "length_ns": float(np.mean([v.get("length_ns", float("nan")) for _, _, v in items])),
                    "tau_chem_events_ns": ev["tau_rate_ns"] if ev else float("nan"),
                    "rate_law_deviation": float(np.nanmean(law)) if law and np.isfinite(law).any()
                    else float("nan")})
    return out


# --- report ---

def f(x, d=3):
    return an.fmt(x, d)


def pm(x, e, d=3):
    return an.pm(x, e, d)


def report(rows, rec, relax, args):
    md = [r for r in rows if r["series"] == "md"]
    parts = []
    hdr = ["B", "rho*", "N", "replicas x ns", "drift (kT/molecule/ns)", "T (K)", "T_trans (K)", "T_rot (K)", "x_agg",
           "S(k_min)", "dispersion", "flags"]
    parts.append("### Monitoring\n\n" + results.md_table(hdr, [
        [f"{r['B']:g}", f"{r['rho']:g}", str(r["n"]), f"{r['replicas']} x {r['ns_per_replica']:.3g}",
         f(r["drift_kT_per_ns"], 2), pm(r["T_K"], r["T_K_err"]), pm(r["T_trans_K"], r["T_trans_K_err"]),
         pm(r["T_rot_K"], r["T_rot_K_err"]), f(r["x_agg"]), f(r["S_k1"]), f(r["dispersion"]),
         "; ".join(x for x in r["flags"] if "dissociations" not in x and "tau_r" not in x) or "none"]
        for r in rows if r["series"] in ("md", "size")]))
    hdr = ["B", "rho*", "N", "f_d MD (NVE)", "f_d MC", "z", "K_hard MD", "K_hard MC", "K_chem pair", "stage 1 f_d (N)"]
    parts.append("### MD against MC: the equilibrium composition\n\n" + results.md_table(hdr, [
        [f"{r['B']:g}", f"{r['rho']:g}", str(r["n"]), pm(r["f_d"], r["f_d_err"], 4),
         pm(r.get("mc_f_d", float("nan")), r.get("mc_f_d_err", float("nan")), 4), f(r.get("fd_z", float("nan")), 2),
         pm(r["K_hard"], r["K_hard_err"]), pm(r.get("mc_K_hard", float("nan")), r.get("mc_K_hard_err", float("nan"))),
         f(r["K_chem_pair"], 4),
         (pm(r["stage1_f_d"], r["stage1_f_d_err"], 4) + f" ({r['stage1_n']})") if "stage1_f_d" in r else "-"]
        for r in rows if r["series"] in ("md", "size")]))
    if relax:
        hdr = ["B", "rho*", "N", "start", "ns", "f_d at the start", "f_d, last quarter", "f_d MC (T* = 1)",
               "drift of the last quarter", "tau_relax (ns)", "tau_chem, events (ns)",
               "max deviation from the rate law / initial excess"]
        parts.append("### Relaxation from both sides (NVT)\n\n" + results.md_table(hdr, [
            [f"{x['B']:g}", f"{x['rho']:g}", str(x["n"]), x["side"], f(x["length_ns"]), f(x["start_f_d"], 4),
             f(x["last_quarter_f_d"], 4), pm(x["mc_f_d"], x["mc_f_d_err"], 4), f(x["last_quarter_drift"], 2),
             f(x["tau_relax_ns"]), f(x["tau_chem_events_ns"]), f(x["rate_law_deviation"], 2)]
            for x in sorted(relax, key=lambda x: (x["B"], x["side"]))]))
    tcs = [f"{t:g}" for t in rx.TC_SCAN_PS]
    hdr = ["B", "rho*", "crossings (assoc. / dissoc.)", "balance z", "k_d all crossings (1/ns)"] + \
        [f"k_d, t_c = {t} ps (reactions)" for t in tcs] + ["transient fraction", "k_d stable survival (1/ns)"]
    parts.append(
        "### Crossings and reactions: the t_c scan (N = 1024, NVE; pooled over the replicas)\n\n"
        "Every committed event against the reactive ones: the pairs formed and broken within t_c dropped "
        "(direct collisions over the barrier and energized complexes that redissociate before a collision "
        f"stabilizes them). Each entry: k_d (reactive dissociations). The plateau over t_c is the "
        f"phenomenological rate constant; the primary t_c is {rx.T_C_PS:g} ps. k_d stable survival: the "
        "long-lag slope of the stable-state survival correlation, an independent estimate.\n\n" +
        results.md_table(hdr, [
            [f"{r['B']:g}", f"{r['rho']:g}", f"{r['events']['associations']:.0f} / {r['events']['dissociations']:.0f}",
             f(r["events"]["balance_z"], 2), f(r["events"]["k_d_cross_per_ns"])] +
            [f"{f(r['events']['scan'][t]['k_d_per_ns'])} ({r['events']['scan'][t]['reactive_dissociations']:.0f})"
             for t in tcs] +
            [f(r["events"]["transient_fraction"], 3), pm(r["k_d_stable_corr_per_ns"], r["k_d_stable_corr_per_ns_err"])]
            for r in md]))
    hdr = ["B", "rho*", "reactions", "k_d (1/ns) [95 %]", "k_d TST (1/ns)", "kappa = k_d / k_TST",
           "kappa, all crossings", "k_a (sigma^3/ns)", "K_kin", "K_committed", "K_kin / K_committed", "K_hard",
           "recrossing"]
    parts.append(f"### Kinetics: the reactive rate constants (t_c = {rx.T_C_PS:g} ps)\n\n" + results.md_table(hdr, [
        [f"{r['B']:g}", f"{r['rho']:g}", f"{r['events']['reactive_dissociations']:.0f}",
         f"{f(r['events']['k_d_per_ns'])} [{f(r['events']['k_d_lo_per_ns'])}, {f(r['events']['k_d_hi_per_ns'])}]",
         f(r.get("k_d_TST_per_ns", float("nan"))), f(r["events"]["k_d_per_ns"] / r.get("k_d_TST_per_ns", float("nan"))),
         f(r["events"]["k_d_cross_per_ns"] / r.get("k_d_TST_per_ns", float("nan"))),
         f(r["events"]["k_a_sigma3_per_ns"]), f(r["events"]["K_kin"]), pm(r["K_committed"], r["K_committed_err"]),
         f(r["events"]["K_kin"] / r["K_committed"] if r["K_committed"] else float("nan")),
         pm(r["K_hard"], r["K_hard_err"]), pm(r["recrossing"], r["recrossing_err"])] for r in md]))
    hdr = ["B", "rho*", "dissociation barrier W_top - W_1 (kT)", "association barrier W_top - W_out (kT)",
           "W_top - W(inf) (kT)", "1/k_d (ns)", "mean completed lifetime (ns, mostly transients)",
           "tau_hard,cont (ns)", "tau_stable (ns)", "tau_chem = 1/(k_d + 4 k_a [M]) (ns)",
           "tau_chem, all crossings (ns)", "tau_r C_f (ns)", "tau_rot (ns)", "replica k_d chi^2/dof"]
    parts.append("### Barriers, lifetimes and chemical relaxation\n\n" + results.md_table(hdr, [
        [f"{r['B']:g}", f"{r['rho']:g}", f(r["pmf"]["dissociation_barrier_kT"]), f(r["pmf"]["association_barrier_kT"]),
         f(r["pmf"]["association_barrier_from_infinity_kT"]),
         f(1.0 / r["events"]["k_d_per_ns"]) if r["events"]["k_d_per_ns"] else
         f"> {f(1.0 / r['events']['k_d_hi_per_ns'])}",
         pm(r["mean_completed_lifetime_ns"], r["mean_completed_lifetime_ns_err"]),
         pm(r["tau_hard_continuous_ns"], r["tau_hard_continuous_ns_err"]), pm(r["tau_stable_ns"], r["tau_stable_ns_err"]),
         pm(r["tau_rate_ns"], r["tau_rate_ns_err"]) if np.isfinite(r["tau_rate_ns"]) else
         f"> {f(r['tau_rate_lower_ns'])}", f(r["events"]["tau_cross_ns"]), pm(r["tau_r_ns"], r["tau_r_ns_err"]),
         pm(r["tau_rot_ns"], r["tau_rot_ns_err"]), f(r["replica_k_d_chi2"], 2)]
        for r in md]))
    hdr = ["B", "rho*", "N", "D_E (1e-5 m^2/s)", "D_E / D_VACF", "D_YH", "D_CE", "eta (uPa s)", "eta_CE",
           "eta_V (uPa s)", "eta_V fast", "lambda (mW/m/K)", "lambda_0", "lambda_R", "lambda_R / BB", "lambda_CE+Eucken",
           "halves eta / lambda"]
    parts.append("### Transport pilots (replica mean and standard error)\n\n" + results.md_table(hdr, [
        [f"{r['B']:g}", f"{r['rho']:g}", str(r["n"]), pm(1e5 * r["D_E"], 1e5 * r["D_E_err"]), f(r["D_E_over_D_VACF"]),
         f(1e5 * r["D_YH"]), f(1e5 * r["D_CE_m2_s"]), pm(1e3 * r["eta_mPa_s"], 1e3 * r["eta_mPa_s_err"]),
         f(1e3 * r["eta_CE_mPa_s"]), pm(1e3 * r["eta_V_mPa_s"], 1e3 * r["eta_V_mPa_s_err"]),
         f(1e3 * r["eta_V_fast_mPa_s"]),
         pm(1e3 * r["lambda_W_m_K"], 1e3 * r["lambda_W_m_K_err"]), f(1e3 * r["lambda_0"]),
         pm(1e3 * r["lambda_R"], 1e3 * r["lambda_R_err"]), f(r["lambda_R_over_BB"]), f(1e3 * r["lambda_CE_eucken_W_m_K"]),
         f"{f(r['eta_halves_ratio'], 2)} / {f(r['lambda_halves_ratio'], 2)}"]
        for r in rows if r["series"] in ("md", "size")]))
    hdr = ["B", "rho*", "total ns", "reactions / ns", "k_d 5 %", "k_d 2 %", "f_d 1 %", "D 2 %", "eta 5 %",
           "lambda 5 %", "lambda_R 10 %", "eta_V 10 %", "20 tau_r (per replica)"]
    parts.append("### Durations: total ns (all replicas, N = 1024) for each target\n\n" + results.md_table(hdr, [
        [f"{r['B']:g}", f"{r['rho']:g}", f(r["total_ns"]), f(r["durations"]["reactive_dissociations_per_ns"]),
         f(r["durations"]["k_d_5pc_ns"]), f(r["durations"]["k_d_2pc_ns"]), f(r["durations"]["f_d_1pc_ns"]),
         f(r["durations"]["D_E_2pc_ns"]), f(r["durations"]["eta_mPa_s_5pc_ns"]),
         f(r["durations"]["lambda_W_m_K_5pc_ns"]), f(r["durations"]["lambda_R_10pc_ns"]),
         f(r["durations"]["eta_V_mPa_s_10pc_ns"]), f(r["durations"]["20_tau_r_ns_per_replica"])] for r in md]))
    size = [r for r in rows if r["series"] in ("md", "size")]
    pts = sorted({(r["B"], r["rho"]) for r in size if r["series"] == "size"})
    if pts:
        hdr = ["B", "rho*", "N", "L / mean free path", "f_d", "k_d (1/ns)", "D_YH (1e-5 m^2/s)", "eta (uPa s)",
               "eta_V (uPa s)", "lambda (mW/m/K)"]
        trs = []
        for b, rho in pts:
            for r in sorted((r for r in size if (r["B"], r["rho"]) == (b, rho)), key=lambda r: r["n"]):
                trs.append([f"{b:g}", f"{rho:g}", str(r["n"]), f(r["n"] ** (1 / 3) / rho ** (1 / 3) /
                                                                  r["mean_free_path_sigma"]),
                            pm(r["f_d"], r["f_d_err"], 4), f(r["events"]["k_d_per_ns"]),
                            pm(1e5 * r["D_YH"], 1e5 * r["D_E_err"]), pm(1e3 * r["eta_mPa_s"], 1e3 * r["eta_mPa_s_err"]),
                            pm(1e3 * r["eta_V_mPa_s"], 1e3 * r["eta_V_mPa_s_err"]),
                            pm(1e3 * r["lambda_W_m_K"], 1e3 * r["lambda_W_m_K_err"])])
        parts.append("### Finite size\n\n" + results.md_table(hdr, trs))
    hdr = ["B", "rho*", "N", "replicas", "ns per replica", "total ns", "core-hours", "limited by", "statistics"]
    parts.append("### Stage 3 recommendation (from these errors)\n\n" + results.md_table(hdr, [
        [f"{x['B']:g}", f"{x['rho']:g}", str(x["n"]), str(x["replicas"]), f(x["ns_per_replica"]), f(x["total_ns"]),
         f(x["core_hours"]), x["limited_by"], "sufficient" if x["statistics_sufficient"] else "bounds only: extend"]
        for x in rec]) + f"\n\nTotal: {f(sum(x['core_hours'] for x in rec if np.isfinite(x['core_hours'])))} "
        f"core-hours at {f(rec[0]['core_s_per_ns_per_molecule'] if rec else float('nan'))} core-s per ns and molecule "
        "(measured).")
    notes = [f"- {label((r['series'], r['B'], r['rho'], r['n'], r['side']))}: {x}" for r in rows for x in r["flags"]]
    parts.append("### Flags\n\n" + ("\n".join(notes) if notes else "none"))
    return "\n\n".join(parts)


# --- plots ---

def plots(rows, groups, relax_items, out_dir, thermo):
    plt = an.maybe_pyplot()
    if plt is None:
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    md = [r for r in rows if r["series"] == "md"]
    dens = sorted({r["rho"] for r in md})
    # Rates against the barrier.
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    for rho in dens:
        rs = sorted((r for r in md if r["rho"] == rho), key=lambda r: r["B"])
        b = [r["B"] for r in rs]
        kd = np.array([r["events"]["k_d_per_ns"] for r in rs])
        lo = np.array([r["events"]["k_d_lo_per_ns"] for r in rs])
        hi = np.array([r["events"]["k_d_hi_per_ns"] for r in rs])
        seen = kd > 0
        line = axes[0].errorbar(np.array(b)[seen], kd[seen], yerr=[(kd - lo)[seen], (hi - kd)[seen]], marker="o",
                                capsize=3, label=f"reactions, rho*={rho:g}")
        if (~seen).any():   # no reaction: the 95 % upper limit
            axes[0].plot(np.array(b)[~seen], hi[~seen], "v", color=line[0].get_color(), label="upper limit")
        axes[0].plot(b, [r["events"]["k_d_cross_per_ns"] for r in rs], ":", marker="x", color=line[0].get_color(),
                     label=f"all crossings, rho*={rho:g}")
        axes[0].plot(b, [r.get("k_d_TST_per_ns", np.nan) for r in rs], "k--", lw=1)
        axes[1].plot(b, [r["events"]["k_a_sigma3_per_ns"] for r in rs], marker="o", label=f"reactions, rho*={rho:g}")
        axes[1].plot(b, [r["events"]["k_a_cross_sigma3_per_ns"] for r in rs], ":", marker="x",
                     label=f"all crossings, rho*={rho:g}")
        axes[2].plot(b, [r["events"]["k_d_per_ns"] / r.get("k_d_TST_per_ns", np.nan) for r in rs], marker="o",
                     label=f"kappa (reactions), rho*={rho:g}")
        axes[2].plot(b, [r["events"]["k_d_cross_per_ns"] / r.get("k_d_TST_per_ns", np.nan) for r in rs], marker="x",
                     ls=":", label=f"kappa (all crossings), rho*={rho:g}")
    axes[0].set_ylabel("k_d (1/ns); dashed: TST")
    axes[1].set_ylabel("k_a (sigma^3/ns)")
    axes[2].set_ylabel("ratio")
    for ax in axes:
        ax.set_yscale("log")
        ax.set_xlabel("B (kT)")
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out_dir / "rates.png", dpi=130)
    plt.close(fig)
    # Survival functions and C_f at the primary density (the highest).
    primary = max(dens) if dens else None
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.8))
    for key, items in sorted(groups.items()):
        series, b, rho, n, side = key
        if series != "md" or rho != primary:
            continue
        for k, (d, _, _) in enumerate(items[:1]):
            wt = an.table(d / "cluster_waiting_times.production.csv")
            if wt is not None and len(wt["lower_fs"]):
                axes[0].plot(wt["lower_fs"] * 1e-6, wt["dimer_survival"], label=f"B={b:g}")
            lt = an.table(d / "cluster_lifetime.production.csv")
            if lt is not None and len(lt["time_fs"]):
                axes[2].plot(lt["time_fs"] * 1e-6, lt["stable_states"], label=f"B={b:g}")
            cf = an.table(d / "cluster_fraction_correlation.production.csv")
            if cf is not None and len(cf["time_fs"]):
                axes[1].plot(cf["time_fs"] * 1e-6, cf["dimer_fraction_correlation"], label=f"B={b:g}")
    axes[0].set_yscale("log")
    axes[0].set_xscale("log")
    axes[0].set_xlabel("t (ns)")
    axes[0].set_ylabel("survival of the completed lifetimes (transients)")
    axes[2].set_xscale("log")
    axes[2].set_xlabel("t (ns)")
    axes[2].set_ylabel("stable-state survival (stabilized dimers)")
    axes[1].set_xscale("log")
    axes[1].set_xlabel("t (ns)")
    axes[1].set_ylabel("C_f(t)")
    for ax in axes:
        ax.legend(fontsize=7)
    fig.suptitle(f"rho* = {primary:g}, N = 1024, replica 1" if dens else "")
    fig.tight_layout()
    fig.savefig(out_dir / "lifetimes.png", dpi=130)
    plt.close(fig)
    # Lifetimes and relaxation times against B.
    fig, ax = plt.subplots(figsize=(6, 4))
    for rho in dens:
        rs = sorted((r for r in md if r["rho"] == rho), key=lambda r: r["B"])
        b = [r["B"] for r in rs]
        tau = [r["tau_rate_ns"] for r in rs]
        bound = [r["tau_rate_lower_ns"] if not np.isfinite(r["tau_rate_ns"]) else np.nan for r in rs]
        line = ax.plot(b, tau, "s-", label=f"tau_chem (reactions), rho*={rho:g}")
        ax.plot(b, bound, "^", color=line[0].get_color(), label="tau_chem lower bound")
        ax.plot(b, [r["events"]["tau_cross_ns"] for r in rs], "x:", label=f"1/(k_d + 4 k_a [M]), all crossings, "
                f"rho*={rho:g}")
        ax.plot(b, [r["tau_rot_ns"] for r in rs], "v-.", label=f"tau_rot, rho*={rho:g}")
        ax.plot(b, [r["tau_hard_continuous_ns"] for r in rs], "^:", label=f"tau hard continuous, rho*={rho:g}")
    ax.set_yscale("log")
    ax.set_xlabel("B (kT)")
    ax.set_ylabel("time (ns)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out_dir / "relaxation.png", dpi=130)
    plt.close(fig)
    # MD against MC.
    fig, ax = plt.subplots(figsize=(6, 4))
    for rho in dens:
        rs = sorted((r for r in md if r["rho"] == rho and "mc_f_d" in r), key=lambda r: r["B"])
        ax.errorbar([r["B"] for r in rs], [r["f_d"] for r in rs], yerr=[r["f_d_err"] for r in rs], marker="o",
                    capsize=3, label=f"MD, rho*={rho:g}")
        ax.errorbar([r["B"] + 0.15 for r in rs], [r["mc_f_d"] for r in rs], yerr=[r["mc_f_d_err"] for r in rs],
                    marker="s", capsize=3, ls="none", label=f"MC, rho*={rho:g}")
    ax.set_xlabel("B (kT)")
    ax.set_ylabel("f_d")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out_dir / "md_vs_mc.png", dpi=130)
    plt.close(fig)
    # Transport convergence: the running slopes of replica 1 per point.
    for key, items in sorted(groups.items()):
        series, b, rho, n, side = key
        if series not in ("md", "size"):
            continue
        d = items[0][0]
        fig, axes = plt.subplots(1, 4, figsize=(16, 3.4))
        va, df = an.table(d / "velocity_autocorrelation.production.csv"), an.table(d / "diffusion.production.csv")
        if va is not None:
            axes[0].plot(va["time_fs"] / 1000, va["diffusion_N_A2_per_fs"] * 1e-5 * 1e5, label="VACF integral")
        if df is not None and len(df["time_fs"]) > 2:
            axes[0].plot(df["time_fs"] / 1000, np.gradient(df["msd_N_A2"], df["time_fs"]) / 6 * 1e-5 * 1e5, ".",
                         label="MSD slope")
        for ax, name, col, yl in ((axes[1], "viscosity", "einstein_mPa_s_fs", "d/dt Helfand eta (mPa s)"),
                                  (axes[2], "viscosity", "bulk_einstein_mPa_s_fs", "d/dt Helfand eta_V (mPa s)"),
                                  (axes[3], "thermal_conductivity", "einstein_W_per_m_K_fs", "d/dt Helfand lambda")):
            t = an.table(d / f"{name}.production.csv")
            if t is not None and col in t and len(t["time_fs"]) > 2:
                ax.plot(t["time_fs"] / 1000, np.gradient(t[col], t["time_fs"]))
            ax.set_ylabel(yl, fontsize=8)
        axes[0].set_ylabel("D(t) (1e-5 m^2/s)", fontsize=8)
        axes[0].legend(fontsize=7)
        for ax in axes:
            ax.set_xscale("log")
            ax.set_xlabel("t (ps)")
        fig.suptitle(label(key), fontsize=9)
        fig.tight_layout()
        fig.savefig(out_dir / f"convergence-{label(key).replace(' ', '_').replace('*', '')}.png", dpi=110)
        plt.close(fig)
    # Relax traces.
    if relax_items:
        fig, ax = plt.subplots(figsize=(7, 4))
        for (b, side), items in sorted(relax_items.items()):
            u_bond = thermo.get(b, {}).get("T_U_bond", float("nan")) * an.EPSILON_K
            for d, meta, _ in items[:1]:
                tr = rx.composition_trace(d, u_bond)
                if tr is not None:
                    ax.plot(tr[0], tr[1], lw=0.8, label=f"B={b:g} from {side}")
        ax.set_xscale("symlog", linthresh=0.01)
        ax.set_xlabel("t (ns)")
        ax.set_ylabel("f_d (from the potential energy)")
        ax.legend(fontsize=6, ncol=2)
        fig.tight_layout()
        fig.savefig(out_dir / "relax.png", dpi=130)
        plt.close(fig)


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return float(x) if np.isfinite(x) else None
    if isinstance(x, np.integer):
        return int(x)
    return x


def write_csv(path, rows, keys):
    with open(path, "w") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(an.fmt(r.get(k, float("nan")), 6) if not isinstance(r.get(k), str) else r[k]
                              for k in keys) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaigns", nargs="+")
    ap.add_argument("--states", nargs="+", default=[], help="the Monte Carlo start-state campaigns")
    ap.add_argument("--stage1", default=str(STAGE1), help="the stage 1 dilute database")
    ap.add_argument("--fit", type=float, nargs=2, metavar=("LO", "HI"), help="the transport fit window, ps")
    ap.add_argument("--drift-tol", type=float, default=1e-3, help="energy drift, kT per molecule per ns (1e-3)")
    ap.add_argument("--t-tol", type=float, default=0.01, help="T, T_trans, T_rot against the target (1 %%)")
    ap.add_argument("--fd-tol", type=float, default=0.02, help="MD and MC f_d: a relative difference that matters")
    ap.add_argument("--min-events", type=int, default=100, help="fewer dissociations: k_d is a bound (100)")
    ap.add_argument("--stage3-replicas", type=int, default=4)
    ap.add_argument("--min-ns-per-replica", type=float, default=5.0)
    ap.add_argument("--max-ns-per-replica", type=float, default=100.0)
    ap.add_argument("--no-frames", action="store_true", help="skip the homogeneity of the trajectories")
    ap.add_argument("--results-dir", help="write RESULTS.md blocks, the databases and plots/ here")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    camps = [Path(x) for x in args.campaigns if (Path(x) / "manifest.json").exists()]
    if not camps:
        sys.exit("no campaigns with a manifest")
    thermo = rx.family_thermo(5.0, 1.0)
    states = mc_states([Path(x) for x in args.states if (Path(x) / "manifest.json").exists()])
    stage1 = stage1_points(args.stage1)
    groups = collect(camps, args, thermo)
    if not groups:
        sys.exit("no finished runs")
    rows = summarize(groups, states, stage1, thermo, args)
    rec = recommend(rows, args)
    relax = relax_rows(groups, states, thermo, [r for r in rows if r["series"] == "md"])
    text = report(rows, rec, relax, args)
    print(text)
    db = {"stage": 2, "campaigns": [str(x) for x in camps], "states": args.states,
          "criteria": {k: getattr(args, k) for k in ("drift_tol", "t_tol", "fd_tol", "min_events")},
          "targets": TARGETS, "points": rows, "relax": relax, "stage3": rec}
    where = Path(args.results_dir) if args.results_dir else camps[0]
    where.mkdir(parents=True, exist_ok=True)
    name = "kinetics_database.json" if args.results_dir else "stage2.json"
    (where / name).write_text(json.dumps(jsonable(db), indent=1) + "\n")
    print(f"{where / name}: {len(rows)} points")
    if args.results_dir:
        flat = [{**r, **{f"ev_{k}": v for k, v in r["events"].items()}} for r in rows]
        write_csv(where / "kinetics.csv", flat,
                  ["series", "B", "rho", "n", "side", "replicas", "total_ns", "f_d", "f_d_err", "mc_f_d", "mc_f_d_err",
                   "K_hard", "K_kin", "K_committed", "ev_associations", "ev_dissociations", "ev_k_d_per_ns",
                   "ev_k_d_lo_per_ns", "ev_k_d_hi_per_ns", "ev_k_a_sigma3_per_ns", "ev_K_kin", "k_d_TST_per_ns",
                   "recrossing", "dimer_lifetime_ns", "tau_r_ns", "tau_rate_ns", "tau_rot_ns", "tau_hard_continuous_ns",
                   "tau_stable_ns", "replica_k_d_chi2"])
        write_csv(where / "transport.csv", rows,
                  ["series", "B", "rho", "n", "replicas", "total_ns", "D_E", "D_E_err", "D_VACF", "D_YH", "eta_mPa_s",
                   "eta_mPa_s_err", "eta_V_mPa_s", "eta_V_mPa_s_err", "lambda_W_m_K", "lambda_W_m_K_err", "lambda_0",
                   "lambda_R", "lambda_R_err", "D_MS", "lambda_BB", "D_CE_m2_s", "eta_CE_mPa_s",
                   "lambda_CE_eucken_W_m_K"])
        (where / "stage3_recommendation.json").write_text(json.dumps(jsonable(rec), indent=1) + "\n")
        if (where / "RESULTS.md").exists():
            results.update(where / "RESULTS.md", "stage2", text, camps[0])
        if args.plots:
            relax_items = defaultdict(list)
            for key, items in groups.items():
                if key[0] == "relax":
                    relax_items[(key[1], key[4])] += items
            plots(rows, groups, relax_items, where / "plots", thermo)


if __name__ == "__main__":
    main()
