#!/usr/bin/env python3
"""Generate the constant-K model database: the single source of model
parameters for Monte Carlo, molecular dynamics and post-processing.

    python3 pipeline/generate_models.py [--D 1 2 3 4 5 6] [--dW 6.5 7 8 9]
        [--densities 0.005 0.01 0.02 0.05] [--out pipeline/models]

Writes
    models/database.json      every model: parameters, observables, checks
    models/database.csv       the main columns, one row per model
    models/profiles/<id>.json radial and angular profiles

For each reference PMF depth D, K_ref = K(D_act = D, dW = 7). Each barrier
dW then solves (eps_b, u_h) for K = K_ref and that dW. A model passes
`valid` only if: the solve converged (|ln K/K_ref| < 1e-9, |dW error| <
1e-9), the quadrature is converged (relative K change < 1e-6 between
the default and doubled orders), alpha_1, alpha_2 in (0, 20), both connecting
branches are monotonic, and the PMF has exactly one inner minimum and one
barrier maximum in [0.5, r_0).
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from patchy.potential import Params  # noqa: E402
from patchy import models as M  # noqa: E402
from patchy import theory as TH  # noqa: E402

SCHEMA = 1
KAPPA_ASSUMED = 0.8  # HTML generator's transmission assumption; replaced by Stage 2 measurements
PRIORITY = {1: "low-association reference", 2: "high", 3: "high", 4: "high", 5: "secondary",
            6: "secondary, difficult to sample"}


def model_id(D, dW):
    return f"D{D:g}_dW{dW:g}"


def git_commit():
    try:
        return subprocess.check_output(["git", "-C", HERE, "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return "unknown"


def k_reference(D):
    p, o, ok, F = M.solve("D", float(D), M.REF_BARRIER)
    if not ok:
        raise RuntimeError(f"reference solve for D={D} did not converge: {F}")
    return p, o


def build_model(args):
    D, dW, K_ref, densities, x0 = args
    p, o, ok, F = M.solve("K", K_ref, dW, x0=x0)
    conv = M.quadrature_convergence(p)
    shape = M.shape_checks(p)
    minima, maxima = M.pmf_extrema(p)
    th = M.thermo_derivatives(p)
    b2 = M.second_virial(p, r_top=o.rt)
    tst = M.tst_rates(p, o.rt, o.K)
    kf_assumed = KAPPA_ASSUMED * tst["kf_tst_site"]
    kb_assumed = kf_assumed / o.K
    # Gas-kinetic scales of the monomer core
    vbar = math.sqrt(8.0 / math.pi)  # mean speed, m = T = 1
    states = []
    for rho in densities:
        c = TH.composition(o.K, rho)
        mix = TH.mixture_thermo(o.K, rho, th["dU_rxn"], th["dCv_rxn"])
        tauT = TH.relaxation_isothermal(kf_assumed, kb_assumed, c["rho_M"])
        tauUV = TH.relaxation_nve(tauT, mix, th["dU_rxn"])
        mfp = 1.0 / (math.sqrt(2.0) * math.pi * rho)
        states.append({
            "rho": rho, **c,
            "mean_free_path": mfp, "collision_time": mfp / vbar,
            "bond_lifetime_estimate": 1.0 / kb_assumed,
            "tau_chem_T_estimate": tauT, "tau_chem_UV_estimate": tauUV,
        })
    valid_solve = ok and abs(F[0]) < 1e-9 and abs(F[1]) < 1e-9
    checks = {
        "solve_converged": bool(valid_solve),
        "K_rel_error": abs(o.K / K_ref - 1.0),
        "dW_abs_error": abs(o.dW - dW),
        "quadrature_rel_dK": conv["rel_dK"],
        "quadrature_ok": conv["rel_dK"] < 1e-6,
        **shape,
        "pmf_minima_inner": [x for x in minima if x < p.r_0 - 1e-3],
        "pmf_maxima_inner": maxima,
        "pmf_shape_ok": len([x for x in minima if x < p.r_0 - 1e-3]) == 1 and len(maxima) == 1,
    }
    checks["valid"] = bool(checks["solve_converged"] and checks["K_rel_error"] < 1e-6 and checks["quadrature_ok"]
                           and shape["alpha1_ok"] and shape["alpha2_ok"] and shape["inner_branch_monotonic"]
                           and shape["outer_branch_monotonic"] and shape["u_h_above_minima"]
                           and checks["pmf_shape_ok"])
    entry = {
        "id": model_id(D, dW), "family_D": D, "dW_target": dW, "K_target": K_ref,
        "priority": PRIORITY.get(int(D), "configurable"),
        "params": {"eps_b": p.eps_b, "u_h": p.u_h, "r_b": p.r_b, "sigma_b": p.sigma_b, "r_h": p.r_h,
                   "r_0": p.r_0, "r_c": p.r_c, "theta_in_deg": p.theta_in_deg,
                   "theta_out_deg": p.theta_out_deg, "u_0": p.u_0, "u_shift": p.u_shift,
                   "alpha1": p.alpha1, "alpha2": p.alpha2, "tail": "truncated and shifted (energy)"},
        "K": o.K, "D_ref": float(D), "D_act": o.D_act, "D_shift": o.D_act - D,
        "dW_assoc": o.dW, "dW_diss": o.dW_diss, "r1": o.r1, "rt": o.rt, "w1": o.w1, "wt": o.wt,
        "thermo": th, "virial": b2, "tst": tst,
        "kinetics_estimate": {"kappa_assumed": KAPPA_ASSUMED, "kf_assumed": kf_assumed, "kb_assumed": kb_assumed,
                              "note": "feasibility estimate only; Stage 2 measures k_f, k_b and kappa"},
        "states": states, "quadrature": conv, "checks": checks,
    }
    prof = M.profiles(p)
    return entry, prof, [p.eps_b, p.u_h]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--D", type=float, nargs="+", default=[1, 2, 3, 4, 5, 6])
    ap.add_argument("--dW", type=float, nargs="+", default=[6.5, 7, 8, 9])
    ap.add_argument("--densities", type=float, nargs="+", default=[0.005, 0.01, 0.02, 0.05])
    ap.add_argument("--out", default=os.path.join(HERE, "models"))
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    a = ap.parse_args(argv)
    os.makedirs(os.path.join(a.out, "profiles"), exist_ok=True)

    with ProcessPoolExecutor(a.jobs) as ex:
        refs = list(ex.map(k_reference, a.D))
    families = {}
    tasks = []
    for D, (pref, oref) in zip(a.D, refs):
        families[f"D{D:g}"] = {"D_ref": D, "K": oref.K, "reference": {"dW": M.REF_BARRIER, "eps_b": pref.eps_b,
                                                                    "u_h": pref.u_h, "D_act": oref.D_act}}
        for dW in a.dW:
            tasks.append((D, dW, oref.K, a.densities, [pref.eps_b, pref.u_h + (dW - M.REF_BARRIER)]))
    with ProcessPoolExecutor(a.jobs) as ex:
        results = list(ex.map(build_model, tasks))
    models = []
    for entry, prof, _ in results:
        models.append(entry)
        with open(os.path.join(a.out, "profiles", entry["id"] + ".json"), "w") as f:
            json.dump(prof, f)
    db = {
        "schema": SCHEMA,
        "description": "Constant-K families of the single-bond patchy LJ model (reduced units, T*=1)",
        "generated": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "generator": {"script": "pipeline/generate_models.py", "git_commit": git_commit(),
                      "reference_barrier": M.REF_BARRIER, "quadrature": {"n_switch": 48, "n_r": 24}},
        "constants": {"sigma0": 1, "epsilon0": 1, "m": 1, "T": 1.0, "m_A": 0.5, "m_B": 0.5, "l_AB": 1.0,
                      "I": 0.25, "r_b": 0.6, "r_h": 0.85, "r_c": 2.5, "theta_in_deg": 24, "theta_out_deg": 30},
        "families": families,
        "models": models,
    }
    with open(os.path.join(a.out, "database.json"), "w") as f:
        json.dump(db, f, indent=1)
    cols = ["id", "family_D", "dW_target", "K_target", "K", "D_act", "D_shift", "dW_assoc", "dW_diss",
            "eps_b", "u_h", "alpha1", "alpha2", "r1", "rt", "dU_rxn", "dH_rxn", "B2", "B2_MM",
            "kf_tst_site", "site_over_com", "valid"]
    with open(os.path.join(a.out, "database.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for m in models:
            pr = m["params"]
            w.writerow([m["id"], m["family_D"], m["dW_target"], f"{m['K_target']:.10g}", f"{m['K']:.10g}",
                        f"{m['D_act']:.6f}", f"{m['D_shift']:+.6f}", f"{m['dW_assoc']:.9f}", f"{m['dW_diss']:.6f}",
                        f"{pr['eps_b']:.10f}", f"{pr['u_h']:.10f}", f"{pr['alpha1']:.4f}", f"{pr['alpha2']:.4f}",
                        f"{m['r1']:.6f}", f"{m['rt']:.6f}", f"{m['thermo']['dU_rxn']:.5f}",
                        f"{m['thermo']['dH_rxn']:.5f}", f"{m['virial']['B2']:.5f}", f"{m['virial']['B2_MM']:.5f}",
                        f"{m['tst']['kf_tst_site']:.6g}", f"{m['tst']['site_over_com']:.5f}",
                        m["checks"]["valid"]])
    bad = [m["id"] for m in models if not m["checks"]["valid"]]
    print(f"{len(models)} models written to {a.out}; invalid: {bad or 'none'}")
    for fam, v in families.items():
        print(f"  {fam}: K = {v['K']:.10g}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
