"""Cost of converged viscosity estimates at longer observation windows, and
the observable-specific extension requirements, for the Stage-3 phase-1
review (2027-01-02). Read-only: it proposes nothing to run and changes no
criterion; the numbers feed the review.

Model (stated, not tuned):

* The relative SE of a Green-Kubo or Helfand estimate at a fixed lag or
  window falls as 1 / sqrt(total production) (replicas x length, with every
  replica much longer than the lag). The required production for a target s
  is the present one times (r / s)^2.
* The replica SE of 8 replicas is itself uncertain; the 80 % upper bound
  multiplies the time by (R - 1) / chi^2_{0.2}(R - 1).
* D, lambda and the frozen eta use plan3.time_for (with the slow,
  composition part of the variance); the lasting-dimer kinetics scale as
  1 / sqrt(time) (counting).
* Core-hours from the measured seconds per step of each state at the
  production time step.
"""

from . import plan3

LONG_ESTIMATORS = ("GK frozen (t_cut)", "GK cutoff 300", "Helfand slope 300-1000", "GK cutoff 1000",
                   "Helfand slope 1000-3000")


def chi2_ppf(p, k):
    """Lower quantile of chi^2_k by bisection on helfand.chi2_sf."""
    from .helfand import chi2_sf
    lo, hi = 0.0, 10.0 * k + 100.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if 1.0 - chi2_sf(mid, k) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def upper_time_factor(replicas, confidence=0.8):
    k = max(1, replicas - 1)
    return k / chi2_ppf(1.0 - confidence, k)


def core_hours(t_per_replica, replicas, sps, dt):
    return replicas * t_per_replica / dt * sps / 3600.0


def _rounds(factor, crit):
    """Extension rounds needed at most max_factor each (the frozen rules)."""
    f, n, mf = 1.0, 0, crit["extension"]["max_factor"]
    while f < factor * (1 - 1e-9):
        f *= mf
        n += 1
    return n


def requirement(r, target, t_now):
    """Production per replica for relative SE target from r at t_now."""
    if not (plan3._fin(r) and r > 0):
        return float("nan")
    return t_now * max(1.0, (r / target) ** 2)


def state_costs(state, summary_state, targets, crit=None):
    """Per-state table: every observable and the eta estimators at longer
    windows, the production per replica and the extra core-hours for each
    target."""
    crit = crit or plan3.CRITERIA3
    dt = crit["dt"]
    R = summary_state["replicas"]
    T = summary_state["t_per_replica"]
    sps = summary_state["seconds_per_step"]
    up = upper_time_factor(R)
    tau = summary_state.get("tau_chem") or float("nan")
    rows = []

    def add(name, r, tneed):
        rows.append({"observable": name, "rel_se": r,
                     "per_target": {f"{s:.4f}": {"t_per_replica": t, "t_upper80": T + (t - T) * up if plan3._fin(t) else t,
                                                 "extra_core_hours": core_hours(max(0.0, t - T), R, sps, dt)
                                                 if plan3._fin(t) else float("nan"),
                                                 "factor": t / T if plan3._fin(t) else float("nan"),
                                                 "wall_hours_per_replica": core_hours(t, 1, sps, dt) if plan3._fin(t) else float("nan"),
                                                 "rounds": _rounds(t / T, crit) if plan3._fin(t) else None,
                                                 "within_extension_rules": bool(
                                                     plan3._fin(t) and _rounds(t / T, crit) <= crit["max_rounds_per_phase"]
                                                     and core_hours(t, 1, sps, dt) <= crit["max_core_hours_per_replica"])}
                                    for s, t in tneed.items()}})

    for q in ("D", "lambda"):
        x = summary_state["transport"][q]
        r = plan3.rel(x)
        add(q, r, {s: plan3.time_for(r, s, T, tau, x.get("slow_fraction"), 1e12) or float("nan") for s in targets})
    k = summary_state.get("kinetics") or {}
    kt = crit["kinetics_precision"][1]
    for q in plan3.KINETICS:
        r = plan3.rel(k.get(q)) if k.get("resolved") else float("nan")
        add(q, r, {s: requirement(r, kt, T) for s in targets})
    x = summary_state["transport"]["eta"]
    r = plan3.rel(x)
    add("eta (frozen, as collected)", r, {s: plan3.time_for(r, s, T, tau, x.get("slow_fraction"), 1e12) or float("nan")
                                          for s in targets})
    h = (state.get("quantities", {}).get("eta", {}) or {}).get("helfand_eta", {})
    est = {e["estimator"]: e["value"] for e in h.get("estimators", [])}
    if not est:  # the Green-Kubo check alone: common cutoffs
        e = state.get("quantities", {}).get("eta", {})
        for c in e.get("common", []):
            if c["t"] in (300.0, 1000.0):
                est[f"GK cutoff {c['t']:g}"] = c["I"]
    for name in LONG_ESTIMATORS[1:]:
        if name in est and est[name]["mean"]:
            r = est[name]["se"] / est[name]["mean"]
            add(f"eta, {name}", r, {s: requirement(r, s, T) for s in targets})
    return {"model": summary_state["model"], "N": summary_state["N"], "replicas": R, "t_per_replica": T,
            "seconds_per_step": sps, "core_hours_per_1000_per_replica": core_hours(1000.0, 1, sps, dt),
            "upper80_time_factor": up, "rows": rows}


SCENARIOS = {
    "frozen": "every observable with the frozen estimators (D, lambda, eta at t_cut; kinetics)",
    "eta_300_1000": "frozen observables + eta from the Helfand slope 300-1000",
    "eta_1000_3000": "frozen observables + eta from the Helfand slope 1000-3000",
}


def scenarios(costs, target):
    """Totals per scenario: observable-specific (each state to its own
    largest requirement) against uniform (every state to the largest
    requirement of any state, as a fixed-length campaign would)."""
    key = f"{target:.4f}"
    out = {}
    for sc in SCENARIOS:
        per, tot, worst_factor = [], 0.0, 0.0
        for c in costs:
            names = [r["observable"] for r in c["rows"] if not r["observable"].startswith("eta, ")]
            if sc == "eta_300_1000":
                names = [n for n in names if not n.startswith("eta (frozen")] + ["eta, Helfand slope 300-1000"]
            elif sc == "eta_1000_3000":
                names = [n for n in names if not n.startswith("eta (frozen")] + ["eta, Helfand slope 1000-3000"]
            have = {r["observable"] for r in c["rows"]}
            missing = [n for n in names if n.startswith("eta, ") and n not in have]
            if missing:
                per.append({"model": c["model"], "driver": f"missing: {missing[0]}", "t_per_replica": float("nan"),
                            "factor": float("nan"), "extra_core_hours": float("nan"), "within_extension_rules": False})
                continue
            req = [(r["observable"], r["per_target"][key]) for r in c["rows"] if r["observable"] in names]
            req = [(n, p) for n, p in req if plan3._fin(p["t_per_replica"])]
            if not req:
                continue
            n, p = max(req, key=lambda x: x[1]["t_per_replica"])
            per.append({"model": c["model"], "driver": n, "t_per_replica": p["t_per_replica"], "factor": p["factor"],
                        "extra_core_hours": p["extra_core_hours"], "within_extension_rules": p["within_extension_rules"]})
            tot += p["extra_core_hours"]
            worst_factor = max(worst_factor, p["factor"])
        uniform = sum(core_hours(max(0.0, c["t_per_replica"] * worst_factor - c["t_per_replica"]), c["replicas"],
                                 c["seconds_per_step"], plan3.CRITERIA3["dt"]) for c in costs)
        out[sc] = {"description": SCENARIOS[sc], "states": per, "observable_specific_core_hours": tot,
                   "complete": all(plan3._fin(x["t_per_replica"]) for x in per),
                   "uniform_factor": worst_factor, "uniform_core_hours": uniform}
    return out
