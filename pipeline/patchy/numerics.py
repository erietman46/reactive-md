"""Time-step validation analysis of `patchy_md timestep` scans.

Criteria (every threshold lives in CRITERIA and is written into the gate
file, so a decision can always be traced to the numbers):

* no SHAKE failure or non-finite step in any run at that time step;
* few-body runs: largest |E - E0| below `fewbody_max_de` (k_B T), drift times
  duration below `fewbody_drift`;
* fluid runs: systematic energy drift per particle below
  `fluid_drift_per_particle` (k_B T per unit time). The statistic is
  |mean| + 2 SE of the signed drifts of the replicas: a single short run's
  slope is dominated by the energy fluctuations (its noise falls as
  duration^-3/2), a systematic drift has one sign. RMS fluctuation per particle below
  `fluid_rms_per_particle`, mean temperature within `fluid_temperature_rel`
  of the reference (smallest) time step;
* constraint errors below `constraint`;
* reaction events: for every scenario the summed committed formations and
  dissociations over replicas agree with the reference time step within
  `events_z` Poisson standard deviations (artificial bond breaking would
  show as extra dissociations, chiefly in the isolated-dimer runs);
* the selected time step is the largest one that passes for EVERY scanned
  model and every smaller time step passes as well (monotone convergence).
"""

from __future__ import annotations

import math

import numpy as np

CRITERIA = {
    "fewbody_max_de": 0.02,
    "fewbody_drift": 0.01,
    "fluid_drift_per_particle": 2e-7,
    "fluid_rms_per_particle": 1e-4,
    "fluid_temperature_rel": 0.005,
    "constraint": 1e-9,
    "events_z": 2.0,
}


def analyse(scan: dict, criteria=None) -> dict:
    c = dict(CRITERIA)
    c.update(criteria or {})
    runs = scan["runs"]
    cfg = scan["config"]
    dts = sorted(cfg["dts"])
    ref = dts[0]
    out = {"model_id": cfg.get("model_id", ""), "dts": dts, "criteria": c, "per_dt": {}}
    by = {}
    for r in runs:
        by.setdefault((r["scenario"], r["dt"]), []).append(r)
    scen = sorted({r["scenario"] for r in runs})
    for dt in dts:
        row = {"failures": 0, "reasons": [], "scenarios": {}}
        for sc in scen:
            rs = by.get((sc, dt), [])
            rr = by.get((sc, ref), [])
            if not rs:
                continue
            fails = [r["failed"] for r in rs if r.get("failed")]
            row["failures"] += len(fails)
            n = np.array([r["n"] for r in rs], float)
            dur = cfg["fluid_duration"] if sc == "fluid" else cfg["duration"]
            maxde = max(r["max_abs_de"] for r in rs)
            drift = max(abs(r["drift"]) for r in rs)
            drift_pp = max(abs(r["drift"]) / r["n"] for r in rs)
            rms_pp = max(r["rms"] / r["n"] for r in rs)
            sd = np.array([r["drift"] / r["n"] for r in rs], float)
            drift_sys = (abs(sd.mean()) + 2 * sd.std(ddof=1) / math.sqrt(len(sd))) if len(sd) > 1 else abs(sd[0])
            cons = max(max(r["constraint"]) for r in rs)
            form = sum(r["formations"] for r in rs)
            diss = sum(r["dissociations"] for r in rs)
            form0 = sum(r["formations"] for r in rr)
            diss0 = sum(r["dissociations"] for r in rr)
            z_f = (form - form0) / math.sqrt(form + form0 + 1)
            z_d = (diss - diss0) / math.sqrt(diss + diss0 + 1)
            T = float(np.mean([r["mean_t"] for r in rs]))
            T0 = float(np.mean([r["mean_t"] for r in rr])) if rr else T
            s = {"runs": len(rs), "max_abs_de": maxde, "max_drift": drift, "drift_per_particle": drift_pp,
                 "drift_per_particle_mean": float(sd.mean()), "drift_per_particle_systematic": float(drift_sys),
                 "rms_per_particle": rms_pp, "constraint": cons, "formations": form, "dissociations": diss,
                 "formations_ref": form0, "dissociations_ref": diss0, "z_formations": z_f,
                 "z_dissociations": z_d, "mean_T": T, "mean_T_ref": T0, "failed": fails,
                 "max_edge_energy": max(r["max_edge_energy"] for r in rs), "max_lambda": max(r["max_lambda"] for r in rs),
                 "n_mean": float(n.mean())}
            reasons = []
            if fails:
                reasons.append(f"{sc}: {len(fails)} failed runs")
            if sc == "fluid":
                if drift_sys > c["fluid_drift_per_particle"]:
                    reasons.append(f"fluid: drift/particle |mean|+2SE {drift_sys:.2e} (mean {sd.mean():.2e})")
                if rms_pp > c["fluid_rms_per_particle"]:
                    reasons.append(f"fluid: rms/particle {rms_pp:.2e}")
                if abs(T / T0 - 1) > c["fluid_temperature_rel"]:
                    reasons.append(f"fluid: T {T:.4f} vs {T0:.4f}")
            else:
                if maxde > c["fewbody_max_de"]:
                    reasons.append(f"{sc}: max|dE| {maxde:.2e}")
                if drift * dur > c["fewbody_drift"]:
                    reasons.append(f"{sc}: drift*duration {drift * dur:.2e}")
            if cons > c["constraint"]:
                reasons.append(f"{sc}: constraint {cons:.1e}")
            if abs(z_f) > c["events_z"] or abs(z_d) > c["events_z"]:
                reasons.append(f"{sc}: events {form}/{diss} vs ref {form0}/{diss0}")
            s["reasons"] = reasons
            row["reasons"] += reasons
            row["scenarios"][sc] = s
        row["passed"] = not row["reasons"]
        out["per_dt"][str(dt)] = row
    # largest dt with all smaller ones passing
    best = None
    for dt in dts:
        if out["per_dt"][str(dt)]["passed"]:
            best = dt
        else:
            break
    out["largest_passing"] = best
    return out


def common_dt(analyses: list) -> dict:
    """The largest time step passing for every model (monotone)."""
    if not analyses:
        return {"dt": None, "limiting": []}
    best = [a["largest_passing"] for a in analyses]
    if any(b is None for b in best):
        return {"dt": None, "limiting": [a["model_id"] for a in analyses if a["largest_passing"] is None]}
    dt = min(best)
    return {"dt": dt, "limiting": [a["model_id"] for a in analyses if a["largest_passing"] == dt],
            "per_model": {a["model_id"]: a["largest_passing"] for a in analyses}}
