"""Stage 2 pilot campaign at the common production density (2026-12-21).

The pilots establish, at rho* = 0.005 for all 12 models, what Stage 3 needs
before it is planned: the physical (stable-bond) reaction rates, the chemical
relaxation time, the correlation times and pilot precision of the transport
coefficients, the system-size requirement and the computational cost. The
pilots start short and are lengthened in rounds (stage2.py extend-md: the last
stage of a finished run is continued from its checkpoint, bit-identical to a
run planned that long; pipeline/tests/test_engine_integration.py) until every
requirement below is met or the per-replica budget is reached. All thresholds
here were fixed before any Stage-2 pilot data existed.

Pure functions (no I/O beyond the arguments): planning of the pilot lengths,
the extension rule, the tiling of an MC state for the larger boxes and the
finite-size comparison.
"""

from __future__ import annotations

import math

from . import gate1

PILOT = {
    "replicas": 4,               # independent replicas per state (distinct Stage-1 MC states)
    "t_prep": 20.0,              # Langevin preparation (gamma = 1)
    "t_eq_min": 200.0,           # NVE equilibration, MC-initialised (equilibrium composition): >= 200
    "t_eq_collisions": 10.0,     # ... and >= 10 collision times
    "t_eq_tiled": 1000.0,        # tiled initial states (larger boxes): the copies decorrelate (L / v ~ 50-100)
    "t_min": 2000.0,             # first production: >= 2000 (about 70 collision times at rho* = 0.005)
    "n_tau0": 5.0,               # ... and >= 5 database tau_chem estimates
    "safety": 1.3, "min_factor": 1.5, "max_factor": 8.0,
    "transport_rel": 0.10,       # pilot relative standard error of eta and lambda per state
    "budget_core_hours_per_replica": 250.0,
    "size_models": ["D2_dW7", "D3_dW7", "D4_dW7"],
    "size_N": [2000, 4096, 8000],
}
# finite size: relative difference of a coefficient at N against N_ref, 90 % CI
# inside +-SIZE_MARGIN (twice the production target of 5 %: a size effect
# below it is smaller than the statistical error Stage 3 aims for)
SIZE_MARGIN = 0.10
SIZE_QUANTITIES = ("eta", "lambda", "D", "kf_stable", "kb_stable")
POWER_Z = 0.84  # 80 % power


def tile_state(s, k=2):
    """A state of k^3 N monomers in a box k L: k^3 copies of the state `s`
    (a Stage-1 MC state), positions shifted by multiples of L, velocities zero
    (the run draws them afresh). The copies are identical at t = 0; the
    equilibration (PILOT t_eq_tiled) decorrelates them."""
    L = s["box_l"]
    n = len(s["pos_a"])
    pos, img, bond = [], [], []
    for ix in range(k):
        for iy in range(k):
            for iz in range(k):
                off = (ix * L, iy * L, iz * L)
                for i in range(n):
                    p = s["pos_a"][i]
                    pos.append([p[0] + off[0], p[1] + off[1], p[2] + off[2]])
                    img.append([0, 0, 0])
                    bond.append(list(s["bond"][i]))
    out = dict(s)
    out.update(box_l=k * L, pos_a=pos, image=img, bond=bond, vel_a=[[0.0] * 3 for _ in pos],
               vel_b=[[0.0] * 3 for _ in pos], time=0.0, step=0)
    return out


def tiling(n, available):
    """(N_source, k) to build a state of n monomers from an MC state of
    N_source = n / k^3 (k = 1 first: an MC state of that size), or None."""
    for k in (1, 2, 3):
        if n % k ** 3 == 0 and n // k ** 3 in available:
            return n // k ** 3, k
    return None


def durations(tau_db, collision_time, tiled, P=PILOT):
    """Equilibration and first production time of a pilot.

    The initial state is an equilibrium configuration of the same Hamiltonian
    (Stage-1 MC, composition included) with Maxwell velocities, so the NVE
    equilibration only has to thermalise the kinetic degrees of freedom (a
    few collision times; tiled boxes: until the copies have decorrelated).
    It no longer scales with tau_chem (until 2026-12-21: max(50, 2 tau_UV)):
    the MD composition is checked against the Stage-1 K_app instead."""
    t_eq = max(P["t_eq_min"], P["t_eq_collisions"] * collision_time, P["t_eq_tiled"] if tiled else 0.0)
    t_prod = max(P["t_min"], P["n_tau0"] * tau_db)
    return t_eq, t_prod


def tau_known(e):
    """The measured tau_chem of a state: the stable-bond relaxation time,
    else the composition ACF if resolved; None if neither is available."""
    v = e.get("tau_chem_stable")
    if isinstance(v, (int, float)) and math.isfinite(v) and v > 0:
        return v
    v = e.get("tau_chem")
    if e.get("kinetics", {}).get("tau_chem_resolved") and isinstance(v, (int, float)) and math.isfinite(v) and v > 0:
        return v
    return None


def transport_rel(x):
    if not x or not x.get("converged") or not x.get("value"):
        return None
    return abs(x["sem"] / x["value"]) if x.get("sem") == x.get("sem") else None


def size_rel_target(margin=SIZE_MARGIN, dof=6):
    """Per-state relative error that gives a pair (N, N_ref) whose true
    difference is zero ~80 % power to be shown equivalent within margin."""
    return margin / (gate1.t_quantile(0.95, dof) + POWER_Z) / math.sqrt(2)


def extension_needs(e, crit, P=PILOT, size_state=False):
    """The production per replica that each requirement asks for, from the
    pooled pilot state `e` (stage2.py aggregate). Returns (needs, t_now):
    needs = [(reason, t_required)], empty when the state is resolved."""
    T = e["duration_total"] / e["replicas"]
    needs = []
    if e.get("stable_lag") is None:
        needs.append(("no plateau of the lag-filtered rates", 2 * T))
    else:
        nf, nd = [x or 0 for x in e["stable_events"]]
        if min(nf, nd) < crit["min_events"]:
            needs.append((f"stable events {nf}/{nd} < {crit['min_events']}",
                          T * crit["min_events"] / max(min(nf, nd), 1)))
    tau = tau_known(e)
    if tau is None:
        needs.append(("tau_chem not resolved", 2 * T))
    elif T < crit["min_tau"] * tau:
        needs.append((f"run/tau_chem {T / tau:.1f} < {crit['min_tau']}", crit["min_tau"] * tau))
    target = min(P["transport_rel"], size_rel_target()) if size_state else P["transport_rel"]
    for q in ("eta", "lambda"):
        x = e.get("transport", {}).get(q)
        rel = transport_rel(x)
        if rel is None:
            needs.append((f"{q}: Green-Kubo integral without plateau", 2 * T))
        elif rel > target:
            needs.append((f"{q}: relative error {rel:.3f} > {target:.3f}", T * (rel / target) ** 2))
    return [(r, t) for r, t in needs if t > T * (1 + 1e-9)], T


def extended_production(T, needs, P=PILOT):
    """New production per replica: safety x the largest requirement, within
    [min_factor, max_factor] x the present one, rounded up to two significant
    digits of the present one (100 time units at T = 2000)."""
    want = P["safety"] * max(t for _, t in needs)
    new = min(P["max_factor"] * T, max(P["min_factor"] * T, want))
    step = 10.0 ** math.floor(math.log10(T)) / 10 if T > 0 else 1.0
    return math.ceil(new / step - 1e-9) * step


def rel_compare(a, b, margin=SIZE_MARGIN):
    """Relative difference a/b - 1 of two estimates {value, sem, n} with the
    Welch degrees of freedom and the equivalence verdict within margin."""
    if not a or not b or not b.get("value") or not all(x == x for x in (a["value"], a["sem"], b["value"], b["sem"])):
        return None
    r = a["value"] / b["value"] - 1
    va, vb = (a["sem"] / a["value"]) ** 2, (b["sem"] / b["value"]) ** 2
    se = (1 + r) * math.sqrt(va + vb)
    na, nb = a.get("n", 1000), b.get("n", 1000)
    den = (va ** 2 / max(na - 1, 1) if na else 0) + (vb ** 2 / max(nb - 1, 1) if nb else 0)
    dof = (va + vb) ** 2 / den if den > 0 else 1000
    iv = gate1.interval(r, se, max(1.0, dof))
    iv["verdict"] = gate1.verdict(iv, margin)
    return iv


def size_comparison(states, n_ref, margin=SIZE_MARGIN, resolved=None):
    """For each model with pilots at N != n_ref: the relative difference of
    every SIZE_QUANTITIES estimate against n_ref. states: {(model, N): {q:
    {value, sem, n}}}; resolved: the (model, N) whose pilots meet every
    requirement (None: all) - a pair with an unresolved member is not
    compared (inconclusive). Returns {model: {"sizes": {N: {q: interval}},
    "verdict": equivalent | different | inconclusive}}."""
    out = {}
    for (mid, n), qs in sorted(states.items()):
        if n == n_ref or (mid, n_ref) not in states:
            continue
        ref = states[(mid, n_ref)]
        o = out.setdefault(mid, {"sizes": {}})
        if resolved is not None and not {(mid, n), (mid, n_ref)} <= set(resolved):
            o["sizes"][n] = {q: None for q in SIZE_QUANTITIES}
            o.setdefault("unresolved_pilots", []).append(n)
            continue
        cmp = {q: rel_compare(qs.get(q), ref.get(q), margin) for q in SIZE_QUANTITIES}
        o["sizes"][n] = cmp
    for mid, o in out.items():
        vs = [c["verdict"] if c else "inconclusive" for s in o["sizes"].values() for c in s.values()]
        o["verdict"] = ("different" if "different" in vs else
                        "equivalent" if vs and all(v == "equivalent" for v in vs) else "inconclusive")
    return out


def production_size(size_cmp, family, n_ref):
    """The production N of a family from the size series of its models:
    n_ref when every larger N is equivalent, else None with the reason."""
    rows = {m: v for m, v in size_cmp.items() if m.startswith(f"D{family}_")}
    if not rows:
        return None, f"no size series for D{family}"
    vs = [v["verdict"] for v in rows.values()]
    if all(v == "equivalent" for v in vs):
        return n_ref, f"N > {n_ref} equivalent within {SIZE_MARGIN:.0%}"
    if "different" in vs:
        return None, "N dependence detected: production needs a larger N (see the size table)"
    return None, "size requirement not established (inconclusive): extend the size series"
