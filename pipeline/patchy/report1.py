"""The Stage-1 validation report (markdown) from the evaluation of
patchy/gate1.py, the superseded single criterion and the time-step scans."""
from __future__ import annotations

import math

from . import gate1

CHANGES = [
    ("2026-12-20", "Single criterion per model and density: every MC replica within max(5 %, 3 SE) of K_design, "
     "at every density including 0.05",
     "Split into (1) potential-design validation: K/K_design - 1 extrapolated to rho* = 0 (90 % CI within "
     "+-{design:.0%}) and barrier matching within each family at each density (all six pairwise differences, "
     "90 % CI within +-{match:.0%}, chi-squared reported); (2) dilute-gas validation per state point: K_app/K - 1 and "
     "Z/Z_ideal - 1 with 90 % CI within +-{dilute:.0%}",
     "The old criterion compared a finite-density measurement with the dilute-limit K: it mixed the design "
     "question with the nonideality of the state, and a non-significant deviation was taken as agreement."),
    ("2026-12-20", "Replicas judged one by one", "Replicas pooled; error = max(replica scatter, block errors); "
     "t intervals; replica consistency chi-squared (p >= {replica_p})", "Four replicas of one state are one "
     "measurement; agreement must be shown with an interval, not by the absence of a significant difference."),
    ("2026-12-20", "Convergence: n_eff >= 200 (autocorrelation) and a blocking plateau", "Unchanged threshold, "
     "applied to min(autocorrelation, blocking) n_eff per replica, plus equilibration (first vs second half, "
     "|z| <= {equil_z}) and error-estimate agreement (block-ratio vs blocking-plateau error within a factor "
     "{sem_ratio}); undersampled runs are extended (stage1.py extend-mc), not accepted; states whose pooled error "
     "exceeds 0.005 get more replicas (up to 24)", "Requested: >= 200 "
     "effective samples per replica, equilibration, replica consistency, stable errors."),
    ("2026-12-20", "Homogeneity: S(k_min) and dispersion below 2 (1 + f_units)", "Unchanged, plus S(k_min) within "
     "{s_virial_tol:.0%} of the second-virial S(0) of the associating gas", "The ideal-gas normalisation 1 + f_units "
     "ignores the attractive physical interactions, which raise S(0) by 5-25 % at rho* = 0.005-0.02."),
    ("2026-12-20", "Densities 0.005, 0.01, 0.02, 0.05 treated alike", "0.005 dilute reference, 0.01 primary "
     "candidate, 0.02 optional finite-density sensitivity, 0.05 excluded from Stages 2 and 3", "rho* = 0.05 "
     "condenses (S(k_min) grows with N); 0.02 deviates ~9 % from ideal."),
    ("2026-12-20", "Finite size on D3_dW7 only", "D2_dW7, D3_dW7 and D4_dW7 at N = 512, 2000 against N = 1000 "
     "(D3_dW7 also N = 256); difference within +-{finite_size:.0%} (90 % CI)", "Requested."),
    ("2026-12-21", "Replica consistency: chi-squared test of the replicas against their block errors (p >= "
     "{replica_p})", "Cochran's Q with its null distribution simulated for block errors that are themselves "
     "15-dof estimates (same threshold p >= {replica_p})", "Correction of a statistical error found in the first "
     "evaluation of the extended campaign (so decided after seeing the data): with estimated errors Q is not "
     "chi-squared (null mean ~15/13 per dof, heavier tail); the chi-squared p-values rejected 4 of 57 consistent-"
     "looking states at 1 %."),
    ("2026-12-21", "Block-error inflation recomputed from the data at every evaluation (1.0926 on the extended "
     "campaign e2a523a; 1.0534 after rounds 5-7)", "Fixed at 1.0926 and no longer recomputed; the recomputed value "
     "and the effect of using it on every verdict are reported (section 3a)",
     "Decision of the investigator, taken before rounds 5-7 (\"retain the 1.09 inflation\"). Disclosed: the fixed "
     "value makes the replica-consistency test more lenient than the recomputed one (and the interval tests "
     "stricter); with it D3_dW6.5 at rho* = 0.005 passes the replica test (p = 0.017), with the recomputed value "
     "it fails (p = 0.0094 < 0.01), and Stage 1 is then not ready. Methodology frozen from here on."),
    ("2026-12-21", "Block errors used as estimated", "Block errors scaled by the global calibration against the "
     "replica scatter (variance ratio, if above 1)", "Stricter: over all states the replicas scatter ~19 % more "
     "(in variance) than the block errors predict."),
    ("2026-12-21", "Runs with n_eff >= 200 but no blocking plateau, halves differing or error estimates "
     "disagreeing: rejected", "Unchanged criteria; such runs are extended (production doubled) by extend-mc",
     "More sampling, not a relaxed test."),
    ("2026-12-21", "Production density: the densest accepted dilute state per family (0.01, else 0.005)",
     "Common production density rho* = 0.005 for all 12 models (--density-policy common, the default); 0.01 and "
     "0.02 only as optional finite-density sensitivity studies",
     "Decision of the investigator: transport is compared across barriers and well depths at one density, so "
     "density is not a confounding variable (D4 cannot be dilute within 5 % at 0.01: Z/Z_ideal - 1 = -4.9 % by "
     "the second-virial theory)."),
    ("2026-12-21", "Replicas planned for a pooled error of 0.005 per state", "Unchanged, and a state in a "
     "barrier pair not yet shown equivalent gets the error that gives the pair ~80 % power to be shown equivalent "
     "within the unchanged margin if its true difference equals the observed one (stage1.py matching_targets)",
     "Planning of the sampling only (D4 at rho* = 0.005: dW7-dW8 inconclusive with 4 replicas); the margin, "
     "the test and the inflation of the block errors are unchanged."),
    ("2026-12-20", "Time step: largest common dt passing numerics.CRITERIA", "Unchanged criteria; dt* = 5e-5 kept",
     "dt* = 1e-4 fails deterministic few-body energy criteria in every family (see below)."),
]


def f(x, d=3, sign=True):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "-"
    return f"{x:+.{d}f}" if sign else f"{x:.{d}f}"


def ci(iv, key="ci90", d=3):
    return f"[{iv[key][0]:+.{d}f}, {iv[key][1]:+.{d}f}]"


def markdown(g, legacy=None, summary=None):
    L = ["# Stage 1 validation (revised criteria)", ""]
    L += ["Two questions are answered separately: is the realised potential the designed one (design "
          "validation), and is a state point close enough to the ideal associating gas for dilute-limit theory "
          "(dilute-gas validation)? Margins: " + ", ".join(f"{k} +-{v:.0%}" for k, v in g["margins"].items()) +
          ". An interval decides, never the absence of a significant difference: equivalence means the 90 % "
          "confidence interval lies inside the margin (two one-sided tests at 5 %).", ""]
    L += ["Readiness for Stage 2: **" + ("yes" if g["ready_for_stage2"] else "no") + "**", ""]

    # ---- 1. design
    L += ["## 1. Potential-design validation", "", "### 1a. Zero-density extrapolation of K/K_design",
          "", "Weighted linear fit of the replica values of K_app/K_design - 1 over rho* = "
          + ", ".join(f"{x:g}" for x in gate1.FIT_DENSITIES) + " (N = 1000), covariance scaled by max(1, "
          "chi2/dof); cross-check: the measurements at rho* <= 0.01 divided by the second-virial K_app/K. "
          "Slopes: fitted, and the second-virial theory's straight line on the same points (its limiting slope "
          "4 B_MM - 2 B_MD in brackets).", "",
          "| model | K_design | intercept ± SE | 90 % CI | virial-corrected ± SE | slope (fit) | slope (theory) | "
          "fit chi2/dof | verdict |", "|---|---|---|---|---|---|---|---|---|"]
    for m, d in g["design"].items():
        if "error" in d:
            L.append(f"| {m} | | | | | | | | {d['error']} |")
            continue
        i, v = d["intercept"], d.get("virial_corrected")
        K = g["equilibrium_reference"].get(m, [{}])[0].get("K_design", float("nan"))
        L.append(f"| {m} | {K:.4f} | {i['est']:+.4f} ± {i['se']:.4f} | {ci(i)} | "
                 + (f"{v['est']:+.4f} ± {v['se']:.4f}" if v else "-") + f" | {d['slope']['est']:.2f} ± "
                 f"{d['slope']['se']:.2f} | {d.get('virial_slope_same_fit', float('nan')):.2f} "
                 f"({d.get('virial_slope_limit', float('nan')):.2f}) | {d['fit_chi2']:.1f}/{d['fit_dof']} | "
                 f"**{d['verdict']}** |")
    L += ["", "### 1b. Barrier matching within each family", "",
          "All six pairwise differences of K_app/K_design - 1 between the barriers 6.5, 7, 8, 9 at each density "
          "(N = 1000), Welch degrees of freedom. The family passes at a density only if every pair is "
          "equivalent (intersection-union test: no multiplicity correction is needed for 'all equivalent').", "",
          "| family | rho* | chi2 (dof) | p | max - min | pairs equivalent | widest 90 % CI | verdict |",
          "|---|---|---|---|---|---|---|---|"]
    for k, mt in g["matching"].items():
        if "error" in mt:
            L.append(f"| D{mt['D']} | {mt['rho']:g} | | | | | | {mt['error']} |")
            continue
        neq = sum(p["verdict"] == "equivalent" for p in mt["pairs"])
        wide = max(mt["pairs"], key=lambda p: max(abs(p["ci90"][0]), abs(p["ci90"][1])))
        L.append(f"| D{mt['D']} | {mt['rho']:g} | {mt['chi2']:.2f} ({mt['chi2_dof']}) | {mt['chi2_p']:.2f} | "
                 f"{mt['max_abs_diff']:.3f} | {neq}/{len(mt['pairs'])} | {ci(wide)} | "
                 f"**{'passed' if mt['passed'] else 'not shown'}** |")
    L += ["", "<details><summary>All pairwise differences</summary>", "",
          "| family | rho* | pair | difference ± SE | 90 % CI | 95 % CI | verdict |", "|---|---|---|---|---|---|---|"]
    for k, mt in g["matching"].items():
        for p in mt.get("pairs", []):
            L.append(f"| D{mt['D']} | {mt['rho']:g} | {p['a']} - {p['b']} | {p['est']:+.4f} ± {p['se']:.4f} | "
                     f"{ci(p)} | {ci(p, 'ci95')} | {p['verdict']} |")
    L += ["", "</details>", ""]

    # ---- 2. dilute gas
    L += ["## 2. Dilute-gas validation and nonideality", "",
          "Measured deviations from the ideal associating gas of the design K (90 % CI), against the "
          "second-virial theory of the monomer-dimer mixture (patchy/virial.py, coefficients in "
          "models/virial_mixture.json). Z = beta P / rho (molecular virial pressure); Z_ideal = (rho_M + rho_D) "
          "/ rho; S(k_min) of the unit centres against the ideal 1 + f_units and the second-virial S(0). "
          "Verdict: dilute (both 90 % CIs inside the margin), not dilute (a point estimate outside), "
          "inconclusive (estimates inside, intervals not). 'theory/margin': the larger second-virial deviation as "
          "a fraction of the margin (>= 1: unattainable by more sampling).", "",
          "| model | rho* | K_app/K - 1 | 90 % CI | 2nd virial | Z/Z_id - 1 | 90 % CI | 2nd virial | "
          "S/(1+f) | S/S_virial | theory/margin | verdict |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, d in sorted(g["dilute"].items(), key=lambda kv: (kv[1]["model"], kv[1]["rho"])):
        th = d.get("virial", {})
        z = d.get("z")
        L.append(f"| {d['model']} | {d['rho']:g} | {d['y']['est']:+.3f} | {ci(d['y'])} | "
                 f"{f(th.get('K_app_over_K', float('nan')) - 1)} | {f(z['est']) if z else '-'} | "
                 f"{ci(z) if z else '-'} | {f(th.get('Z_over_ideal', float('nan')) - 1)} | "
                 f"{d['S_over_ideal']:.2f} | {f(d.get('S_over_virial'), 2, False)} | "
                 f"{f(d.get('virial_fraction_of_margin'), 2, False)} | {d['verdict']} |")

    # ---- convergence
    L += ["", "## 3. Statistical convergence (N = 1000)", "",
          f"Per replica: n_eff >= {gate1.CONVERGENCE['min_neff']} (smaller of the autocorrelation and blocking "
          f"estimates), a blocking plateau, |z| <= {gate1.CONVERGENCE['equil_z']} between the halves of the "
          f"production, block-ratio and blocking-plateau errors within a factor {gate1.CONVERGENCE['sem_ratio']}; "
          f"across replicas: Cochran's Q consistency p >= {gate1.CONVERGENCE['replica_p']}, its null distribution "
          "simulated with the per-run block errors treated as the 15-degree-of-freedom estimates they are.", ""]
    rc = g.get("replica_calibration") or {}
    if rc and rc.get("inflation_policy") == "fixed":
        L += [f"Block-error inflation: **fixed at {rc['block_error_inflation']:.4f}** (frozen on 2026-12-21, before "
              "extension rounds 5-7, from the global calibration of the extended campaign e2a523a: variance "
              "ratio 1.1938). Every block error is scaled by it before pooling and testing; it is not recomputed. "
              f"The global calibration of these data, reported as a diagnostic: Q/dof = {rc['q_over_dof']:.3f} "
              f"against {rc['null_q_over_dof']:.3f} expected for consistent replicas ({rc['dof']} dof, "
              f"p = {rc['p']:.3g}), variance ratio {rc['variance_ratio']:.3f}, i.e. a recomputed inflation of "
              f"{rc['recomputed_inflation']:.4f}. The larger fixed inflation widens the intervals of the design, "
              "matching, dilute-gas and finite-size tests (stricter), but makes the replica-consistency test "
              "**more lenient** (the replicas are compared with larger errors); its effect on every verdict is "
              "given in section 3a.", ""]
    elif rc:
        L += [f"Global calibration over all states (rho* <= 0.02): Q/dof = {rc['q_over_dof']:.3f} against "
              f"{rc['null_q_over_dof']:.3f} expected for consistent replicas ({rc['dof']} dof, p = {rc['p']:.3g}): "
              f"the replica scatter exceeds the per-run block errors by a variance factor "
              f"{rc['variance_ratio']:.3f}; every block error is therefore scaled by "
              f"{rc['block_error_inflation']:.3f} (never below 1) before pooling and testing.", ""]
    L += [
          "| model | rho* | min n_eff | max abs(halves z) | error ratio range | replica p | passed |",
          "|---|---|---|---|---|---|---|"]
    for k, d in sorted(g["dilute"].items(), key=lambda kv: (kv[1]["model"], kv[1]["rho"])):
        c = g["pooled_convergence"].get(k, {})
        L.append(f"| {d['model']} | {d['rho']:g} | {c.get('min_neff', float('nan')):.0f} | "
                 f"{f(c.get('max_equil_z'), 1, False)} | {c.get('sem_ratio_range', '-')} | "
                 f"{f(c.get('replica_p'), 2, False)} | {'yes' if d['convergence']['passed'] else 'no'} |")

    # ---- sensitivity to the inflation
    sens = g.get("inflation_sensitivity")
    if sens:
        thr = gate1.CONVERGENCE["replica_p"]
        L += ["", "### 3a. Sensitivity to the block-error inflation", "",
              f"The same data evaluated with the fixed inflation {sens['fixed_inflation']:.4f} and with the "
              f"inflation recomputed from these data ({sens['recomputed_inflation']:.4f}, the procedure before "
              f"the freeze). Replica-consistency threshold p >= {thr}. States listed: p < 0.05 under either "
              "inflation, or a changed verdict.", "",
              "| state | p (fixed) | p (recomputed) | passes (fixed) | passes (recomputed) |", "|---|---|---|---|---|"]
        yn2 = {True: "yes", False: "**no**"}
        for x in sens["replica_tests"]:
            if min(x["p_fixed"], x["p_recomputed"]) < 0.05 or x["passes_fixed"] != x["passes_recomputed"]:
                L.append(f"| {x['state']} | {x['p_fixed']:.4f} | {x['p_recomputed']:.4f} | "
                         f"{yn2[x['passes_fixed']]} | {yn2[x['passes_recomputed']]} |")
        ch = sens["statepoints_changed"]
        L += ["", "* Replica-consistency verdicts that depend on the inflation: "
              + (", ".join(sens["replica_verdicts_changed"]) or "none") + ".",
              "* State points whose verdict depends on it: "
              + ("; ".join(f"D{x['D']} rho* {x['rho']:g}: {x['fixed']} (fixed) / {x['recomputed']} (recomputed)"
                           for x in ch) or "none") + ".",
              f"* Ready for Stage 2: {sens['ready_fixed']} with the fixed inflation, {sens['ready_recomputed']} "
              "with the recomputed one.",
              "* The decision to fix the inflation at 1.09 was taken before rounds 5-7; that it is the fixed "
              "inflation which lets D3_dW6.5 at rho* = 0.005 pass the replica test was seen after those rounds "
              "and is disclosed here. With the recomputed inflation that state fails only the replica test; its "
              "pooled interval already uses the replica scatter (24 replicas), so its design, matching and "
              "dilute-gas verdicts do not rest on the block errors."]

    # ---- state points
    L += ["", "## 4. State-point acceptance (per family and density)", "",
          "| family | rho* | role | design | matching | converged | homogeneous | dilute | verdict |",
          "|---|---|---|---|---|---|---|---|---|"]
    yn = {True: "yes", False: "no"}
    for sp in g["statepoints"]:
        L.append(f"| D{sp['D']} | {sp['rho']:g} | {sp['role']} | {yn[sp['design']]} | {yn[sp['matching']]} | "
                 f"{yn[sp['converged']]} | {yn[sp['homogeneous']]} | {yn[sp['dilute']]} | **{sp['verdict']}** |")

    # ---- finite size
    L += ["", "## 5. Finite size", "", f"K_app/K - 1 at N against N = {gate1.N_REF} (difference, 90 % CI, "
          f"equivalence margin +-{g['margins']['finite_size']:.0%}).", "",
          "| model | rho* | N | difference ± SE | 90 % CI | verdict |", "|---|---|---|---|---|---|"]
    for k, fs in sorted(g["finite_size"].items()):
        for s in fs["sizes"]:
            L.append(f"| {fs['model']} | {fs['rho']:g} | {s['N']} | {s['est']:+.4f} ± {s['se']:.4f} | {ci(s)} | "
                     f"{s['verdict']} |")

    # ---- reference
    L += ["", "## 6. Equilibrium reference for the MD validation (N = 1000)", "",
          "The measured K_app(rho) (not the dilute-limit K) is the reference that the Stage-2 MD composition "
          "must reproduce at the same density (equilibrium_reference.json).", "",
          "| model | rho* | role | K_design | K_app ± SE | 95 % CI | K_app (2nd virial) | f_units ± SE |",
          "|---|---|---|---|---|---|---|---|"]
    for m, rows in g["equilibrium_reference"].items():
        for e in rows:
            L.append(f"| {m} | {e['rho']:g} | {e['role']} | {e['K_design']:.4f} | {e['K_app']:.4f} ± "
                     f"{e['K_app_se']:.4f} | [{e['K_app_ci95'][0]:.4f}, {e['K_app_ci95'][1]:.4f}] | "
                     f"{e.get('K_app_virial', float('nan')):.4f} | {e['f_units']:.4f} ± {e['f_units_se']:.4f} |")

    # ---- dilute limit vs finite density
    L += ["", "## 7. Dilute-limit theory and finite-density equilibrium", "",
          "* K_app/K = rho_D / (rho_M^2 K) rises linearly at low density with the second-virial slope "
          "4 B_MM - 2 B_MD (+3.7 to +3.8 for all models; the bound pair is excluded from B_MM). Over "
          "rho* = 0.005-0.02 the theory's chord slope is 4.1-5.1 (it curves upwards: the dimer-dimer term).",
          "* The physical attractions lower Z below the ideal associating gas and raise S(0) above 1 + f_units; "
          "the measured Z and S(k_min) follow the second-virial predictions (tables of section 2).",
          "* Measured minus second-virial K_app/K (in standard errors) at each density:"]
    for rho in sorted({d["rho"] for d in g["dilute"].values()}):
        zs = [d.get("K_vs_virial_z") for d in g["dilute"].values() if d["rho"] == rho]
        zs = [z for z in zs if z is not None and math.isfinite(z)]
        if zs:
            L.append(f"  * rho* = {rho:g}: mean {sum(zs) / len(zs):+.2f}, range {min(zs):+.2f} to {max(zs):+.2f} "
                     f"({len(zs)} models)")
    L += ["* Consequence: dilute-limit expressions (with K_design) describe rho* = 0.005 to ~2 %, rho* = 0.01 to "
          "~4-5 %, rho* = 0.02 to ~9-11 %; Stage 2 compares the MD composition with the measured K_app(rho), "
          "and the transport analysis carries the density of each state."]

    # ---- recommendation
    pol = g.get("density_policy", "per-family")
    if pol == "common":
        intro = [f"Density policy **common**: rho* = {g.get('production_density')} is the production density of "
                 "all 12 models (D2, D3, D4 at every barrier), so that transport properties are compared across "
                 "barrier heights and well depths without density as a confounding variable. Stage 2 requires "
                 "every family to be accepted at this density; rho* = 0.01 and 0.02 are optional finite-density "
                 "sensitivity studies, listed below when their state points pass every check but the dilute gas.",
                 ""]
    else:
        intro = ["Density policy **per-family**: the densest accepted dilute state point of each family.", ""]
    L += ["", "## 8. Production density and system size", ""] + intro + ["| family | density | N | size validated | note | "
          "sensitivity densities |", "|---|---|---|---|---|---|"]
    for fam, r in g["recommendation"].items():
        L.append(f"| {fam} | {r['density'] if r['density'] is not None else '-'} | {r['N'] or '-'} | "
                 f"{yn[r['size_validated']]} | {r['note']} | {', '.join(map(str, r['sensitivity_densities'])) or '-'} |")

    # ---- time step
    L += ["", "## 9. Time step", ""] + timestep_section(summary)

    # ---- change log
    c = dict(g["margins"])
    c.update(g["convergence_criteria"])
    c.update(g["homogeneity_criteria"])
    L += ["", "## 10. Changes to the validation criteria", "",
          "The first DelftBlue evaluation (single criterion) is archived unchanged in "
          "`archive/2026-12-19_initial/`.", "", "| date | before | after | reason |", "|---|---|---|---|"]
    for date, before, after, why in CHANGES:
        L.append(f"| {date} | {before} | {after.format(**c)} | {why} |")
    if legacy:
        L += ["", f"Superseded criterion on the same data: approved {len(legacy['approved'])}, rejected "
              f"{len(legacy['rejected'])} (model, density) combinations."]
    return "\n".join(L) + "\n"


def timestep_section(summary):
    if not summary or not summary.get("timestep"):
        return ["No time-step scans collected."]
    cdt = summary.get("common_dt", {})
    L = [f"Common validated time step: dt* = {cdt.get('dt')} (criteria of patchy/numerics.py, unchanged). "
         "Failures at dt* = 1e-4:", ""]
    fam_fail = {}
    for a in summary["timestep"]:
        r = a["per_dt"].get("0.0001", {})
        if r.get("reasons"):
            L.append(f"* {a['model_id']}: " + "; ".join(r["reasons"]))
            fam_fail.setdefault(a["model_id"].split("_")[0], []).append(a["model_id"])
    fewbody = [a["model_id"] for a in summary["timestep"]
               if any(not x.startswith("fluid") for x in a["per_dt"].get("0.0001", {}).get("reasons", []))]
    L += ["", "Assessment of dt* = 1e-4 (halves the MD cost of Stages 2 and 3, the dominant cost: of order 10^5 "
          "core-hours at 5e-5 against half that at 1e-4, IMPLEMENTATION_REPORT.md section 7):", "",
          "* The few-body failures (" + ", ".join(fewbody) + ") are the largest energy excursion over fixed, "
          "deterministic trajectories (8 replicas, the same initial conditions at every dt). More or longer runs "
          "cannot lower a maximum over trajectories that already exceed 0.02 k_BT; only a relaxed threshold "
          "could, and the criteria are not relaxed.",
          "* The fluid failures (temperature shift, drift) are statistical and could be decided by longer runs, "
          "but they would not rescue the families: every family (" + ", ".join(sorted(fam_fail)) + ") has a "
          "model with a deterministic few-body failure at 1e-4, and all barriers of a family must share a "
          "time step for the barrier comparison.",
          "* Conclusion: extended 1e-4 runs cannot change the decision under the unchanged criteria, so none are "
          "submitted; dt* = 5e-5 is the common production time step."]
    return L
