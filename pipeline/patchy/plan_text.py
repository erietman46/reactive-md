"""Text of the Stage-3 plan (stage3.py plan) and report (stage3.py collect)."""

from __future__ import annotations


from . import plan3


def _f(x, fmt="{:.3g}"):
    return fmt.format(x) if plan3._fin(x) else "-"


def _pct(x):
    return f"{100 * x:.1f} %" if plan3._fin(x) else "-"


def _pct2(x):
    return f"{100 * x:.2f} %" if plan3._fin(x) else "-"


def plan_markdown(P):
    c = P["criteria"]
    b, t, tu = P["budget"], P["totals"], P["totals_upper"]
    ap = P.get("approval")
    L = ["# Stage 3 plan (scope A): production of D, eta, lambda and the reaction kinetics", "",
         f"Generated from the Stage-2 summary of {P['summary2']['time']} (commit `{P['summary2']['git_commit']}`). "
         + ("" if ap else "**Nothing has been submitted.** The plan becomes binding when "
            "`pipeline/gates/stage3_plan.json` is approved; ")
         + "The criteria are frozen on approval (pinned by `tests/test_stage3_plan.py`).", ""]
    if ap:
        L += ["## 0. Decision", "",
              f"**Approved {ap['approved_on']} by {ap['approved_by']}: option {ap['option']}, phase"
              f"{'s' if len(ap['approved_phases']) > 1 else ''} {', '.join(map(str, ap['approved_phases']))} only.** "
              + ap.get("note", ""), ""]
    L += ["## 1. In short", "",
         f"* All 12 models (D2, D3, D4 x barriers 6.5, 7, 8, 9) at rho* = {c['rho']}, T* = {c['temperature']}, "
         f"dt* = {c['dt']:g}, N = {c['N_production']}, potentials unchanged; no bulk-viscosity production.",
         f"* {c['replicas']} independent replicas per state (D4_dW7: 6, the number of its Stage-1 MC states): the 4 "
         "Stage-2 pilots are copied and continued, the others start from further MC states with the identical "
         "protocol.",
         f"* Phase 1 to {_pct(c['precision'][0])} relative standard error, then phase 2 to "
         f"{_pct(c['precision'][1])} where it is not yet met, by lengthening the runs to what the measured errors "
         "require.",
         f"* System size: N = {c['N_production']} against N = {c['size_test_N']} for one barrier per family, per "
         "observable, with predefined margins.",
         f"* **Budget: {t['campaign']:,.0f} core-hours** of new simulation (upper estimate {tu['campaign']:,.0f}), "
         f"reusing {t['pilots_reused']:,.0f} core-hours of pilots. Longest single replica: "
         f"{max([r['phase1']['wall_hours_replica'] for r in b['size_rows']] or [0]):.0f} h "
         f"(N = {c['size_test_N']}); production: "
         f"{max([r['phase2']['wall_hours_replica'] for r in b['rows']] or [0]):.0f} h.",
         "", "## 2. Stage 2 status", "",
         "Stage 2 is closed as **unresolved** under its original 20-relaxation-time criterion (not passed); the "
         "gate, its evaluation and every unresolved finding are kept in `pipeline/gates/stage2.json` and "
         "`pipeline/results/stage2/closure.md`, which also explains why meeting that criterion with separate "
         "pilots is inefficient. Stage 3 answers the open questions inside the production validation:", "",
         "| Stage-2 open item | where Stage 3 answers it |", "|---|---|",
         "| run/tau_chem < 20 | not needed for unbiased estimates (replicas start canonical); slow chemistry in "
         "the errors through independent replicas, the composition covariate and the extension model (section 3) |",
         "| size requirement inconclusive | targeted size comparison per observable (section 5) |",
         "| MD vs MC composition (D3_dW7) | predefined composition test with 8 replicas, the temperature control "
         "variate and Holm's correction (section 6) |",
         "| bulk viscosity unresolved | desk assessment only, no jobs (section 9) |", "",
         "## 3. Estimation and uncertainty", "",
         "* **Independent replicas only.** Each replica starts from its own Stage-1 MC state: an equilibrium "
         "sample of the same Hamiltonian at T = 1, composition included. The replica ensemble is canonical and "
         "stays so under NVE, so replica means are unbiased at any run length relative to tau_chem, and the "
         "scatter of independent replicas contains every slow chemical fluctuation. Errors come only from that "
         "scatter (dof = replicas - 1), never from time blocks or from the short velocity, stress or "
         "heat-current correlation times.",
         "* **Temperature control variate.** In NVE every replica runs at its own temperature (Stage 2: "
         "0.957-1.033). Its canonical mean is exactly 1, so each observable is reported as "
         "ybar - b (Tbar - 1), unbiased for any b. b is fitted in common over the four barriers of a family "
         "(more dof than per state). In the Stage-2 data this cut the error of D 2-5 fold; for eta and lambda "
         "phase 1 will measure it (the budget does not assume it).",
         "* **Green-Kubo at the replica temperature.** The prefactors 1/(V T) and 1/(V T^2) use each replica's "
         "temperature (Stage 2 used the target 1).",
         "* **Slow chemical relaxation.** (a) The replica-mean composition minus its MC value is a second "
         "covariate: it gives the composition-adjusted estimate (secondary) and the slow part of each error. "
         "(b) An extension is planned with the fast part of the variance falling as 1/t and the slow part as "
         "the time average of an Ornstein-Uhlenbeck process with the measured tau_chem, so a run much shorter "
         "than tau_chem is not lengthened in the belief that time alone helps. (c) Every Green-Kubo integral is "
         f"tested for a slow tail beyond its plateau cut, up to max({c['tail']['factor']:g} t_cut, "
         f"{c['tail']['min_lag']:g}) (at most {c['tail']['max_run_fraction']:.0%} of the run): flagged when the "
         f"change differs from 0 at z > {c['tail']['z']} and exceeds half the precision target; a flag forces "
         "an extension.",
         "* **Kinetics.** Lasting-dimer rates at the plateau lag (collision-time lag grid), the lasting "
         "probability, the mean lifetimes and tau_chem = 1/(k_b + 4 k_f rho_M); error = the larger of the "
         "counting error and the replica scatter after the temperature adjustment (dissociation is activated: "
         "a 3 % temperature spread moves k_b by up to 40 %).", "",
         "## 4. Convergence criteria (frozen on approval)", "",
         "| criterion | value |", "|---|---|",
         f"| precision (relative SE at T = 1) of D, eta, lambda | phase 1 {_pct(c['precision'][0])}, phase 2 "
         f"{_pct(c['precision'][1])} |",
         f"| precision of k_f, k_b, lasting probability (lasting dimers) | {_pct(c['kinetics_precision'][0])} "
         f"(the rates of all committed bonds come with < 1 %) |",
         f"| replicas | {c['replicas']} (at least {c['min_replicas']}) |",
         f"| slow-tail test | lag max({c['tail']['factor']:g} t_cut, {c['tail']['min_lag']:g}), z > {c['tail']['z']}, "
         f"> {c['tail']['fraction_of_target']:.0%} of the target |",
         f"| size test | N = {c['N_production']} vs {c['size_test_N']} ({', '.join(c['size_models'])}), "
         f"{c['size_replicas']} replicas at N = {c['size_test_N']}; margins: "
         + ", ".join(f"{q} +-{m:.0%}" for q, m in c["size_margin"].items())
         + f"; lengths for ~60 % power (z {c.get('size_power_z', c['power_z'])}), not enlarged |",
         f"| barrier test power | z = {c['power_z']} (80 % for two one-sided tests at zero true change) |",
         f"| barrier equivalence margin | +-{c['barrier_margin']:.0%} total change over dW 6.5 -> 9 within a family |",
         f"| composition | Holm-corrected difference at {c['family_alpha']:.0%}; equivalence +-"
         f"{c['composition_margin']:.0%} (pooled over states and per family) |",
         f"| extension per round | x{c['extension']['safety']} the requirement, within "
         f"[{c['extension']['min_factor']}, {c['extension']['max_factor']}] x the current length |",
         f"| budget caps | {c['max_core_hours_per_replica']:.0f} core-h per replica; {c['max_rounds_per_phase']} "
         "rounds per phase; the chain stops after phase 1 for review |",
         "", "Equivalence always means that the 90 % interval lies inside the margin (two one-sided tests). A "
         "difference that is not significant is reported as inconclusive, never as no effect.", "",
         "## 5. Production system size", "",
         "N = 1000 is not assumed sufficient. For D2_dW7, D3_dW7 and D4_dW7 every observable is compared between "
         f"N = {c['N_production']} and N = {c['size_test_N']} (box 58.5 vs 117, mean free path ~45); the Stage-2 "
         "pilots at 2000 and 4096 enter a 1/L trend fit as supporting evidence. Verdict per observable: "
         "equivalent -> N = 1000 for that observable in its family; different -> the observable needs the larger "
         "box (contingency, not in this budget); inconclusive -> the size series is extended.", "",
         "Why these margins: D and the formation rate of all bonds are cheap to measure precisely at both sizes "
         "(+-5 %). For the collective currents (eta, lambda) the error per unit of simulated time does not fall "
         "with N (measured in Stage 2), so their cost grows with N: a +-5 % size test of eta and lambda would "
         f"cost {P['options']['size_5pct_eta_lambda']['totals']['size']:,.0f} core-hours at N = 8000 alone, "
         f"against {t['size']:,.0f} for the Stage-2 margin of +-10 %. The error budget of each pair is split "
         "between the two sizes at the least cost. Within a family the barrier comparisons are made at the same "
         "N, density and K, so a size bias largely cancels there; it matters for the absolute values and the "
         "theory comparison. The all-bond dissociation rate is not a size test quantity: its bound time is "
         "dominated by the lasting dimers, so it follows the slow composition (Stage-2 replica scatter 3-16 %).",
         "", "## 6. Analyses", "",
         "1. **MD vs MC composition and finite size:** T = 1 estimate of K_md per state against the Stage-1 "
         f"K_app; Holm over all states; pooled ratio within +-{c['composition_margin']:.0%}. Stage 1 already "
         "showed by MC that K_app does not depend on N within +-3 % (N = 256-2000).",
         "2. **Kinetics:** k_f, k_b, the lasting probability, lifetimes and tau_chem with errors, per state.",
         "3. **Barrier dependence per family:** weighted linear trend of each transport coefficient over "
         f"dW = 6.5-9 (K is the same within a family), equivalence within +-{c['barrier_margin']:.0%} of the total "
         "change; pairwise differences when the trend is not linear; the smallest margin the data support is "
         "reported as well.",
         "4. **Theory:** Chapman-Enskog (second approximation, exact scattering of the truncated LJ) for eta, D "
         "and the translational lambda, the Eucken rotational term, Butler-Brokaw for the reactive lambda. "
         "**Your own analytical dilute-gas predictions were never supplied to the pipeline**; they are compared "
         "too as soon as they are put in `pipeline/models/analytical_predictions.json` "
         "(`{\"source\": ..., \"models\": {\"D2_dW6.5\": {\"D\": ..., \"eta\": ..., \"lambda\": ...}}}`).",
         "5. **Influences, separately:** equilibrium composition (within-state coefficient d q/d f_units: the "
         "replicas share one Hamiltonian and differ only in composition history), well depth (family against "
         "family, beyond what the composition predicts), chemical timescale (within a family, d ln q / d ln "
         "tau_chem at fixed K).", "",
         "### Power of the barrier test", "",
         "**Correction (2026-12-30).** The first version of this plan computed the precision for 80 % power with "
         "z = 0.84, the one-sided value. An equivalence test must clear both bounds, so 80 % power at zero true "
         "change needs z = 1.28. A simulation of `barrier_test` itself (8 replicas per barrier, errors "
         "estimated from the replicas, 20,000 data sets per cell) gives:", "",
         "| per-state SE | power, true change 0 | true change 2 % | true change 3 % |", "|---|---|---|---|",
         "| 2.5 % | 5 % | 4 % | 3 % |", "| 1.5 % | 59 % | 42 % | 27 % |", "| 1.24 % | 80 % | 56 % | 35 % |",
         "| 1.0 % | 93 % | 72 % | 45 % |", "",
         f"The normal approximation (`plan3.barrier_power`) gives {100 * P['barrier_supported_margin_at_target']['power_at_target']:.0f} % "
         f"at the approved {_pct(c['precision'][1])} and asks {_pct2(P['options']['barrier_5pct']['precision_phase2'])} "
         "for 80 %. So option B as approved (1.5 %) gives about 59 % power, not 80 %; 80 % needs about 1.24 % "
         "per state. Phase 1 (to 5 %) is the same for both; the phase-2 target is decided at the phase-1 "
         "review, with the measured errors.", "",
         "Assumptions behind these numbers:", "",
         "1. **What is tested**: per family and per coefficient (D, eta, lambda: 9 tests), the total change "
         "over dW = 6.5 -> 9 of a weighted straight-line fit, relative to the mean, inside +-5 % (90 % interval, "
         "two one-sided tests at 5 %). K, the density and T are the same for the four barriers of a family, so "
         "the comparison is at constant equilibrium. 80 % is per test; if all 9 changes were truly 0 and the "
         "tests independent, all 9 would succeed with probability ~0.8^9 = 13 %.",
         "2. **Power at zero true change.** A real change of 2-3 % (inside the margin) lowers it (table). The "
         "test can only show that the change is smaller than 5 %, not that it is zero.",
         "3. **Equal per-state errors** across the four barriers; the trend's error is the per-state error x "
         "1.30 (the lever of 6.5, 7, 8, 9). Satterthwaite dof 17.8 for 8 replicas per barrier.",
         "4. **Slow chemical relaxation** affects the cost, not the validity: replicas start from equilibrium "
         "MC states and are independent, so their scatter contains the slow composition fluctuations "
         "whatever run/tau_chem is. If half of the pilot variance relaxed with tau_chem, the phase-2 lengths "
         "would grow by 2-18 % (table in section 8); phase 1 measures the slow fraction.",
         "5. **Linearity**: when the straight line does not fit (chi-square p < 0.01) the six pairwise "
         "differences decide, which has much less power. With estimated errors that switch happens in ~3 % of "
         "data sets without any curvature (more than the nominal 1 %), and a curvature of 3 % without a "
         "linear trend lowers the power at 1.24 % to ~57 %.",
         "6. **Not included**: systematic errors (Green-Kubo truncation, finite size). A barrier-dependent "
         "slow chemical tail of lambda beyond the plateau cut would bias the comparison; the slow-tail test "
         "probes it only up to max(10 t_cut, 1000), shorter than tau_chem for most states. The family-pooled "
         "temperature coefficient is treated as fixed; for D its error adds ~0.03 % (Stage-2 data), for eta and "
         "lambda phase 1 measures it.", "",
         "## 7. Replicas and protocol", "",
         "Protocol of the pilots: Langevin preparation (gamma = 1), NVE equilibration, NVE production; no "
         "velocity rescaling (it would fix the kinetic energy instead of sampling the canonical energy, and the "
         "temperature control variate relies on that). New replicas copy the stages and sampling of the "
         "state's pilot replica 0; seeds follow the run id. The Stage-2 directories are copied, never changed.",
         "", "## 8. Computational budget", "",
         "From the Stage-2 pilot errors: an error falls as 1/sqrt(replicas x production), so the production per "
         "replica t = max over observables (c / target)^2 / replicas, c = relative error x sqrt(total pilot "
         "time). Transport constants are the root mean square over the four states of a family (a 4-replica "
         "error is itself uncertain by ~40 %); kinetics constants are per state. Measured seconds per step. "
         f"Upper estimate: transport errors x {plan3.UPPER_FACTOR:.2f} (80 % bound).", "",
         "| model | N | reps | pilot t | phase 1 t | new core-h (phase 1) | phase 2 t | driver | new core-h (phases 1+2) | wall h / replica | t / tau_chem |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in b["rows"]:
        p1, p2 = r["phase1"], r["phase2"]
        L.append(f"| {r['model']} | {r['N']} | {r['replicas']} | {r['t_pilot']:,.0f} | {p1['t']:,.0f} | "
                 f"{p1['core_hours_new']:,.0f} | {p2['t']:,.0f} | {p2['driver']} | {p2['core_hours_new']:,.0f} | "
                 f"{p2['wall_hours_replica']:.0f} | {_f(p2['t_over_tau_chem'], '{:.1f}')} |")
    L += ["", "Size comparison (N = 8000; the N = 1000 dW7 states carry their share in phase 2 above):", "",
          "| model | N | reps | pilot t | t | driver | new core-h | wall h / replica |", "|---|---|---|---|---|---|---|---|"]
    for r in b["size_rows"]:
        p1 = r["phase1"]
        L.append(f"| {r['model']} | {r['N']} | {r['replicas']} | {r['t_pilot']:,.0f} | {p1['t']:,.0f} | "
                 f"{p1['driver']} | {p1['core_hours_new']:,.0f} | {p1['wall_hours_replica']:.0f} |")
    os_ = P["options"]["size_5pct_eta_lambda"]["totals"]
    L += ["", "| core-hours (new) | central | upper |", "|---|---|---|",
          f"| production, phase 1 (to 5 %) | {t['production_phase1']:,.0f} | {tu['production_phase1']:,.0f} |",
          f"| production, phases 1+2 (to {_pct(c['precision'][1])}) | {t['production_phase2']:,.0f} | {tu['production_phase2']:,.0f} |",
          f"| size comparison | {t['size']:,.0f} | {tu['size']:,.0f} |",
          f"| **campaign** | **{t['campaign']:,.0f}** | **{tu['campaign']:,.0f}** |",
          f"| pilots reused (already spent) | {t['pilots_reused']:,.0f} | |", "",
          "Phase-2 target and power of the +-5 % barrier test (phase 1 and the size comparison are the same "
          "for all):", "",
          "| phase-2 precision per state | power (normal approx.) | campaign core-hours | upper |", "|---|---|---|---|"]
    for k, v in sorted(P.get("phase2_alternatives", {}).items(), key=lambda kv: -kv[1]["precision_phase2"]):
        mark = " (approved, option B)" if abs(v["precision_phase2"] - c["precision"][1]) < 1e-9 else ""
        L.append(f"| {_pct2(v['precision_phase2'])}{mark} | {100 * v['power_analytic']:.0f} % | "
                 f"{v['totals']['campaign']:,.0f} | {v['totals_upper']['campaign']:,.0f} |")
    L += ["", "The simulation of the test itself (section 6) gives 80 % at 1.24 % and 59 % at 1.50 %; the normal "
          "approximation is slightly optimistic.", "",
          f"Option C (size test of eta, lambda within +-5 %, on top of option B): {os_['campaign']:,.0f} core-hours; not approved. "
          "If meaningful size effects persist after phase 1, targeted additional runs are proposed instead.", "",
          "Slow-chemistry sensitivity of the phase-2 lengths (half of the pilot variance relaxing with tau_chem; "
          "'-' where a kinetics target drives the length):", "",
          "| model | phase-2 t | driver | t, slow half |", "|---|---|---|---|"]
    for r in P.get("slow_sensitivity", []):
        L.append(f"| {r['model']} | {r['t']:,.0f} | {r['driver']} | "
                 f"{'-' if r['t_slow_half'] is None else format(r['t_slow_half'], ',.0f')} |")
    L += ["",
          "Not included: a larger production box for an observable that fails the size test, and anything for "
          "bulk viscosity.", "",
          "## 9. Bulk viscosity: desk assessment (no jobs)", "",
          "The preliminary Stage-2 Green-Kubo values are kept. The Mandelstam-Leontovich chemical bulk viscosity "
          "eta_V = (K_S,frozen - K_S,equilibrium) tau_UV needs only thermodynamics (database) and the measured "
          "lasting-dimer rates, i.e. no dedicated simulation. A Green-Kubo integral cut at t_cut contains only "
          "the fraction 1 - exp(-t_cut / tau_UV) of a Debye relaxation; that truncated prediction is what the "
          "preliminary values can be compared with:", "",
          "| model | N | tau_UV | eta_V (M-L) | t_cut | fraction decayed | M-L truncated | GK (Stage 2) |",
          "|---|---|---|---|---|---|---|---|"]
    for r in P["bulk"]["rows"]:
        L.append(f"| {r['model']} | {r['N']} | {r['tau_UV']:,.0f} | {_f(r['eta_V_ML'])} | {_f(r['t_cut'])} | "
                 f"{_f(r['fraction_decayed'], '{:.2f}')} | {_f(r['eta_V_ML_truncated'])} | "
                 f"{_f(r['gk'])} +- {_f(r['gk_sem'], '{:.2g}')} |")
    fit = P["bulk"]["fit"]
    if fit:
        L += ["", f"Weighted fit GK = a + b x (M-L truncated): a = {fit['a']:.3f} +- {fit['a_se']:.3f}, "
                  f"b = {fit['b']:.2f} +- {fit['b_se']:.2f}, chi2 = {fit['chi2']:.1f} for {fit['dof']} dof."]
    fr = [r["fraction_decayed"] for r in P["bulk"]["rows"] if plan3._fin(r["fraction_decayed"])]
    L += ["", "Reading: relaxation theory predicts a chemical bulk viscosity of 0.2-22 at T = 1 (the frozen, "
          "non-chemical part was not measured separately). The preliminary GK values follow the truncated "
          "prediction in trend, but with a slope b of about half, an offset, and a chi-square (p ~ 0.004) that "
          f"rejects this simple model. The GK windows cover only {100 * min(fr):.0f}-{100 * max(fr):.0f} % of "
          "the chemical relaxation, so the preliminary values are not converged estimates of eta_V, and the "
          "relaxation-theory prediction is NOT validated by them. A validated "
          "low-cost estimator would be: (1) relaxation theory with the measured rates (cost: none), validated on "
          "one or two states by (2) the frequency-dependent eta_V(omega) of the stored correlators at "
          "omega >> 1/tau_UV (the frozen part) plus (3) the composition response to a small adiabatic volume "
          "step (a non-equilibrium relaxation experiment over a few tau_UV, expected to be much cheaper than a "
          "Green-Kubo integral converged over many tau_UV; to be costed before any decision). Nothing is "
          "submitted; proposed for a decision after Stage 3.", "",
          "## 10. Launch procedure", "",
          "1. Approval is recorded with `stage3.py approve` in `pipeline/gates/stage3_plan.json` "
          "(approved_phases); `prepare` and `extend` refuse a phase that is not approved.",
          "2. On DelftBlue: `cd /scratch/erietman/reactive-md && git pull && ./full.sh submit-s3` (prepare, "
          "phase-1 array, follow-up jobs; the chain stops after phase 1 and copies the report to "
          "`pipeline/results/stage3/phase1`).",
          "3. Phase-1 review: achieved precision, chemical equilibration (MD vs MC composition, run/tau_chem, "
          "slow fractions), finite-size differences, Green-Kubo convergence (plateaus, slow-tail flags), the "
          "remaining cost (`stage3.py extend --phase 2 --dry-run`) and the phase-2 target (1.5 % or ~1.24 %).",
          "4. Only after phase 2 is approved: `./full.sh extend-s3 2`.", ""]
    return "\n".join(L)


# Standing limitation of the frozen eta estimator (project lead, 2027-01-02):
# display only; the collected values, verdicts and criteria are unchanged.
ETA_LIMITATION = (
    "**eta: convergence limitation.** The eta values are the frozen short-cutoff Green-Kubo estimates (plateau "
    "cutoff t_cut of about 100-200). Beyond t_cut the running integral is not converged at the present precision "
    "(results/stage3/gkcheck/analysis.md: the integrals at lags 300-3000 differ from the frozen values by up to "
    "+-8 % with 2-7 % standard errors). The eta barrier verdicts below rest on the short-cutoff estimator and "
    "are provisional: no conclusion that eta is barrier-dependent or barrier-independent is drawn until the "
    "long-time estimator sensitivity is resolved.")


def report_markdown(doc):
    c = doc["criteria"]
    L = ["# Stage 3 report (scope A)", "", f"Generated {doc['time']}, commit `{doc['git_commit']}`.", ""]
    if doc["unfinished"]:
        L += ["Unfinished or failed states (not analysed): " + ", ".join(doc["unfinished"]), ""]
    L += ["## Transport at T = 1 (temperature control variate; 95 % intervals from replica scatter)", "",
          "| model | N | reps | t/replica | T range | D | eta | lambda | lambda (composition-adjusted) | tail flags |",
          "|---|---|---|---|---|---|---|---|---|---|"]

    def ci(x):
        if not x or not plan3._fin(x.get("value")):
            return "unresolved"
        h = x["sem"] * (plan3.gate1.t_quantile(0.975, max(1, x.get("dof", 1))) if plan3._fin(x.get("sem")) else 0)
        return f"{x['value']:.4g} +- {h:.2g} ({_pct(plan3.rel(x))})"

    for e in doc["states"]:
        tp = e["transport"]
        flags = [q for q in ("eta", "lambda") if (tp[q].get("tail") or {}).get("flag")]
        L.append(f"| {e['model']} | {e['N']} | {e['replicas']} | {e['t_per_replica']:,.0f} | "
                 f"{e['T_range'][0]:.3f}-{e['T_range'][1]:.3f} | {ci(tp['D'])} | {ci(tp['eta'])} | "
                 f"{ci(tp['lambda'])} | {ci(tp['lambda'].get('composition_adjusted'))} | {', '.join(flags) or '-'} |")
    L += ["", ETA_LIMITATION]
    L += ["", "## Reaction kinetics (lasting dimers, T = 1)", "",
          "| model | N | plateau lag | k_f | k_b | lasting probability | lifetime | tau_chem | k_f all bonds |",
          "|---|---|---|---|---|---|---|---|---|"]
    for e in doc["states"]:
        k = e["kinetics"]
        if not k.get("resolved"):
            L.append(f"| {e['model']} | {e['N']} | no plateau | | | | | | |")
            continue
        L.append(f"| {e['model']} | {e['N']} | {k['plateau_lag']:.3g} | {ci(k['kf_stable'])} | {ci(k['kb_stable'])} | "
                 f"{ci(k['p_stable'])} | {ci(k.get('lifetime_stable'))} | {ci(k.get('tau_chem'))} | {ci(k['kf_all'])} |")
    comp = doc["composition"]
    L += ["", "## MD vs MC composition (T = 1)", "", "| state | MD/MC - 1 | 95 % | p | verdict |", "|---|---|---|---|---|"]
    for k, iv in comp["states"].items():
        if iv:
            L.append(f"| {k} | {iv['est']:+.3f} | [{iv['ci95'][0]:+.3f}, {iv['ci95'][1]:+.3f}] | {iv['p']:.3g} | {iv['verdict']} |")
    for name, iv in [("all states", comp["pooled"])] + list(comp["families"].items()):
        if iv:
            L.append(f"| pooled {name} | {iv['est']:+.3f} | [{iv['ci95'][0]:+.3f}, {iv['ci95'][1]:+.3f}] | | "
                     f"{iv['verdict']} (+-{comp['margin']:.0%}) |")
    L += ["", f"## System size (N = {c['N_production']} vs {c['size_test_N']})", "",
          "| model | quantity | difference | 90 % | margin | verdict |", "|---|---|---|---|---|---|"]
    for mid, s in doc["size"].items():
        for q, tt in (s.get("tests") or {}).items():
            if tt and "ci90" in tt:
                L.append(f"| {mid} | {q} | {tt['est']:+.3f} | [{tt['ci90'][0]:+.3f}, {tt['ci90'][1]:+.3f}] | "
                         f"+-{c['size_margin'][q]:.0%} | {tt['verdict']} |")
            else:
                L.append(f"| {mid} | {q} | - | - | +-{c['size_margin'][q]:.0%} | inconclusive (missing) |")
    L += ["", "## Barrier dependence within each family", "",
          "| family, quantity | barriers | total change | 90 % | supported margin | primary | verdict (+-margin) |",
          "|---|---|---|---|---|---|---|"]
    for k, bt in doc["barrier"].items():
        tr_ = bt.get("trend")
        if not tr_:
            L.append(f"| {k} | - | - | - | - | - | {bt['verdict']} ({bt.get('reason', '')}) |")
            continue
        rg = ", ".join(f"{w:g}" for w in bt.get("barriers", [])) or "-"
        prov = " - provisional: short-cutoff eta, not converged at long times" if k.endswith(" eta") else ""
        L.append(f"| {k} | {rg} | {tr_['est']:+.3f} | [{tr_['ci90'][0]:+.3f}, {tr_['ci90'][1]:+.3f}] | "
                 f"+-{tr_['supported_margin']:.3f} | {bt['primary']} | {bt['verdict']} (+-{bt['margin']:.0%}){prov} |")
    L += ["", "Total change: of the straight-line fit over the barriers listed, relative to the mean (the plan's "
          "test uses 6.5, 7, 8, 9; fewer barriers while states are unfinished). Equivalent: the 90 % interval lies "
          "inside the margin. Inconclusive is not evidence of independence. The family verdicts are not corrected "
          "for multiplicity.",
          "", "## Theory comparison (dilute gas)", "",
          "| model | D MD / CE | eta MD / CE | lambda MD / (CE + Eucken + Butler-Brokaw) | project prediction |",
          "|---|---|---|---|---|"]
    for e in doc["states"]:
        th, tp = e["theory"], e["transport"]
        r = {q: tp[q]["value"] / th[q] if plan3._fin(tp[q].get("value")) else float("nan") for q in ("D", "eta", "lambda")}
        L.append(f"| {e['model']} N{e['N']} | {_f(r['D'], '{:.3f}')} | {_f(r['eta'], '{:.3f}')} | "
                 f"{_f(r['lambda'], '{:.3f}')} | {'yes' if th.get('project') else 'not supplied'} |")
    inf = doc["influences"]
    L += ["", "## Influences, separately", "", "The eta rows of the tables below use the frozen short-cutoff eta and carry "
          "its convergence limitation (see the transport section).", "", "Equilibrium composition (share of q from the dimers at the MC "
          "composition, within-state coefficient):", "", "| family, quantity | d q / d f_units | share |", "|---|---|---|"]
    for k, v in inf["composition"].items():
        if not plan3._fin(v["dq_df_se"]):
            L.append(f"| {k} | not determined (too few replicas) | - |")
            continue
        L.append(f"| {k} | {v['dq_df']:.3g} +- {v['dq_df_se']:.2g} | {v['share']:+.3f} +- {v['share_se']:.3f} |")
    L += ["", "Well depth (family against D2; part predicted by the composition coefficient):", "",
          "| comparison | relative difference | from composition | beyond composition |", "|---|---|---|---|"]
    for k, v in inf["well_depth"].items():
        L.append(f"| {k} | {v['rel_diff']:+.3f} +- {v['se']:.3f} | {_f(v['composition_predicted'], '{:+.3f}')} | "
                 f"{_f(v['beyond_composition'], '{:+.3f}')} |")
    L += ["", "Chemical timescale (within a family, K fixed):", "", "| family, quantity | d ln q / d ln tau_chem | tau range |",
          "|---|---|---|"]
    for k, v in inf["chemical_timescale"].items():
        L.append(f"| {k} | {v['dlnq_dlntau']:+.4f} +- {v['se']:.4f} | {v['tau_range'][0]:,.0f}-{v['tau_range'][1]:,.0f} |")
    L.append("")
    return "\n".join(L)


