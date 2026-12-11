#!/usr/bin/env python3
"""The task 7 and stage 1 report: reads the full (non-pilot) results of
runs/kickanchored/task07-nve-validation/RESULTS.md and
runs/kickanchored/stage1-screening/screening_database.json (written on DelftBlue by
`./full.sh collect-b` and `./full.sh collect-stage1`) and writes
runs/kickanchored/report/task7_stage1_report.pdf with its figures.

    python3 runs/kickanchored/report/task7_stage1_report.py

Needs reportlab and matplotlib; the page layout and the table helpers are
those of pilot_report.py. The text is the reading of the full campaigns
(DelftBlue, 10-11 December 2026); the tables and figures are read from the
results files each time.
"""

import json
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pilot_report as pr  # noqa: E402  (fonts, chart style, table helpers)
from pilot_report import (A4, KeepTogether, CAPTION, H1, H2, INK, INK2, MARKERS, SERIES, SMALL, TITLE, PageBreak,  # noqa: E402
                          SimpleDocTemplate, Spacer, Table, TableStyle, bullets, cm, colors, figure, num, p, plt,
                          rows, save, table)

RUNS = HERE.parent
OUT = HERE / "task7_stage1_report.pdf"
DB = RUNS / "stage1-screening" / "screening_database.json"
T7 = "task07-nve-validation/RESULTS.md"

# The final stage 1 selection (also the grid recommendation of the database,
# which stages 2 and 3 read).
FINAL = {4.0: 0.015, 6.0: 0.0075}
BARRIERS = [3.0, 4.0, 5.0, 6.0, 7.0, 10.0]
DENSITIES = [0.005, 0.0075, 0.01, 0.0125, 0.015, 0.02, 0.05]
# B is ordered: a one-hue (blue) sequential ramp, light (low B) -> dark.
B_RAMP = {3.0: "#6aabf1", 4.0: "#338ced", 5.0: "#2370cd", 6.0: "#1757ac", 7.0: "#0f4a96", 10.0: "#0e3d7e"}
B_MARK = {3.0: "o", 4.0: "s", 5.0: "^", 6.0: "D", 7.0: "v", 10.0: "P"}

MODELS = ["no2", "toy-D4-B3", "toy-D10-B10", "toy-D1-B10"]
NAMES = {"no2": "NO2", "toy-D4-B3": "toy D=4, B=3", "toy-D10-B10": "toy D=10, B=10", "toy-D1-B10": "toy D=1, B=10"}
SYSTEMS = ["free", "pair", "dimer", "encounter", "small", "dense"]


def load_db():
    return json.loads(DB.read_text())


def point(db, series, d, b, rho):
    for q in db["points"]:
        if q["series"] == series and q["D"] == d and q["B"] == b and abs(q["rho"] - rho) < 1e-12:
            return q
    return None


# ---------------------------------------------------------------- task 7
def sweep():
    return rows(T7, "sweep")


def largest_passing(data, model, system):
    """The largest dt (fs) at which `system` passes and below which every
    step passes too."""
    pts = sorted(((num(r["dt_fs"]), r["pass"] == "yes") for r in data
                  if r["model"] == model and r["system"] == system))
    best = None
    for dt, ok in pts:
        if not ok:
            break
        best = dt
    return best


def fig_task07(data):
    fig, axes = plt.subplots(2, 3, figsize=(7.4, 4.9), sharex=True)
    panels = [("dimer", "bound dimer"), ("encounter", "head-on encounter"), ("dense", "dense fluid (ρ* = 0.6)")]
    for col, (system, title) in enumerate(panels):
        for row, (key, crit) in enumerate([("rms_eE", 1e-3), ("drift_eE_per_ns", 1e-3)]):
            ax = axes[row, col]
            for k, m in enumerate(MODELS):
                pts = sorted((num(r["dt_fs"]), abs(num(r[key])), r["status"] == "completed") for r in data
                             if r["model"] == m and r["system"] == system)
                pts = [(x, y) for x, y, ok in pts if ok and y == y and y > 0]
                if not pts:
                    continue
                xs, ys = zip(*pts)
                ax.plot(xs, ys, color=SERIES[k], marker=MARKERS[k], markeredgecolor="white", markeredgewidth=1,
                        markersize=5, linewidth=1.6)
            ax.axhline(crit, color=INK2, linewidth=1, linestyle="--")
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xticks([0.214, 0.428, 0.856, 1.71, 4.28, 8.56])
            ax.set_xticklabels(["0.21", "0.43", "0.86", "1.7", "4.3", "8.6"], fontsize=7.5)
            ax.minorticks_off()
            if row == 0:
                ax.set_title(title, fontsize=9, color=INK, loc="left")
            else:
                ax.set_xlabel("time step (fs)")
        axes[0, 0].set_ylabel("rms e_E")
        axes[1, 0].set_ylabel("|drift of e_E| per ns")
    axes[0, 0].text(0.23, 1.35e-3, "criterion", fontsize=7, color=INK2)
    axes[1, 0].text(0.23, 1.35e-3, "criterion", fontsize=7, color=INK2)
    handles = [plt.Line2D([], [], color=SERIES[k], marker=MARKERS[k], label=NAMES[m]) for k, m in enumerate(MODELS)]
    fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.05), fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    return save(fig, "t7s1_task07")


# ---------------------------------------------------------------- stage 1
def fig_stage1(db):
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.2), sharex=True)
    for row, d in enumerate([4.0, 6.0]):
        for b in BARRIERS:
            pts = sorted((q["rho"], q["f_d"], q["S_k1"], q["homogeneous"]) for q in db["points"]
                         if q["series"] == "grid" and q["D"] == d and q["B"] == b)
            rho = [t[0] for t in pts]
            for ax, col in zip(axes[row], [1, 2]):
                ys = [t[col] for t in pts]
                ax.plot(rho, ys, color=B_RAMP[b], linewidth=1.2, zorder=1)
                for t, y in zip(pts, ys):
                    ax.plot(t[0], y, marker=B_MARK[b], color=B_RAMP[b], markersize=5, zorder=2,
                            markerfacecolor=B_RAMP[b] if t[3] else "white", markeredgewidth=1.2,
                            markeredgecolor="white" if t[3] else B_RAMP[b])
        ax0, ax1 = axes[row]
        for ax in (ax0, ax1):
            ax.axvline(FINAL[d], color=INK, linewidth=1, linestyle=":", zorder=0)
        ax0.axhspan(0.1, 0.9, color="#eef4fc", zorder=0)
        ax0.set_ylim(0, 1)
        ax0.set_ylabel(f"D = {d:g}:  dimer fraction f_d")
        ax0.text(0.0052, 0.93, "useful band 0.1–0.9", fontsize=7, color=INK2, va="top")
        ax0.text(FINAL[d] * 1.04, 0.80, f"chosen ρ* = {FINAL[d]:g}", fontsize=7, color=INK)
        ax1.axhline(4, color=INK2, linewidth=1, linestyle="--")
        ax1.text(0.0052, 5, "homogeneity limit S = 4", fontsize=7, color=INK2)
        ax1.set_yscale("log")
        ax1.set_ylabel("S(k_min)")
    for ax in axes[1]:
        ax.set_xscale("log")
        ax.set_xlabel("density ρ*")
        ax.set_xlim(0.0045, 0.06)
        ax.set_xticks([0.005, 0.0075, 0.01, 0.015, 0.02, 0.05])
        ax.set_xticklabels(["0.005", "0.0075", "0.01", "0.015", "0.02", "0.05"], fontsize=7.5)
        ax.minorticks_off()
    axes[0, 0].set_title("N = 256, T* = 1, 2 replicas", fontsize=9, loc="left")
    axes[0, 1].set_title("hollow marker: not homogeneous", fontsize=9, loc="left", color=INK2)
    handles = [plt.Line2D([], [], color=B_RAMP[b], marker=B_MARK[b], label=f"B = {b:g}") for b in BARRIERS]
    fig.legend(handles=handles, loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.04), fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    return save(fig, "t7s1_stage1_phase")


def fig_matched(db):
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.8), sharey=True)
    for ax, d in zip(axes, [4.0, 6.0]):
        rho = FINAL[d]
        for k, (series, n, dx) in enumerate([("grid", 256, -0.08), ("size", 1024, 0.08)]):
            pts = [point(db, series, d, b, rho) for b in BARRIERS]
            med = statistics.median(q["K"] for q in pts)
            xs = [i + dx for i in range(len(BARRIERS))]
            ys = [q["K"] / med for q in pts]
            es = [q["K_err"] / med for q in pts]
            ax.errorbar(xs, ys, yerr=es, color=SERIES[k], marker=MARKERS[k], linestyle="none", markersize=5,
                        markeredgecolor="white", capsize=2, label=f"N = {n}")
        ax.axhspan(0.9, 1.1, color="#eef4fc", zorder=0)
        ax.axhline(1, color=INK2, linewidth=0.8)
        ax.set_xticks(range(len(BARRIERS)))
        ax.set_xticklabels([f"{b:g}" for b in BARRIERS])
        ax.set_xlabel("barrier B (k_B T)")
        ax.set_title(f"D = {d:g}, ρ* = {rho:g}", fontsize=9, loc="left")
        ax.set_ylim(0.86, 1.14)
    axes[0].set_ylabel("K / median over B")
    axes[0].text(-0.3, 1.115, "matched band ±10 %", fontsize=7, color=INK2)
    axes[1].legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    return save(fig, "t7s1_stage1_matched")


STATUS_TINT = {"ok": "#e3f5e6", "low": "#f0f0f0", "cond": "#fbe1e1", "K": "#fff3d6"}


def status_map(db, series, d):
    """A B x rho table: f_d and the verdict of every point, tinted."""
    head = ["B"] + [f"ρ* {r:g}" for r in DENSITIES]
    data, tints = [], []
    for i, b in enumerate(BARRIERS):
        line = [f"{b:g}"]
        for j, rho in enumerate(DENSITIES):
            q = point(db, series, d, b, rho)
            if q is None:
                line.append("–")
                continue
            if q["suitable"]:
                tag, key = "suitable", "ok"
            elif not q["homogeneous"]:
                tag, key = ("condensed" if q["S_k1"] >= 4 else "drifting"), "cond"
            elif not q["matched"]:
                tag, key = "K off", "K"
            else:
                tag, key = "f_d &lt; 0.1", "low"
            line.append(f"{q['f_d']:.3f}<br/><font size='6.5'>{tag}</font>")
            tints.append((j + 1, i + 1, STATUS_TINT[key]))
        data.append(line)
    t = table(head, data, [1.0] + [2.28] * len(DENSITIES))
    t.setStyle(TableStyle([("BACKGROUND", (c, r), (c, r), colors.HexColor(h)) for c, r, h in tints]
                          + [("BOX", (DENSITIES.index(FINAL[d]) + 1, 0), (DENSITIES.index(FINAL[d]) + 1, -1), 1.2,
                              colors.HexColor(INK))]))
    return t


def selection_table(db):
    out = []
    for d in [4.0, 6.0]:
        rho = FINAL[d]
        for b in BARRIERS:
            g, s = point(db, "grid", d, b, rho), point(db, "size", d, b, rho)
            out.append([f"{d:g}", f"{b:g}", f"{g['f_d']:.3f} ± {g['f_d_err']:.3f}", f"{s['f_d']:.3f}",
                        f"{g['K']:.2f} ± {g['K_err']:.2f}", f"{s['K']:.2f}", f"{g['K_over_K_pair']:.3f}",
                        f"{g['S_k1']:.2f} / {s['S_k1']:.2f}", f"{g['dispersion']:.2f} / {s['dispersion']:.2f}",
                        f"{g['p_star']:.2e}"])
    return table(["D", "B", "f_d (N = 256)", "f_d (1024)", "K σ³ (256)", "K (1024)", "K / K_pair (256)",
                  "S(k_min) 256 / 1024", "dispersion 256 / 1024", "p* (256)"],
                 out, [0.7, 0.7, 2.2, 1.4, 1.9, 1.3, 1.7, 2.3, 2.3, 1.5])


# ---------------------------------------------------------------- document
def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Sans", 7.5)
    canvas.setFillColor(colors.HexColor(INK2))
    canvas.drawString(2 * cm, 1.2 * cm, "KickAnchored – task 7 and stage 1, full campaigns on DelftBlue, December 2026")
    canvas.drawRightString(A4[0] - 2 * cm, 1.2 * cm, f"page {doc.page}")
    canvas.restoreState()


def legend_row():
    cells = [["suitable", "f_d &lt; 0.1 (not useful)", "not homogeneous: condensed or drifting", "K off (not matched)"]]
    t = Table([[p(c, SMALL) for c in cells[0]]], colWidths=[2.6 * cm, 3.6 * cm, 5.8 * cm, 3.6 * cm])
    t.setStyle(TableStyle([("BACKGROUND", (i, 0), (i, 0), colors.HexColor(h))
                           for i, h in enumerate(STATUS_TINT.values())]
                          + [("TOPPADDING", (0, 0), (-1, -1), 2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2)]))
    return t


def build():
    data, db = sweep(), load_db()
    f7, fs1, fk = fig_task07(data), fig_stage1(db), fig_matched(db)
    s = []

    # ---------------------------------------------------------------- title + summary
    s += [p("Task 7 and stage 1: results and conclusions", TITLE),
          p("KickAnchored campaign · full campaigns on DelftBlue (compute-p1, education account) · "
            "10–11 December 2026", SMALL), Spacer(1, 10)]
    s += [p("Summary", H2)]
    s += [table(["", "question", "answer"], [
        ["Task 7", "Which time step conserves energy for each model?",
         "<b>NO2: 0.214 fs</b> (dt* = 1.25·10⁻⁴). <b>Generator toys with D ≥ 4: 0.85 fs</b> (dt* = 5·10⁻⁴). "
         "Toys with D &lt; 4: 0.43 fs. The integrator is second order; momentum and rod constraints hold to "
         "round-off. Both steps are in config.sh."],
        ["Stage 1", "Where is each toy one homogeneous fluid with a useful dimer fraction, with the same "
         "equilibrium for every barrier?",
         "<b>D = 4 at ρ* = 0.015</b> (f_d = 0.13) and <b>D = 6 at ρ* = 0.0075</b> (f_d = 0.26), T* = 1, for "
         "B = 3, 4, 5, 6, 7 and 10. Every barrier is homogeneous there at N = 256 and N = 1024, and K is the "
         "same for every B within 2.4 % (D = 4) and 1.4 % (D = 6)."],
        ["Next", "What stage 2 inherits",
         "screening_database.json selects exactly these densities (the grid recommendation); the stage 2 and "
         "stage 3 generators read them when no --points are given. Production MD of D = 4 and 6 runs at 0.85 fs."],
    ], [1.3, 4.6, 11.1], bold_first=True)]

    s += [p("What ran", H2), p(
        "Two Slurm jobs of <font name='Sans-Bold'>full.slurm</font> on DelftBlue (round a: Monte Carlo, 24 cores; "
        "round b: MD, 8 cores, job 1672267, 24 h) and one extra stage 1 round (<font name='Sans-Bold'>"
        "./full.sh submit-s1x</font>, 24 cores) for the densities between those of the first grid. Task 7: four "
        "models × six systems × six time steps (144 runs), 20 ps for the two-molecule systems and 100 ps for the "
        "fluids. Stage 1: D = 4 and 6 × B = 3, 4, 5, 6, 7, 10 × ρ* = 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.02, "
        "0.05 at T* = 1, both at N = 256 (2 replicas, the grid series) and N = 1024 (1 replica, the size series): "
        "168 points, each 50 000 equilibration and 200 000 production AVBMC cycles. Results were collected on "
        "DelftBlue and pushed to main (commits ece8d1e and c325779).")]
    s += [PageBreak()]

    # ---------------------------------------------------------------- task 7
    s += [p("1  Task 7 – NVE validation and the production time step", H1)]
    s += [p(
        "Each model is integrated in NVE in six systems: free rotors, a non-bonded pair, a bound dimer, a "
        "head-on encounter of two monomers, a small fluid and a dense fluid (256 rods, ρ* = 0.6). The models are "
        "NO2 and three generator toys at the corners of the table: D = 4, B = 3 (the softest well that is "
        "produced), D = 10, B = 10 (the deepest) and D = 1, B = 10 (the stiffest angular well). Six steps run from "
        "8.56 fs (dt* = 0.005) down to 0.214 fs (dt* = 1.25·10⁻⁴).")]
    s += [p("Criteria", H2)]
    s += bullets([
        "Energy: rms e_E ≤ 10⁻³ and |drift of e_E| ≤ 10⁻³ per ns, with e_E(t) = (E(t) − E(0)) / (N ε), over the "
        "same physical time for every step.",
        "Momentum: |P_tot| / √(N m kT) ≤ 10⁻⁸. Constraints: rod-length and rod-velocity residuals ≤ 10⁻⁸.",
        "The justified step of a model is the largest step that passes every system and below which every step "
        "passes; the rms error must fall as dt² (the convergence order).",
    ])
    s += [figure(f7, 16.5, "Figure 1. rms energy error (top) and its drift per ns (bottom) against the time step "
                 "for the bound dimer, the head-on encounter and the dense fluid; dashed: the criteria. Runs that "
                 "blew up are left out. The NO2 encounter is the only system whose drift, not its rms error, "
                 "limits the step.")]
    t7 = rows(T7, "timesteps")
    s += [p("Justified time steps", H2)]
    s += [table(["model", "justified dt*", "dt (fs)", "convergence order of rms e_E", "steps passing every system"],
                [[NAMES[r["model"]], r["justified dt*"], r["dt (fs)"], r["convergence order of rms e_E"],
                  r["passing dt*"]] for r in t7], [3.3, 2.4, 2.0, 4.0, 5.3])]
    s += [Spacer(1, 6), p("Largest passing step per system (fs)", H2)]
    s += [table(["model"] + SYSTEMS,
                [[NAMES[m]] + [f"{v:g}" if (v := largest_passing(data, m, sy)) else "–" for sy in SYSTEMS]
                 for m in MODELS if any(r["model"] == m for r in data)], [3.3] + [2.28] * 6)]
    s += [p("Every system passes at the step shown and at every smaller step. Only the NO2 encounter and the "
            "bound dimer of the toy D = 1, B = 10 are below 0.856 fs.", CAPTION)]

    s += [p("Conclusions of task 7", H2)]
    s += bullets([
        "<b>The integrator is correct.</b> The rms energy error falls as dt² for every model (order 1.98–2.20; "
        "3.0 for the toy D = 1, B = 10). The total momentum stays at 10⁻¹⁴–10⁻¹⁰ of its thermal scale and the "
        "rod-length residual at 2·10⁻¹⁶ (round-off) at every step that completes. The only failures are "
        "blow-ups at the largest steps: nine runs at 8.6 fs and the dense fluid of the toy D = 1, B = 10 at "
        "4.3 fs.",
        "<b>NO2: 0.214 fs.</b> The free rotors, the pair, the dimer and both fluids pass at 0.856 fs; the head-on "
        "encounter passes only at 0.214 fs. At 0.428 fs its rms error is 2.4·10⁻⁴ (passes), but its drift is "
        "1.6·10⁻³ per ns. In a single 20 ps collision that drift is the energy jump of the one collision, "
        "extrapolated to a ns. The largest error during the collision is 10⁻² at 0.428 fs and 2.4·10⁻³ at "
        "0.214 fs. By the criterion as written, the justified step is 0.214 fs; config.sh uses it.",
        "<b>Toys: 0.85 fs for D ≥ 4.</b> D = 4, B = 3 and D = 10, B = 10 pass all six systems at 0.856 fs and "
        "fail at 1.71 fs on the bound dimer. The toy D = 1, B = 10 needs 0.428 fs for its bound dimer (rms "
        "1.9·10⁻³ at 0.856 fs). Stage 2 found D = 4 and 6 (B = 5, 7) to conserve energy at 1 fs (drift below "
        "7·10⁻⁵ k_B T per ns over 200 ps). The production toys of stages 2 and 3 (D = 4 and 6) therefore run "
        "at 0.85 fs (TOY_TIME_STEP_FS), toys with D &lt; 4 at 0.43 fs.",
        "<b>The pilot verdict changed.</b> The 2–10 ps pilot runs could not judge the drift. The full lengths "
        "can, and they move NO2 from the rms-based 0.43 fs to 0.214 fs.",
        "<b>Open, not blocking:</b> NO2 at 0.43 fs would halve the cost of a long NO2 campaign, but only if the "
        "encounter's collision jump is set aside. Decide (and record in the task 7 RESULTS.md) before such a "
        "campaign; the toy stages do not depend on it.",
    ])
    s += [PageBreak()]

    # ---------------------------------------------------------------- stage 1
    s += [p("2  Stage 1 – phase and equilibrium screening", H1)]
    s += [p(
        "NVT Monte Carlo with aggregation-volume-bias moves (AVBMC) and the chemical bond criterion (pair energy "
        "below −3 ε) screens where each toy is one homogeneous fluid with a useful dimer fraction, and whether "
        "the barriers B of one well depth D share one equilibrium there. The pair integrals give the same K for "
        "every B of one D, but the low barriers leave a shelf of non-bonded attraction (B2_nb from −3.75 σ³ at "
        "B = 3 to −3.12 σ³ at B = 10). The barrier series is therefore matched only where that extra attraction "
        "does not yet cause clustering.")]
    s += [p("Criteria", H2)]
    s += bullets([
        "<b>Homogeneous:</b> S(k_min) &lt; 4, cell dispersion index &lt; 4 and |drift of S(k_min)| &lt; 1.5 "
        "over the production.",
        "<b>Matched:</b> K within 10 % of the median over the barriers at the same D, density and N.",
        "<b>Useful:</b> 0.1 ≤ f_d ≤ 0.9 and aggregates (three or more molecules) x_agg ≤ 0.05.",
        "<b>Suitable</b> = all three. The recommended density of a D is the densest at which every barrier is "
        "suitable.",
    ])
    s += [figure(fs1, 16.5, "Figure 2. Dimer fraction (left) and structure factor at the smallest wave vector "
                 "(right) against density, N = 256. Barrier B is shown from light (B = 3) to dark (B = 10); a "
                 "hollow marker is a point that is not homogeneous. Dotted: the chosen density. Where the fluid is "
                 "homogeneous, f_d is the same for every barrier; B = 3 condenses first.")]
    s += [PageBreak()]

    s += [p("Screening maps", H2), p(
        "f_d and the verdict of every point. The boxed column is the chosen density. The grid series (N = 256) "
        "has 2 replicas, the size series (N = 1024) one.")]
    s += [legend_row(), Spacer(1, 6)]
    for d in [4.0, 6.0]:
        for series, n in [("grid", 256), ("size", 1024)]:
            s += [KeepTogether([p(f"D = {d:g}, N = {n}", SMALL), Spacer(1, 2), status_map(db, series, d)]),
                  Spacer(1, 7)]

    s += [p("The selected state points", H2)]
    s += [selection_table(db)]
    s += [p("f_d and K: mean ± standard error over the 2 replicas of N = 256; N = 1024 is a single replica. "
            "K / K_pair compares with the pair-integral K of the same (shifted-force) tail. S(k_min) and the "
            "dispersion index are 1 for an ideal gas; the limit is 4.", CAPTION)]
    s += [figure(fk, 16, "Figure 3. Equilibrium constant of every barrier relative to the median over the "
                 "barriers, at the chosen density, with standard errors (N = 256) and the single N = 1024 "
                 "replica. Shaded: the ±10 % matching criterion. The spread is 2.4 % (D = 4) and 1.4 % (D = 6) "
                 "at N = 256.")]

    s += [p("Conclusions of stage 1", H2)]
    s += bullets([
        "<b>D = 4 at ρ* = 0.015.</b> All six barriers are homogeneous (S(k_min) 1.2–1.4), matched and useful "
        "(f_d = 0.127–0.130) at N = 256 and at N = 1024. At ρ* = 0.02 the B = 3 fluid condenses at both sizes "
        "(S = 15 at N = 256, 410 at N = 1024) and B = 4 drifts at N = 1024; ρ* = 0.0125 also passes but has "
        "f_d = 0.11, just above the useful limit. 0.015 is the densest suitable density with the 0.02 boundary "
        "a factor 1.33 away.",
        "<b>D = 6 at ρ* = 0.0075.</b> All six barriers are homogeneous (S(k_min) 1.3–1.5), matched and useful "
        "(f_d = 0.261–0.263) at both sizes. ρ* = 0.01 passes at N = 1024 but its B = 3 fluid condensed at "
        "N = 256 (S = 30); the size series alone would recommend 0.01. Condensation near the boundary is a "
        "nucleation event that one replica may or may not see, so 0.0075, which passes in every replica and at "
        "both sizes, is the safe choice. At ρ* = 0.0125 B = 3 condenses at both sizes; at 0.015 B = 3–5 "
        "condense at N = 256 and B = 3–7 at N = 1024.",
        "<b>The barrier series is matched where the fluid is homogeneous.</b> K agrees between the barriers "
        "within 1.4–2.4 %, far inside the 10 % criterion, and f_d within 0.003. K rises slowly with density "
        "(K / K_pair 0.99–1.02 at ρ* = 0.005, 1.05–1.08 at the chosen D = 4 point): a small non-ideality. At "
        "D = 4 it grows weakly with B (K / K_pair 1.05 at B = 3 to 1.08 at B = 10), well inside the criterion.",
        "<b>B = 3 limits the density.</b> The low barrier, with the most non-bonded attraction, condenses first "
        "at every D and N, as the pair integrals predict; B ≥ 5 stays homogeneous up to ρ* = 0.02 (D = 4) and "
        "B ≥ 4 up to 0.0125 (D = 6), at both sizes. Dropping B = 3 would allow these higher densities; the "
        "selection keeps it, so the whole barrier range 3–10 is studied at one state point per D.",
        "<b>At the boundary, condensation depends on size and chance.</b> At D = 4, ρ* = 0.02 the B = 3 fluid "
        "condenses at both sizes but far more at N = 1024 (S = 410 against 15), and B = 4 starts to drift only "
        "at N = 1024: a small box suppresses the long-wavelength fluctuations that start the condensation. At "
        "D = 6, ρ* = 0.01 it is the other way round (B = 3 condensed at N = 256, not in the single N = 1024 "
        "replica): near coexistence, nucleation within a finite run is a rare, random event. Hence the margin "
        "below the boundary. The chosen densities are homogeneous at both sizes and in every replica, so stages "
        "2 and 3 can use N up to 1024 there.",
        "<b>The useful window is narrow for D = 4.</b> Its f_d stays below 0.17 wherever it is homogeneous at "
        "T* = 1; for larger dimer fractions a higher temperature with refitted parameters (the hot series of "
        "the README) would be needed. For the barrier study f_d = 0.13 is enough.",
    ])

    s += [p("3  Consequences for stage 2", H1)]
    s += bullets([
        "<b>State points.</b> The stage 2 and 3 generators read the grid recommendation of "
        "screening_database.json when no --points are given: D = 4 at ρ* = 0.015 and D = 6 at ρ* = 0.0075, "
        "T* = 1, at the barriers asked for (--barriers).",
        "<b>The stage 2 run of December 2026 used the pilot points</b> (D = 4 at ρ* = 0.02, D = 6 at ρ* = 0.01, "
        "B = 5 and 7). Those barriers are homogeneous there, and its main finding stands: MC, long MC and MD "
        "give the same composition. Its check 8 failed on a condensed N = 4096 start, and both points lie at the "
        "condensation boundary of B = 3. The new stage 2 runs at the final densities.",
        "<b>Time step:</b> 0.85 fs for D = 4 and 6 (config.sh, TOY_TIME_STEP_FS).",
        "<b>Start states:</b> check the homogeneity of every AVBMC start state before an MD production. A "
        "condensed start persists for tens of ns in MD.",
        "<b>Composition relaxation</b> from a monomer gas takes tens of ns (τ_r 4.6–8 ns at the pilot points); "
        "productions need about 150 ns per replica (stage 2, check 7).",
    ])
    s += [p("Reproducing this report", H2), p(
        "Regenerate with <font name='Sans-Bold'>python3 runs/kickanchored/report/task7_stage1_report.py</font>. It reads the "
        "<i>sweep</i> and <i>timesteps</i> blocks of runs/kickanchored/task07-nve-validation/RESULTS.md and "
        "runs/kickanchored/stage1-screening/screening_database.json, both written on DelftBlue by <font name='Sans-Bold'>"
        "./full.sh collect-b</font> and <font name='Sans-Bold'>./full.sh collect-stage1</font>.")]

    doc = SimpleDocTemplate(str(OUT), pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm, topMargin=1.8 * cm,
                            bottomMargin=2 * cm, title="Task 7 and stage 1: results and conclusions",
                            author="KickAnchored campaign", subject="Time step and toy-model screening")
    doc.build(s, onFirstPage=footer, onLaterPages=footer)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    build()
