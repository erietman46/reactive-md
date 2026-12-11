#!/usr/bin/env python3
"""The pilot report: reads the *-pilot blocks of the RESULTS.md files of
runs/ (written by `./pilots.sh collect` on DelftBlue) and writes
runs/kickanchored/report/pilot_report.pdf with its figures.

    python3 runs/kickanchored/report/pilot_report.py

Needs reportlab and matplotlib. The findings text is the reading of the
DelftBlue pilot job 1663368 (9 December 2026); the tables and figures are
read from the RESULTS.md files each time.
"""

import math
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from reportlab.lib import colors  # noqa: E402
from reportlab.lib.enums import TA_LEFT  # noqa: E402
from reportlab.lib.pagesizes import A4  # noqa: E402
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet  # noqa: E402
from reportlab.lib.units import cm  # noqa: E402
from reportlab.pdfbase import pdfmetrics  # noqa: E402
from reportlab.pdfbase.ttfonts import TTFont  # noqa: E402
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate,  # noqa: E402
                                Spacer, Table, TableStyle)

HERE = Path(__file__).resolve().parent
RUNS = HERE.parent
OUT = HERE / "pilot_report.pdf"
FIGS = HERE / "figures"

# --- fonts: Liberation Sans has the Greek letters the text needs ---
FONT_DIR = Path("/usr/share/fonts/truetype/liberation")
pdfmetrics.registerFont(TTFont("Sans", str(FONT_DIR / "LiberationSans-Regular.ttf")))
pdfmetrics.registerFont(TTFont("Sans-Bold", str(FONT_DIR / "LiberationSans-Bold.ttf")))
pdfmetrics.registerFont(TTFont("Sans-Italic", str(FONT_DIR / "LiberationSans-Italic.ttf")))
pdfmetrics.registerFont(TTFont("Sans-BoldItalic", str(FONT_DIR / "LiberationSans-BoldItalic.ttf")))
pdfmetrics.registerFontFamily("Sans", normal="Sans", bold="Sans-Bold", italic="Sans-Italic",
                              boldItalic="Sans-BoldItalic")

# --- chart style (reference palette, light mode; validated: first four slots,
# adjacent pairs; slots 2-4 are below 3:1 on white, so every series is also
# direct-labelled and carries its own marker shape) ---
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
MARKERS = ["o", "s", "^", "D"]
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2, "lines.markersize": 6,
    "legend.frameon": False, "figure.dpi": 200, "savefig.bbox": "tight",
})


# ---------------------------------------------------------------- data
def blocks(path, name):
    """The markdown tables of the auto block `name` of `path`: a list of
    (header, rows), rows as lists of strings."""
    text = (RUNS / path).read_text()
    m = re.search(rf"<!-- auto:{re.escape(name)}:begin -->(.*?)<!-- auto:{re.escape(name)}:end -->", text, re.S)
    if not m:
        raise SystemExit(f"{path}: no block {name}")
    tables, cur = [], None
    for line in m.group(1).splitlines():
        if line.startswith("|") and not line.startswith("|---"):
            # some headers hold an unescaped |z| or |z(a-d)|
            line = re.sub(r"\|(z(?:\([^)|]*\))?)\|", "\x00\\1\x00", line)
            cells = [c.strip().replace("\x00", "|") for c in line.strip().strip("|").split("|")]
            if cur is None:
                cur = (cells, [])
                tables.append(cur)
            else:
                cur[1].append(cells)
        elif not line.startswith("|"):
            cur = None
    return tables


def rows(path, name, index=0):
    head, body = blocks(path, name)[index]
    return [dict(zip(head, r)) for r in body]


def num(s):
    """A number out of a table cell ('1.2', '1.2 +- 0.1', 'nan', 'n/a')."""
    m = re.match(r"\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)", str(s))
    return float(m.group(1)) if m else float("nan")


# ---------------------------------------------------------------- figures
def save(fig, name):
    FIGS.mkdir(parents=True, exist_ok=True)
    path = FIGS / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def label_end(ax, x, y, text, color, dx=4, dy=0):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", va="center", fontsize=8, color=INK)


def fig_task07():
    data = rows("task07-nve-validation/RESULTS.md", "sweep-pilot")
    models = ["no2", "toy-D4-B3", "toy-D10-B10", "toy-D1-B10"]
    names = {"no2": "NO2", "toy-D4-B3": "toy D=4, B=3", "toy-D10-B10": "toy D=10, B=10",
             "toy-D1-B10": "toy D=1, B=10"}
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
    for ax, system, title in zip(axes, ["dense", "dimer"], ["dense fluid (256 rods, ρ* = 0.6)", "bound dimer"]):
        for k, m in enumerate(models):
            pts = sorted((num(r["dt_fs"]), num(r["rms_eE"])) for r in data
                         if r["model"] == m and r["system"] == system)
            pts = [(x, y) for x, y in pts if y == y and y > 0]
            if not pts:
                continue
            xs, ys = zip(*pts)
            ax.plot(xs, ys, color=SERIES[k], marker=MARKERS[k], markeredgecolor="white", markeredgewidth=1)
        ax.axhline(1e-3, color=INK2, linewidth=1, linestyle="--")
        ax.text(0.2, 1.3e-3, r"criterion $10^{-3}$", fontsize=7.5, color=INK2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([0.25, 0.5, 1, 2, 4, 8])
        ax.set_xticklabels(["0.25", "0.5", "1", "2", "4", "8"])
        ax.minorticks_off()
        ax.set_xlabel("time step (fs)")
        ax.set_title(title, fontsize=9, color=INK, loc="left")
    axes[0].set_ylabel("rms energy error e_E")
    handles = [plt.Line2D([], [], color=SERIES[k], marker=MARKERS[k], label=names[m]) for k, m in enumerate(models)]
    fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.16), fontsize=8)
    return save(fig, "task07_rms")


def fig_task08():
    data = [r for r in rows("task08-equilibrium/RESULTS.md", "dilute-pilot") if r["model"] == "no2"]
    t = [num(r["T (K)"]) for r in data]
    mc = [num(r["ln K_p"]) for r in data]
    ref = [num(r["ln K_p JANAF / toy ref"]) for r in data]
    x = [1000 / v for v in t]
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    ax.plot(x, ref, color=SERIES[0], marker=None, label="JANAF")
    ax.plot(x, mc, color=SERIES[1], linestyle="none", marker="s", markeredgecolor="white", label="MC pilot")
    label_end(ax, x[0], ref[0], "JANAF", SERIES[0], dx=-34, dy=8)
    label_end(ax, x[-1], mc[-1], "MC pilot", SERIES[1], dx=6, dy=-6)
    ax.set_xlabel("1000 / T (1/K)")
    ax.set_ylabel("ln K_p")
    ax.set_title("NO2 dimerisation, dilute gas", fontsize=9, loc="left")
    return save(fig, "task08_vant_hoff")


def fig_stage1():
    data = [r for r in rows("stage1-screening/RESULTS.md", "screening-pilot")
            if r["series"] == "grid" and num(r["B"]) == 5]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    for k, d in enumerate([2, 4, 6]):
        pts = sorted((num(r["rho"]), num(r["f_d"]), num(r["S_k1"]), r["homogeneous"] == "yes")
                     for r in data if num(r["D"]) == d)
        rho = [p[0] for p in pts]
        for ax, col in zip(axes, [1, 2]):
            ys = [p[col] for p in pts]
            ax.plot(rho, ys, color=SERIES[k], linewidth=1.5, zorder=1)
            for p, y in zip(pts, ys):
                ax.plot(p[0], y, marker=MARKERS[k], color=SERIES[k], markersize=7, zorder=2,
                        markerfacecolor=SERIES[k] if p[3] else "white", markeredgewidth=1.5,
                        markeredgecolor=SERIES[k] if not p[3] else "white")
            label_end(ax, rho[-1], ys[-1], f"D = {d}", SERIES[k], dx=6,
                      dy={2: 0, 4: -7, 6: 7}[d] if col == 2 else 0)
    ax0, ax1 = axes
    ax0.axhspan(0.1, 0.9, color="#eef4fc", zorder=0)
    ax0.text(0.0052, 0.62, "useful: 0.1 ≤ f_d ≤ 0.9", fontsize=7.5, color=INK2)
    ax0.set_ylabel("dimer fraction f_d")
    ax0.set_ylim(0, 1)
    ax1.axhline(4, color=INK2, linewidth=1, linestyle="--")
    ax1.text(0.0052, 5, "homogeneity limit S = 4", fontsize=7.5, color=INK2)
    ax1.set_yscale("log")
    ax1.set_ylabel("S(k_min)")
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlabel("density ρ*")
        ax.set_xlim(0.004, 0.09)
        ax.set_xticks([0.005, 0.01, 0.02, 0.05])
        ax.set_xticklabels(["0.005", "0.01", "0.02", "0.05"])
        ax.minorticks_off()
    ax0.set_title("B = 5, T* = 1, N = 128", fontsize=9, loc="left")
    ax1.set_title("hollow marker: not homogeneous", fontsize=9, loc="left", color=INK2)
    return save(fig, "stage1_phase")


def fig_kinetics():
    t12 = [r for r in rows("task12-kinetics/RESULTS.md", "kinetics-pilot")
           if r["series"] == "family" and num(r["rho*"]) == 0.1]
    t3 = rows("stage3-production/RESULTS.md", "production-pilot", 0)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
    ax = axes[0]
    for k, fam in enumerate(["D=2", "D=4"]):
        pts = []
        for r in t12:
            if r["family"] != fam:
                continue
            ev = num(r["assoc / dissoc"].split("/")[1])
            if num(r["k_d (1/ps)"]) > 0:
                pts.append((num(r["B"]), num(r["k_d (1/ps)"]), ev))
        pts.sort()
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=SERIES[k], linewidth=1.5)
        for b, kd, ev in pts:
            ax.plot(b, kd, marker=MARKERS[k], color=SERIES[k], markersize=7, markeredgewidth=1.5,
                    markerfacecolor=SERIES[k] if ev >= 10 else "white",
                    markeredgecolor="white" if ev >= 10 else SERIES[k])
        label_end(ax, pts[-1][0], pts[-1][1], fam.replace("=", " = "), SERIES[k], dx=6)
    ax.set_title("task 12: ρ* = 0.1, 0.5 ns", fontsize=9, loc="left")
    ax.set_ylabel("dissociation rate k_d (1/ps)")
    ax = axes[1]
    for k, d in enumerate([2, 4, 6]):
        pts = []
        for r in t3:
            m = re.match(r"D=(\d+) B=(\d+)", r["point"])
            if m and int(m.group(1)) == d and num(r["k_d (1/ps)"]) > 0:
                pts.append((int(m.group(2)), num(r["k_d (1/ps)"])))
        pts.sort()
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=SERIES[k], marker=MARKERS[k],
                markeredgecolor="white", linewidth=1.5)
        label_end(ax, pts[-1][0], pts[-1][1], f"D = {d}", SERIES[k], dx=6)
    ax.set_title("stage 3: ρ* = 0.01, 5 ns", fontsize=9, loc="left")
    for ax in axes:
        ax.set_yscale("log")
        ax.set_xlabel("barrier B (k_B T*)")
        b = [2.5, 7.5]
        ax.plot(b, [4e-3 * math.exp(-(x - 3)) for x in b], color=INK2, linewidth=1, linestyle=":")
    axes[0].text(5.6, 2.2e-4, r"slope $e^{-B}$", fontsize=7.5, color=INK2)
    axes[0].text(0.98, 0.97, "hollow: fewer than 10 events", fontsize=7.5, color=INK2, ha="right", va="top",
                 transform=axes[0].transAxes)
    return save(fig, "kinetics_kd")


# ---------------------------------------------------------------- document
styles = getSampleStyleSheet()
BODY = ParagraphStyle("body", parent=styles["BodyText"], fontName="Sans", fontSize=9.5, leading=13,
                      alignment=TA_LEFT, spaceAfter=5)
SMALL = ParagraphStyle("small", parent=BODY, fontSize=8, leading=10, spaceAfter=0)
CELL = ParagraphStyle("cell", parent=BODY, fontSize=7.8, leading=9.6, spaceAfter=0)
CELLB = ParagraphStyle("cellb", parent=CELL, fontName="Sans-Bold")
H1 = ParagraphStyle("h1", parent=styles["Heading1"], fontName="Sans-Bold", fontSize=15, leading=19,
                    spaceBefore=12, spaceAfter=8, textColor=colors.HexColor(INK), keepWithNext=1)
H2 = ParagraphStyle("h2", parent=styles["Heading2"], fontName="Sans-Bold", fontSize=11.5, leading=15,
                    spaceBefore=10, spaceAfter=4, textColor=colors.HexColor(INK), keepWithNext=1)
TITLE = ParagraphStyle("title", parent=H1, fontSize=22, leading=27, spaceAfter=4)
BULLET = ParagraphStyle("bullet", parent=BODY, leftIndent=12, bulletIndent=2, spaceAfter=3)
CAPTION = ParagraphStyle("caption", parent=SMALL, textColor=colors.HexColor(INK2), spaceAfter=8)


SUPER = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789−")


def sup(text):
    """Unicode superscripts -> <super> markup (the fonts lack most of those glyphs)."""
    return re.sub("[⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+", lambda m: f"<super>{m.group(0).translate(SUPER)}</super>", str(text))


def p(text, style=BODY):
    return Paragraph(sup(text), style)


def bullets(items):
    return [Paragraph(sup(t), BULLET, bulletText="•") for t in items]


def table(head, body, widths, bold_first=False):
    data = [[Paragraph(sup(h), CELLB) for h in head]]
    for r in body:
        data.append([Paragraph(sup(c), CELLB if (bold_first and i == 0) else CELL) for i, c in enumerate(r)])
    t = Table(data, colWidths=[w * cm for w in widths], repeatRows=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#eef0f3")),
        ("LINEBELOW", (0, 0), (-1, 0), 0.6, colors.HexColor("#999999")),
        ("LINEBELOW", (0, 1), (-1, -1), 0.3, colors.HexColor("#dddddd")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
        ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3),
    ]))
    return t


def figure(path, width_cm, caption):
    from PIL import Image as PILImage
    w, h = PILImage.open(path).size
    img = Image(str(path), width=width_cm * cm, height=width_cm * cm * h / w)
    return KeepTogether([img, Spacer(1, 3), p(caption, CAPTION)])


def g(x, d=3):
    return f"{x:.{d}g}" if x == x else "–"


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Sans", 7.5)
    canvas.setFillColor(colors.HexColor(INK2))
    canvas.drawString(2 * cm, 1.2 * cm, "KickAnchored pilot simulations on DelftBlue – job 1663368, 9 December 2026")
    canvas.drawRightString(A4[0] - 2 * cm, 1.2 * cm, f"page {doc.page}")
    canvas.restoreState()


def build():
    f7, f8, fs1, fk = fig_task07(), fig_task08(), fig_stage1(), fig_kinetics()
    s = []

    # ---------------------------------------------------------------- title + summary
    s += [p("Pilot simulations on DelftBlue", TITLE),
          p("KickAnchored campaign: tasks 7–14 and stages 1–3 · job 1663368 · 9 December 2026", SMALL),
          Spacer(1, 10)]
    s += [p("What ran", H2), p(
        "One Slurm job (<font name='Sans-Bold'>pilots.slurm</font>) on 24 cores of a DelftBlue "
        "<i>compute-p1</i> node (Intel Xeon Gold 6248R), education account, ran every pilot campaign in three "
        "rounds: 312 runs (round A, 3 min), 266 runs (round B, 18 min) and 55 runs (round C, 11 min), "
        "633 runs in 37 campaigns in 39 minutes of wall time, about 16 core-hours. Every run completed "
        "except four task 7 runs at the largest time step, dt* = 0.005 (8.6 fs), which are expected to blow up. "
        "The results were collected with <font name='Sans-Bold'>./pilots.sh collect</font> and pushed to "
        "<i>main</i> (commits 742b3f8 and 1a2f5f1). A pilot runs every production run small (N ≤ 128), with one "
        "replica and at most a tenth of the length: its numbers are rough and carry no error bars. This report "
        "reads them as a check of the setup, the analysis and the cost.")]

    s += [p("Verdict per task", H2)]
    summary = [
        ["7", "NVE integrator, time step", "Energy error scales as dt² (order 1.96–2.10); rod constraints to 2·10⁻¹⁶, "
         "momentum to 10⁻¹³. The per-ns drift test cannot be judged on 2–10 ps pilot runs.",
         "Full sweep decides dt; see section 2."],
        ["8", "Equilibrium K, ΔH, trimers", "NO2: ln K_p within 0.04–0.15 of JANAF, ΔH −58.5 vs −58.0 kJ/mol. "
         "Toy D=4, B=3: K 5.32 vs 5.84 σ³ (−9 %). Bond cut-off R_c 0.78–0.90 σ: f_d unchanged.", "Sound."],
        ["9", "MC against MD", "AVBMC and MD agree on f_d; AVBMC energy 2–5 % above MD. Local moves alone do "
         "not equilibrate the composition. MD gives 3–10× more ESS per CPU hour.", "Full run (3 seeds) for z-scores."],
        ["10", "Stress tensor", "Symmetric to 10⁻¹⁴, site and molecular pressure identical, ideal gas within "
         "0.35 %. Toy pressure is the small difference of ±10⁵–10⁶ bar terms.", "Sound; toy p is noisy."],
        ["11", "Viscosity", "<b>Bug found and fixed:</b> collect.py divided by the η* factor. Corrected LJ argon "
         "η* = 3.49 against 3.24 (+8 %). Green-Kubo unusable at pilot length (negative values).",
         "Fixed in collect.py and RESULTS.md."],
        ["12", "Reaction kinetics", "k_d falls about 5× per 2 k_BT of barrier; B ≥ 7 gives fewer than 15 events "
         "in 0.5 ns, B = 10 none. NO2: E_a = 54.7 kJ/mol ≈ |ΔH|; dimer lifetime 26 ns at 300 K.",
         "B = 10 needs far longer runs."],
        ["13", "Transport", "D Einstein ≈ D VACF. Toy dimers diffuse 2–13× slower than toy monomers (NO2: 2×); "
         "toy η 10–60× NO2 at ρ* ≥ 0.4: the toy fluid aggregates.", "Read toy transport at ρ* ≥ 0.2 with care."],
        ["S1", "Phase and equilibrium screening", "Toy fluids condense above ρ* ≈ 0.02 (D = 6) to 0.05 "
         "(D = 2, 4). D = 2 never reaches f_d ≥ 0.1 while homogeneous. Selection: D = 4 at ρ* = 0.02, "
         "D = 6 at 0.01.", "Decide D = 2 (section 9)."],
        ["S2", "MD validation (8 checks)", "PASS: homogeneity, Einstein/VACF, duration. FAIL: temperature (10 %), "
         "MC vs MD composition (D=6, B=5: 0.20 vs 0.31), λ slope, N = 128 vs 512.",
         "Resolve the composition mismatch first."],
        ["S3", "Production chain", "All 18 points run and stay homogeneous; D_E/D_VACF 0.96–1.01. With one replica "
         "the reactive/frozen ratios (0.46–2.2) are noise.", "Run with stage 2's settings."],
    ]
    s += [table(["task", "checks", "pilot result", "before production"], summary, [1.0, 2.9, 9.5, 3.6],
                bold_first=True)]

    s += [p("Most important before the production runs", H2)]
    s += bullets([
        "<b>MC and MD disagree on the composition</b> (stage 2 check 3): NVE and NVT MD give f_d 0.20 where "
        "AVBMC gives 0.31 (D = 6, B = 5). Every MD production starts from an MC state: run stage 2 in full first.",
        "<b>Time step.</b> The drift test cannot be judged at pilot length. On the rms error the fluids pass at "
        "0.86 fs, the stiff toy dimer and the NO2 encounter need 0.43 fs: use 0.5 fs for toys and NO2 "
        "(config.sh has 1.0 for NO2) until the full task 7 sweep is in.",
        "<b>D = 2</b> has f_d below 0.05 wherever its fluid is homogeneous at T* = 1, so stage 3 has no density "
        "for it (the pilot fell back to ρ* = 0.01 for every D): drop it or choose its state by hand.",
        "<b>Stage 2 recommends</b> N = 512, 5 replicas of 16.9 ns, dt = 1 fs (dilute points only), "
        "fit window 94–500 ps.",
    ])
    s += [PageBreak()]

    # ---------------------------------------------------------------- task 7
    s += [p("1  Task 7 – NVE validation and the time step", H1)]
    s += [p(
        "Four models (NO2 and three toys spanning the table) in six systems (free rotors, a pair, a bound "
        "dimer, a head-on encounter, a small and a dense fluid) at six time steps from 8.56 fs down to 0.21 fs. "
        "A step passes when rms e_E ≤ 10⁻³, |drift| ≤ 10⁻³ per ns, and momentum and rod constraints hold.")]
    s += [figure(f7, 16, "Figure 1. rms energy error against the time step for the dense fluid and the bound dimer. "
                 "The error falls as dt² in every case. The dimer of the toy D = 1, B = 10 (the stiffest angular "
                 "well) is the most demanding system.")]
    t7 = rows("task07-nve-validation/RESULTS.md", "timesteps-pilot")
    s += [table(["model", "justified dt (fs)", "convergence order", "steps passing everything (dt*)"],
                [[r["model"], r["dt (fs)"] if num(r["dt (fs)"]) == num(r["dt (fs)"]) else "none", r["convergence order of rms e_E"], r["passing dt*"] or "none"]
                 for r in t7], [3.2, 3.2, 3.2, 7.4])]
    s += [Spacer(1, 6)]
    s += bullets([
        "The integrator is correct: rms e_E converges with order 1.96–2.10, the rod-length and rod-velocity "
        "residuals stay at 2·10⁻¹⁶ and 10⁻¹⁷, the total momentum at 10⁻¹³–10⁻¹¹ of its thermal scale.",
        "The <b>drift</b> test is what fails at small steps (e.g. NO2 pair at 0.86 fs: rms 8·10⁻⁶ but drift "
        "2.5·10⁻³ per ns). A pilot pair runs 2 ps, so a drift per ns extrapolates its slope 500-fold, and the "
        "encounter systems contain a collision, not a drift. The full sweep (20 and 100 ps) is needed for this.",
        "On the <b>rms</b> criterion alone: NO2 fluids and dimer pass at 0.86 fs, the NO2 encounter needs "
        "0.43 fs; the toys D = 4, B = 3 and D = 10, B = 10 pass every system at 0.86 fs, the toy D = 1, B = 10 "
        "dimer needs 0.43 fs (rms 1.9·10⁻³ at 0.86 fs). Interpolating as dt², 0.5 fs keeps every system "
        "below 10⁻³ except the NO2 encounter (about 8·10⁻⁴ at 0.5 fs, a borderline pass).",
        "Failures at dt* = 0.005 (8.6 fs): NO2 dense fluid and encounter, the toy dimers D = 4, B = 3 and "
        "D = 1, B = 10, as the README predicts.",
    ])

    # ---------------------------------------------------------------- task 8
    s += [p("2  Task 8 – Equilibrium constant, ΔH and trimers", H1)]
    dil = rows("task08-equilibrium/RESULTS.md", "dilute-pilot")
    s += [table(["model", "T (K)", "f_d", "K_n (σ³)", "ln K_p MC", "reference", "ΔH (kJ/mol)", "ΔH model"],
                [[r["model"], r["T (K)"], r["f_d"], r["K_n (sigma^3)"], r["ln K_p"], r["ln K_p JANAF / toy ref"],
                  r["dH (kJ/mol)"], r["dH model (note)"]] for r in dil],
                [2.0, 1.4, 1.4, 1.6, 1.7, 3.0, 2.0, 2.0])]
    s += [Spacer(1, 6), figure(f8, 8, "Figure 2. van 't Hoff plot of NO2 in the dilute gas: the MC pilot against "
                               "JANAF. One seed per temperature.")]
    s += bullets([
        "NO2 reproduces the JANAF equilibrium constant within 0.04–0.15 in ln K_p over 298–500 K, and ΔH within "
        "1 kJ/mol of the model value. This is the strongest result of the pilots.",
        "The toy D = 4, B = 3 gives K_n = 5.32 σ³ at T* against the generator's 5.84 σ³ (−9 %), one seed, "
        "N = 128. Task 8's toy-table series checks this for every toy.",
        "The bond criterion is robust: f_d = 0.730–0.734 for R_c from 0.78 to 0.90 σ.",
        "Finite densities: MD started from the MC states keeps the MC composition (NO2 f_d 0.97–1.00; "
        "toy 0.60–0.74), while MD from a monomer start has not equilibrated in the pilot length "
        "(NO2 f_d 0.02–0.94). Use MC start states, as the protocol does.",
        "The toy D = 4, B = 3 forms many clusters of three or more at ρ* ≥ 0.05 (MC: 5–6 per frame, with "
        "two and three chemical bonds), NO2 essentially none: the toy fluid aggregates.",
    ])

    # ---------------------------------------------------------------- tasks 9 and 10
    s += [p("3  Task 9 – Monte Carlo against molecular dynamics", H1)]
    t9 = rows("task09-sampling/RESULTS.md", "sampling-pilot")
    s += [table(["model", "ρ*", "method", "U/N (K)", "P (bar)", "f_d", "AVBMC acc. %", "τ_int U", "ESS(U) / CPU h"],
                [[r["model"], r["rho*"], r["method"], r["U/N (K)"], r["P (bar)"], r["f_d"], r["AVBMC acc. %"],
                  r["tau_int U (samples)"], r["ESS(U) per CPU h"]] for r in t9],
                [2.0, 0.9, 1.4, 1.6, 1.5, 1.3, 2.0, 1.5, 2.4])]
    s += [Spacer(1, 6)]
    s += bullets([
        "AVBMC and both MD ensembles agree on the dimer fraction (NO2 0.969–0.970; toy 0.72–0.78).",
        "The AVBMC energy lies 2–5 % above the MD energies (NO2 ρ* = 0.2: −3515 against −3658 K). One seed "
        "each, so not yet significant, but it points the same way as the stage 2 composition mismatch.",
        "Local moves alone (no AVBMC) leave the composition far from equilibrium (NO2 f_d 0.79 against 0.97): "
        "AVBMC is required.",
        "AVBMC acceptance is very low for NO2 (0.003–0.02 %) against 0.16 % for the toy; the NO2 MC relies on "
        "few accepted bond moves.",
        "MD is the efficient sampler: NVE MD gives 3–10× more effective samples of U per CPU hour than AVBMC.",
    ])
    s += [p("4  Task 10 – The stress tensor", H1)]
    t10 = rows("task10-stress/RESULTS.md", "fluid-pilot")
    s += [table(["model", "ρ*", "trace deviation", "asymmetry", "max |z| off-diagonal", "P site (bar)",
                 "P molecular (bar)"],
                [[r["model"], r["rho*"], r["max trace deviation (rel)"], r["max asymmetry (rel)"],
                  r["max |z| off-diagonal mean"], r["P site (bar)"], r["P mol samples (bar)"]] for r in t10],
                [2.2, 1.0, 2.3, 2.0, 2.7, 2.4, 2.8])]
    ideal = rows("task10-stress/RESULTS.md", "ideal-pilot")[0]
    lj = rows("task10-stress/RESULTS.md", "lj-pilot")
    s += [Spacer(1, 6)]
    s += bullets([
        f"The tensor is symmetric to 10⁻¹⁴ and its trace matches the scalar pressure; the site and the molecular "
        f"pressure agree to 0.1 bar. The ideal gas gives P V/(k_B T) = {ideal['P_mol V / (k_B T_trans)']} "
        f"against N − 1 = 127 ({ideal['relative deviation']}).",
        f"Lennard-Jones argon: p* = {lj[0]['p* = p sigma^3 / epsilon']} (MD) and "
        f"{lj[1]['p* = p sigma^3 / epsilon']} (MC), one seed each.",
        "The off-diagonal means reach |z| = 4.4 (toy, ρ* = 0.6); with one seed the error estimate is too small to "
        "call this a bias.",
        "The toy pressure is the difference of a core and a patch term of ±10⁵ to ±3·10⁶ bar that cancel to "
        "a few hundred bar: toy pressures will be noisy and need long runs.",
    ])

    # ---------------------------------------------------------------- task 11
    s += [p("5  Task 11 – Viscosity", H1)]
    t11 = rows("task11-viscosity/RESULTS.md", "viscosity-pilot")
    s += [table(["series", "model", "ρ*", "dt (fs)", "p*", "η GK (mPa s)", "η* GK", "η Helfand (mPa s)",
                 "η* Helfand", "η* ref."],
                [[r["series"], r["model"], r["rho*"], r["dt (fs)"], r["p*"], r["eta GK (mPa s)"], r["eta* GK"],
                  r["eta Helfand (mPa s)"], r["eta* Helfand"], r["eta* reference"]] for r in t11],
                [1.2, 2.0, 1.2, 1.1, 1.5, 1.8, 1.4, 2.1, 1.7, 1.2])]
    s += [Spacer(1, 6)]
    s += bullets([
        "<b>A bug in task 11's collect.py, now fixed.</b> The function eta_star_per_mpa_s returns η* per mPa s, "
        "but the table divided by it. The pilot table printed η* = 0.028 for argon; the correct value is "
        "0.315 mPa s × 11.07 = 3.49, against the literature 3.24 (+8 % on a single 100 ps run). The η* columns "
        "above are corrected; task 13 was not affected.",
        "Green-Kubo is unusable at pilot length: the plateau over 2–6 ps is noise, with negative values for the "
        "toy. The Helfand slope is the usable estimate.",
        "NO2: η ≈ 0.015–0.02 mPa s (Helfand), gas-like and nearly independent of density between ρ* = 0.2 and 0.6.",
        "The toy D = 4, B = 3 becomes very viscous with density: 0.0017, 0.73 and 4.7 mPa s at ρ* = 0.2, 0.4 and "
        "0.6, up to 250× NO2. Together with the clusters of task 8 this is the toy fluid aggregating.",
    ])

    # ---------------------------------------------------------------- task 12
    s += [p("6  Task 12 – Reaction kinetics", H1)]
    s += [figure(fk, 16, "Figure 3. Dissociation rate against the barrier. Left: the task 12 families at ρ* = 0.1 "
                 "(hollow markers rest on fewer than 10 events; B = 10 gave none). Right: the stage 3 pilot at "
                 "ρ* = 0.01. The dotted line is the Arrhenius slope e^(−B).")]
    fam = rows("task12-kinetics/RESULTS.md", "families-pilot")
    s += [table(["family", "ρ*", "B", "f_d", "f_d spread", "τ_r (fs)", "τ_r max/min"],
                [[r["family"], r["rho*"], r["B"], r["f_d"], r["f_d spread"], r["tau_r (fs)"], r["tau_r max/min"]]
                 for r in fam], [1.4, 1.0, 2.8, 3.6, 1.6, 4.6, 1.8])]
    arr = rows("task12-kinetics/RESULTS.md", "arrhenius-pilot")[0]
    s += [Spacer(1, 6)]
    s += bullets([
        "The barrier controls the rate as designed: for D = 2, k_d falls from 0.022 to 0.0040 to 0.00078 ps⁻¹ "
        "from B = 3 to 5 to 7, a factor 5.5 per 2 k_BT (the bare Arrhenius factor would be 7.4).",
        "The families should share one f_d (matched K), but the spread is 0.16–0.19: B = 7 and 10 have so few "
        "events (0–15 in 0.5 ns) that their composition does not relax, and τ_r from C_f is then meaningless "
        "(τ_r = 0.65 ps for D = 2, B = 10, which had no event).",
        f"NO2: E_a = {arr['E_a of k_d (kJ/mol)']} kJ/mol for k_d over 350–500 K, close to |ΔH| (barrierless "
        f"association); the dimer lifetime at 300 K is {g(num(arr['dimer lifetime at 300 K (ns)']))} ns, so NO2 "
        "at 298 K showed no event in the pilot.",
        "Production (5 ns) gives about 10× the events: enough for B ≤ 5, marginal for B = 7, still nothing for "
        "B = 10 (k_d below 10⁻⁴ ps⁻¹ needs ≥ 100 ns).",
    ])

    # ---------------------------------------------------------------- task 13
    s += [p("7  Task 13 – Transport coefficients", H1)]
    t13 = rows("task13-transport/RESULTS.md", "transport-pilot")
    sp = {(r["series"], r["model"], r["rho*"], r["T set (K)"]): r for r in rows("task13-transport/RESULTS.md",
                                                                                 "species-pilot")}
    body = []
    for r in t13:
        if r["series"] == "family":
            continue
        q = sp.get((r["series"], r["model"], r["rho*"], r["T set (K)"]), {})
        ratio = num(q.get("D monomer (1e-9 m^2/s)", "nan")) / num(q.get("D dimer (1e-9 m^2/s)", "nan"))
        body.append([r["series"], r["model"], r["rho*"], r["T (K)"], r["f_d"], r["D Einstein (1e-9 m^2/s)"],
                     r["D VACF (1e-9 m^2/s)"], g(ratio, 2), r["eta (mPa s)"], r["lambda (mW/m/K)"]])
    s += [table(["series", "model", "ρ*", "T (K)", "f_d", "D Einstein", "D VACF", "D_M / D_D", "η (mPa s)",
                 "λ (mW/m/K)"], body, [1.8, 2.0, 0.9, 1.2, 1.1, 1.7, 1.5, 1.6, 1.6, 1.7])]
    s += [p("D in 10⁻⁹ m²/s; D_M / D_D is the ratio of the state-gated monomer and dimer diffusion.", CAPTION)]
    s += bullets([
        "Einstein and VACF diffusion agree within 5–20 % at ρ* ≥ 0.2; at ρ* = 0.1 the VACF window (5–20 ps) is "
        "too short for the gas-like toy (54 against 32).",
        "NO2 dimers diffuse about half as fast as monomers, as expected for twice the mass and size. Toy dimers "
        "diffuse 2–13× slower than toy monomers: the toy 'dimers' sit in larger aggregates (compare tasks 8 "
        "and 11).",
        "NVE temperatures settle up to 6 % away from the set temperature (association releases or absorbs energy "
        "after the thermostat is switched off).",
        "Yeh-Hummer correction at N = 128: +18 % for NO2 at ρ* = 0.4, +2 % for the viscous toy.",
        "The family series (D = 4, B = 3–10) cannot resolve the effect of B on transport with one replica: "
        "η* varies 4.6–15.8 at ρ* = 0.4 without order in B.",
    ])
    s += [p("8  Task 14 – Dilute reacting gas", H1), p(
        "All 15 task 14 pilot runs completed. Its collect.py writes no RESULTS.md block; its table and CSV "
        "(<i>collect-pilot/task14.log</i> and <i>task14.csv</i>) are on DelftBlue scratch only and are not "
        "part of this report. Copy them into the repository to include them.")]

    # ---------------------------------------------------------------- stage 1
    s += [PageBreak(), p("9  Stage 1 – Phase and equilibrium screening", H1)]
    s += [figure(fs1, 16, "Figure 4. The grid series at B = 5: dimer fraction and the structure factor at the "
                 "smallest wavevector against density. Hollow markers fail the homogeneity test; the shaded band "
                 "is the useful range of f_d.")]
    sel = [["D = 2", "none", "none", "none (B = 5, 7: 0.05 at T* = 1.25, 1.5; B = 3: none)"],
           ["D = 4", "0.02", "0.02", "0.02, 0.05"],
           ["D = 6", "0.005, 0.01", "0.01", "0.005–0.05"]]
    s += [table(["well", "suitable at T* = 1 (all B)", "recommended", "suitable at T* = 1.25 / 1.5"], sel,
                [1.6, 4.4, 2.6, 8.4])]
    s += [Spacer(1, 6)]
    s += bullets([
        "The toy fluids condense into a drop and vapour above a density that falls with the well depth: "
        "S(k_min) jumps from about 1 to 17–72 at ρ* = 0.05 for D = 2 and 4, and already at ρ* = 0.02 for D = 6 "
        "(B = 3). The higher temperatures (refitted toys at T* = 1.25 and 1.5) keep D = 4 and 6 homogeneous "
        "up to 0.05.",
        "D = 2 binds too weakly: f_d = 0.011–0.048 at ρ* ≤ 0.02, below the useful 0.1. It reaches 0.12–0.44 only "
        "at ρ* = 0.05, where B = 3 condenses and the equilibrium constants no longer match.",
        "Where the fluid is homogeneous, the MC equilibrium constant matches the two-body prediction "
        "(K/K_pair = 0.84–1.2) and is the same for every barrier of one well (spread < 0.17), as the model "
        "design requires.",
        "The distance-only bond criterion of the earlier campaigns counts shelf contacts as bonds: 10–25 % of "
        "its 'bonds' for D = 2, 1–4 % for D = 4, under 1 % for D = 6.",
        "Pilot artefact: the size series is identical to the grid series, because the pilot caps N at 128 "
        "(36 runs duplicated). In production it runs at N = 1024.",
    ])

    # ---------------------------------------------------------------- stage 2
    s += [p("10  Stage 2 – MD validation", H1)]
    s += [p("The four points of the stage 1 selection: D = 4 at ρ* = 0.02 and D = 6 at ρ* = 0.01, each with "
            "B = 5 and 7, N = 128, one replica, 5 ns NVE.")]
    checks = [["1 Phase homogeneity during MD", "PASS", "S(k_min) 1.3–1.5 on average, all runs homogeneous."],
              ["2 Energy conservation, temperature", "FAIL", "Energy conserved at 0.25, 0.5 and 1 fs (drift ≤ 5·10⁻⁴ "
               "k_BT/ns); fails on the temperature: up to 10 % off in the NVE runs."],
              ["3 MC and MD composition", "FAIL", "f_d NVE / MC / NVT: D=4,B=5 0.14/0.16/0.14; D=4,B=7 0.19/0.17/0.19; "
               "D=6,B=5 0.20/0.31/0.19; D=6,B=7 0.28/0.32/0.28. NVE and NVT agree with each other, not with MC."],
              ["4 Detailed balance, recrossing", "n/a", "2–52 events: too few."],
              ["5 Einstein and VACF diffusion", "PASS", "D_E/D_VACF = 0.99–1.01."],
              ["6 Viscosity and heat current", "FAIL", "η slopes consistent; λ Helfand slope changes by up to 44 % "
               "between the halves; λ_R/λ = 0.66–0.86."],
              ["7 Required duration", "PASS", "16.9 ns per replica (20 τ_r for D = 4) with 5 replicas."],
              ["8 Finite size", "FAIL", "N = 128 against 512 (D=4, B=5): f_d, k_d, D, η agree within 5 %; λ differs by 50 %."]]
    s += [table(["check", "verdict", "detail"], checks, [4.6, 1.4, 11.0])]
    s += [Spacer(1, 6)]
    s += bullets([
        "<b>Check 3 is the one to resolve.</b> MD from an MC start state moves to a different composition and "
        "stays there in both NVE and NVT (D = 6, B = 5: 0.20 against 0.31). Either the 5 ns pilot is still "
        "relaxing (31 events), or MC and MD sample different equilibria (AVBMC acceptance, the bond criterion "
        "on snapshots against trajectories). Task 9's 2–5 % energy offset points the same way. The full "
        "stage 2 (3 replicas, N = 256, 50 ns) separates the two.",
        "The temperature failure follows from check 3: when the composition relaxes in NVE, the bond energy "
        "goes into or out of the kinetic energy.",
        "Recommended for stage 3 (validation-pilot.json): dt = 1 fs, N = 512, 5 replicas, 16.9 ns, Einstein fit "
        "window 94–500 ps.",
    ])

    # ---------------------------------------------------------------- stage 3
    s += [p("11  Stage 3 – Reactive transport production (pilot)", H1)]
    s += [p("Toys D = 2, 4, 6 × B = 3–7 plus the frozen reference B = 10, all at ρ* = 0.01 (the fallback, because "
            "stage 1 recommends no density for D = 2), N = 128, one replica, 5 ns.")]
    t3 = rows("stage3-production/RESULTS.md", "production-pilot", 0)
    rf = {r["point"]: r for r in rows("stage3-production/RESULTS.md", "production-pilot", 2)}
    body = []
    for r in t3:
        q = rf.get(r["point"], {})
        name = re.sub(r" rho\*=.*", "", r["point"]).replace(" B=", ", B=")
        body.append([name, r["f_d"], r["K / K_pair"], r["k_d (1/ps)"], r["D_E (1e-9 m^2/s)"],
                     r["eta (uPa s)"], r["lambda (mW/m/K)"], q.get("D_E / frozen", "").split(" ")[0],
                     q.get("eta_mPa_s / frozen", "").split(" ")[0], q.get("lambda_W_m_K / frozen", "").split(" ")[0]])
    s += [table(["point", "f_d", "K/K_pair", "k_d (1/ps)", "D_E", "η (µPa s)", "λ (mW/m/K)", "D / frozen",
                 "η / frozen", "λ / frozen"], body, [2.0, 1.3, 1.5, 1.7, 1.5, 1.6, 1.8, 1.8, 1.8, 1.8])]
    s += [p("D_E in 10⁻⁹ m²/s. The last three columns divide by the frozen-reaction run of the same D.", CAPTION)]
    s += bullets([
        "The whole stage 3 chain works: every point stays homogeneous (S(k_min) 1.1–1.8), D_E/D_VACF = 0.96–1.01, "
        "and K_kin/K_committed = 0.75–1.22.",
        "The rates follow the barrier (Figure 3, right), but with one replica and 2–20 dimers in the box the "
        "composition at fixed D varies by ±25 % (D = 4: f_d 0.08–0.12; should be constant) and the "
        "reactive/frozen ratios scatter between 0.46 and 2.2 without order in B. The pilot cannot show a "
        "reactive contribution to transport; that needs the stage 2 settings.",
        "D = 2 at ρ* = 0.01 has f_d = 0.004–0.047: below the useful range, as stage 1 predicted.",
        "N = 128 against 512 changes f_d by factors 0.3–4 and λ_R by up to 23×: N = 128 is too small, "
        "consistent with stage 2's recommendation of 512.",
    ])
    s += [PageBreak()]

    # ---------------------------------------------------------------- actions
    s += [p("12  Before the production runs", H1)]
    acts = [
        ["1", "Settle the MC–MD composition mismatch.", "Run stage 2 in full (states, md, nvt; 3 replicas, N = 256). "
         "If MD and MC still differ, check AVBMC detailed balance and the bond criterion before any production.",
         "stage 2, task 9"],
        ["2", "Fix the time steps.", "Run the full task 7 sweep (20 / 100 ps) and write the justified steps into "
         "NO2_TIME_STEP_FS and TOY_TIME_STEP_FS of config.sh. Until then: 0.5 fs for toys and NO2.", "task 7"],
        ["3", "Decide D = 2.", "Drop it (stage 3 --depths 4 6), take the T* = 1.25/1.5 route at ρ* = 0.05 for "
         "B = 5 and 7, or set a density by hand (--densities 2=…).", "stage 1, 3"],
        ["4", "Collect task 11 again.", "git pull on DelftBlue, then python3 collect.py "
         "$RUNS_ROOT/task11-viscosity-pilot --update-results (already corrected in RESULTS.md).", "task 11"],
        ["5", "Plan for long barriers.", "B = 10 (and NO2 at 298 K) give no events in production lengths; leave "
         "them as the frozen reference or plan ≥ 100 ns.", "task 12, 13"],
        ["6", "Size the production.", "Stage 3 with N = 512, 5 replicas × 16.9 ns per point; the pilots took about "
         "16 core-hours in 39 minutes on 24 cores of compute-p1.", "stage 2, 3"],
        ["7", "Mind the toy aggregation.", "Above ρ* ≈ 0.2 the toy forms clusters of three or more and a viscous "
         "network (tasks 8, 11, 13); interpret dense toy transport accordingly.", "task 8, 11, 13"],
    ]
    s += [table(["#", "action", "how", "from"], acts, [0.6, 4.0, 10.0, 2.4], bold_first=False)]
    s += [p("Reproducing this report", H2), p(
        "The tables come from the <i>-pilot</i> blocks of the RESULTS.md files in <i>runs/</i>, written on "
        "DelftBlue by <font name='Sans-Bold'>./pilots.sh collect</font>; regenerate with "
        "<font name='Sans-Bold'>python3 runs/kickanchored/report/pilot_report.py</font>. The pilot job itself is "
        "<font name='Sans-Bold'>sbatch runs/kickanchored/pilots.slurm</font>; its output is <i>runs/kickanchored/pilots-1663368.out</i>.")]

    doc = SimpleDocTemplate(str(OUT), pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm, topMargin=1.8 * cm,
                            bottomMargin=2 * cm, title="Pilot simulations on DelftBlue",
                            author="KickAnchored campaign", subject="Pilot results, tasks 7-14 and stages 1-3")
    doc.build(s, onFirstPage=footer, onLaterPages=footer)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    build()
