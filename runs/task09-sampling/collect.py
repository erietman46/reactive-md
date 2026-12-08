#!/usr/bin/env python3
"""Task 9: the sampling methods: local MC, AVBMC MC, NVT MD and NVE MD.

    python3 collect.py $RUNS_ROOT/task09-sampling [--update-results]

Per model, density and method (mean +- standard error over the seeds):
the potential energy and pressure (the `averages` table), the dimer
fraction (`clusters`), the acceptance of the AVBMC moves (stdout), the
integrated autocorrelation time of U and f_d in samples (Sokal window)
and the effective sample size per CPU hour of the production (U). z is
the difference from the AVBMC Monte Carlo in units of the combined
error: every method must sample the same distribution (|z| <~ 2; NVE
at the energy of the NVT start, so within its own fluctuations).
"""

import argparse
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import analysis as a  # noqa: E402
import results  # noqa: E402

HERE = Path(__file__).resolve().parent
METHODS = ["local", "avbmc", "nvtmd", "nvemd"]
REFERENCE = "avbmc"


def wall_time(run_dir):
    p = run_dir / "stdout.txt"
    times = re.findall(r"wall_time_s\s*:\s*([0-9.eE+-]+)", p.read_text()) if p.exists() else []
    return float(times[-1]) if times else float("nan")


def one(run_dir, meta):
    out = {}
    av = a.text_table(run_dir / "averages.production.csv")
    mean = next((r for r in av if r.get("statistic") == "mean"), None)
    if mean is None:
        return None
    out["u"] = float(mean["potential_energy_per_particle_K"])
    out["p"] = float(mean["pressure_Pa"]) / 1e5
    cl = a.text_table(run_dir / "clusters.production.csv")
    cm = next((r for r in cl if r.get("statistic") == "mean"), None)
    out["fd"] = float(cm["dimer_fraction"]) if cm else float("nan")
    s = a.table(run_dir / "samples.production.csv")
    wall = wall_time(run_dir)
    if s is not None and len(s.get("cycle", [])) > 20:
        tau_u, ess_u = a.integrated_time(s["potential_energy_per_particle_box1_K"])
        out["tau_u"], out["ess_per_hour"] = tau_u, ess_u / (wall / 3600.0) if wall > 0 else float("nan")
        if "dimer_fraction_box1" in s:
            out["tau_fd"], _ = a.integrated_time(s["dimer_fraction_box1"])
    acc = []
    for move in ("avbmc_in", "avbmc_out"):
        rows = a.report_rows(run_dir, move)
        if rows:
            acc.append(float(rows[-1][3]))  # the production row: box attempted accepted acceptance%
    if acc:
        out["acc"] = sum(acc) / len(acc)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign")
    ap.add_argument("--update-results", action="store_true")
    args = ap.parse_args()
    camp = Path(args.campaign)
    groups = defaultdict(list)
    runs = dict(a.manifest(camp)["runs"])
    sibling_name = "task09-sampling-md" + ("-pilot" if camp.name.endswith("-pilot") else "")
    sibling = camp.parent / sibling_name
    if (sibling / "manifest.json").exists():
        runs.update({f"../{sibling_name}/{r}": m for r, m in a.manifest(sibling)["runs"].items()})
    for run, meta in runs.items():
        r = one(camp / run, meta)
        if r is not None:
            groups[(meta["model"], meta["rho"], meta["method"])].append(r)
    rows = []
    for (model, rho) in sorted({(k[0], k[1]) for k in groups}):
        ref = groups.get((model, rho, REFERENCE), [])
        ref_u = a.mean_sem([r["u"] for r in ref])
        ref_fd = a.mean_sem([r["fd"] for r in ref])
        for method in METHODS:
            items = groups.get((model, rho, method))
            if not items:
                continue
            u = a.mean_sem([r["u"] for r in items])
            p = a.mean_sem([r["p"] for r in items])
            fd = a.mean_sem([r["fd"] for r in items])

            def z(x, y):
                e = math.hypot(x[1], y[1])
                return (x[0] - y[0]) / e if e > 0 and math.isfinite(e) else float("nan")

            rows.append([model, rho, method, len(items), a.pm(*u, 5), a.pm(*p, 4), a.pm(*fd, 4),
                         f"{z(u, ref_u):.2f}", f"{z(fd, ref_fd):.2f}",
                         a.fmt(a.mean_sem([r.get("acc", float("nan")) for r in items])[0], 3),
                         a.fmt(a.mean_sem([r.get("tau_u", float("nan")) for r in items])[0], 3),
                         a.fmt(a.mean_sem([r.get("tau_fd", float("nan")) for r in items])[0], 3),
                         a.fmt(a.mean_sem([r.get("ess_per_hour", float("nan")) for r in items])[0], 3)])
    header = ["model", "rho*", "method", "seeds", "U/N (K)", "P (bar)", "f_d", "z_U", "z_fd",
              "AVBMC acc. %", "tau_int U (samples)", "tau_int f_d (samples)", "ESS(U) per CPU h"]
    a.write_csv(camp / "task09_sampling.csv", header, rows)
    print(results.md_table(header, rows))
    if args.update_results:
        results.update(HERE / "RESULTS.md", "sampling", results.md_table(header, rows), camp)


if __name__ == "__main__":
    main()
