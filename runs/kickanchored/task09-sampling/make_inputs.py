#!/usr/bin/env python3
"""Task 9: the sampling methods of the rods against each other.

Every method must sample the same canonical distribution; they differ in
how fast. Per model and density (N = 256, 3 seeds):

    local      NVT Monte Carlo: translations, axis rotations, reorientations
               (no AVBMC: bonds made and broken by the local moves alone)
    avbmc      local + the AVBMC in/out moves (bonded region R < R_c)
    nvtmd      NVT molecular dynamics (SVR, 100 fs) from the final state of
               avbmc (stage md, campaign task09-sampling-md)
    nvemd      the same start, a short SVR equilibration (50 ps), then NVE:
               the microcanonical production of the transport runs

collect.py compares the means (U, P, f_d; z against avbmc) and the
efficiency: the integrated autocorrelation times of U and f_d and the
effective sample size per CPU hour.

    python3 make_inputs.py [--models ...] [--pilot | --test]
    ../../submit.sh $RUNS_ROOT/task09-sampling
    # when it has finished:
    python3 make_inputs.py md [--pilot]
    ../../submit.sh $RUNS_ROOT/task09-sampling-md

--pilot: N = 128, one seed, a tenth of the cycles and steps.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import common as c  # noqa: E402

MODELS = ["no2", "toy:D=4,B=3"]
DENSITIES = [0.2, 0.4]
N = 256


def md(args):
    t, pilot = args.test, args.pilot
    n = c.pilot_n(N, pilot)
    source = Path(args.root or c.runs_root()) / c.campaign_name("task09-sampling", args)
    camp = c.Campaign(c.campaign_name("task09-sampling-md", args), args.root, t)
    for spec in args.models:
        model = c.load_model(spec)
        name = model["name"]
        dt = c.production_dt(model)
        for rho in args.densities:
            for seed in range(1, (args.replicas or (1 if pilot else 3)) + 1):
                start = source / name / f"rho{rho:g}" / "avbmc" / f"s{seed}" / "output.h5"
                if not t and not start.exists():
                    sys.exit(f"{start} is missing: run task09-sampling first")
                every = max(1, round(20.0 / dt))
                for method, ensemble, eq_ps in (("nvtmd", "NVT", 0.0), ("nvemd", "NVE", 50.0)):
                    eq = c.shrink(c.steps_for(eq_ps, dt), t, 200, pilot) if eq_ps else 0
                    prod = c.shrink(c.steps_for(1000.0, dt), t, 200, pilot)
                    inp = c.md_input(model, n, rho, dt, eq, prod, seed=100 + seed, sample_every=every,
                                     ensemble=ensemble)
                    inp["RestartFile"] = str(start)
                    c.add_clusters(inp, model, every)
                    inp["Description"] += f" (task 9: {method} from the AVBMC state)"
                    camp.add(f"{name}/rho{rho:g}/{method}/s{seed}", inp,
                             {**c.model_meta(model), "n": n, "rho": rho, "seed": seed, "method": method,
                              "temperature_K": c.temperature_k(model), "dt_fs": dt},
                             c.md_hours(n, eq + prod, rho))
    camp.write()


def main():
    ap = c.parser(__doc__, MODELS)
    ap.add_argument("stage", nargs="?", choices=["mc", "md"], default="mc")
    ap.add_argument("--densities", type=float, nargs="+", default=DENSITIES)
    args = ap.parse_args()
    if args.stage == "md":
        md(args)
        return
    t, pilot = args.test, args.pilot
    n = c.pilot_n(N, pilot)
    camp = c.Campaign(c.campaign_name("task09-sampling", args), args.root, t)
    for spec in args.models:
        model = c.load_model(spec)
        name = model["name"]
        for rho in args.densities:
            for seed in range(1, (args.replicas or (1 if pilot else 3)) + 1):
                cycles, eq = c.shrink(100_000, t, 200, pilot), c.shrink(20_000, t, 100, pilot)
                common = {**c.model_meta(model), "n": n, "rho": rho, "seed": seed,
                          "temperature_K": c.temperature_k(model)}
                for method, avbmc in (("local", 0), ("avbmc", 0.25)):
                    inp = c.mc_input(model, n, rho, cycles, eq, seed=seed, sample_every=10, avbmc=avbmc)
                    c.add_clusters(inp, model, 10)
                    inp["Description"] += f" (task 9: {method})"
                    camp.add(f"{name}/rho{rho:g}/{method}/s{seed}", inp, {**common, "method": method},
                             c.mc_hours(n, cycles + eq, rho))
    camp.write()


if __name__ == "__main__":
    main()
