#!/usr/bin/env python3
"""Task 8: chemical equilibrium and trimer formation.

One campaign, task08-equilibrium, with three series:

    dilute   NVT Monte Carlo (translations, rotations, reorientations, AVBMC)
             in the dilute limit: NO2 as Table 3 of the model note (N = 100,
             rho* = 0.001, T = 298.15 ... 500 K, 3 seeds, 1e8 moves after 1e7),
             with the Lennard-Jones truncated and shifted as there (Tail Shifted);
             a toy at rho* = 0.01 (N = 200) over T*/T*_fit = 0.8 ... 1.25 for
             ln K_n(T) and the van 't Hoff enthalpy.
    density  the finite densities rho* = 0.05, 0.1, 0.2, 0.4, 0.6 at the
             temperature of the model, each by Monte Carlo (AVBMC) and by
             molecular dynamics (SVR then NVE): the dimer fraction, the cluster
             populations, trimers (patch contacts and snapshots of clusters of
             3 or more), the bond-length distribution.
    rc       the sensitivity to the bond criterion: the dilute NO2 point at
             298.15 K with R_c = 0.65, 0.70, 0.73, 0.80 sigma (bonded region of
             the AVBMC moves and of the clusters sampler alike).

    python3 make_inputs.py [--models no2 seed:T=1,D=4,B=4] [--test]
    ../submit.sh $RUNS_ROOT/task08-equilibrium

and, when it has finished, molecular dynamics from the Monte Carlo states
(the fast way to an equilibrated composition; campaign task08-md-from-mc):

    python3 make_inputs.py --series md-from-mc
    ../submit.sh $RUNS_ROOT/task08-md-from-mc
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import common as c  # noqa: E402

MODELS = ["no2", "seed:T=1,D=4,B=4"]
NO2_TEMPERATURES = [298.15, 350.0, 400.0, 450.0, 500.0]
TOY_FACTORS = [0.8, 0.9, 1.0, 1.1, 1.25]
DENSITIES = [0.05, 0.1, 0.2, 0.4, 0.6]
RC_SIGMA = [0.65, 0.70, 0.73, 0.80]


def mc_run(camp, model, name, n, rho, temperature, cycles, eq, seed, meta, bonded_radius=None,
           tail="ShiftedForce"):
    inp = c.mc_input(model, n, rho, cycles, eq, temperature=temperature, seed=seed, sample_every=10,
                     bonded_radius=bonded_radius, tail=tail)
    c.add_clusters(inp, model, 10, contacts=True, snapshots=20, bond_cutoff=bonded_radius)
    inp["Description"] += f" (task 8 {meta['series']})"
    camp.add(name, inp, {**c.model_meta(model), **meta, "method": "mc", "n": n, "rho": rho,
                         "temperature_K": temperature, "seed": seed, "tail": tail,
                         "bond_cutoff_A": bonded_radius or c.bond_cutoff_a(model)},
             c.mc_hours(n, cycles + eq, rho))


def main():
    ap = c.parser(__doc__, MODELS)
    ap.add_argument("--series", nargs="+", default=["dilute", "density", "rc"])
    args = ap.parse_args()
    t = args.test
    seeds = range(1, (args.replicas or 3) + 1)
    if args.series == ["md-from-mc"]:
        md_from_mc(args)
        return
    camp = c.Campaign("task08-equilibrium", args.root, t)
    for spec in args.models:
        model = c.load_model(spec)
        name = model["name"]
        t_model = c.temperature_k(model)
        if "dilute" in args.series:
            if c.is_no2(model):
                n, rho, temps = 100, 0.001, NO2_TEMPERATURES
            else:
                n, rho, temps = 200, 0.01, [round(f * t_model, 4) for f in TOY_FACTORS]
            for temperature in temps:
                for seed in seeds:
                    mc_run(camp, model, f"dilute/{name}/T{temperature:g}/s{seed}", n, rho, temperature,
                           c.shrink(1_000_000, t, 300), c.shrink(100_000, t, 100), seed,
                           {"series": "dilute"}, tail="Shifted" if c.is_no2(model) else "ShiftedForce")
        if "density" in args.series:
            dt = c.production_dt(model)
            for rho in DENSITIES:
                n = 256
                for seed in seeds:
                    mc_run(camp, model, f"density/{name}/rho{rho:g}/mc/s{seed}", n, rho, t_model,
                           c.shrink(200_000, t, 300), c.shrink(50_000, t, 100), seed, {"series": "density"})
                    nvt = c.shrink(c.steps_for(500.0, dt), t)
                    nve = c.shrink(c.steps_for(2000.0, dt), t)
                    every = max(1, round(20.0 / dt))
                    inp = c.md_input(model, n, rho, dt, nvt, nve, seed=seed, sample_every=every)
                    c.add_clusters(inp, model, every, contacts=True, snapshots=20)
                    inp["Description"] += " (task 8 density: the dimer fraction by MD)"
                    camp.add(f"density/{name}/rho{rho:g}/md/s{seed}", inp,
                             {**c.model_meta(model), "series": "density", "method": "md", "n": n, "rho": rho,
                              "temperature_K": t_model, "seed": seed, "dt_fs": dt},
                             c.md_hours(n, nvt + nve, rho))
        if "rc" in args.series and c.is_no2(model):
            for rc in RC_SIGMA:
                for seed in seeds:
                    mc_run(camp, model, f"rc/{name}/rc{rc:g}/s{seed}", 100, 0.001, 298.15,
                           c.shrink(1_000_000, t, 300), c.shrink(100_000, t, 100), seed,
                           {"series": "rc", "rc_sigma": rc}, bonded_radius=round(rc * c.SIGMA_A, 6),
                           tail="Shifted")
    camp.write()
    if "md-from-mc" in args.series:
        md_from_mc(args)


def md_from_mc(args):
    """task08-md-from-mc: NVE molecular dynamics from the final states of
    the density Monte Carlo runs of task08-equilibrium (velocities drawn at
    the temperature, a short SVR equilibration): the dimer fraction of
    physical MD started from an equilibrated composition."""
    t = args.test
    source = Path(args.root or c.runs_root()) / "task08-equilibrium"
    camp = c.Campaign("task08-md-from-mc", args.root, t)
    for spec in args.models:
        model = c.load_model(spec)
        name = model["name"]
        dt = c.production_dt(model)
        for rho in DENSITIES:
            for seed in range(1, (args.replicas or 3) + 1):
                start = source / "density" / name / f"rho{rho:g}" / "mc" / f"s{seed}" / "output.h5"
                if not t and not start.exists():
                    sys.exit(f"{start} is missing: run the density series of task08-equilibrium first")
                nvt = c.shrink(c.steps_for(50.0, dt), t)
                nve = c.shrink(c.steps_for(2000.0, dt), t)
                every = max(1, round(20.0 / dt))
                inp = c.md_input(model, 256, rho, dt, nvt, nve, seed=100 + seed, sample_every=every)
                inp["RestartFile"] = str(start)
                c.add_clusters(inp, model, every, contacts=True, snapshots=20)
                inp["Description"] += " (task 8: MD from the Monte Carlo state)"
                camp.add(f"density/{name}/rho{rho:g}/md-from-mc/s{seed}", inp,
                         {**c.model_meta(model), "series": "density", "method": "md-from-mc", "n": 256,
                          "rho": rho, "temperature_K": c.temperature_k(model), "seed": seed, "dt_fs": dt},
                         c.md_hours(256, nvt + nve, rho))
    camp.write()


if __name__ == "__main__":
    main()
