#!/usr/bin/env python3
"""Task 8: chemical equilibrium and trimer formation.

One campaign, task08-equilibrium, with three series:

    dilute   NVT Monte Carlo (translations, rotations, reorientations, AVBMC)
             in the dilute limit: NO2 as Table 3 of the model description
             (N = 100, rho* = 0.001, T = 298.15 ... 500 K, 3 seeds, 1e8 moves
             after 1e7), with the Lennard-Jones truncated and shifted as there
             (Tail Shifted); a toy at rho* = 0.01 (N = 200) over T/T* = 0.8 ...
             1.25 for ln K_n(T) and the van 't Hoff enthalpy.
    density  the finite densities rho* = 0.05, 0.1, 0.2, 0.4, 0.6 at the
             temperature of the model, each by Monte Carlo (AVBMC) and by
             molecular dynamics (SVR then NVE): the dimer fraction, the cluster
             populations, trimers (patch contacts and snapshots of clusters of
             3 or more), the bond-length distribution.
    rc       the sensitivity to the bond criterion: the dilute NO2 point at
             298.15 K with R_c = 0.78, 0.82, 0.86, 0.90 sigma (bonded region of
             the AVBMC moves and of the clusters sampler alike; the model's
             R_c is 0.86 sigma, the top of the barrier in F(R)).
    toy-table (not by default) the equilibrium constant of every toy of
             --toys (default all 171 with B >= 2) at its design temperature T* = 1 by
             Monte Carlo at rho* = 0.01 (N = 200), against the K of the
             generator (toy_observables.json; K_n at R_c = 0.78 sigma).

    python3 make_inputs.py [--models no2 toy:D=4,B=3] [--pilot | --test]
    python3 make_inputs.py --series toy-table [--toys all | D=4 | B=3 | D=4,B=3 ...]
    ../../submit.sh $RUNS_ROOT/task08-equilibrium

--pilot writes task08-equilibrium-pilot: the same points with N <= 128
and runs a tenth as long (at most 20000 cycles): the dimer fractions to
about 10%, the acceptance of the AVBMC moves and the costs.

and, when it has finished, molecular dynamics from the Monte Carlo states
(the fast way to an equilibrated composition; campaign task08-md-from-mc):

    python3 make_inputs.py --series md-from-mc
    ../../submit.sh $RUNS_ROOT/task08-md-from-mc
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import common as c  # noqa: E402

MODELS = ["no2", "toy:D=4,B=3"]
NO2_TEMPERATURES = [298.15, 350.0, 400.0, 450.0, 500.0]
TOY_FACTORS = [0.8, 0.9, 1.0, 1.1, 1.25]
DENSITIES = [0.05, 0.1, 0.2, 0.4, 0.6]
RC_SIGMA = [0.78, 0.82, 0.86, 0.90]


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
    ap.add_argument("--series", nargs="+", default=["dilute", "density", "rc"],
                    choices=["dilute", "density", "rc", "toy-table", "md-from-mc"])
    ap.add_argument("--toys", nargs="+", default=["all"], help="the toys of the toy-table series")
    args = ap.parse_args()
    t, pilot = args.test, args.pilot

    def shrink(steps, minimum=300):
        return c.shrink(steps, t, minimum, pilot)

    def size(n):
        return c.pilot_n(n, pilot)

    seeds = range(1, (args.replicas or (1 if pilot else 3)) + 1)
    if args.series == ["md-from-mc"]:
        md_from_mc(args)
        return
    camp = c.Campaign(c.campaign_name("task08-equilibrium", args), args.root, t)
    if "toy-table" in args.series:
        for spec in c.toy_specs(args.toys):
            model = c.load_model(spec)
            for seed in seeds:
                mc_run(camp, model, f"toy-table/{model['name']}/s{seed}", size(200), 0.01,
                       c.temperature_k(model), shrink(1_000_000), shrink(100_000, 100), seed,
                       {"series": "toy-table"})
    for spec in args.models if set(args.series) & {"dilute", "density", "rc"} else []:
        model = c.load_model(spec)
        name = model["name"]
        t_model = c.temperature_k(model)
        if "dilute" in args.series:
            if c.is_no2(model):
                n, rho, temps = size(100), 0.001, NO2_TEMPERATURES
            else:
                n, rho, temps = size(200), 0.01, [round(f * t_model, 4) for f in TOY_FACTORS]
            for temperature in temps:
                for seed in seeds:
                    mc_run(camp, model, f"dilute/{name}/T{temperature:g}/s{seed}", n, rho, temperature,
                           shrink(1_000_000), shrink(100_000, 100), seed,
                           {"series": "dilute"}, tail="Shifted" if c.is_no2(model) else "ShiftedForce")
        if "density" in args.series:
            dt = c.production_dt(model)
            for rho in DENSITIES:
                n = size(256)
                for seed in seeds:
                    mc_run(camp, model, f"density/{name}/rho{rho:g}/mc/s{seed}", n, rho, t_model,
                           shrink(200_000), shrink(50_000, 100), seed, {"series": "density"})
                    nvt = shrink(c.steps_for(500.0, dt), 200)
                    nve = shrink(c.steps_for(2000.0, dt), 200)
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
                    mc_run(camp, model, f"rc/{name}/rc{rc:g}/s{seed}", size(100), 0.001, 298.15,
                           shrink(1_000_000), shrink(100_000, 100), seed,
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
    t, pilot = args.test, args.pilot
    source = Path(args.root or c.runs_root()) / c.campaign_name("task08-equilibrium", args)
    camp = c.Campaign(c.campaign_name("task08-md-from-mc", args), args.root, t)
    n = c.pilot_n(256, pilot)
    for spec in args.models:
        model = c.load_model(spec)
        name = model["name"]
        dt = c.production_dt(model)
        for rho in DENSITIES:
            for seed in range(1, (args.replicas or (1 if pilot else 3)) + 1):
                start = source / "density" / name / f"rho{rho:g}" / "mc" / f"s{seed}" / "output.h5"
                if not t and not start.exists():
                    sys.exit(f"{start} is missing: run the density series of task08-equilibrium first")
                nvt = c.shrink(c.steps_for(50.0, dt), t, 200, pilot)
                nve = c.shrink(c.steps_for(2000.0, dt), t, 200, pilot)
                every = max(1, round(20.0 / dt))
                inp = c.md_input(model, n, rho, dt, nvt, nve, seed=100 + seed, sample_every=every)
                inp["RestartFile"] = str(start)
                c.add_clusters(inp, model, every, contacts=True, snapshots=20)
                inp["Description"] += " (task 8: MD from the Monte Carlo state)"
                camp.add(f"density/{name}/rho{rho:g}/md-from-mc/s{seed}", inp,
                         {**c.model_meta(model), "series": "density", "method": "md-from-mc", "n": n,
                          "rho": rho, "temperature_K": c.temperature_k(model), "seed": seed, "dt_fs": dt},
                         c.md_hours(n, nvt + nve, rho))
    camp.write()


if __name__ == "__main__":
    main()
