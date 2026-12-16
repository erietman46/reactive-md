#!/usr/bin/env python3
"""Stage 1 (Tasks 1.3 and 1.4): the equilibrium of the constant-K family.

NVT Monte Carlo with AVBMC of every member of a constant-K family (default
the K5 family of models/patchy_lj/K5: K = 5 sigma^3 at T* = 1, dW = 6.5,
7, 8, 9, 10 kT, ShiftedForce core) at the dilute densities rho* = 0.005,
0.01, 0.02 and 0.05 (default 4 replicas of 1024 monomers). Every run
samples

- the dimer fraction and the cluster sizes up to 5 (`Clusters`), with the
  patch contacts of every bond (`PatchContacts`: the trimer check);
- the bond-length distribution R < r_bar (the PMF of the bonded well);
- the energy and the pressure (`Averages`, the samples);
- trajectory frames for g(R) and the homogeneity test (S(k_min), the cell
  counts, the largest linked group).

collect.py turns them into K_n = f_d / (2 rho (1 - f_d)^2) against the
quadrature K of the model, its limit rho -> 0, the bonded-well PMF against
the quadrature PMF, Z against the ideal associating gas 1 - f_d / 2, the
clusters of three or more and the homogeneity of every state point.

    python3 make_inputs.py                       # RUNS_ROOT/patchylj/stage1-equilibrium
    python3 make_inputs.py --pilot               # a tenth of the cycles, one replica
    python3 make_inputs.py --models K5:Shifted   # the family of the Shifted core
    python3 make_inputs.py --models K=5,DW=10 --densities 0.05 --n 4096

--pilot keeps the box size (a dilute box of 128 monomers holds 3 dimers)
and cuts the cycles to at most 20000.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import common as c  # noqa: E402

NAME = "stage1-equilibrium"
DENSITIES = [0.005, 0.01, 0.02, 0.05]


def main():
    ap = c.parser(__doc__, ["K5"])
    ap.add_argument("--densities", type=float, nargs="+", default=DENSITIES, help="rho* = N sigma^3 / V")
    ap.add_argument("--n", type=int, default=1024, help="monomers per box")
    ap.add_argument("--cycles", type=int, default=500_000, help="production cycles")
    ap.add_argument("--eq-cycles", type=int, default=100_000, help="equilibration cycles")
    ap.add_argument("--sample", type=int, default=20, help="cycles between samples")
    ap.add_argument("--frames", type=int, default=100, help="trajectory frames of the production")
    args = ap.parse_args()
    replicas = 1 if args.pilot else (args.replicas or 4)
    camp = c.Campaign(c.campaign_name(NAME, args), args.root or c.family_root(), args.test)
    specs = c.model_specs(args.models)
    for im, spec in enumerate(specs):
        model = c.load_model(spec)
        for ir, rho in enumerate(args.densities):
            for s in range(replicas):
                cycles = c.shrink(args.cycles, args.test, 200, args.pilot)
                eq = c.shrink(args.eq_cycles, args.test, 100, args.pilot)
                n = min(args.n, 64) if args.test else args.n
                seed = 1 + s + 100 * ir + 10_000 * im
                inp = c.mc_input(model, n, rho, cycles, eq, seed=seed, sample_every=args.sample)
                c.add_clusters(inp, model, args.sample, contacts=True)
                inp["Output"]["Trajectory"] = {"Frequency": max(1, cycles // args.frames)}
                inp["Description"] += f" (Stage 1 equilibrium, replica {s})"
                meta = {**c.model_meta(model), "rho": rho, "n": n, "seed": seed, "replica": s, "method": "mc",
                        "temperature_K": c.temperature_k(model), "spec": spec}
                camp.add(f"{model['name']}/rho{rho:g}/s{s}", inp, meta,
                         c.mc_hours(n, cycles + eq, rho, extra=0.25))
    camp.write({"densities": args.densities, "models": specs})


if __name__ == "__main__":
    main()
