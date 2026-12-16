#!/usr/bin/env python3
"""Stage 3 (Tasks 3.1-3.3): the production matrix of the reacting gas.

rho* = 0.005, 0.01, 0.02, 0.025 x the K5 family (dW = 6.5, 7, 8, 9, 10 kT,
K = 5 sigma^3 at T* = 1) x 5 replicas, on Snellius (runs/config.sh,
CLUSTER=snellius). Along the family T, rho, K, r_b, r_h, the patch
geometry, the core U0 and the moment of inertia I = m l^2 / 4 stay fixed;
only the barrier dW changes (and with it, slightly, the bonded basin:
collect.py quantifies it). Two series (campaigns under RUNS_ROOT/patchylj):

    states   NVT Monte Carlo with AVBMC of every point and replica (the
             Stage 1 protocol, its own seeds): the equilibrated start states
    md       from each state: SVR (translation and rotation apart) for
             --equil-ps, the kinetic energy rescaled to T, then NVE with the
             two-site (LINCS) integrator and every sampler: the committed
             events, lifetimes, the dimer-fraction relaxation, the
             recrossings, the self-diffusion (MSD and VACF), the shear and
             bulk viscosity and the thermal conductivity with the dimer
             current (its reactive part), 200 trajectory frames

The production length per density (`DURATION_NS`, ns per replica) and the
box (--n, 1024 monomers) come from the Stage 2 pilots
(runs/patchylj/stage2-md, the kinetics and transport-pilot tables): set
them from there before the submission (--ns overrides every density).

    python3 make_inputs.py states            # then submit.sh (or run_local.sh) the states
    python3 make_inputs.py md                # then submit.sh the MD
    python3 make_inputs.py states md --pilot # the pilot: a tenth as long, one replica
    python3 collect.py RUNS_ROOT/patchylj/stage3-md --update-results --plots
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
import common as c  # noqa: E402
import reactive_md as rmd  # noqa: E402

#: 0.025, not 0.05: the gas condenses at rho* = 0.05 and T* = 1 (Stage 1).
DENSITIES = [0.005, 0.01, 0.02, 0.025]
#: The NVE production per replica (ns) by density: the transport
#: correlations of the dilute gas last some mean free times (the mean free
#: path is 45 sigma at rho* = 0.005), so the dilute points run longest. To
#: be set from the Stage 2 pilots.
DURATION_NS = {0.005: 20.0, 0.01: 10.0, 0.02: 10.0, 0.025: 8.0}
#: The longest VACF lag (ps) by density: several velocity correlation times.
VACF_PS = {0.005: 4000.0, 0.01: 2000.0, 0.02: 1000.0, 0.025: 800.0}


def points(args):
    reps = 1 if args.pilot else args.replicas or 5
    for spec in c.model_specs(args.models):
        model = c.load_model(spec)
        for rho in args.densities:
            for s in range(reps):
                yield model, rho, s


def run_name(model, rho, s):
    return f"{model['name']}/rho{rho:g}/s{s}"


def states(args):
    camp = c.Campaign(c.campaign_name("stage3-states", args), args.root, args.test)
    for model, rho, s in points(args):
        inp, meta, h = rmd.state_input(model, rho, args.n, 1.0, 3000 + s, args.state_eq_cycles,
                                       args.state_cycles, args.test, what="Stage 3 start state", pilot=args.pilot)
        camp.add(run_name(model, rho, s), inp, {**meta, "series": "states", "replica": s}, h)
    camp.write({"stage": 3, "series": "states"})


def md(args):
    camp = c.Campaign(c.campaign_name("stage3-md", args), args.root, args.test)
    states_dir = Path(args.root) / c.campaign_name("stage3-states", args)
    for model, rho, s in points(args):
        ns = args.ns or DURATION_NS.get(rho, 10.0)
        if args.pilot:
            ns /= 10.0
        dc, mc_ = rmd.stable_cutoffs(model)
        start = states_dir / run_name(model, rho, s) / "output.h5"
        inp, meta, h = rmd.production_input(
            model, rho, args.n, 1.0, 4000 + s, ns, c.production_dt(model), start, args.test,
            equil_ps=args.equil_ps, dimer_cutoff=dc, monomer_cutoff=mc_, vacf_ps=VACF_PS.get(rho, 1000.0),
            label="Stage 3 production")
        camp.add(run_name(model, rho, s), inp, {**meta, "series": "md", "replica": s}, h)
    camp.write({"stage": 3, "series": "md"})


def main():
    ap = c.parser(__doc__, ["K5"])
    ap.add_argument("series", nargs="+", choices=["states", "md"])
    ap.add_argument("--densities", type=float, nargs="+", default=DENSITIES)
    ap.add_argument("--n", type=int, default=1024, help="monomers per box")
    ap.add_argument("--ns", type=float, help="NVE per replica, ns (default DURATION_NS by density)")
    ap.add_argument("--equil-ps", type=float, default=250.0, help="SVR before the NVE, ps")
    ap.add_argument("--state-cycles", type=int, default=200_000)
    ap.add_argument("--state-eq-cycles", type=int, default=100_000)
    args = ap.parse_args()
    args.root = args.root or c.family_root()
    for series in args.series:
        {"states": states, "md": md}[series](args)


if __name__ == "__main__":
    main()
