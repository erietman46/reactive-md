#!/usr/bin/env python3
"""Stage 2 (Tasks 2.3-2.5): molecular dynamics of the constant-K family
with the two-site (LINCS) monomers, validated against Stage 1.

Every MD run starts from a final state of the Stage 1 Monte Carlo
(runs/patchylj/stage1-equilibrium; `--states`, by default
RUNS_ROOT/patchylj/stage1-equilibrium): the composition is then at
equilibrium from the first step (an MD start from a random gas forms its
bonds over nanoseconds). The velocities and angular velocities are drawn
at T. Series (campaigns `stage2-<series>` under RUNS_ROOT/patchylj):

    nve       Task 2.3, the MD validation of production-size boxes: NVE
              (after 20 ps of SVR) at dt = 0.1, 0.2, 0.4, 0.8 fs, the
              rotor and LINCS, the ShiftedForce and the Shifted core
              (`--nve-models`, default dW = 7 and 10), at rho* = 0.025 (the
              most collisions of the gas; 0.05 condenses at T* = 1): the
              energy drift and noise against dt, the
              temperatures; and one long NVE run per model at rho* = 0.005
              (`--dilute-ns`), the stability of the periodic dilute gas.
              The unit checks (forces against finite differences, momenta,
              the constraint, the isolated dimer, the exact association
              probability of two monomers) are the Rust tests of
              src/md/integrator/two_site_tests.rs.
    compare   Task 2.4, MD against MC: NVT MD (SVR on the translation and
              the rotations apart) of every member at every density of
              Stage 1, with the patch contacts (trimers), the bond lengths,
              the energy samples and trajectory frames, against the Stage 1
              numbers of the same states.
    kinetics  Task 2.5, the kinetics pilots: NVE after SVR with every
              sampler (the committed events, lifetimes, waiting times, the
              dimer-fraction relaxation, recrossings; and the transport
              samplers, the Stage 3 pilot) at `--kinetics-densities`.

    python3 make_inputs.py nve compare kinetics            # after Stage 1
    python3 make_inputs.py kinetics --pilot                # a tenth as long, one replica
    python3 make_inputs.py nve --nve-models K=5,DW=7 --dts 0.2 0.4

collect.py reads every series.
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
import common as c  # noqa: E402
import reactive_md as rmd  # noqa: E402

plm = c.plm
STAGE1 = "stage1-equilibrium"


def state_of(args, model, rho, replica):
    """The output.h5 of the Stage 1 state of `model` at `rho`: a member of
    the other core tail uses the state of the family's own tail (its eps_b
    differs by 0.8 %; the SVR equilibration does the rest)."""
    name = model["name"]
    for t in plm.TAILS:
        name = name.removesuffix(f"-{t}")
    path = Path(args.states) / name / f"rho{rho:g}" / f"s{replica}" / "output.h5"
    if not args.test and not path.exists():
        sys.exit(f"{path} is missing: run Stage 1 first ({STAGE1}), or give --states")
    return path


def nve(args):
    camp = c.Campaign(c.campaign_name("stage2-nve", args), args.root, args.test)
    specs = c.model_specs(args.nve_models)
    specs += [s + ",TAIL=Shifted" for s in specs if "TAIL" not in s]
    for spec in specs:
        model = c.load_model(spec)
        start = state_of(args, model, args.nve_density, 0)
        for integrator in args.integrators:
            for dt in args.dts:
                inp, meta, h = rmd.production_input(
                    model, args.nve_density, args.n, 1.0, 7, args.nve_ps / 1000.0, dt, start, args.test,
                    equil_ps=20.0, sampling=False, integrator=integrator, label="stage 2 NVE validation")
                every = max(1, round(5.0 / dt))  # the samples every 5 fs
                inp["Output"]["ProductionSamples"]["Frequency"] = every
                inp["Sampling"]["Averages"]["Frequency"] = every
                camp.add(f"{model['name']}/{integrator}/dt{dt:g}", inp,
                         {**meta, "series": "nve", "check": "dt"}, h)
        if "Shifted" in model["name"]:
            continue
        start = state_of(args, model, min(args.densities), 0)
        ns = c.shrink(args.dilute_ns * 1000, args.test, 1, args.pilot) / 1000.0
        inp, meta, h = rmd.production_input(
            model, min(args.densities), args.n, 1.0, 8, ns, c.production_dt(model), start, args.test,
            equil_ps=20.0, transport=False, label="stage 2 dilute-gas stability")
        camp.add(f"{model['name']}/dilute", inp, {**meta, "series": "nve", "check": "dilute"}, h)
    camp.write({"stage": 2, "series": "nve"})


def compare(args):
    camp = c.Campaign(c.campaign_name("stage2-compare", args), args.root, args.test)
    reps = 1 if args.pilot else args.replicas or 2
    ns = c.shrink(args.compare_ns * 1000, args.test, 1, args.pilot) / 1000.0
    for spec in c.model_specs(args.models):
        model = c.load_model(spec)
        dc, mc_ = rmd.stable_cutoffs(model)
        for rho in args.densities:
            for s in range(reps):
                inp, meta, h = rmd.production_input(
                    model, rho, args.n, 1.0, 100 + s, ns, c.production_dt(model), state_of(args, model, rho, s),
                    args.test, ensemble="NVT", equil_ps=50.0, transport=False, dimer_cutoff=dc,
                    monomer_cutoff=mc_, frames=100, label="stage 2 MD against MC")
                cl = inp["Sampling"]["Clusters"]
                cl["PatchContacts"] = True
                for key in ("Lifetime", "FractionCorrelation", "Diffusion", "Correlator", "OrderNBlocks",
                            "OrderNBlockElements", "DimerCutoff", "MonomerCutoff"):
                    cl.pop(key, None)
                every = max(1, round(100.0 / c.production_dt(model)))  # the samples every 100 fs
                inp["Output"]["ProductionSamples"]["Frequency"] = every
                inp["Sampling"]["Averages"]["Frequency"] = every
                camp.add(f"{model['name']}/rho{rho:g}/s{s}", inp, {**meta, "series": "compare", "replica": s}, h)
    camp.write({"stage": 2, "series": "compare"})


def kinetics(args):
    camp = c.Campaign(c.campaign_name("stage2-kinetics", args), args.root, args.test)
    reps = 1 if args.pilot else args.replicas or 2
    ns = c.shrink(args.kinetics_ns * 1000, args.test, 1, args.pilot) / 1000.0
    for spec in c.model_specs(args.models):
        model = c.load_model(spec)
        dc, mc_ = rmd.stable_cutoffs(model)
        for rho in args.kinetics_densities:
            for s in range(reps):
                inp, meta, h = rmd.production_input(
                    model, rho, args.n, 1.0, 200 + s, ns, c.production_dt(model), state_of(args, model, rho, s),
                    args.test, equil_ps=100.0, dimer_cutoff=dc, monomer_cutoff=mc_, label="stage 2 kinetics pilot")
                camp.add(f"{model['name']}/rho{rho:g}/s{s}", inp, {**meta, "series": "kinetics", "replica": s}, h)
    camp.write({"stage": 2, "series": "kinetics"})


def main():
    ap = c.parser(__doc__, ["K5"])
    ap.add_argument("series", nargs="+", choices=["nve", "compare", "kinetics"])
    ap.add_argument("--states", help=f"the Stage 1 campaign (default RUNS_ROOT/patchylj/{STAGE1})")
    ap.add_argument("--densities", type=float, nargs="+", default=[0.005, 0.01, 0.02, 0.025])
    ap.add_argument("--n", type=int, default=1024, help="monomers (the Stage 1 states have 1024)")
    ap.add_argument("--nve-models", nargs="+", default=["K=5,DW=7", "K=5,DW=10"],
                    help="the members of the dt scan; each also with the Shifted core")
    ap.add_argument("--nve-density", type=float, default=0.025)
    ap.add_argument("--nve-ps", type=float, default=20.0, help="the NVE of each dt, ps")
    ap.add_argument("--dts", type=float, nargs="+", default=[0.1, 0.2, 0.4, 0.8])
    ap.add_argument("--integrators", nargs="+", default=["Rotor", "Lincs"], choices=["Rotor", "Lincs"])
    ap.add_argument("--dilute-ns", type=float, default=1.0, help="the dilute-gas stability run, ns")
    ap.add_argument("--compare-ns", type=float, default=2.0, help="the NVT MD against MC, ns per replica")
    ap.add_argument("--kinetics-ns", type=float, default=5.0, help="the NVE kinetics pilot, ns per replica")
    ap.add_argument("--kinetics-densities", type=float, nargs="+", default=[0.01, 0.025])
    args = ap.parse_args()
    args.root = args.root or c.family_root()
    args.states = args.states or str(Path(args.root) / STAGE1)
    for series in args.series:
        {"nve": nve, "compare": compare, "kinetics": kinetics}[series](args)


if __name__ == "__main__":
    main()
