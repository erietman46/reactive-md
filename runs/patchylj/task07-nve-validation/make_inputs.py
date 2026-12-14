#!/usr/bin/env python3
"""Task 7 for the PatchyLJ monomers: NVE simulations and conservation checks,
the time-step sweep.

Two stages, each a campaign under RUNS_ROOT/patchylj:

    make_inputs.py prepare   task07-prepare: per model the fluid start states,
                             SVR (NVT) at a small step (0.25 fs) for 100 ps
    make_inputs.py sweep     task07-sweep: per model, system and time step one
                             NVE run of the same physical duration, without
                             thermostat or momentum removal (the start states
                             of the fluids are the final coordinates of prepare)

The systems (Table 3 of the roadmap):

    free       two monomers beyond the cut-off that only rotate (20 ps)
    pair       an isolated interacting pair in a 12 sigma box (20 ps)
    dimer      a bound dimer, facing patches at the bond length r_b = 0.85 sigma
               (the minimum of the facing pair energy, -eps_b) (20 ps)
    encounter  two facing monomers approaching at 3 kT (20 ps)
    small      a small periodic box: 64 monomers at rho* = 0.4 (100 ps)
    dense      256 monomers at rho* = 0.6 (100 ps)

and the time steps dt* = dt / tau (tau = 1712.2 fs): 0.005, 0.0025,
0.001, 0.0005, 0.00025, 0.000125 (8.56 ... 0.214 fs). Every run writes
the samples (kinetic, potential, total energy per monomer) and the
conservation table (momentum, angular momentum, orientation residual) at a
common time grid of 1/2000 of its duration. collect.py then gives the
report and the time step per model.

The models: three PatchyLJ toys (models/patchy_lj; B = 1 is left out of
every campaign): D = 4, B = 3 (the reference toy), D = 10, B = 10 (the
narrowest bond switch, w_b = 0.048 sigma, and the highest barrier) and
D = 1, B = 10.

    python3 make_inputs.py prepare [--models ...] [--pilot | --test]
    python3 make_inputs.py sweep --durations dimer=200      # a system's duration in ps

--root puts the campaigns elsewhere (default RUNS_ROOT/patchylj; the
constant-K family: RUNS_ROOT/patchylj-k5, runs/patchylj-k5/full.sh).
    ../../submit.sh $RUNS_ROOT/patchylj/task07-prepare          # wait for it, then:
    python3 make_inputs.py sweep [--models ...] [--pilot | --test]
    ../../submit.sh $RUNS_ROOT/patchylj/task07-sweep

--pilot writes task07-prepare-pilot and task07-sweep-pilot: the fluids
with at most 128 monomers and every run a tenth as long (2 ps for the pairs,
10 ps for the fluids): enough to see the drift order with dt and to
check the costs.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import common as c  # noqa: E402
import states  # noqa: E402

MODELS = ["patchy:D=4,B=3", "patchy:D=10,B=10", "patchy:D=1,B=10"]
FAMILY = "patchylj"
DT_STAR = [0.005, 0.0025, 0.001, 0.0005, 0.00025, 0.000125]
PAIRS = {"free": 20.0, "pair": 20.0, "dimer": 20.0, "encounter": 20.0}
FLUIDS = {"small": (64, 0.4, 100.0), "dense": (256, 0.6, 100.0)}
PREPARE_DT = 0.25
PREPARE_PS = 100.0
SAMPLES_PER_RUN = 2000


def prepare(args):
    camp = c.Campaign(c.campaign_name("task07-prepare", args), args.root, args.test)
    check_models(args)
    for spec in args.models:
        model = c.load_model(spec)
        for system, (n, rho, _) in FLUIDS.items():
            n = c.pilot_n(n, args.pilot)
            steps = c.shrink(c.steps_for(PREPARE_PS, PREPARE_DT), args.test, 400, args.pilot)
            inp = c.md_input(model, n, rho, PREPARE_DT, steps, 0, seed=11)
            # Then 100 NVE steps (the shortest run) write the start state.
            inp["NumberOfCycles"] = 100
            inp["Description"] += " (PatchyLJ task 7: the start state of the NVE sweep)"
            run = f"{model['name']}/{system}"
            camp.add(run, inp, {**c.model_meta(model), "system": system, "n": n, "rho": rho},
                     c.md_hours(n, steps, rho))
    camp.write()


def sweep(args):
    camp = c.Campaign(c.campaign_name("task07-sweep", args), args.root, args.test)
    check_models(args)
    prepared = Path(args.root) / c.campaign_name("task07-prepare", args)
    for spec in args.models:
        model = c.load_model(spec)
        temperature = c.temperature_k(model)
        for dt_star in args.dt_star:
            dt = round(dt_star * c.tau_fs(), 6)
            runs = [(s, 2, None, args.durations.get(s, ps)) for s, ps in PAIRS.items()]
            runs += [(s, c.pilot_n(n, args.pilot), rho, args.durations.get(s, ps)) for s, (n, rho, ps) in FLUIDS.items()]
            for system, n, rho, ps in runs:
                if args.test:
                    ps = ps / 100
                elif args.pilot:
                    ps = ps / 10
                steps = max(100, c.steps_for(ps, dt))
                every = max(1, steps // SAMPLES_PER_RUN)
                files = {}
                if system in PAIRS:
                    pair = states.two_monomers(system, model, temperature, seed=7)
                    files["start.xyz"] = pair.xyz(f"task 7 {system} {model['name']}")
                    inp = c.md_input(model, 2, 0.01, dt, 0, steps, seed=7, sample_every=every)
                    inp["Systems"][0]["BoxLengths"] = [pair.box] * 3
                    inp["RestartFile"] = "start.xyz"
                else:
                    inp = c.md_input(model, n, rho, dt, 0, steps, seed=7, sample_every=every)
                    start = prepared / model["name"] / system / "coordnew.xyz"
                    if not args.test and not start.exists():
                        sys.exit(f"{start} is missing: run the prepare stage first")
                    inp["RestartFile"] = str(start)
                inp["Ensemble"] = "NVE"
                inp["Sampling"]["Conservation"] = {"Frequency": every}
                inp["Output"]["PrintFrequency"] = max(1, steps // 10)
                inp["Description"] = (
                    f"PatchyLJ task 7 NVE validation: {system}, model {model['name']}, dt* = {dt_star} ({dt} fs), "
                    f"{ps} ps without thermostat or momentum removal"
                )
                run = f"{model['name']}/{system}/dt{dt_star:g}"
                meta = {**c.model_meta(model), "system": system, "n": n, "rho": rho, "dt_star": dt_star,
                        "dt_fs": dt, "duration_ps": ps, "temperature_K": temperature}
                camp.add(run, inp, meta, c.md_hours(max(n, 2), steps, rho or 0.4), files)
    camp.write({"dt_star": args.dt_star})


def check_models(args):
    for spec in args.models:
        if not c.is_patchy(c.load_model(spec)):
            sys.exit(f"{spec}: not a PatchyLJ model (patchy:D=..,B=..)")


def main():
    ap = c.parser(__doc__, MODELS)
    ap.add_argument("stage", choices=["prepare", "sweep"])
    ap.add_argument("--dt-star", type=float, nargs="+", default=DT_STAR)
    ap.add_argument("--durations", nargs="+", default=[], metavar="SYSTEM=PS",
                    help="the duration of a system in ps (default: 20 for the pairs, 100 for the fluids)")
    args = ap.parse_args()
    try:
        args.durations = {k: float(v) for k, v in (item.split("=") for item in args.durations)}
    except ValueError:
        sys.exit("--durations: SYSTEM=PS, e.g. dimer=200")
    unknown = set(args.durations) - set(PAIRS) - set(FLUIDS)
    if unknown:
        sys.exit(f"--durations: unknown systems {sorted(unknown)}")
    args.root = args.root or str(c.family_root(FAMILY))
    prepare(args) if args.stage == "prepare" else sweep(args)


if __name__ == "__main__":
    main()
