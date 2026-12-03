#!/usr/bin/env python3
"""Write the inputs of roadmap task 7, the NVE validation (its Table 3 tests).

    python3 make_inputs.py prepare OUT_DIR        # 1. the start states of the two fluids
    python3 make_inputs.py sweep OUT_DIR          # 2. every test at every time step
    (add --test to either for runs of a few hundred steps)

`prepare` writes OUT_DIR/prepare/{small,dense}/input.json: NVT runs (SVR,
300 K) from a random start that equilibrate the fluids. `sweep` writes
OUT_DIR/<test>/dt<dt*>/ with input.json and start.xyz for every test and
time step; the fluids start from the final coordinates of `prepare`,
the two-molecule tests from states set here. Every time step of a test
starts from the same start.xyz, runs the same physical time and samples
at the same times, without any thermostat; the total momentum is set
once, in start.xyz. Each OUT_DIR/<stage>/tasks.txt lists the run
directories, one per Slurm array task (../md/run.slurm).

The tests (roadmap Table 3), all NO2 with the masses and cut-off of
../md/template.json, at 300 K:

  free      two molecules 5 sigma apart (no interaction), each drifting
            and spinning (K_rot = kT and 2 kT): constant K, fixed bonds
  pair      two molecules 1.3 sigma apart, axes perpendicular and patches
            turned away (s > the size switch), a slow orbit: the
            Lennard-Jones branch, with torques; E, P and L conserved
  dimer     the patches bonded head to head at the minimum of the bonded
            Lennard-Jones well, a bond vibration (kT/2) and the dimer
            spinning (kT): a stable bound state
  encounter head-on, patches facing, 2 sigma apart, each molecule moving
            in at sqrt(3 kT / m): the pair passes through the bonded well
            and, with no third body, separates again
  small     N = 64 at rho* = 0.4 (the smallest N at this density whose box,
            5.4 sigma, holds twice the 2.5 sigma cut-off), 10 tau
  dense     N = 256 at rho* = 0.8, 100 tau: long-time stability
"""

import json
import math
import shutil
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "md"))
from template import load_template, site_masses  # noqa: E402  (runs/md/template.py)

# The trial sweep of the roadmap, dt* = dt / tau, and two halvings below
# it: in a first local run (half the mass on each site) the encounter
# failed the energy tolerance at every trial step. Add further halvings
# here if needed.
TIME_STEPS_REDUCED = [0.005, 0.0025, 0.001, 0.0005, 0.00025, 0.000125, 0.0000625]

T_K = 300.0
AMU_KG = 1.66053906660e-27
KB = 1.380649e-23

# The model of md/template.json, the site masses of PATCH_MASS_AMU (config.sh).
TEMPLATE_JSON = load_template()
COMPONENT = TEMPLATE_JSON["Components"][0]
PARAMS = COMPONENT["ForceField"]["Parameters"]
SIGMA = PARAMS["Sigma"]  # A
EPSILON = PARAMS["Epsilon"]  # K
MASS = COMPONENT["Mass"]  # amu
A = COMPONENT["Sites"]["CorePatchDistance"]  # A
CORE_MASS, PATCH_MASS = site_masses(TEMPLATE_JSON)

TAU_FS = SIGMA * 1e-10 * math.sqrt(MASS * AMU_KG / (EPSILON * KB)) * 1e15
V0 = SIGMA / TAU_FS  # A/fs, sqrt(epsilon / m)
KT = T_K / EPSILON  # kT in epsilon

# Lengths in tau: run, samples, trajectory frames. The sample interval is
# the largest step, so every step samples at the same times.
TESTS = {
    "free": {"run": 2.0, "frames": 0.01},
    "pair": {"run": 2.0, "frames": 0.01},
    "dimer": {"run": 2.0, "frames": 0.01},
    "encounter": {"run": 2.0, "frames": 0.01},
    "small": {"run": 10.0, "frames": 0.5},
    "dense": {"run": 100.0, "frames": 1.0},
}
SAMPLES_TAU = max(TIME_STEPS_REDUCED)
FLUIDS = {"small": (64, 0.4), "dense": (256, 0.8)}  # N, rho*
PAIR_BOX = 12.0  # sigma: the two-molecule tests never see an image
# The preparation of the fluids: NVT (SVR, 100 fs) at 0.5 fs from a random start.
PREPARE = {"time_step_fs": 0.5, "length_ps": 50.0, "thermostat_fs": 100.0}
# --test: the preparation 100 steps, every test 100 of its largest steps (the
# fewest the code runs): a check that the inputs run, not a result.
TEST_RUN_TAU = 100 * SAMPLES_TAU


# ---------------------------------------------------------------- vectors
def add(*vs):
    return [sum(c) for c in zip(*vs)]


def scale(s, v):
    return [s * x for x in v]


def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return [x / n for x in v]


# -------------------------------------------------------------- molecules
def molecule(com, axis, velocity, spin):
    """Core and patch (position, velocity) of a molecule with its COM at
    `com` (sigma), its axis `axis` (core to patch), the COM velocity
    `velocity` (v0) and the angular velocity `spin` (1/tau, normal to the
    axis). Returns positions in A and velocities in A/fs."""
    n = unit(axis)
    d = scale(A, n)  # A
    rc = add(scale(SIGMA, com), scale(-PATCH_MASS / MASS, d))
    rp = add(scale(SIGMA, com), scale(CORE_MASS / MASS, d))
    w = scale(1.0 / TAU_FS, spin)  # 1/fs
    v = scale(V0, velocity)
    vc = add(v, cross(w, scale(-PATCH_MASS / MASS, d)))
    vp = add(v, cross(w, scale(CORE_MASS / MASS, d)))
    return (rc, vc), (rp, vp)


def spin_for(k_rot, normal):
    """The angular velocity (1/tau) about `normal` with the rotational
    kinetic energy k_rot (epsilon)."""
    inertia = CORE_MASS * PATCH_MASS / MASS * A**2 / (MASS * SIGMA**2)  # I* = I / (m sigma^2)
    return scale(math.sqrt(2.0 * k_rot / inertia), unit(normal))


def two_molecule_state(test):
    """The two molecules of a two-molecule test, COMs about the origin."""
    if test == "free":
        v = math.sqrt(3.0 * KT)  # a thermal speed, along y and z only:
        return [  # the x distance (5 sigma, beyond the cut-off) never shrinks
            molecule([-2.5, 0, 0], [0, 1, 0], [0, v * 0.6, v * 0.8], spin_for(KT, [1, 0, 1])),
            molecule([2.5, 0, 0], [1, 1, 1], [0, -v * 0.8, v * 0.6], spin_for(2 * KT, [1, -1, 0])),
        ]
    if test == "pair":
        u = 0.3  # the orbit: +-u v0 along y
        return [
            molecule([-0.65, 0, 0], [0, 1, 0], [0, u, 0], [0, 0, 0]),
            molecule([0.65, 0, 0], [0, 0, 1], [0, -u, 0], [0, 0, 0]),
        ]
    if test == "dimer":
        # Head to head along x (core-patch ... patch-core), the cores at
        # the minimum of the bonded Lennard-Jones well, R = 2^(1/6) k0.
        r = 2 ** (1 / 6) * PARAMS["BondedSize"] / SIGMA
        offset = PATCH_MASS / MASS * A / SIGMA  # COM from core along the axis
        coms = [[side * (r / 2 - offset), 0, 0] for side in (-1, 1)]
        # The bond vibration, K = kT / 2: relative speed sqrt(2 kT / (m/2) / 2)
        # = sqrt(2 kT) v0, the molecules moving towards each other.
        u = math.sqrt(2.0 * KT) / 2
        # The dimer spinning about z with K = kT: I* = sum m x^2 / (m sigma^2).
        xs = [r / 2, r / 2 - A / SIGMA]  # |x| of a core and a patch
        inertia = 2 * (CORE_MASS * xs[0] ** 2 + PATCH_MASS * xs[1] ** 2) / MASS
        omega = [0, 0, math.sqrt(2.0 * KT / inertia)]
        return [
            molecule(com, [-side, 0, 0], add([-side * u, 0, 0], cross(omega, com)), omega)
            for side, com in zip((-1, 1), coms)
        ]
    if test == "encounter":
        v = math.sqrt(3.0 * KT)
        return [
            molecule([-1.0, 0, 0], [1, 0, 0], [v, 0, 0], [0, 0, 0]),
            molecule([1.0, 0, 0], [-1, 0, 0], [-v, 0, 0], [0, 0, 0]),
        ]
    raise ValueError(test)


def write_xyz(path, length, cores, patches):
    """An extended XYZ of the sites: the cores, then the patches, with velocities."""
    lines = [
        str(len(cores) + len(patches)),
        'Properties=species:S:1:pos:R:3:velocities:R:3 Lattice="{0} 0.0 0.0 0.0 {0} 0.0 0.0 0.0 {0}"'.format(length),
    ]
    for name, sites in ((COMPONENT["Name"], cores), ("X", patches)):
        for r, v in sites:
            lines.append(" ".join([name] + [repr(x) for x in r + v]))
    Path(path).write_text("\n".join(lines) + "\n")


# ----------------------------------------------------------------- inputs
def base_input(description, box, n):
    d = json.loads(json.dumps(TEMPLATE_JSON))
    d["Description"] = description
    d.pop("Sampling", None)
    d["Systems"][0]["BoxLengths"] = [round(box, 9)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = n
    d["RandomSeed"] = 7
    return d


def steps(time_fs, dt_fs):
    return max(1, round(time_fs / dt_fs))


def prepare_input(name, test_mode):
    n, rho = FLUIDS[name]
    box = (n / rho) ** (1 / 3) * SIGMA
    p = PREPARE
    d = base_input(f"Task 7 preparation of '{name}': {n} NO2 at rho* = {rho}, NVT 300 K from a random start", box, n)
    d["Ensemble"] = "NVT"
    d["NumberOfEquilibrationCycles"] = 0
    d["NumberOfCycles"] = 100 if test_mode else steps(p["length_ps"] * 1000, p["time_step_fs"])
    d["MolecularDynamics"] = {"TimeStep": p["time_step_fs"], "Thermostat": {"TimeConstant": p["thermostat_fs"]}}
    d["Output"] = {"PrintFrequency": d["NumberOfCycles"], "ProductionSamples": {"Frequency": 100}}
    return d


def sweep_input(test, dt_star, box, n, test_mode):
    dt = dt_star * TAU_FS
    run = TEST_RUN_TAU if test_mode else TESTS[test]["run"]
    frames = min(TESTS[test]["frames"], run)
    d = base_input(f"Task 7 '{test}': NVE from start.xyz, dt* = {dt_star} (dt = {dt:.6f} fs, tau = {TAU_FS:.4f} fs)", box, n)
    d["Ensemble"] = "NVE"
    d["RestartFile"] = "start.xyz"
    d["NumberOfEquilibrationCycles"] = 0
    d["NumberOfCycles"] = steps(run * TAU_FS, dt)
    d["MolecularDynamics"] = {"TimeStep": round(dt, 12)}
    d["Output"] = {
        "PrintFrequency": d["NumberOfCycles"],
        "ProductionSamples": {"Frequency": steps(SAMPLES_TAU * TAU_FS, dt)},
        "Trajectory": {"Frequency": steps(max(frames, SAMPLES_TAU) * TAU_FS, dt)},
    }
    return d


def write_run(run_dir, d):
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "input.json").write_text(json.dumps(d, indent=2) + "\n")


def main():
    args = [a for a in sys.argv[1:] if a != "--test"]
    if len(args) != 2 or args[0] not in ("prepare", "sweep"):
        sys.exit(__doc__)
    stage, root = args[0], Path(args[1])
    test_mode = "--test" in sys.argv

    if stage == "prepare":
        tasks = []
        for name in FLUIDS:
            write_run(root / "prepare" / name, prepare_input(name, test_mode))
            tasks.append(name)
        (root / "prepare" / "tasks.txt").write_text("\n".join(tasks) + "\n")
        print(f"{root / 'prepare'}: {len(tasks)} runs; then: make_inputs.py sweep {root}")
        return

    tasks = []
    for test in TESTS:
        if test in FLUIDS:
            n, rho = FLUIDS[test]
            box = (n / rho) ** (1 / 3) * SIGMA
            start = root / "prepare" / test / "coordnew.xyz"
            if not start.exists():
                sys.exit(f"make_inputs.py: {start} is missing: run the preparation first")
        else:
            n, box, start = 2, PAIR_BOX * SIGMA, None
        for dt_star in TIME_STEPS_REDUCED:
            name = f"{test}/dt{dt_star:.7f}".rstrip("0")  # dt0.0000625, not dt6.25e-05
            run_dir = root / name
            write_run(run_dir, sweep_input(test, dt_star, box, n, test_mode))
            if start is None:
                mols = two_molecule_state(test)
                centre = [box / 2] * 3
                cores = [(add(c[0], centre), c[1]) for c, _ in mols]
                patches = [(add(p[0], centre), p[1]) for _, p in mols]
                write_xyz(run_dir / "start.xyz", box, cores, patches)
            else:
                shutil.copy(start, run_dir / "start.xyz")
            tasks.append(name)
    (root / "tasks.txt").write_text("\n".join(tasks) + "\n")
    print(f"{root}: {len(tasks)} runs (tasks.txt), tau = {TAU_FS:.4f} fs, core/patch {CORE_MASS:g}/{PATCH_MASS:g} amu")


if __name__ == "__main__":
    main()
