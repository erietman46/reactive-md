#!/usr/bin/env python3
"""Write the inputs of roadmap task 7, the NVE validation (its Table 3 tests).

    python3 make_inputs.py prepare OUT_DIR        # 1. the start states of the two fluids
    python3 make_inputs.py sweep OUT_DIR          # 2. every test at every time step
    options: --model NAME   no2 (default) or a toy model of ../md/toy_models.json
             --linked       sweep: the fluids restart from the preparation's
                            final state by path, so the sweep can be written
                            (and submitted) before the preparation has run
             --test         runs of a few hundred steps

`prepare` writes OUT_DIR/prepare/{small,dense}/input.json: NVT runs (SVR)
from a random start that equilibrate the fluids. `sweep` writes
OUT_DIR/<test>/dt<dt*>/ with input.json and start.xyz for every test and
time step; the fluids start from the final coordinates of `prepare`
(copied to start.xyz, or with --linked named as the RestartFile), the
two-molecule tests from states set here. Every time step of a test
starts from the same state, runs the same physical time and samples at
the same times, without any thermostat; the total momentum is set once,
in the start state. Each OUT_DIR/<stage>/tasks.txt lists the run
directories, one per Slurm array task (../md/run.slurm).

The models: NO2 (../md/template.json, the masses of PATCH_MASS_AMU) at
300 K, or a toy (../md/template.py: load_model; sigma, epsilon and m of
NO2, a = 0.2 sigma, the patch mass of TOY_PATCH_MASS_AMU) at T* = 1.
The tests (roadmap Table 3), with the model's masses, cut-off and
temperature T:

  free      two molecules 5 sigma apart (no interaction), each drifting
            and spinning (K_rot = kT and 2 kT): constant K, fixed bonds
  pair      two molecules 1.3 sigma apart, axes perpendicular and patches
            turned away (s > the size switch), a slow orbit: the
            Lennard-Jones branch, with torques; E, P and L conserved
  dimer     the patches bonded, facing inwards, at the minimum of the
            model's bonded energy (bond_geometry), a bond vibration
            (kT/2) and the dimer spinning (kT): a stable bound state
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
from template import load_model, production_time_step_fs, site_masses, tau_fs  # noqa: E402  (runs/md/template.py)

# The trial sweep of the roadmap, dt* = dt / tau, and two halvings below
# it: in a first local run (half the mass on each site) the encounter
# failed the energy tolerance at every trial step. Add further halvings
# here if needed.
TIME_STEPS_REDUCED = [0.005, 0.0025, 0.001, 0.0005, 0.00025, 0.000125, 0.0000625]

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
# The preparation of the fluids: NVT (SVR, 100 fs) from a random start at
# the production step of every campaign (PRODUCTION_TIME_STEP_FS of
# ../config.sh, 0.21402559 fs; the toys too).
PREPARE = {"time_step_fs": production_time_step_fs(), "length_ps": 50.0, "thermostat_fs": 100.0}
# --test: the preparation 100 steps, every test 100 of its largest steps (the
# fewest the code runs): a check that the inputs run, not a result.
TEST_RUN_TAU = 100 * SAMPLES_TAU


# ------------------------------------------------------------------ model
class Model:
    """The model's template and the numbers the start states need."""

    def __init__(self, name):
        self.name = name
        self.template = load_model(name)
        comp = self.template["Components"][0]
        self.component = comp
        self.params = comp["ForceField"]["Parameters"]
        self.sigma = self.params["Sigma"]  # A
        self.epsilon = self.params["Epsilon"]  # K
        self.mass = comp["Mass"]  # amu
        self.a = comp["Sites"]["CorePatchDistance"]  # A
        self.core_mass, self.patch_mass = site_masses(self.template)
        self.tau = tau_fs(self.template)  # fs
        self.v0 = self.sigma / self.tau  # A/fs, sqrt(epsilon / m)
        self.t_k = self.template["ExternalTemperature"]
        self.kt = self.t_k / self.epsilon  # kT in epsilon


M = None  # the Model of this run of the script (main)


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
    d = scale(M.a, n)  # A
    rc = add(scale(M.sigma, com), scale(-M.patch_mass / M.mass, d))
    rp = add(scale(M.sigma, com), scale(M.core_mass / M.mass, d))
    w = scale(1.0 / M.tau, spin)  # 1/fs
    v = scale(M.v0, velocity)
    vc = add(v, cross(w, scale(-M.patch_mass / M.mass, d)))
    vp = add(v, cross(w, scale(M.core_mass / M.mass, d)))
    return (rc, vc), (rp, vp)


def spin_for(k_rot, normal):
    """The angular velocity (1/tau) about `normal` with the rotational
    kinetic energy k_rot (epsilon)."""
    inertia = M.core_mass * M.patch_mass / M.mass * M.a**2 / (M.mass * M.sigma**2)  # I* = I / (m sigma^2)
    return scale(math.sqrt(2.0 * k_rot / inertia), unit(normal))


def switch(y):
    y = min(max(y, 0.0), 1.0)
    return 6 * y**5 - 15 * y**4 + 10 * y**3


def pair_energy(r, s):
    """The anchor energy (epsilon) of cores r and patches s apart (sigma)."""
    p, sig, eps = M.params, M.sigma, M.epsilon
    k = p["BondedSize"] / sig
    k += (1 - k) * switch((s - p["SizeSwitchLower"] / sig) / ((p["SizeSwitchUpper"] - p["SizeSwitchLower"]) / sig))
    e = p["BondDepth"] / eps
    e += (1 - e) * switch((s - p["DepthSwitchLower"] / sig) / ((p["DepthSwitchUpper"] - p["DepthSwitchLower"]) / sig))
    q = (k / r) ** 6
    return 4 * e * (q * q - q)


def bond_geometry():
    """(R, s) in sigma of the bound minimum with the patches facing inwards:
    the cores R apart, the patches s apart, s as small as the geometry
    allows (max(0, R - 2a): the size grows and the depth falls with s),
    R minimising the energy on that line. Collinear for R >= 2a (NO2), a
    symmetric V with coincident patches for R < 2a (the toys, a = 0.2 sigma)."""
    a = M.a / M.sigma
    s_max = max(M.params["SizeSwitchUpper"], M.params["DepthSwitchUpper"]) / M.sigma

    def energy(r):
        return pair_energy(r, max(0.0, r - 2 * a))

    lo, hi = 0.2, 2 * a + s_max
    grid = [lo + (hi - lo) * i / 4000 for i in range(4001)]
    r = min(grid, key=energy)
    h = (hi - lo) / 4000
    lo, hi = r - h, r + h
    for _ in range(100):  # golden section on the bracketing cell
        c, d = hi - 0.618033988749895 * (hi - lo), lo + 0.618033988749895 * (hi - lo)
        if energy(c) < energy(d):
            hi = d
        else:
            lo = c
    r = (lo + hi) / 2
    return r, max(0.0, r - 2 * a)


def two_molecule_state(test):
    """The two molecules of a two-molecule test, COMs about the origin."""
    kt = M.kt
    if test == "free":
        v = math.sqrt(3.0 * kt)  # a thermal speed, along y and z only:
        return [  # the x distance (5 sigma, beyond the cut-off) never shrinks
            molecule([-2.5, 0, 0], [0, 1, 0], [0, v * 0.6, v * 0.8], spin_for(kt, [1, 0, 1])),
            molecule([2.5, 0, 0], [1, 1, 1], [0, -v * 0.8, v * 0.6], spin_for(2 * kt, [1, -1, 0])),
        ]
    if test == "pair":
        u = 0.3  # the orbit: +-u v0 along y
        return [
            molecule([-0.65, 0, 0], [0, 1, 0], [0, u, 0], [0, 0, 0]),
            molecule([0.65, 0, 0], [0, 0, 1], [0, -u, 0], [0, 0, 0]),
        ]
    if test == "dimer":
        # Cores at (-+R/2, 0, 0), patches at (-+s/2, h, 0), |patch - core| = a.
        r, s = bond_geometry()
        a = M.a / M.sigma
        h = math.sqrt(max(0.0, a * a - ((r - s) / 2) ** 2))
        mc, mp = M.core_mass / M.mass, M.patch_mass / M.mass
        cores = [[side * r / 2, 0, 0] for side in (-1, 1)]
        patches = [[side * s / 2, h, 0] for side in (-1, 1)]
        axes = [add(p, scale(-1, c)) for c, p in zip(cores, patches)]
        coms = [add(scale(mc, c), scale(mp, p)) for c, p in zip(cores, patches)]
        centre = scale(0.5, add(*coms))
        # The bond vibration, K = kT / 2: relative speed sqrt(2 kT / (m/2) / 2)
        # = sqrt(2 kT) v0, the molecules moving towards each other along x.
        u = math.sqrt(2.0 * kt) / 2
        # The dimer spinning about z through its centre with K = kT.
        inertia = sum(w * ((x[0] - centre[0]) ** 2 + (x[1] - centre[1]) ** 2) for x, w in
                      [(c, mc) for c in cores] + [(p, mp) for p in patches])
        omega = [0, 0, math.sqrt(2.0 * kt / inertia)]
        return [
            molecule(com, axis, add([-side * u, 0, 0], cross(omega, add(com, scale(-1, centre)))), omega)
            for side, com, axis in zip((-1, 1), coms, axes)
        ]
    if test == "encounter":
        v = math.sqrt(3.0 * kt)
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
    for name, sites in ((M.component["Name"], cores), ("X", patches)):
        for r, v in sites:
            lines.append(" ".join([name] + [repr(x) for x in r + v]))
    Path(path).write_text("\n".join(lines) + "\n")


# ----------------------------------------------------------------- inputs
def base_input(description, box, n):
    d = json.loads(json.dumps(M.template))
    d["Description"] = f"[{M.name}] {description}"
    d.pop("Sampling", None)
    d["Systems"][0]["BoxLengths"] = [round(box, 9)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = n
    d["RandomSeed"] = 7
    return d


def steps(time_fs, dt_fs):
    return max(1, round(time_fs / dt_fs))


def prepare_input(name, test_mode):
    n, rho = FLUIDS[name]
    box = (n / rho) ** (1 / 3) * M.sigma
    p = PREPARE
    d = base_input(f"Task 7 preparation of '{name}': {n} molecules at rho* = {rho}, NVT {M.t_k:g} K from a random start", box, n)
    d["Ensemble"] = "NVT"
    d["NumberOfEquilibrationCycles"] = 0
    d["NumberOfCycles"] = 100 if test_mode else steps(p["length_ps"] * 1000, p["time_step_fs"])
    d["MolecularDynamics"] = {"TimeStep": p["time_step_fs"], "Thermostat": {"TimeConstant": p["thermostat_fs"]}}
    d["Output"] = {"PrintFrequency": d["NumberOfCycles"], "ProductionSamples": {"Frequency": 100}}
    return d


def sweep_input(test, dt_star, box, n, test_mode, restart):
    dt = dt_star * M.tau
    run = TEST_RUN_TAU if test_mode else TESTS[test]["run"]
    frames = min(TESTS[test]["frames"], run)
    d = base_input(f"Task 7 '{test}': NVE from {restart}, dt* = {dt_star} (dt = {dt:.6f} fs, tau = {M.tau:.4f} fs)", box, n)
    d["Ensemble"] = "NVE"
    d["RestartFile"] = restart
    d["NumberOfEquilibrationCycles"] = 0
    d["NumberOfCycles"] = steps(run * M.tau, dt)
    d["MolecularDynamics"] = {"TimeStep": round(dt, 12)}
    d["Output"] = {
        "PrintFrequency": d["NumberOfCycles"],
        "ProductionSamples": {"Frequency": steps(SAMPLES_TAU * M.tau, dt)},
        "Trajectory": {"Frequency": steps(max(frames, SAMPLES_TAU) * M.tau, dt)},
    }
    return d


def write_run(run_dir, d):
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "input.json").write_text(json.dumps(d, indent=2) + "\n")


def main():
    global M
    argv = sys.argv[1:]
    model = "no2"
    if "--model" in argv:
        i = argv.index("--model")
        model = argv[i + 1] if i + 1 < len(argv) else ""
        del argv[i : i + 2]
    flags = {a for a in argv if a.startswith("--")}
    args = [a for a in argv if not a.startswith("--")]
    if len(args) != 2 or args[0] not in ("prepare", "sweep") or flags - {"--test", "--linked"}:
        sys.exit(__doc__)
    stage, root = args[0], Path(args[1])
    test_mode, linked = "--test" in flags, "--linked" in flags
    M = Model(model)

    if stage == "prepare":
        tasks = []
        for name in FLUIDS:
            write_run(root / "prepare" / name, prepare_input(name, test_mode))
            tasks.append(name)
        (root / "prepare" / "tasks.txt").write_text("\n".join(tasks) + "\n")
        print(f"{root / 'prepare'}: {len(tasks)} runs ({model}, {M.t_k:g} K); then: make_inputs.py sweep {root}")
        return

    tasks = []
    for test in TESTS:
        if test in FLUIDS:
            n, rho = FLUIDS[test]
            box = (n / rho) ** (1 / 3) * M.sigma
            start = root / "prepare" / test / "coordnew.xyz"
            if not linked and not start.exists():
                sys.exit(f"make_inputs.py: {start} is missing: run the preparation first (or use --linked)")
        else:
            n, box, start = 2, PAIR_BOX * M.sigma, None
        for dt_star in TIME_STEPS_REDUCED:
            name = f"{test}/dt{dt_star:.7f}".rstrip("0")  # dt0.0000625, not dt6.25e-05
            run_dir = root / name
            restart = f"../../prepare/{test}/coordnew.xyz" if start is not None and linked else "start.xyz"
            write_run(run_dir, sweep_input(test, dt_star, box, n, test_mode, restart))
            if start is None:
                mols = two_molecule_state(test)
                centre = [box / 2] * 3
                cores = [(add(c[0], centre), c[1]) for c, _ in mols]
                patches = [(add(p[0], centre), p[1]) for _, p in mols]
                write_xyz(run_dir / "start.xyz", box, cores, patches)
            elif not linked:
                shutil.copy(start, run_dir / "start.xyz")
            tasks.append(name)
    (root / "tasks.txt").write_text("\n".join(tasks) + "\n")
    r, s = bond_geometry()
    print(
        f"{root}: {len(tasks)} runs (tasks.txt), {model} at {M.t_k:g} K, tau = {M.tau:.4f} fs, "
        f"core/patch {M.core_mass:g}/{M.patch_mass:g} amu, a = {M.a:g} A; dimer start R = {r:.6f}, s = {s:.6f} sigma"
    )


if __name__ == "__main__":
    main()
