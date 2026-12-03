"""An independent NumPy reference of the anchor pair potential: the
fixture data of the Rust tests in tests/anchor_reference.rs.

    python3 reference/anchor_reference.py

writes, next to this script,

    anchor_models.json   the parameters of the models (Angstrom, Kelvin)
    anchor_pairs.csv     random pair configurations: the energy and the
                         four site forces
    anchor_systems.json  periodic boxes of molecules: the brute-force
                         potential energy, site forces and virials

and prints the self-checks of the reference (finite differences of its
forces). Only NumPy; nothing is shared with the Rust code. The output is
deterministic (a fixed seed), so the committed fixtures are regenerated
bit for bit.

The model (roadmap "Reactive Fluids Project", Eqs. 1-3, 10-13, 24-26).
Molecule i: a Lennard-Jones core at r_i, a patch at p_i = r_i + a n_i.

    R = r_j - r_i,  s = p_j - p_i = R + a (n_j - n_i)
    U(R, s) = 4 eps(s) [(k(s)/R)^12 - (k(s)/R)^6]
    k(s)    = k0    + (sigma   - k0)    S((s - s_lo) / (s_hi - s_lo))
    eps(s)  = delta + (epsilon - delta) S((s - z_lo) / (z_hi - z_lo))
    S(y)    = 6 y^5 - 15 y^4 + 10 y^3 on [0, 1], 0 below, 1 above

With q = k / R, R and s independent:

    U_R = 24 eps / R (q^6 - 2 q^12)
    U_s = 4 eps' (q^12 - q^6) + 24 eps k' / k (2 q^12 - q^6)

and the site forces (f = -grad U)

    core i: U_R R/|R|   core j: -U_R R/|R|   patch i: U_s s/|s|   patch j: -U_s s/|s|

The cut-off is that of the Rust runs: r_c = 2.5 sigma on the core
distance with the shifted-force tail of plain Lennard-Jones (every pair
at R >= 2a + max(s_hi, z_hi) < r_c is plain LJ),

    U_sf(R, s) = U(R, s) - U_LJ(r_c) - (R - r_c) U_LJ'(r_c),   U_sf,R = U_R - U_LJ'(r_c),

zero at and beyond r_c.

The virials of a box (positive for repulsion), with F_j the force of a
pair on molecule j and e = (m_p / m) d the centre of mass from the core:

    W_site = sum_pairs R (x) f_j,core + s (x) f_j,patch
    W_mol  = sum_pairs (R + e_j - e_i) (x) F_j

The models: the NO2 baseline (roadmap Table 1) and one toy model of
fits/quintic-fit/toy_models.tsv (independent switches, D* = 1, B* = 10,
a = 0.2 sigma), both scaled by sigma = 3.727 A and epsilon/kB = 262.17 K.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 20261203

SIGMA_A = 3.727
EPSILON_K = 262.17
CUTOFF_SIGMA = 2.5
# The total NO2 mass split equally over core and patch, as the Rust
# SiteModel::equal_split: the centre of mass halfway along the bond.
PATCH_MASS_FRACTION = 0.5

# Reduced parameters (sigma = epsilon = 1).
REDUCED_MODELS = {
    "no2_baseline": dict(
        a=0.325, k0=0.5906, delta=26.975,
        s_lo=0.005397, s_hi=0.55, z_lo=0.005397, z_hi=0.072561,
    ),
    "toy_independent_b10": dict(
        a=0.2, k0=0.32153706758, delta=5.156721720048,
        s_lo=0.0075, s_hi=0.656284815255, z_lo=0.1975, z_hi=0.542223,
    ),
}

# The pairs per model and region (see `region`), and the shortest core
# distance of a pair in sigma.
PAIRS_PER_REGION = 110
BOUNDARY_PAIRS = 8
R_MIN_SIGMA = 0.3
# Plain-LJ pairs below this core distance, cut-off tail pairs beyond it.
TAIL_START_SIGMA = 2.0


def physical(reduced: dict) -> dict:
    """The model in Angstrom and Kelvin."""
    p = {k: v * SIGMA_A for k, v in reduced.items() if k != "delta"}
    p["delta"] = reduced["delta"] * EPSILON_K
    p["sigma"] = SIGMA_A
    p["epsilon"] = EPSILON_K
    p["cutoff"] = CUTOFF_SIGMA * SIGMA_A
    return p


# ---------------------------------------------------------------------------
# The pair potential, vectorized over configurations
# ---------------------------------------------------------------------------


def smoothstep(y):
    """S(y) and S'(y) (the derivative in y), clamped outside [0, 1]."""
    y = np.clip(y, 0.0, 1.0)
    return y**3 * (10.0 - 15.0 * y + 6.0 * y**2), 30.0 * y**2 * (1.0 - y) ** 2


def lennard_jones(p: dict, r):
    """Plain LJ of size sigma and depth epsilon: U and dU/dR."""
    x6 = (p["sigma"] / r) ** 6
    return 4.0 * p["epsilon"] * (x6**2 - x6), 24.0 * p["epsilon"] / r * (x6 - 2.0 * x6**2)


def energy_and_partials(p: dict, r, s):
    """U, U_R and U_s at core distances r and patch distances s, with the
    shifted-force tail; zero at and beyond the cut-off."""
    r, s = np.asarray(r, dtype=float), np.asarray(s, dtype=float)
    w_k = p["s_hi"] - p["s_lo"]
    w_e = p["z_hi"] - p["z_lo"]
    s_k, ds_k = smoothstep((s - p["s_lo"]) / w_k)
    s_e, ds_e = smoothstep((s - p["z_lo"]) / w_e)
    k = p["k0"] + (p["sigma"] - p["k0"]) * s_k
    dk = (p["sigma"] - p["k0"]) / w_k * ds_k
    eps = p["delta"] + (p["epsilon"] - p["delta"]) * s_e
    deps = (p["epsilon"] - p["delta"]) / w_e * ds_e

    q6 = (k / r) ** 6
    q12 = q6**2
    u = 4.0 * eps * (q12 - q6)
    u_r = 24.0 * eps / r * (q6 - 2.0 * q12)
    u_s = 4.0 * deps * (q12 - q6) + 24.0 * eps * dk / k * (2.0 * q12 - q6)

    rc = p["cutoff"]
    u_c, du_c = lennard_jones(p, rc)
    u = u - u_c - (r - rc) * du_c
    u_r = u_r - du_c
    inside = r < rc
    return np.where(inside, u, 0.0), np.where(inside, u_r, 0.0), np.where(inside, u_s, 0.0)


def pair_forces(p: dict, big_r, small_s):
    """The energy and the forces on core i and patch i of pairs with core
    displacements big_r = r_j - r_i and patch displacements small_s (N x 3)."""
    r = np.linalg.norm(big_r, axis=1)
    s = np.linalg.norm(small_s, axis=1)
    u, u_r, u_s = energy_and_partials(p, r, s)
    f_core = (u_r / r)[:, None] * big_r
    # U_s vanishes at s = 0 (both switch derivatives are flat there).
    safe_s = np.where(s > 0.0, s, 1.0)
    f_patch = np.where((s > 0.0)[:, None], (u_s / safe_s)[:, None] * small_s, 0.0)
    return u, f_core, f_patch


def site_energy(p: dict, core_i, patch_i, core_j, patch_j):
    """The pair energy from the four site positions (N x 3 each)."""
    r = np.linalg.norm(core_j - core_i, axis=1)
    s = np.linalg.norm(patch_j - patch_i, axis=1)
    return energy_and_partials(p, r, s)[0]


# ---------------------------------------------------------------------------
# Random pair configurations
# ---------------------------------------------------------------------------


def random_units(rng, n):
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1)[:, None]


def region(p: dict, r, s):
    """The region of the kernel a pair is in: 'bonded' (both switches at
    their low end: k = k0, eps = delta), 'switch', 'lj' (plain LJ below
    2 sigma) and 'tail' (plain LJ from 2 sigma to the cut-off)."""
    if s <= min(p["s_lo"], p["z_lo"]):
        return "bonded"
    if s < max(p["s_hi"], p["z_hi"]):
        return "switch"
    if r < TAIL_START_SIGMA * p["sigma"]:
        return "lj"
    return "tail"


def pair_candidates(p: dict, rng, which: str, n: int):
    """n candidate (n_i, n_j, R) of the stratum `which`: the patch
    distance drawn for 'bonded' and 'switch', the core distance for 'lj'
    and 'tail'."""
    n_i, n_j = random_units(rng, n), random_units(rng, n)
    sigma, a = p["sigma"], p["a"]
    if which in ("bonded", "switch"):
        lo, hi = (0.0, min(p["s_lo"], p["z_lo"])) if which == "bonded" else (
            min(p["s_lo"], p["z_lo"]), max(p["s_hi"], p["z_hi"]))
        s = (lo + (hi - lo) * rng.random(n))[:, None] * random_units(rng, n)
        return n_i, n_j, s - a * (n_j - n_i)
    lo, hi = (R_MIN_SIGMA, TAIL_START_SIGMA) if which == "lj" else (TAIL_START_SIGMA, CUTOFF_SIGMA)
    r = sigma * (lo + (hi - lo) * rng.random(n))
    return n_i, n_j, r[:, None] * random_units(rng, n)


def boundary_candidates(p: dict, rng, n: int):
    """Pairs with s within 1e-9 (relative) of every switch boundary."""
    out = []
    for b in sorted({p["s_lo"], p["s_hi"], p["z_lo"], p["z_hi"]}):
        for factor in (1.0 - 1e-9, 1.0 + 1e-9):
            n_i, n_j = random_units(rng, n), random_units(rng, n)
            s = b * factor * random_units(rng, n)
            out.append((n_i, n_j, s - p["a"] * (n_j - n_i)))
    return out


def pair_configurations(p: dict, rng):
    """Rows (region, r_i, n_i, r_j, n_j) of the strata, every core distance
    in [0.3 sigma, r_c)."""
    rows = []

    def keep(n_i, n_j, big_r, wanted, limit):
        taken = 0
        for ni, nj, rv in zip(n_i, n_j, big_r):
            r = np.linalg.norm(rv)
            if not R_MIN_SIGMA * p["sigma"] <= r < p["cutoff"]:
                continue
            s = np.linalg.norm(rv + p["a"] * (nj - ni))
            label = region(p, r, s)
            if wanted is not None and label != wanted:
                continue
            r_i = rng.uniform(-10.0, 10.0, size=3)
            rows.append((label, r_i, ni, r_i + rv, nj))
            taken += 1
            if taken == limit:
                break
        return taken

    for which in ("bonded", "switch", "lj", "tail"):
        missing = PAIRS_PER_REGION
        while missing > 0:
            missing -= keep(*pair_candidates(p, rng, which, 4 * PAIRS_PER_REGION), which, missing)
    for n_i, n_j, big_r in boundary_candidates(p, rng, BOUNDARY_PAIRS):
        keep(n_i, n_j, big_r, None, BOUNDARY_PAIRS)
    # Coincident patches (s = 0 exactly): the patch force is zero. The
    # cores are 2a sin(angle / 2) apart.
    for angle in (120.0, 150.0, 180.0):
        t = np.radians(angle)
        n_i, n_j = np.array([1.0, 0.0, 0.0]), np.array([np.cos(t), np.sin(t), 0.0])
        big_r = p["a"] * (n_i - n_j)
        if np.linalg.norm(big_r) >= R_MIN_SIGMA * p["sigma"]:
            r_i = np.array([0.5, -1.5, 2.5])
            rows.append(("bonded", r_i, n_i, r_i + big_r, n_j))
    return rows


# ---------------------------------------------------------------------------
# Periodic boxes
# ---------------------------------------------------------------------------


def minimum_image(d, box):
    return d - box * np.round(d / box)


def box_sums(p: dict, box, cores, bonds):
    """The brute-force potential energy, site forces and virials of the
    molecules (cores in the box, bonds d = p - r) over all pairs, every
    pair at the minimum image of its cores."""
    n = len(cores)
    i, j = np.triu_indices(n, k=1)
    big_r = minimum_image(cores[j] - cores[i], box)
    small_s = big_r + bonds[j] - bonds[i]
    u, f_core, f_patch = pair_forces(p, big_r, small_s)
    core = np.zeros((n, 3))
    patch = np.zeros((n, 3))
    for forces, f in ((core, f_core), (patch, f_patch)):
        np.add.at(forces, i, f)
        np.add.at(forces, j, -f)
    com = PATCH_MASS_FRACTION * bonds
    on_j = -(f_core + f_patch)
    w_site = np.einsum("pa,pb->ab", big_r, -f_core) + np.einsum("pa,pb->ab", small_s, -f_patch)
    w_mol = np.einsum("pa,pb->ab", big_r + com[j] - com[i], on_j)
    return dict(energy=float(u.sum()), core_forces=core, patch_forces=patch,
                site_virial=w_site, molecular_virial=w_mol)


def periodic_box(p: dict, rng, box, count: int, dimers: int, straddlers: int):
    """`count` molecules in `box`: `dimers` facing pairs with their patches
    inside the bonded well, `straddlers` molecules with their cores just
    inside a box face and their patches across it (two of the dimers
    straddle a face too), the rest at random, cores at least 0.8 sigma
    apart (a dimer's two cores excepted)."""
    sigma, a = p["sigma"], p["a"]
    cores, bonds = [], []

    def fits(x, exempt=()):
        for k, c in enumerate(cores):
            if k not in exempt and np.linalg.norm(minimum_image(c - x, box)) < 0.8 * sigma:
                return False
        return True

    while len(cores) < 2 * dimers:
        n = random_units(rng, 1)[0]
        s = rng.uniform(0.0, max(p["z_lo"], 0.5 * p["z_hi"]))
        r = (2.0 * a + s) * n
        first = rng.uniform(0.0, 1.0, 3) * box
        if len(cores) < 4:
            # Across the x face: the pair's midpoint on it.
            first[0] = box[0] - 0.5 * r[0] if r[0] > 0 else -0.5 * r[0]
        second = np.mod(first + r, box)
        if fits(first) and fits(second):
            cores += [first, second]
            bonds += [a * n, -a * n]
    placed = 0
    while placed < straddlers:
        axis = placed % 3
        x = rng.uniform(0.0, 1.0, 3) * box
        outward = 1.0 if placed % 2 == 0 else -1.0
        x[axis] = box[axis] - 0.1 if outward > 0 else 0.1
        n = random_units(rng, 1)[0]
        n[axis] = outward * (abs(n[axis]) + 1.0)
        n /= np.linalg.norm(n)
        if fits(x):
            cores.append(x)
            bonds.append(a * n)
            placed += 1
    while len(cores) < count:
        x = rng.uniform(0.0, 1.0, 3) * box
        if fits(x):
            cores.append(x)
            bonds.append(a * random_units(rng, 1)[0])
    return np.array(cores), np.array(bonds)


# ---------------------------------------------------------------------------
# Self-checks
# ---------------------------------------------------------------------------


def finite_difference_error(p: dict, rows) -> float:
    """The largest error of the 12 site-force components against
    fourth-order central differences of the energy, relative to the
    largest site force of the pair."""
    sites = [np.array([row[k] for row in rows]) for k in range(1, 5)]
    core_i, n_i, core_j, n_j = sites
    x = [core_i, core_i + p["a"] * n_i, core_j, core_j + p["a"] * n_j]
    _, f_core, f_patch = pair_forces(p, x[2] - x[0], x[3] - x[1])
    analytic = [f_core, f_patch, -f_core, -f_patch]
    h = 1e-5 * p["sigma"]
    worst = 0.0
    scale = np.maximum(np.abs(f_core).max(axis=1), np.abs(f_patch).max(axis=1))
    for site in range(4):
        for axis in range(3):
            def moved(step):
                y = [v.copy() for v in x]
                y[site][:, axis] += step
                return site_energy(p, *y)

            gradient = (moved(-2 * h) - 8 * moved(-h) + 8 * moved(h) - moved(2 * h)) / (12 * h)
            err = np.abs(analytic[site][:, axis] + gradient) / np.maximum(scale, 1e-300)
            worst = max(worst, float(err.max()))
    return worst


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


def number(x) -> str:
    """The shortest decimal that reads back as the same double."""
    return repr(float(x))


def rows_of(x):
    return [[float(v) for v in row] for row in np.atleast_2d(x)]


def main() -> None:
    rng = np.random.default_rng(SEED)
    models = {name: physical(reduced) for name, reduced in REDUCED_MODELS.items()}
    (HERE / "anchor_models.json").write_text(json.dumps(
        {"sigma_A": SIGMA_A, "epsilon_K": EPSILON_K, "tail": "ShiftedForce",
         "patch_mass_fraction": PATCH_MASS_FRACTION, "models": models}, indent=1) + "\n")

    header = ["model", "region"]
    for name in ("r_i", "n_i", "r_j", "n_j"):
        header += [f"{name}_{c}" for c in "xyz"]
    header += ["energy"]
    for name in ("f_core_i", "f_patch_i", "f_core_j", "f_patch_j"):
        header += [f"{name}_{c}" for c in "xyz"]
    with open(HERE / "anchor_pairs.csv", "w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(header)
        for name, p in models.items():
            rows = pair_configurations(p, rng)
            r_i, n_i, r_j, n_j = (np.array([row[k] for row in rows]) for k in range(1, 5))
            big_r = r_j - r_i
            u, f_core, f_patch = pair_forces(p, big_r, big_r + p["a"] * (n_j - n_i))
            for k, row in enumerate(rows):
                values = np.concatenate([row[1], row[2], row[3], row[4], [u[k]],
                                         f_core[k], f_patch[k], -f_core[k], -f_patch[k]])
                writer.writerow([name, row[0]] + [number(v) for v in values])
            counts = {label: sum(1 for row in rows if row[0] == label)
                      for label in ("bonded", "switch", "lj", "tail")}
            r = np.linalg.norm(big_r, axis=1) / p["sigma"]
            print(f"{name}: {len(rows)} pairs {counts}, R/sigma in [{r.min():.3f}, {r.max():.3f}]")
            print(f"  site forces vs finite differences: {finite_difference_error(p, rows):.2e}")

    systems = []
    for name, box_sigma, count, dimers, straddlers in (
        ("no2_baseline", (6.5, 6.5, 6.5), 100, 8, 12),
        ("no2_baseline", (6.3, 6.6, 7.0), 80, 5, 9),
        ("toy_independent_b10", (6.5, 6.5, 6.5), 100, 8, 12),
    ):
        p = models[name]
        box = np.array(box_sigma) * p["sigma"]
        cores, bonds = periodic_box(p, rng, box, count, dimers, straddlers)
        sums = box_sums(p, box, cores, bonds)
        straddling = int(np.sum(np.any((cores + bonds < 0.0) | (cores + bonds >= box), axis=1)))
        print(f"{name} box {box_sigma} sigma: {count} molecules, {straddling} patches across a "
              f"face, U/N = {sums['energy'] / count / p['epsilon']:.6f} epsilon")
        systems.append(dict(
            model=name, box=[float(v) for v in box], cores=rows_of(cores), bonds=rows_of(bonds),
            energy=sums["energy"], core_forces=rows_of(sums["core_forces"]),
            patch_forces=rows_of(sums["patch_forces"]),
            molecular_virial=rows_of(sums["molecular_virial"]),
            site_virial=rows_of(sums["site_virial"]),
        ))
    (HERE / "anchor_systems.json").write_text(json.dumps({"systems": systems}) + "\n")


if __name__ == "__main__":
    main()
