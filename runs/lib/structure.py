"""Structure and phase homogeneity of rigid-molecule runs, from their
trajectory frames (`Output.Trajectory`, wrapped positions): the frames of
each stage, the molecular centres, the centre-centre g(R), the
structure factor at the smallest wavevectors of the box, the statistics
of the counts in cells and the largest connected group.

A homogeneous fluid has S(k_min) of order 1 (an ideal gas of monomers 1,
of dimers up to 2) and cell counts close to Poisson (variance / mean ~ 1
+ the dimer fraction); a drop or slab in its vapour puts a large fraction
of the molecules into a few cells: S(k_min) of order N times the
condensed fraction, a dispersion index far above 1. The drift of these
numbers over the frames shows a phase separation under way.

Needs numpy.
"""

import json
from pathlib import Path

import numpy as np

SIGMA_A = 3.727


def frame_counts(run_dir):
    """The number of trajectory frames of the equilibration and of the
    production: one every `Trajectory.Frequency` cycles from cycle 0 of
    each stage."""
    inp = json.loads((Path(run_dir) / "input.json").read_text())
    freq = inp["Output"]["Trajectory"]["Frequency"]
    eq = inp.get("NumberOfEquilibrationCycles", 0)
    prod = inp["NumberOfCycles"]
    return (eq // freq + 1 if eq > 0 else 0), prod // freq + 1


def read_frames(path):
    """Every frame of an extended XYZ of rigid molecules: (box edges [3],
    centres [N, 3]) in Angstrom. The frame lists the N beads B named
    after the component, then the N beads A (named X); the centre is the
    midpoint of the rod (minimum image of A from B)."""
    frames = []
    with open(path) as fh:
        while True:
            head = fh.readline()
            if not head.strip():
                break
            count = int(head)
            comment = fh.readline()
            lattice = comment.split('Lattice="')[1].split('"')[0].split()
            box = np.array([float(lattice[0]), float(lattice[4]), float(lattice[8])])
            xyz = np.array([[float(v) for v in fh.readline().split()[1:4]] for _ in range(count)])
            n = count // 2
            b, a = xyz[:n], xyz[n:]
            rod = a - b
            rod -= box * np.round(rod / box)
            frames.append((box, np.mod(b + 0.5 * rod, box)))
    return frames


def production_frames(run_dir, name="traject.xyz"):
    path = Path(run_dir) / name
    if not path.exists():
        return []
    frames = read_frames(path)
    _, prod = frame_counts(run_dir)
    return frames[-prod:]


def pair_distances(box, x):
    """All minimum-image centre distances (upper triangle), Angstrom."""
    d = x[:, None, :] - x[None, :, :]
    d -= box * np.round(d / box)
    r = np.sqrt((d * d).sum(-1))
    iu = np.triu_indices(len(x), 1)
    return r[iu], r


def g_of_r(frames, dr_sigma=0.02):
    """The centre-centre g(R) up to half the box: (R / sigma, g)."""
    box0 = frames[0][0]
    rmax = 0.5 * box0.min()
    edges = np.arange(0.0, rmax + 1e-9, dr_sigma * SIGMA_A)
    hist = np.zeros(len(edges) - 1)
    norm = 0.0
    for box, x in frames:
        r, _ = pair_distances(box, x)
        hist += np.histogram(r, edges)[0]
        n = len(x)
        norm += 0.5 * n * (n - 1) / np.prod(box)
    shell = 4.0 / 3.0 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    centres = 0.5 * (edges[1:] + edges[:-1]) / SIGMA_A
    return centres, hist / (shell * norm)


def wavevectors(box, shells=(1, 2, 3, 4)):
    """The wavevectors 2 pi n / L with |n|^2 in `shells`, by shell."""
    out = {}
    rng = range(-2, 3)
    for s in shells:
        ns = [(i, j, k) for i in rng for j in rng for k in rng if i * i + j * j + k * k == s]
        out[s] = 2.0 * np.pi * np.array(ns, dtype=float) / box
    return out


def structure_factor(box, x, shells=(1, 2, 3, 4)):
    """S(k) = |sum exp(i k.r)|^2 / N averaged over each shell of the
    smallest wavevectors of the box."""
    out = {}
    for s, ks in wavevectors(box, shells).items():
        phase = x @ ks.T
        rho = np.exp(1j * phase).sum(axis=0)
        out[s] = float(np.mean(np.abs(rho) ** 2) / len(x))
    return out


def cell_statistics(box, x, per_cell=8.0):
    """Counts in m^3 cells, m chosen for some `per_cell` molecules per cell:
    the dispersion index (variance / mean), the empty fraction, and the
    largest count over the mean."""
    m = max(2, int(round((len(x) / per_cell) ** (1.0 / 3.0))))
    idx = np.minimum((x / box * m).astype(int), m - 1)
    counts = np.bincount((idx[:, 0] * m + idx[:, 1]) * m + idx[:, 2], minlength=m ** 3)
    mean = counts.mean()
    return {"cells": m ** 3, "dispersion": float(counts.var() / mean), "empty": float((counts == 0).mean()),
            "max_over_mean": float(counts.max() / mean)}


def largest_group(box, x, link_sigma=1.5):
    """The fraction of the molecules in the largest group linked by centre
    distances below `link_sigma` (a drop is one large group; in a dilute
    homogeneous gas the groups stay small)."""
    _, r = pair_distances(box, x)
    adj = r < link_sigma * SIGMA_A
    n = len(x)
    seen = np.zeros(n, bool)
    best = 0
    for start in range(n):
        if seen[start]:
            continue
        stack, size = [start], 0
        seen[start] = True
        while stack:
            i = stack.pop()
            size += 1
            nb = np.nonzero(adj[i] & ~seen)[0]
            seen[nb] = True
            stack.extend(nb.tolist())
        best = max(best, size)
    return best / n


def homogeneity(frames, link_sigma=1.5):
    """Per-frame S(k_min), cell dispersion and largest group, their means
    and their drift (second half less first half of the frames)."""
    rows = []
    for box, x in frames:
        s = structure_factor(box, x)
        c = cell_statistics(box, x)
        rows.append({"S_k1": s[1], "S_k2": s[2], "S_k3": s[3], "S_k4": s[4], "dispersion": c["dispersion"],
                     "empty": c["empty"], "max_over_mean": c["max_over_mean"],
                     "largest_group": largest_group(box, x, link_sigma)})
    out = {}
    if not rows:
        return out, rows
    half = len(rows) // 2
    for key in rows[0]:
        v = np.array([r[key] for r in rows])
        out[key] = float(v.mean())
        out[key + "_max"] = float(v.max())
        out[key + "_drift"] = float(v[half:].mean() - v[:half].mean()) if half else 0.0
    return out, rows


#: The default thresholds of a homogeneous fluid: the mean S over the
#: smallest-k shell, the mean dispersion index of the cell counts, and
#: their drift (an absolute change from the first half of the frames to
#: the second).
THRESHOLDS = {"S_k1": 4.0, "dispersion": 4.0, "S_k1_drift": 1.5}


def is_homogeneous(h, thresholds=None):
    t = dict(THRESHOLDS, **(thresholds or {}))
    if not h:
        return None
    return bool(h["S_k1"] < t["S_k1"] and h["dispersion"] < t["dispersion"]
                and abs(h["S_k1_drift"]) < t["S_k1_drift"])
