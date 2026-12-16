"""Reading run outputs and the model database; writing run configurations."""

from __future__ import annotations

import hashlib
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PIPELINE = os.path.dirname(HERE)
REPO = os.path.dirname(PIPELINE)
DB_PATH = os.path.join(PIPELINE, "models", "database.json")
BINARY = os.environ.get("PATCHY_MD", os.path.join(REPO, "target", "release", "patchy_md"))


def load_db(path: str = DB_PATH) -> dict:
    with open(path) as f:
        return json.load(f)


def model(db: dict, model_id: str) -> dict:
    for m in db["models"]:
        if m["id"] == model_id:
            return m
    raise KeyError(model_id)


def series(run_dir: str, name: str):
    """A binary series as (array, columns). Missing file -> (None, None)."""
    meta_path = os.path.join(run_dir, name + ".json")
    bin_path = os.path.join(run_dir, name + ".bin")
    if not os.path.exists(meta_path) or not os.path.exists(bin_path):
        return None, None
    with open(meta_path) as f:
        meta = json.load(f)
    x = np.fromfile(bin_path, dtype="<f8")
    n = meta["ncols"]
    x = x[: (len(x) // n) * n].reshape(-1, n)
    return x, meta["columns"]


def column(x, cols, name):
    return x[:, cols.index(name)]


def read_json(path):
    with open(path) as f:
        return json.load(f)


def status(run_dir: str) -> dict:
    p = os.path.join(run_dir, "status.json")
    if not os.path.exists(p):
        return {"state": "missing"}
    try:
        return read_json(p)
    except Exception as e:  # a torn file cannot happen (atomic writes), but be safe
        return {"state": "unreadable", "message": str(e)}


def run_id(*parts) -> str:
    """Deterministic identifier from the defining parameters."""
    key = "|".join(str(p) for p in parts)
    return key.replace("|", "_").replace("/", "-") if len(key) < 80 else hashlib.sha1(key.encode()).hexdigest()[:16]


def seed_of(*parts) -> int:
    """Independent, deterministic 63-bit seed from the run identity."""
    h = hashlib.sha256("|".join(str(p) for p in parts).encode()).digest()
    return int.from_bytes(h[:8], "little") & ((1 << 63) - 1)


def model_params(m: dict) -> dict:
    p = m["params"]
    return {"eps_b": p["eps_b"], "u_h": p["u_h"], "r_b": p["r_b"], "r_h": p["r_h"], "r_c": p["r_c"],
            "theta_in_deg": p["theta_in_deg"], "theta_out_deg": p["theta_out_deg"]}


def bond_cutoffs(m: dict) -> list:
    """Primary: the PMF barrier top r_t (the K boundary); then the sensitivity set."""
    return [m["rt"], 0.75, 0.80, 0.90, 1.00]


def write_config(path: str, cfg: dict):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(cfg, f, indent=1)
