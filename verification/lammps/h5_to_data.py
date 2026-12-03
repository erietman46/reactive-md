"""Write the final state of an `mc` run of rigid molecules as a LAMMPS
data file (atom_style bond, units real):

    python h5_to_data.py input.json output.h5 state.data

Atoms 1..N are the cores (type 1) and N+1..2N the patches (type 2), the
order of the `mc` trajectory; molecule i is the bond (i, N+i). A patch
is its core plus the bond vector, wrapped into the box with its own
image flags, so the unwrapped sites are those of `mc`. Every number is
written with 17 significant digits, which LAMMPS reads back exactly.
"""

import sys

import numpy as np

from common import final_state, model


def wrap(x, length):
    """Positions `x` wrapped into [0, L) and their image counts."""
    image = np.floor(x / length).astype(int)
    return x - image * length, image


def write_data(input_json, h5_path, data_path):
    m = model(input_json)
    s = final_state(h5_path)
    n = len(s["cores"])
    patches, patch_images = wrap(s["cores"] + s["bonds"], s["length"])
    positions = np.vstack([s["cores"], patches])
    images = np.vstack([s["images"], s["images"] + patch_images])
    velocities = np.vstack([s["core_velocities"], s["patch_velocities"]])
    ids = np.arange(1, 2 * n + 1)
    molecules = np.concatenate([np.arange(1, n + 1)] * 2)
    types = np.repeat([1, 2], n)

    g = "{:.17g}".format
    lines = [
        f"rigid two-site molecules from {h5_path}",
        "",
        f"{2 * n} atoms",
        f"{n} bonds",
        "2 atom types",
        "1 bond types",
        "",
    ]
    lines += [f"0 {g(l)} {a}lo {a}hi" for l, a in zip(s["length"], "xyz")]
    lines += ["", "Masses", "", f"1 {g(m['core_mass'])}", f"2 {g(m['patch_mass'])}"]
    lines += ["", "Atoms # bond", ""]
    for i in range(2 * n):
        x = " ".join(map(g, positions[i]))
        img = " ".join(map(str, images[i]))
        lines.append(f"{ids[i]} {molecules[i]} {types[i]} {x} {img}")
    lines += ["", "Velocities", ""]
    lines += [f"{ids[i]} " + " ".join(map(g, velocities[i])) for i in range(2 * n)]
    lines += ["", "Bonds", ""]
    lines += [f"{i + 1} 1 {i + 1} {n + i + 1}" for i in range(n)]
    with open(data_path, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    write_data(*sys.argv[1:])
