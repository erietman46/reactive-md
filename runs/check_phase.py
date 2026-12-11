#!/usr/bin/env python3
"""Is each final configuration one uniform fluid, or a liquid drop plus vapour?

    python3 check_phase.py $RUNS_ROOT/patchylj/stage1-grid

For every coordnew.xyz under the folder it prints:
  empty   the fraction of empty cells when the box is cut into 4x4x4 cells
          (a uniform fluid has almost none; a drop leaves most cells empty);
  disp    variance / mean of the cell counts (about 1 or a few for a uniform
          fluid; far above 10 for a drop or a bubble);
  biggest the share of atoms in the largest group of atoms closer than 1.25
          sigma (4.7 A) to each other (a drop gives a large connected group
          even in the dilute box).
Needs only numpy.
"""
import re
import sys
from pathlib import Path

import numpy as np

CUT = 1.25 * 3.727  # A


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0].split()[0])
    lat = re.search(r'Lattice="([^"]+)"', lines[1])
    cell = [float(v) for v in lat.group(1).split()]
    box = np.array([cell[0], cell[4], cell[8]])
    pos = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2:2 + n]])
    return box, pos % box


def largest_group(box, pos):
    n = len(pos)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(n - 1):
        d = pos[i + 1:] - pos[i]
        d -= box * np.round(d / box)
        for j in np.nonzero((d * d).sum(1) < CUT * CUT)[0] + i + 1:
            a, b = find(i), find(int(j))
            if a != b:
                parent[a] = b
    roots = np.array([find(i) for i in range(n)])
    return np.bincount(roots).max() / n


def main(root):
    files = sorted(Path(root).rglob("coordnew.xyz"))
    if not files:
        sys.exit(f"no coordnew.xyz under {root}")
    print(f"{'run':60s} {'empty':>6s} {'disp':>6s} {'biggest':>8s}")
    for f in files:
        box, pos = read_xyz(f)
        idx = np.floor(pos / box * 4).astype(int).clip(0, 3)
        counts = np.bincount(idx[:, 0] * 16 + idx[:, 1] * 4 + idx[:, 2], minlength=64)
        empty = (counts == 0).mean()
        disp = counts.var() / counts.mean()
        name = str(f.parent.relative_to(root))
        print(f"{name:60s} {empty:6.2f} {disp:6.1f} {largest_group(box, pos):8.2f}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
