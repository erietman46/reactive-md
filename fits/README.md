# Fits of the retired Anchor model

These directories hold the fits of the former `Anchor` potential (a
core-patch Lennard-Jones whose size and depth switch with the patch
distance), which the code no longer implements. They are kept for the
record only.

The current model is `PatchyLJ` (two-bead rods with a Lennard-Jones core
and one switched bonding patch; see [docs/molecules.md](../docs/molecules.md)).
Its 190 toy models are in `models/patchy_lj/` and compiled into the
code; `scripts/patchylj_model.py` turns any of them into an input.
