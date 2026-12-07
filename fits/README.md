# Fits of the retired Anchor model

These directories hold the fits of the former `Anchor` potential (a
core-patch Lennard-Jones whose size and depth switch with the patch
distance), which the code no longer implements. They are kept for the
record only.

The current model is `KickAnchored` (two-bead rods with an on-axis
KickQuintic double well; see [docs/molecules.md](../docs/molecules.md)).
Its parameters come from the model note (NO2, Table 1) and from the toy
model generator, whose database is `models/generator/seeds.json`;
`scripts/kickanchored_model.py` turns either into an input.
