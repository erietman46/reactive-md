# Fits of the retired Anchor model

These directories hold the fits of the former `Anchor` potential (a
core-patch Lennard-Jones whose size and depth switch with the patch
distance), which the code no longer implements. They are kept for the
record only.

The current model is `KickAnchored` (two-bead rods with an on-axis
controlled-barrier axis profile; see [docs/molecules.md](../docs/molecules.md)).
Its NO2 knots and the 190 toy models are in `models/controlled_barrier/`
and compiled into the code; `scripts/kickanchored_model.py` turns any of
them, or your own knots, into an input.
