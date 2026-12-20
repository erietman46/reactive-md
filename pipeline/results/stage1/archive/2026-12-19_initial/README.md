# First DelftBlue Stage 1 campaign (archived 2026-12-20)

The results of the first Stage 1 campaign on DelftBlue (commit 011d6b5,
"Stage 1 results from DelftBlue"), copied here unchanged before the
validation criteria were revised. `gate_evaluation.txt` is the evaluation
with the original single criterion (approved 5, rejected 43; common
dt* = 5e-5).

The revised criteria and every change are documented in
`../../validation_report.md` (section "Changes to the validation
criteria") once `stage1.py gate` has been run on the extended campaign, and
in `pipeline/IMPLEMENTATION_REPORT.md`. The MC runs of this campaign are not
discarded: the extension continues them from their checkpoints, so their
samples are the first part of the extended runs.
