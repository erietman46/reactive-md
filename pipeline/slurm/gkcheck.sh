#!/bin/bash -l
# The read-only Green-Kubo / Einstein-Helfand check (pipeline/gk_check.py) as a
# batch job, submitted by ./full.sh helfand-s3. Reads the Stage-3 production
# runs, writes only under pipeline/results/stage3/ (the --out directory);
# touches no run, criterion or job of the campaign.
set -u
REPO="${PATCHY_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# shellcheck disable=SC1091
source "$REPO/pipeline/slurm/env.sh"
cd "$REPO" || exit 1
python3 pipeline/gk_check.py "$@"
