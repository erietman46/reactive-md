#!/bin/bash -l
# Follow-up jobs of Stage 1, submitted by launch_stage1.sh (never by hand
# needed, but it can be run by hand: stage1_next.sh PHASE [ATTEMPT]).
#   verify          the local test suites (stage1.py verify): the MC array
#                   depends on this job succeeding
#   mc N            after the MC array: unfinished runs (time limit, node
#                   failure) are resubmitted (up to MAX_ATTEMPTS arrays, they
#                   continue from their checkpoints); once all are finished:
#                   collect, prepare the time-step scans, submit them
#   timestep N      after the scans: resubmit interrupted ones, then collect
#                   and EVALUATE the gate (it is not written: gate --write is
#                   a decision for the person reviewing the report)
# Failed runs (exit 3: a blown-up step) are never rerun automatically; they
# are listed in the task directory's *_failed.tsv by `stage1.py status --resubmit`.
set -u
REPO="${PATCHY_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
HERE="$REPO/pipeline/slurm"
source "$HERE/env.sh"
TASKDIR="$PATCHY_RUNS/stage1/tasks"
# shellcheck disable=SC1091
[ -e "$TASKDIR/launch.env" ] && source "$TASKDIR/launch.env"
MAX_ATTEMPTS=${MAX_ATTEMPTS:-3}
phase=${1:?phase: verify | mc | timestep}
attempt=${2:-1}
cd "$REPO" || exit 1
SBATCH_OPTS=()
[ -n "${PATCHY_ACCOUNT:-}" ] && SBATCH_OPTS+=(--account="$PATCHY_ACCOUNT")
[ -n "${PATCHY_PARTITION:-}" ] && SBATCH_OPTS+=(--partition="$PATCHY_PARTITION")
log() { echo "$(date +%FT%T) stage1_next $phase $attempt: $*" | tee -a "$TASKDIR/launch.log"; }

submit_next() {  # submit_next PHASE ATTEMPT AFTER_JOB
    sbatch --parsable ${SBATCH_OPTS[@]+"${SBATCH_OPTS[@]}"} --dependency=afterany:"$3" --job-name=patchy_s1_next \
        --time=04:00:00 --ntasks=1 --cpus-per-task=1 --mem-per-cpu=3900M \
        --output="$TASKDIR/logs/next_%j.out" "$HERE/stage1_next.sh" "$1" "$2"
}

verified() {
    python3 - "$PATCHY_RUNS/stage1/verification.json" << 'EOF'
import json, sys
try:
    v = json.load(open(sys.argv[1]))
except Exception:
    sys.exit(1)
sys.exit(0 if v["suites"] and all(s["returncode"] == 0 for s in v["suites"].values()) else 1)
EOF
}

case $phase in
    verify)
        python3 pipeline/stage1.py verify
        code=$?
        log "verification exit code $code"
        exit $code
        ;;
    mc | timestep)
        if ! verified; then
            log "the verification did not pass ($PATCHY_RUNS/stage1/verification.json): stopping"
            exit 1
        fi
        campaign=$phase
        python3 "$HERE/pending.py" "$TASKDIR/$campaign.tsv"
        state=$?
        if [ $state -eq 10 ]; then
            if [ "$attempt" -ge "$MAX_ATTEMPTS" ]; then
                log "unfinished $campaign runs after $attempt arrays: stopping; inspect with stage1.py status"
                exit 1
            fi
            # an array of only the unfinished runs (they continue: MC from its
            # checkpoint, a scan after its last finished sub-run)
            sb=$(python3 pipeline/stage1.py rerun "$campaign") || { log "nothing to rerun?"; exit 1; }
            jid=$(sbatch --parsable "$sb") || { log "sbatch failed"; exit 1; }
            nid=$(submit_next "$phase" $((attempt + 1)) "$jid")
            log "resubmitted $campaign (job $jid), next check job $nid"
            exit 0
        fi
        [ $state -eq 11 ] && log "some $campaign runs FAILED (see stage1.py status --resubmit); continuing with the rest"
        if [ "$phase" = mc ]; then
            python3 pipeline/stage1.py collect || { log "collect failed"; exit 1; }
            # shellcheck disable=SC2086
            python3 pipeline/stage1.py prepare-timestep ${TIMESTEP_ARGS:-} || { log "prepare-timestep failed"; exit 1; }
            jid=$(sbatch --parsable "$TASKDIR/timestep.sbatch") || { log "sbatch failed"; exit 1; }
            nid=$(submit_next timestep 1 "$jid")
            log "MC collected; time-step scans submitted (job $jid), next check job $nid"
        else
            python3 pipeline/stage1.py collect || { log "collect failed"; exit 1; }
            python3 pipeline/stage1.py gate | tee "$PATCHY_RUNS/stage1/gate_evaluation.txt"
            # the small outputs into the repository (scratch is cleaned): commit them
            res="$REPO/pipeline/results/stage1"
            mkdir -p "$res/figures"
            for f in report.md summary.json verification.json gate_evaluation.txt; do
                [ -f "$PATCHY_RUNS/stage1/$f" ] && cp "$PATCHY_RUNS/stage1/$f" "$res/"
            done
            cp "$PATCHY_RUNS"/stage1/figures/*.png "$PATCHY_RUNS"/stage1/figures/*.csv "$res/figures/" 2> /dev/null || true
            log "Stage 1 finished: review pipeline/results/stage1/report.md and gate_evaluation.txt, then: ./full.sh gate-s1 --write"
        fi
        ;;
    *)
        echo "unknown phase $phase" >&2
        exit 1
        ;;
esac
