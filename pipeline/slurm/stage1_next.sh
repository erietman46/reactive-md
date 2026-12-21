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
#   extend R        round R of the MC extension (stage1.py extend-mc: runs
#                   with < 200 effective samples, replicas for precision,
#                   the finite-size series): submits the array mc2rR and the
#                   check job `mc2 1 R`; nothing to run: finish
#   mc2 N R         after the array of round R: resubmit unfinished runs,
#                   then the next round (up to EXTEND_LAST_ROUND, default
#                   MAX_ROUNDS; ./full.sh extend-s1 sets it), then finish:
#                   collect, evaluate the gate, copy the results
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
MAX_ROUNDS=${MAX_ROUNDS:-4}
phase=${1:?phase: verify | mc | timestep | extend | mc2}
attempt=${2:-1}
round=${3:-1}
cd "$REPO" || exit 1
SBATCH_OPTS=()
[ -n "${PATCHY_ACCOUNT:-}" ] && SBATCH_OPTS+=(--account="$PATCHY_ACCOUNT")
[ -n "${PATCHY_PARTITION:-}" ] && SBATCH_OPTS+=(--partition="$PATCHY_PARTITION")
log() {
    local tag="$phase $attempt"
    [ "$phase" = mc2 ] && tag="$tag (round $round)"
    echo "$(date +%FT%T) stage1_next $tag: $*" | tee -a "$TASKDIR/launch.log"
}

submit_next() {  # submit_next PHASE ATTEMPT AFTER_JOB [ROUND]
    sbatch --parsable ${SBATCH_OPTS[@]+"${SBATCH_OPTS[@]}"} --dependency=afterany:"$3" --job-name=patchy_s1_next \
        --time=04:00:00 --ntasks=1 --cpus-per-task=1 --mem-per-cpu=3900M \
        --output="$TASKDIR/logs/next_%j.out" "$HERE/stage1_next.sh" "$1" "$2" ${4:+"$4"}
}

# collect, evaluate the gate (not written) and copy the small outputs into
# the repository (scratch is cleaned): the person commits them
finish() {
    python3 pipeline/stage1.py collect || { log "collect failed"; exit 1; }
    python3 pipeline/stage1.py gate --density-policy common | tee "$PATCHY_RUNS/stage1/gate_evaluation.txt"
    local res="$REPO/pipeline/results/stage1" f
    mkdir -p "$res/figures"
    for f in report.md summary.json verification.json gate_evaluation.txt validation_report.md validation.json \
        equilibrium_reference.json; do
        [ -f "$PATCHY_RUNS/stage1/$f" ] && cp "$PATCHY_RUNS/stage1/$f" "$res/"
    done
    cp "$PATCHY_RUNS"/stage1/figures/*.png "$PATCHY_RUNS"/stage1/figures/*.csv "$res/figures/" 2> /dev/null || true
    log "$1: review pipeline/results/stage1/validation_report.md, commit pipeline/results/stage1; approve with ./full.sh gate-s1 --density-policy common --write"
}

# round R of the MC extension: submit its array and the check job, or finish
extend_round() {
    local r=$1 sb jid nid
    # shellcheck disable=SC2086
    if ! sb=$(python3 pipeline/stage1.py extend-mc --campaign "mc2r$r" ${EXTEND_ARGS:-}); then
        finish "MC extension complete after round $((r - 1))"
        return
    fi
    jid=$(sbatch --parsable "$sb") || { log "sbatch failed"; exit 1; }
    nid=$(submit_next mc2 1 "$jid" "$r")
    log "extension round $r submitted (job $jid), next check job $nid"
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
    extend)
        if ! verified; then
            log "the verification did not pass ($PATCHY_RUNS/stage1/verification.json): stopping"
            exit 1
        fi
        extend_round "$attempt"
        ;;
    mc | timestep | mc2)
        if ! verified; then
            log "the verification did not pass ($PATCHY_RUNS/stage1/verification.json): stopping"
            exit 1
        fi
        campaign=$phase
        [ "$phase" = mc2 ] && campaign="mc2r$round"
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
            nid=$(submit_next "$phase" $((attempt + 1)) "$jid" "$([ "$phase" = mc2 ] && echo "$round")")
            log "resubmitted $campaign (job $jid), next check job $nid"
            exit 0
        fi
        [ $state -eq 11 ] && log "some $campaign runs FAILED (see stage1.py status --resubmit); continuing with the rest"
        if [ "$phase" = mc2 ]; then
            if [ "$round" -ge "${EXTEND_LAST_ROUND:-$MAX_ROUNDS}" ]; then
                finish "MC extension stopped after round $round (the last of this launch): runs may still be below target"
            else
                extend_round $((round + 1))
            fi
        elif [ "$phase" = mc ]; then
            python3 pipeline/stage1.py collect || { log "collect failed"; exit 1; }
            # shellcheck disable=SC2086
            python3 pipeline/stage1.py prepare-timestep ${TIMESTEP_ARGS:-} || { log "prepare-timestep failed"; exit 1; }
            jid=$(sbatch --parsable "$TASKDIR/timestep.sbatch") || { log "sbatch failed"; exit 1; }
            nid=$(submit_next timestep 1 "$jid")
            log "MC collected; time-step scans submitted (job $jid), next check job $nid"
        else
            finish "Stage 1 finished"
        fi
        ;;
    *)
        echo "unknown phase $phase" >&2
        exit 1
        ;;
esac
