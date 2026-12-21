#!/bin/bash -l
# Follow-up jobs of the Stage 2 pilot campaign, submitted by ./full.sh
# submit-s2 / extend-s2 (or by hand: stage2_next.sh PHASE [ATTEMPT] [ROUND]).
#   pilot N R   after the array of round R (R = 0: the campaign `pilot`, else
#               `pilotrR`): unfinished pilots (time limit, node failure) are
#               resubmitted (up to MAX_ATTEMPTS arrays; they continue from
#               their checkpoints); then the next extension round (up to
#               S2_LAST_ROUND, default MAX_ROUNDS), then finish
#   extend R    round R of stage2.py extend-md (pilots not yet resolved are
#               lengthened, within the per-replica budget): submits the array
#               pilotrR and the check job `pilot 1 R`; nothing to run: finish
#   finish      collect, evaluate the Stage-2 gate (NOT written: gate --write
#               after review), copy the results into pipeline/results/stage2
# Failed runs (exit 3) are never rerun automatically.
set -u
REPO="${PATCHY_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
HERE="$REPO/pipeline/slurm"
source "$HERE/env.sh"
TASKDIR="$PATCHY_RUNS/stage2/tasks"
mkdir -p "$TASKDIR/logs"
# shellcheck disable=SC1091
[ -e "$TASKDIR/launch.env" ] && source "$TASKDIR/launch.env"
MAX_ATTEMPTS=${MAX_ATTEMPTS:-12}  # long pilots span several array jobs
MAX_ROUNDS=${MAX_ROUNDS:-4}
phase=${1:?phase: pilot | extend | finish}
attempt=${2:-1}
round=${3:-0}
cd "$REPO" || exit 1
SBATCH_OPTS=()
[ -n "${PATCHY_ACCOUNT:-}" ] && SBATCH_OPTS+=(--account="$PATCHY_ACCOUNT")
[ -n "${PATCHY_PARTITION:-}" ] && SBATCH_OPTS+=(--partition="$PATCHY_PARTITION")
log() {
    echo "$(date +%FT%T) stage2_next $phase $attempt (round $round): $*" | tee -a "$TASKDIR/launch.log"
}

submit_next() {  # submit_next PHASE ATTEMPT AFTER_JOB ROUND
    sbatch --parsable ${SBATCH_OPTS[@]+"${SBATCH_OPTS[@]}"} --dependency=afterany:"$3" --job-name=patchy_s2_next \
        --time=04:00:00 --ntasks=1 --cpus-per-task=2 --mem-per-cpu=3900M \
        --output="$TASKDIR/logs/next_%j.out" "$HERE/stage2_next.sh" "$1" "$2" "$4"
}

campaign_of() { if [ "$1" -eq 0 ]; then echo pilot; else echo "pilotr$1"; fi; }

finish() {
    python3 pipeline/stage2.py collect || { log "collect failed"; exit 1; }
    python3 pipeline/stage2.py gate | tee "$PATCHY_RUNS/stage2/gate_evaluation.txt"
    local res="$REPO/pipeline/results/stage2" f
    mkdir -p "$res/figures"
    for f in report.md summary.json gate_evaluation.txt; do
        [ -f "$PATCHY_RUNS/stage2/$f" ] && cp "$PATCHY_RUNS/stage2/$f" "$res/"
    done
    cp "$PATCHY_RUNS"/stage2/figures/*.png "$PATCHY_RUNS"/stage2/figures/*.csv "$res/figures/" 2> /dev/null || true
    log "$1: review pipeline/results/stage2/report.md, commit pipeline/results/stage2; write the matrix with ./full.sh gate-s2 --write"
}

extend_round() {
    local r=$1 sb jid nid
    # shellcheck disable=SC2086
    if ! sb=$(python3 pipeline/stage2.py extend-md --campaign "pilotr$r" ${S2_EXTEND_ARGS:-}); then
        finish "pilots resolved or out of budget after round $((r - 1))"
        return
    fi
    jid=$(sbatch --parsable "$sb") || { log "sbatch failed"; exit 1; }
    nid=$(submit_next pilot 1 "$jid" "$r")
    log "extension round $r submitted (job $jid), next check job $nid"
}

case $phase in
    extend)
        extend_round "$round"
        ;;
    finish)
        finish "finished by hand"
        ;;
    pilot)
        campaign=$(campaign_of "$round")
        python3 "$HERE/pending.py" "$TASKDIR/$campaign.tsv"
        state=$?
        if [ $state -eq 10 ]; then
            if [ "$attempt" -ge "$MAX_ATTEMPTS" ]; then
                log "unfinished $campaign pilots after $attempt arrays: stopping; inspect with stage2.py status"
                exit 1
            fi
            sb=$(python3 pipeline/stage2.py rerun "$campaign") || { log "nothing to rerun?"; exit 1; }
            jid=$(sbatch --parsable "$sb") || { log "sbatch failed"; exit 1; }
            nid=$(submit_next pilot $((attempt + 1)) "$jid" "$round")
            log "resubmitted $campaign (job $jid), next check job $nid"
            exit 0
        fi
        [ $state -eq 11 ] && log "some $campaign pilots FAILED (see stage2.py status --resubmit); continuing with the rest"
        if [ "$round" -ge "${S2_LAST_ROUND:-$MAX_ROUNDS}" ]; then
            finish "pilot extension stopped after round $round (the last of this launch): states may be unresolved"
        else
            extend_round $((round + 1))
        fi
        ;;
    *)
        echo "unknown phase $phase" >&2
        exit 1
        ;;
esac
