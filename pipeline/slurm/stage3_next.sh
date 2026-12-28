#!/bin/bash -l
# Follow-up jobs of the Stage-3 production (scope A), submitted by ./full.sh
# submit-s3 / extend-s3 (or by hand: stage3_next.sh PHASE_STEP P [ATTEMPT] [ROUND]).
#   run P A R     after the array of round R of phase P (campaign p1 for
#                 P = 1, R = 0, the prepare step; else pPrR): unfinished runs
#                 (time limit, node failure) are resubmitted, up to
#                 MAX_ATTEMPTS arrays (they continue from their checkpoints);
#                 then round R + 1 of phase P (up to MAX_ROUNDS), then finish
#   extend P R    round R of phase P: stage3.py extend (states that miss the
#                 phase targets are lengthened on every replica, within the
#                 per-replica cap); submits the array pPrR and the check job
#                 `run P 1 R`; nothing to run: finish
#   finish P      collect; the report goes to pipeline/results/stage3/phaseP.
#                 The chain STOPS after phase 1 for review (./full.sh extend-s3 2
#                 starts phase 2), unless S3_AUTO_PHASE2=1.
# Failed runs (exit 3) are never rerun automatically. S3_ARGS adds arguments to
# stage3.py extend / collect (local tests of the chain).
set -u
REPO="${PATCHY_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
HERE="$REPO/pipeline/slurm"
source "$HERE/env.sh"
TASKDIR="$PATCHY_RUNS/stage3/tasks"
mkdir -p "$TASKDIR/logs"
# shellcheck disable=SC1091
[ -e "$TASKDIR/launch.env" ] && source "$TASKDIR/launch.env"
MAX_ATTEMPTS=${MAX_ATTEMPTS:-12}
MAX_ROUNDS=${MAX_ROUNDS:-4}  # = CRITERIA3 max_rounds_per_phase
step=${1:?step: run | extend | finish}
phase=${2:?phase: 1 | 2}
attempt=${3:-1}
round=${4:-0}
[ "$step" = extend ] && round=${3:-1}
cd "$REPO" || exit 1
SBATCH_OPTS=()
[ -n "${PATCHY_ACCOUNT:-}" ] && SBATCH_OPTS+=(--account="$PATCHY_ACCOUNT")
[ -n "${PATCHY_PARTITION:-}" ] && SBATCH_OPTS+=(--partition="$PATCHY_PARTITION")
log() {
    echo "$(date +%FT%T) stage3_next $step phase $phase (attempt $attempt, round $round): $*" | tee -a "$TASKDIR/launch.log"
}

submit_next() {  # submit_next STEP PHASE ATTEMPT AFTER_JOB ROUND
    sbatch --parsable ${SBATCH_OPTS[@]+"${SBATCH_OPTS[@]}"} --dependency=afterany:"$4" --job-name=patchy_s3_next \
        --time=04:00:00 --ntasks=1 --cpus-per-task=2 --mem-per-cpu=3900M \
        --output="$TASKDIR/logs/next_%j.out" "$HERE/stage3_next.sh" "$1" "$2" "$3" "$5"
}

campaign_of() {  # campaign_of PHASE ROUND
    if [ "$1" -eq 1 ] && [ "$2" -eq 0 ]; then echo p1; else echo "p$1r$2"; fi
}

finish() {
    # shellcheck disable=SC2086
    python3 pipeline/stage3.py collect ${S3_ARGS:-} || { log "collect failed"; exit 1; }
    local res="$REPO/pipeline/results/stage3/phase$phase" f
    mkdir -p "$res"
    for f in report.md summary.json; do
        [ -f "$PATCHY_RUNS/stage3/$f" ] && cp "$PATCHY_RUNS/stage3/$f" "$res/"
    done
    if [ "$phase" -eq 1 ] && [ "${S3_AUTO_PHASE2:-0}" = 1 ]; then
        log "$1: phase 1 finished; S3_AUTO_PHASE2=1: starting phase 2"
        phase=2
        extend_round 1
        return
    fi
    log "$1: review pipeline/results/stage3/phase$phase/report.md and commit it" \
        "$([ "$phase" -eq 1 ] && echo '; then ./full.sh extend-s3 2 starts phase 2')"
}

extend_round() {
    local r=$1 sb jid nid
    round=$r
    # shellcheck disable=SC2086
    if ! sb=$(python3 pipeline/stage3.py extend --phase "$phase" --campaign "$(campaign_of "$phase" "$r")" ${S3_ARGS:-}); then
        finish "phase $phase met or out of budget after round $((r - 1))"
        return
    fi
    jid=$(sbatch --parsable "$sb") || { log "sbatch failed"; exit 1; }
    nid=$(submit_next run "$phase" 1 "$jid" "$r")
    log "phase $phase round $r submitted (job $jid), next check job $nid"
}

case $step in
    extend)
        extend_round "$round"
        ;;
    finish)
        finish "finished by hand"
        ;;
    run)
        campaign=$(campaign_of "$phase" "$round")
        python3 "$HERE/pending.py" "$TASKDIR/$campaign.tsv"
        state=$?
        if [ $state -eq 10 ]; then
            if [ "$attempt" -ge "$MAX_ATTEMPTS" ]; then
                log "unfinished $campaign runs after $attempt arrays: stopping; inspect with stage3.py status"
                exit 1
            fi
            sb=$(python3 pipeline/stage3.py rerun "$campaign") || { log "nothing to rerun?"; exit 1; }
            jid=$(sbatch --parsable "$sb") || { log "sbatch failed"; exit 1; }
            nid=$(submit_next run "$phase" $((attempt + 1)) "$jid" "$round")
            log "resubmitted $campaign (job $jid), next check job $nid"
            exit 0
        fi
        [ $state -eq 11 ] && log "some $campaign runs FAILED (see stage3.py status --resubmit); continuing with the rest"
        if [ "$round" -ge "$MAX_ROUNDS" ]; then
            finish "phase $phase stopped after round $round (the last): some states may miss the targets"
        else
            extend_round $((round + 1))
        fi
        ;;
    *)
        echo "unknown step $step" >&2
        exit 1
        ;;
esac
