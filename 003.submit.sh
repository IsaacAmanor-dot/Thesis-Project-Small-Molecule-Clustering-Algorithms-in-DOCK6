#!/bin/bash
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"

source 000.configuration.sh

if [[ $# -lt 3 ]]; then
    echo "Usage: bash 003.submit.sh METHOD CONFIGURATION RANK [RANK ...]"
    exit 1
fi

python3 002.run_performance.py --plan "$@"

mkdir -p "$LOG_ROOT"

exec 9>"$LOG_ROOT/submission.lock"
flock -n 9

if [[ -s "$LOG_ROOT/submission.txt" ]]; then

    OLD_JOB="$(cut -d';' -f1 "$LOG_ROOT/submission.txt")"

    ACTIVE="$(squeue -h -u "$USER" -o '%i')"

    if grep -Fxq "$OLD_JOB" <<< "$ACTIVE"; then
        echo "ERROR: Performance job $OLD_JOB is active."
        exit 1
    fi
fi

JOB_ID="$(sbatch --parsable \
    --job-name="$JOB_NAME" \
    --partition="$PARTITION" \
    --nodes=1 --ntasks=1 \
    --cpus-per-task="$CORES_PER_NODE" \
    --exclusive --mem=0 \
    --no-requeue \
    --time="$WALLTIME" \
    --output="$LOG_ROOT/%j.out" \
    --error="$LOG_ROOT/%j.err" \
    002.run_benchmark.slurm "$@")"

printf '%s\n' "$JOB_ID" > "$LOG_ROOT/submission.txt"

echo "Submitted MPI performance job: $JOB_ID"
