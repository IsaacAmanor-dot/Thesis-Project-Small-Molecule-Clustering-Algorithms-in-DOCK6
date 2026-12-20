#!/bin/bash
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"

source 000.configuration.sh

if [[ $# -lt 2 ]]; then
    echo "Usage: bash 003.submit.sh METHOD CONFIGURATION [all|RANK ...]"
    exit 1
fi

METHOD="$1"
CONFIGURATION="$2"
shift 2

# Use every configured rank when no rank arguments are supplied.
if [[ $# -eq 0 ]] || [[ $# -eq 1 && "$1" == "all" ]]; then
    read -ra RANKS <<< "$PERFORMANCE_RANKS"
else
    RANKS=("$@")
fi

mkdir -p "$LOG_ROOT"

# Prevent simultaneous submissions.
exec 9>"$LOG_ROOT/submission.lock"

if ! flock -n 9; then
    echo "ERROR: Another submission is in progress."
    exit 1
fi

# Prevent submission while an existing benchmark job is active.
if [[ -s "$LOG_ROOT/submission.txt" ]]; then
    OLD_JOB="$(cut -d';' -f1 "$LOG_ROOT/submission.txt")"
    ACTIVE="$(squeue -h -u "$USER" -o '%i')"

    if grep -Fxq "$OLD_JOB" <<< "$ACTIVE"; then
        echo "ERROR: Performance job $OLD_JOB is active."
        echo "Wait for it to finish before submitting another job."
        exit 1
    fi
fi

# Detect direct benchmark execution inside an allocation.
if ! flock -n "$LOG_ROOT/performance.lock" true; then
    echo "ERROR: Another benchmark calculation is active."
    exit 1
fi

if [[ ! -f "$INPUT_ROOT/experiment.json" ]]; then
    echo "ERROR: Benchmark inputs have not been prepared."
    echo "Run python3 001.prepare_benchmark.py first."
    exit 1
fi

PLAN="$(python3 002.run_performance.py --plan \
    "$METHOD" "$CONFIGURATION" "${RANKS[@]}")"

if [[ -z "$PLAN" ]]; then
    echo "All requested MPI calculations are already completed."
    exit 0
fi

echo "Pending calculations:"
printf '%s\n' "$PLAN"

RAW_JOB="$(sbatch --parsable \
    --job-name="$JOB_NAME" \
    --partition="$PARTITION" \
    --nodes=1 --ntasks=1 \
    --cpus-per-task="$CORES_PER_NODE" \
    --exclusive --mem=0 \
    --no-requeue \
    --time="$WALLTIME" \
    --output="$LOG_ROOT/%j.out" \
    --error="$LOG_ROOT/%j.err" \
    002.run_benchmark.slurm \
    "$METHOD" "$CONFIGURATION" "${RANKS[@]}")"

JOB_ID="${RAW_JOB%%;*}"

# Record the specific configurations belonging to this job.
printf '%s;%s;%s;%s\n' \
    "$JOB_ID" "$METHOD" "$CONFIGURATION" "${RANKS[*]}" \
    > "$LOG_ROOT/submission.tmp"

mv "$LOG_ROOT/submission.tmp" "$LOG_ROOT/submission.txt"

echo "Submitted MPI performance job: $JOB_ID"
echo "Method: $METHOD"
echo "Configuration: $CONFIGURATION"
echo "Requested ranks: ${RANKS[*]}"
