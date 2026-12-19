#!/bin/bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source 000.configuration.sh

# Creation and verification are safe to call again before submission.
python3 001.prepare_benchmark.py
mkdir -p "$LOG_ROOT"

exec 9>"$LOG_ROOT/submission.lock"
flock -n 9

# Do not submit a second array while the first remains queued or running.
if [[ -s "$LOG_ROOT/submission.txt" ]]; then
    OLD_JOB="$(cut -d';' -f1 "$LOG_ROOT/submission.txt")"
    ACTIVE="$(squeue -h -r -u "$USER" -o '%i')"
    if grep -Eq "^(${OLD_JOB})(_|$)" <<< "$ACTIVE"; then
        echo "ERROR: Benchmark array $OLD_JOB is active."
        exit 1
    fi
fi

JOB_ID="$(sbatch --parsable \
    --job-name="$JOB_NAME" \
    --partition="$PARTITION" \
    --array="1-7%${MAX_NODES}" \
    --nodes=1 --ntasks=1 \
    --cpus-per-task="$CORES_PER_NODE" \
    --exclusive --mem=0 \
    --time="$WALLTIME" \
    --output="$LOG_ROOT/%A_%a.out" \
    --error="$LOG_ROOT/%A_%a.err" \
    002.run_benchmark.slurm)"

printf '%s\n' "$JOB_ID" > "$LOG_ROOT/submission.txt"
echo "Submitted benchmark array: $JOB_ID"
