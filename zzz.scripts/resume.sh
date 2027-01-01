#!/bin/bash

set -euo pipefail

cd "$(dirname "$(realpath "$0")")/.."

source 000.configuration.sh

mkdir -p zzz.logs

exec 8>zzz.logs/submission.lock
flock -n 8

RECEIPT=zzz.logs/submission.txt

QUEUE=$(squeue -h -r -u "$USER" -o "%i")

for RECEIPT_FILE in "$RECEIPT" zzz.logs/submission_history.txt; do

    [[ -s "$RECEIPT_FILE" ]] || continue

    while IFS= read -r LINE; do

        PREVIOUS="${LINE%%;*}"

        if awk -v id="$PREVIOUS" \
            '$1 == id || index($1,id "_") == 1 {found=1}
             END {exit !found}' <<< "$QUEUE"
        then
            echo "ERROR: Previous array $PREVIOUS is still active."
            exit 1
        fi

    done < "$RECEIPT_FILE"

done

test "$(wc -l < zzz.inputs/array_groups.tsv)" -eq 18

"$PYTHON" zzz.scripts/sweep.py verify

GROUPS_TO_RUN=$(
    "$PYTHON" zzz.scripts/recovery.py prepare
)

if [[ -z "$GROUPS_TO_RUN" ]]; then
    echo "All stress-test calculations are complete."
    exit 0
fi

if [[ "$GROUPS_TO_RUN" == "$(seq -s, 1 18)" ]]; then
    GROUPS_TO_RUN="1-18"
fi

JOB_ID=$(sbatch --parsable \
    --array="${GROUPS_TO_RUN}%8" \
    --partition="$PARTITION" \
    --exclude=rn001 \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task="$MPI_RANKS" \
    --exclusive \
    --mem=0 \
    --requeue \
    --time="$WALLTIME" \
    --job-name=SMI_STRESS \
    --chdir="$WORK_ROOT" \
    --output=zzz.logs/sweep_%A_%a.out \
    --error=zzz.logs/sweep_%A_%a.err \
    zzz.scripts/run_sweep.slurm)

if [[ -s "$RECEIPT" ]]; then
    cat "$RECEIPT" >> zzz.logs/submission_history.txt
fi

printf '%s\n' "$JOB_ID" > "$RECEIPT"

echo "Submitted benchmark array: $JOB_ID"
echo "Selected array tasks: $GROUPS_TO_RUN"
echo "Excluded node: rn001"
echo "Maximum concurrent nodes: 8"
