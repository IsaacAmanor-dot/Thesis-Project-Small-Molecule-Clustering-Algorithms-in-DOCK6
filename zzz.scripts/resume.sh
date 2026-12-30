#!/bin/bash

set -euo pipefail

cd "$(dirname "$(realpath "$0")")/.."

source 000.configuration.sh

mkdir -p zzz.logs

exec 8>zzz.logs/submission.lock
flock -n 8

RECEIPT=zzz.logs/submission.txt

MODE="${1:-full}"

LIMIT=8

if [[ "$MODE" == "parallel" ]]; then

    test -s "$RECEIPT"
    test ! -s zzz.logs/submission_history.txt

    PREVIOUS=$(cut -d';' -f1 "$RECEIPT")

    "$PYTHON" zzz.scripts/sweep.py verify

    GROUPS_TO_RUN=$(
        "$PYTHON" zzz.scripts/parallel.py "$PREVIOUS"
    )

    LIMIT=7

else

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

    "$PYTHON" zzz.scripts/sweep.py verify

    case "$MODE" in

        pilot)
            ACTION=pilot
            ;;

        full)
            "$PYTHON" zzz.scripts/recovery.py gate
            ACTION=prepare
            ;;

        *)
            exit 2
            ;;

    esac

    GROUPS_TO_RUN=$(
        "$PYTHON" zzz.scripts/recovery.py "$ACTION"
    )

fi

if [[ -z "$GROUPS_TO_RUN" ]]; then
    echo "All experimental pairs are complete."
    exit 0
fi

MAX_ARRAY_TASKS="${SMI_ARRAY_BATCH_SIZE:-60}"

if ! [[ "$MAX_ARRAY_TASKS" =~ ^[1-9][0-9]*$ ]]; then

    echo "ERROR: Invalid array batch size."
    exit 1

fi

TOTAL_GROUPS=$(awk -F, '{print NF}' <<< "$GROUPS_TO_RUN")

GROUPS_TO_RUN=$(cut -d, -f1-"$MAX_ARRAY_TASKS" <<< "$GROUPS_TO_RUN")

SUBMITTED_GROUPS=$(awk -F, '{print NF}' <<< "$GROUPS_TO_RUN")

echo "Remaining array groups: $TOTAL_GROUPS"
echo "Submitting array groups: $SUBMITTED_GROUPS"
echo "Partition: $PARTITION"

JOB_ID=$(sbatch --parsable \
    --array="${GROUPS_TO_RUN}%${LIMIT}" \
    --partition="$PARTITION" \
    --exclude=rn001 \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task="$MPI_RANKS" \
    --exclusive \
    --mem=0 \
    --requeue \
    --time="$WALLTIME" \
    --job-name=SMI_FINAL \
    --chdir="$WORK_ROOT" \
    --output=zzz.logs/sweep_%A_%a.out \
    --error=zzz.logs/sweep_%A_%a.err \
    zzz.scripts/run_sweep.slurm)

if [[ -s "$RECEIPT" ]]; then
    cat "$RECEIPT" >> zzz.logs/submission_history.txt
fi

printf '%s\n' "$JOB_ID" > "$RECEIPT"

echo "Submitted recovery array: $JOB_ID"
echo "Selected array tasks: $GROUPS_TO_RUN"
echo "Excluded node: rn001"
echo "Maximum concurrent nodes for this array: $LIMIT"
