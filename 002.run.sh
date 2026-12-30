#!/bin/bash

set -eo pipefail

cd "$(dirname "$(realpath "$0")")"
source 000.configuration.sh

case "${1:-submit}" in

    validate)
        "$PYTHON" -m py_compile zzz.scripts/*.py

        for FILE in *.sh zzz.scripts/*.slurm; do
            bash -n "$FILE"
        done

        exit 0
        ;;

    resume)
        exec bash zzz.scripts/resume.sh
        ;;

    submit) ;;

    *)
        echo "Usage: bash 002.run.sh [submit|resume|validate]"
        exit 1
        ;;

esac

mkdir -p zzz.logs

exec 8>zzz.logs/submission.lock
flock -n 8

test ! -s zzz.logs/submission.txt
test "$(wc -l < zzz.inputs/array_groups.tsv)" -eq 90

echo "Verifying prepared experimental assets..."

"$PYTHON" zzz.scripts/sweep.py verify

JOB_ID=$(sbatch --parsable \
    --array=1-90%8 \
    --partition="$PARTITION" \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task="$MPI_RANKS" \
    --exclusive \
    --mem=0 \
    --time="$WALLTIME" \
    --job-name=SMI_500K_1M \
    --chdir="$WORK_ROOT" \
    --output=zzz.logs/sweep_%A_%a.out \
    --error=zzz.logs/sweep_%A_%a.err \
    zzz.scripts/run_sweep.slurm)

printf '%s\n' "$JOB_ID" > zzz.logs/submission.txt

echo "Submitted: $JOB_ID"
echo "Array tasks: 90"
echo "Calculations: 220 scheduled; 20 excluded"
echo "Maximum concurrent nodes: 8"
