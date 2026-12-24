#!/bin/bash

set -euo pipefail

cd "$SLURM_SUBMIT_DIR"

source 000.configuration.sh

python3 003.verify_eds.py --gate

FAILED=0

for TESTSET in $TESTSETS; do

    DIRECTORY="$SWEEP_ROOT/zzz.testset/$TESTSET"

    echo
    echo "Population: $TESTSET"
    echo "Configuration task: $SLURM_ARRAY_TASK_ID"
    echo "Node: $(hostname)"
    echo "Started: $(date)"

    if SLURM_SUBMIT_DIR="$DIRECTORY" \
        bash "$DIRECTORY/002.run_benchmark.slurm"; then

        echo "Completed: $TESTSET"

    else

        echo "Failed: $TESTSET" >&2
        FAILED=1

    fi

done

exit "$FAILED"
