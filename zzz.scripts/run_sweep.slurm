#!/bin/bash -l

set -eo pipefail

cd "$SLURM_SUBMIT_DIR"
source 000.configuration.sh

module purge
unset LD_LIBRARY_PATH LD_RUN_PATH LIBRARY_PATH MPI_HOME

module load "$GCC_MODULE"
module load "$MPI_MODULE"

export MPI_HOME="/gpfs/software/mpich-3.4.2"
export LD_LIBRARY_PATH="$MPI_RUNTIME"
export PATH="$MPI_HOME/bin:$PATH"

unset SMI_MPI_RESULT_EXCHANGE

hash -r

exec 9>"zzz.logs/group_${SLURM_ARRAY_TASK_ID}.lock"
flock -n 9

read -ra TASKS <<< "$(sed -n "${SLURM_ARRAY_TASK_ID}p" \
    zzz.inputs/array_groups.tsv)"

[[ "${#TASKS[@]}" -eq 2 || "${#TASKS[@]}" -eq 4 ]]

FAILED=0

for TASK in "${TASKS[@]}"; do

    echo "Calculation: $TASK"
    echo "Node: $(hostname)"
    echo "Started: $(date)"

    if "$PYTHON" -u zzz.scripts/sweep.py run "$TASK"; then
        echo "Completed: $TASK"
    else
        echo "Failed: $TASK" >&2
        FAILED=1
    fi

done

exit "$FAILED"
