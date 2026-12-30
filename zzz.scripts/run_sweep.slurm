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


# Check the runtime on the allocated compute node.

echo "MPI runtime preflight: $(hostname)"

for PROGRAM in \
    "$MPI_HOME/bin/mpiexec" \
    "$WORK_ROOT/zzz.executables/dock6.mpi" \
    "$WORK_ROOT/zzz.executables/dock6.serial"
do

    test -x "$PROGRAM"

    DEPENDENCIES=$(ldd "$PROGRAM")
    printf '%s\n' "$DEPENDENCIES"

    if grep -q "not found" <<< "$DEPENDENCIES"; then
        echo "ERROR: Unresolved runtime dependency." >&2
        exit 1
    fi

done

timeout 120 "$MPI_HOME/bin/mpiexec" \
    -launcher fork \
    -hosts "$(hostname -s)" \
    -bind-to none \
    -n "$MPI_RANKS" \
    /bin/true

echo "PASS: MPI launcher preflight."

# Prevent overlapping execution of the same array group.

exec 9>"zzz.logs/group_${SLURM_ARRAY_TASK_ID}.lock"
flock -n 9

exec "$PYTHON" -u zzz.scripts/recovery.py \
    run "$SLURM_ARRAY_TASK_ID"
