#!/bin/bash
set -eo pipefail

# Support both direct execution inside an allocation and sbatch.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ -f "$SCRIPT_DIR/000.configuration.sh" ]]; then
    cd "$SCRIPT_DIR"
else
    cd "${SLURM_SUBMIT_DIR:?}"
fi

source 000.configuration.sh

module purge
unset LD_LIBRARY_PATH LD_RUN_PATH LIBRARY_PATH MPI_HOME
module load "$GCC_MODULE"
module load "$MPI_MODULE"
hash -r

export MPI_HOME="$(dirname "$(dirname "$(command -v mpicxx)")")"
export MPLBACKEND=Agg

mkdir -p "$LOG_ROOT"

exec 9>"$LOG_ROOT/performance.lock"
flock -n 9

python3 -u 002.run_performance.py "$@"
