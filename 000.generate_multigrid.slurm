#!/bin/bash
#SBATCH --job-name=1O86_MultiGrid
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1

set -eo pipefail

cd "${SLURM_SUBMIT_DIR}"
source 000.configuration.sh

module purge
unset LD_LIBRARY_PATH LD_RUN_PATH LIBRARY_PATH MPI_HOME
module load "$GCC_MODULE"

python3 -u 000.prepare_multigrid.py generate
