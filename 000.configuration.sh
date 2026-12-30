#!/bin/bash

export WORK_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

export PROJECT_ROOT="/gpfs/projects/rizzo/iamanor/DOCK6_Development/Similarity_Island"

export THESIS_ROOT="/gpfs/scratch/iamanor/Thesis_Projects/001_Similarity_Islands"

export OLD_RUN="$THESIS_ROOT/001_24_12_2026_Parameter_Sweep"

export BUILD_ROOT="$PROJECT_ROOT/014_SMI_EDS_Output_Optimization/zzz.build/production_4a109592"

export DOCK_BIN="$BUILD_ROOT/executables/dock6.mpi"
export DOCK_SERIAL="$BUILD_ROOT/executables/dock6.serial"

export SYSTEM="1O86"
export TESTSETS="10k 100k 500k 1M"
export PAIRED_TESTSETS="10k"
export PREVIOUS_RUN="$THESIS_ROOT/005_29_12_2026_100k_Four_Way_MPI_EDS_Benchmark/Thesis-Project-Small-Molecule-Clustering-Algorithms-in-DOCK6"

export LARGE_RUN="$THESIS_ROOT/006_29_12_2026_Large_Scale_MPI_EDS_Benchmark/Thesis-Project-Small-Molecule-Clustering-Algorithms-in-DOCK6"

export SMI_OUTPUT_THREADS=8

export PARTITION="rn-long-40core"
export WALLTIME="8-08:00:00"
# Maximum aggregate application time per array group: 192 hours.
export CASE_TIMEOUT_10K=21600
export CASE_TIMEOUT_100K=43200

export CASE_TIMEOUT_500K_DEDICATED_ON=86400
export CASE_TIMEOUT_500K_DEDICATED_OFF=388800
export CASE_TIMEOUT_500K_SHARED_ON=43200
export CASE_TIMEOUT_500K_SHARED_OFF=86400

export CASE_TIMEOUT_1M_DEDICATED_ON=172800
export CASE_TIMEOUT_1M_DEDICATED_OFF=518400
export CASE_TIMEOUT_1M_SHARED_ON=86400
export CASE_TIMEOUT_1M_SHARED_OFF=259200

export MPI_RANKS=40

export GCC_MODULE="gcc/13.2.0"
export MPI_MODULE="mpich/gcc/3.4.2"

export MPI_HOME="/gpfs/software/mpich-3.4.2"

export MPI_RUNTIME="/gpfs/software/gcc/13.2.0/lib64:$MPI_HOME/lib:/gpfs/software/ucx/1.8.1/lib:/gpfs/software/numactl-2.0.11/lib"

export PATH="/cm/shared/apps/slurm/current/bin:$PATH"

export OMP_NUM_THREADS=1
export PYTHON="${PYTHON:-python3}"

export HMS_CUTOFFS="-5 -4 -3 -2 -1 0 1 3 5 10"
export TAN_CUTOFFS="1.0 0.9 0.8 0.7 0.6 0.5 0.4 0.3 0.2 0.1"
export VOL_CUTOFFS="1.0 0.9 0.8 0.7 0.6 0.5 0.4 0.3 0.2 0.1"
export FMS_CUTOFFS="0 1 2 3 4 5 7 10 15 20"
export FPS_CARTESIAN_CUTOFFS="0 1 2 3 4 5 6 7 8 9"
export FPS_MULTIGRID_CUTOFFS="0 1 2 3 4 5 6 7 8 9"
