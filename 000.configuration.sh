#!/bin/bash

export WORK_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

export PROJECT_ROOT="/gpfs/projects/rizzo/iamanor/DOCK6_Development/Similarity_Island"

export THESIS_ROOT="/gpfs/scratch/iamanor/Thesis_Projects/001_Similarity_Islands"

export OLD_RUN="$THESIS_ROOT/001_24_12_2026_Parameter_Sweep"

export BUILD_ROOT="$PROJECT_ROOT/014_SMI_EDS_Output_Optimization/zzz.build/production_4a109592"

export DOCK_BIN="$BUILD_ROOT/executables/dock6.mpi"
export DOCK_SERIAL="$BUILD_ROOT/executables/dock6.serial"

export SYSTEM="1O86"
export TESTSETS="2p45M"
export PAIRED_TESTSETS=""
export PREVIOUS_RUN="$THESIS_ROOT/008_30_12_2026_Final_Comprehensive_SMI_Benchmark/Thesis-Project-Small-Molecule-Clustering-Algorithms-in-DOCK6"

export STRESS_SOURCE="${STRESS_SOURCE:-}"

export SMI_OUTPUT_THREADS=8

export PARTITION="rn-long-40core"
export WALLTIME="8-08:00:00"
# Leave eight hours for validation and cleanup.
export CASE_TIMEOUT=691200

export MPI_RANKS=40

export GCC_MODULE="gcc/13.2.0"
export MPI_MODULE="mpich/gcc/3.4.2"

export MPI_HOME="/gpfs/software/mpich-3.4.2"

export MPI_RUNTIME="/gpfs/software/gcc/13.2.0/lib64:$MPI_HOME/lib:/gpfs/software/ucx/1.8.1/lib:/gpfs/software/numactl-2.0.11/lib"

export PATH="/cm/shared/apps/slurm/current/bin:$PATH"

export OMP_NUM_THREADS=1
export PYTHON="${PYTHON:-python3}"

export HMS_CUTOFFS="-5 -3 -1"
export TAN_CUTOFFS="1.0 0.7 0.5"
export VOL_CUTOFFS="1.0 0.9 0.5"
export FMS_CUTOFFS="0 3 10"
export FPS_CARTESIAN_CUTOFFS="0 5 9"
export FPS_MULTIGRID_CUTOFFS="0 5 9"
