#!/bin/bash

# Edit this file when moving the experiment to another system or library.
export WORK_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Original project location; this experiment runs in scratch.
export SI_ROOT="/gpfs/projects/rizzo/iamanor/DOCK6_Development/Similarity_Island"


export SYSTEM="1O86"

if [[ "$(basename "$(dirname "$WORK_ROOT")")" == "zzz.testset" ]]; then
    export SWEEP_ROOT="$(dirname "$(dirname "$WORK_ROOT")")"
    export TESTSET="$(basename "$WORK_ROOT")"
else
    export SWEEP_ROOT="$WORK_ROOT"
    export TESTSET=""
fi

export BENCHMARK_ROOT="$SWEEP_ROOT"

export TESTSETS="10k 50k 100k 250k 500k 1M"

export SHARED_ASSETS="/gpfs/scratch/iamanor/Thesis_Projects/001_Similarity_Islands/010_Comprehensive_Test_23_12_2026_SMI"

export EDS_DEV="$SI_ROOT/010_Similarity_Islands_with_EDS_Parameter_24_12_2026"

export BUILD_ROOT="$EDS_DEV/zzz.build/eds_optimized"
export DOCK_BIN="$BUILD_ROOT/executables/dock6.mpi"

export EDS_REGRESSION="$EDS_DEV/zzz.validation/2ITY_eds"
export EDS_REGRESSION_SUITE="$EDS_DEV/DOCK6-Similarity-Island-Regression-and-Benchmarking-Test-Suit"

export REFERENCE_MANIFEST="$SI_ROOT/006_SMI_Serial_MPI40_Cutoff_Sweep_FMS_Fixed/zzz.inputs/experiment.json"

export EDS_SETTING="yes"

export PATH="/cm/shared/apps/slurm/current/bin:$PATH"

export PARTITION="rn-long-40core"
export WALLTIME="8-08:00:00"
export CORES_PER_NODE=40
export MPI_RANKS=40
export CASE_TIMEOUT=716400

export GCC_MODULE="gcc/13.2.0"
export MPI_MODULE="mpich/gcc/3.4.2"
export OMP_NUM_THREADS=1

export ARRAY_TASKS=60
export JOB_NAME="SMI_EDS_1O86"

# Ten configurations per method, from restrictive to permissive.
export HMS_CUTOFFS="-5 -4 -3 -2 -1 0 1 3 5 10"
export TAN_CUTOFFS="1.0 0.9 0.8 0.7 0.6 0.5 0.4 0.3 0.2 0.1"
export VOL_CUTOFFS="1.0 0.9 0.8 0.7 0.6 0.5 0.4 0.3 0.2 0.1"
export FMS_CUTOFFS="0 1 2 3 4 5 7 10 15 20"
export FPS_CARTESIAN_CUTOFFS="0 1 2 3 4 5 6 7 8 9"
export FPS_MULTIGRID_CUTOFFS="0 1 2 3 4 5 6 7 8 9"

if [[ -z "$TESTSET" ]]; then
    export LOG_ROOT="$SWEEP_ROOT/zzz.logs"
    export ANALYSIS_ROOT="$SWEEP_ROOT/zzz.analysis"

    if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
        printf '%s\n' \
            "System: $SYSTEM" \
            "Testsets: $TESTSETS" \
            "MPI ranks: $MPI_RANKS" \
            "Partition: $PARTITION" \
            "DOCK: $DOCK_BIN" \
            "EDS: $EDS_SETTING" \
            "Array tasks: $ARRAY_TASKS"
    fi

    return 0 2>/dev/null || exit 0
fi

case "$TESTSET" in
    10k)  export POPULATION=10000 ;;
    50k)  export POPULATION=50000 ;;
    100k) export POPULATION=100000 ;;
    250k) export POPULATION=250000 ;;
    500k) export POPULATION=500000 ;;
    1M)   export POPULATION=1000000 ;;
    *)
        echo "Unknown molecular testset: $TESTSET" >&2
        return 1 2>/dev/null || exit 1
        ;;
esac

export DATASET_ROOT="/gpfs/projects/rizzo/iamanor/Systems_and_Library_Files/005_Clustering_Dataset"
case "$TESTSET" in
    100k)
        SAMPLE_PREFIX="$DATASET_ROOT/All_DN_Generated_random_100000"
        ;;
    500k)
        SAMPLE_PREFIX="$DATASET_ROOT/All_DN_Generated_random_500k"
        ;;
    *)
        SAMPLE_PREFIX="$BENCHMARK_ROOT/zzz.datasets/All_DN_Generated_random_$TESTSET"
        ;;
esac

export LIGAND_FILE="${SAMPLE_PREFIX}.mol2"
export SAMPLE_METADATA="${SAMPLE_PREFIX}.sampling.json"

# Reuse the existing validated MultiGrid assets.
export MG_ROOT="$BENCHMARK_ROOT/zzz.multigrid"

# Generated and validated inputs for the clustering benchmark.
export REFERENCE_INPUTS="$MG_ROOT/inputs"
export SOURCE_MANIFEST="$MG_ROOT/asset_manifest.json"

export RECEPTOR_FILE="$REFERENCE_INPUTS/receptor.mol2"
export BOX_FILE="$REFERENCE_INPUTS/box.pdb"
export GRID_PREFIX="$MG_ROOT/full/grid"
export GRID_INPUT="$MG_ROOT/full/grid.in"

export VDW_FILE="$REFERENCE_INPUTS/vdw_AMBER_parm99.defn"
export FLEX_FILE="$REFERENCE_INPUTS/flex.defn"
export PH4_FILE="$REFERENCE_INPUTS/ph4.defn"

export MG_COMPONENTS="$MG_ROOT/components.json"
export MG_HBMAP="$MG_ROOT/hbond_map.tsv"
export MG_GRID_DIR="$MG_ROOT/grids"

# Common DOCK Analysis and grid-ranking parameters.
export DOCK_COMMON_PARAMETERS="$(cat <<'PARAMETERS'
conformer_search_type analysis
limit_max_ligands no
skip_molecule no
read_mol_solvation no
calculate_rmsd no
cluster_by_similarity_island yes
similarity_island_retention_mode all
score_molecules yes
descriptor_score_primary yes
descriptor_use_grid_score yes
descriptor_use_grid_lig_efficiency no
descriptor_grid_score_rep_rad_scale 1
descriptor_grid_score_vdw_scale 1
descriptor_grid_score_es_scale 1
descriptor_weight_grid_score 1
atom_model all
contact_score_primary no
grid_score_primary no
gist_score_primary no
multigrid_score_primary no
dock3.5_score_primary no
continuous_score_primary no
footprint_similarity_score_primary no
pharmacophore_score_primary no
hbond_score_primary no
internal_energy_score_primary no
descriptor_use_pharmacophore no
descriptor_use_tanimoto no
descriptor_use_hungarian no
descriptor_use_volume_overlap no
descriptor_use_gist no
descriptor_use_dock3.5 no
PARAMETERS
)"

# FPS uses the validated total Euclidean score without footprint data export.
export DOCK_FPS_PARAMETERS="$(cat <<'PARAMETERS'
similarity_island_fps_compare_type euclidean
similarity_island_fps_score_type total
similarity_island_fps_vdw_rep_rad_scale 1.0
similarity_island_fps_write_data no
PARAMETERS
)"
export DOCK_CARTESIAN_PARAMETERS="$(cat <<'PARAMETERS'
similarity_island_fps_use_distance_dependent_dielectric yes
similarity_island_fps_dielectric 4.0
PARAMETERS
)"

export INPUT_ROOT="$WORK_ROOT/zzz.inputs"
export EXEC_ROOT="$WORK_ROOT/zzz.executables"
export LOG_ROOT="$WORK_ROOT/zzz.logs"
export RESULT_ROOT="$WORK_ROOT/zzz.results"
export ANALYSIS_ROOT="$WORK_ROOT/zzz.analysis"

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
    printf '%s\n' "System: $SYSTEM" "Population: $POPULATION" \
        "MPI ranks: $MPI_RANKS" "Array concurrency: Slurm-managed" \
        "Ligands: $LIGAND_FILE" "DOCK: $DOCK_BIN" \
        "Results: $RESULT_ROOT"
fi
