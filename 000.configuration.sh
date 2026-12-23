#!/bin/bash

# Edit this file when moving the experiment to another system or library.
export WORK_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Original project location; this experiment runs in scratch.
export SI_ROOT="/gpfs/projects/rizzo/iamanor/DOCK6_Development/Similarity_Island"

export SYSTEM="1O86"
export BENCHMARK_ROOT="$(dirname "$(dirname "$WORK_ROOT")")"
export TESTSET="$(basename "$WORK_ROOT")"

if [[ "$(basename "$(dirname "$WORK_ROOT")")" != "zzz.testset" ]]; then
    echo "Run the workflow from zzz.testset/<population>." >&2
    return 1 2>/dev/null || exit 1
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

export SYSTEM_DIR="/gpfs/projects/rizzo/iamanor/Systems_and_Library_Files/001_Systems_Files/004_One_System/1O86"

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

# Native grid generation utilities.
export DOCK_ROOT="$SI_ROOT/001_SMI_MPI_Integration/dock6_dev"

# Scientifically validated Optimization III MPI executable.
export BUILD_ROOT="$SI_ROOT/009_SMI_HMS_MultiDescriptor_Optimization/zzz.build/hms_fms_memory_optimized"
export DOCK_BIN="$BUILD_ROOT/executables/dock6.mpi"
export BASELINE=""

export PARAMETER_SOURCE="$SI_ROOT/002_SMI_MPI_Regression/DOCK6-Similarity-Island-Regression-and-Benchmarking/inputs/parameters"

export SOURCE_VDW_FILE="$PARAMETER_SOURCE/vdw_AMBER_parm99.defn"
export SOURCE_FLEX_FILE="$PARAMETER_SOURCE/flex.defn"
export SOURCE_PH4_FILE="$PARAMETER_SOURCE/ph4.defn"
export SOURCE_CHEM_FILE="$DOCK_ROOT/parameters/chem.defn"

# Original receptor and scoring assets.
export SOURCE_RECEPTOR="$SYSTEM_DIR/1O86.rec.clean.mol2"
export SOURCE_BOX="$SYSTEM_DIR/box.pdb"
export REFERENCE_LIGAND="$SYSTEM_DIR/1O86.lig.am1bcc.mol2"
export ORIGINAL_GRID_PREFIX="$SYSTEM_DIR/1O86.rec"

# MultiGrid generation: 19 selected residues and one remainder.
export MG_ROOT="$BENCHMARK_ROOT/zzz.multigrid"
export MG_NUMBER_OF_GRIDS=20

export GRID_SPACING=0.3
export GRID_PARTITION="long-40core"
export GRID_WALLTIME="2-00:00:00"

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

# Slurm requests are centralized here, not duplicated in the job script.
export JOB_NAME="SMI_1O86_${POPULATION}_MPI40"
export PARTITION="long-40core"
export WALLTIME="2-00:00:00"
export CORES_PER_NODE=40
export MPI_RANKS=40
export MAX_NODES=6
export CASE_TIMEOUT=169200
export GCC_MODULE="gcc/13.2.0"
export MPI_MODULE="mpich/gcc/3.4.2"
export OMP_NUM_THREADS=1

# Ten configurations per method, from restrictive to permissive.
export HMS_CUTOFFS="-5 -3 -2 -1 0 1 3 5 10 20"
export TAN_CUTOFFS="1.0 0.9 0.8 0.7 0.6 0.5 0.4 0.3 0.2 0.1"
export VOL_CUTOFFS="1.0 0.9 0.8 0.7 0.6 0.5 0.4 0.3 0.2 0.1"
export FMS_CUTOFFS="0 1 2 3 4 5 7 10 15 20"
export FPS_CARTESIAN_CUTOFFS="0 1 2 3 4 5 6 7 8 9"
export FPS_MULTIGRID_CUTOFFS="0 1 2 3 4 5 6 7 8 9"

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
        "MPI ranks: $MPI_RANKS" "Maximum nodes: $MAX_NODES" \
        "Ligands: $LIGAND_FILE" "DOCK: $DOCK_BIN" \
        "Results: $RESULT_ROOT"
fi
