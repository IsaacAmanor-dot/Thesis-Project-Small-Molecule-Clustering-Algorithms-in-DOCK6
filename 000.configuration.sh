#!/bin/bash

# Edit this file when moving the experiment to another system or library.
export WORK_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SI_ROOT="$(dirname "$WORK_ROOT")"

export SYSTEM="2ITY"
export POPULATION=5282
export LIGAND_FILE="$SI_ROOT/TesTING_SMI_2/000_VS_For_DOCKING_SCORE/Dock_Scored_Molecules_for_SMI_Clustering_scored.mol2"

# Source files are copied into the benchmark; the existing suite is not run.
export REFERENCE_INPUTS="$SI_ROOT/002_SMI_MPI_Regression/DOCK6-Similarity-Island-Regression-and-Benchmarking/inputs"
export SOURCE_MANIFEST="$REFERENCE_INPUTS/asset_manifest.json"
export RECEPTOR_FILE="$REFERENCE_INPUTS/receptor.mol2"
export BOX_FILE="$REFERENCE_INPUTS/box.pdb"
export GRID_PREFIX="$REFERENCE_INPUTS/grid"
export GRID_INPUT="$REFERENCE_INPUTS/grid.in"
export VDW_FILE="$REFERENCE_INPUTS/parameters/vdw_AMBER_parm99.defn"
export FLEX_FILE="$REFERENCE_INPUTS/parameters/flex.defn"
export PH4_FILE="$REFERENCE_INPUTS/parameters/ph4.defn"
export MG_COMPONENTS="$REFERENCE_INPUTS/multigrid_20/components.json"
export MG_HBMAP="$REFERENCE_INPUTS/multigrid_20/hbond_map.tsv"
export MG_GRID_DIR="$REFERENCE_INPUTS/multigrid_20/grids"

export BASELINE="$SI_ROOT/dock6_si_614_mpi/bin/dock6"
export DOCK_BIN="$SI_ROOT/001_SMI_MPI_Integration/dock6_dev/bin/dock6.mpi"

# Slurm requests are centralized here, not duplicated in the job script.
export JOB_NAME="SMI_Benchmark"
export PARTITION="rn-long-40core"
export WALLTIME="2-00:00:00"
export CORES_PER_NODE=40
export MPI_RANKS=40
export MAX_NODES=7
export CASE_TIMEOUT=172800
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

# FPS uses the validated total Euclidean score and combined footprint export.
export DOCK_FPS_PARAMETERS="$(cat <<'PARAMETERS'
similarity_island_fps_compare_type euclidean
similarity_island_fps_score_type total
similarity_island_fps_vdw_rep_rad_scale 1.0
similarity_island_fps_write_data yes
similarity_island_fps_data_mode combined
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
