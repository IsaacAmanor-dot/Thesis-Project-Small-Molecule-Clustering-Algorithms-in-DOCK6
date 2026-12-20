#!/bin/bash

# Edit this file when moving the experiment to another system or library.
export WORK_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Original project location; this experiment runs in scratch.
export SI_ROOT="/gpfs/projects/rizzo/iamanor/DOCK6_Development/Similarity_Island"

export SYSTEM="1O86"
export POPULATION=100000

export SYSTEM_DIR="/gpfs/projects/rizzo/iamanor/Systems_and_Library_Files/001_Systems_Files/004_One_System/1O86"

# Extract the first 100,000 records from the frozen large dataset.
export SOURCE_LIGAND_FILE="/gpfs/scratch/iamanor/Development/Similarity_Island/Thesis-Project-Small-Molecule-Clustering-Algorithms-in-DOCK6/zzz.inputs/ligands_2447319.mol2"
export SOURCE_EXPERIMENT_MANIFEST="/gpfs/scratch/iamanor/Development/Similarity_Island/Thesis-Project-Small-Molecule-Clustering-Algorithms-in-DOCK6/zzz.inputs/experiment.json"
export LIGAND_FILE="$WORK_ROOT/zzz.inputs/source/ligands_first_100000.mol2"

# Native DOCK executables and parameter files.
export DOCK_ROOT="$SI_ROOT/001_SMI_MPI_Integration/dock6_dev"
export DOCK_BIN="$DOCK_ROOT/bin/dock6.mpi"
export BASELINE="$SI_ROOT/dock6_si_614_mpi/bin/dock6"

export PARAMETER_SOURCE="$SI_ROOT/002_SMI_MPI_Regression/DOCK6-Similarity-Island-Regression-and-Benchmarking/inputs/parameters"

export SOURCE_VDW_FILE="$PARAMETER_SOURCE/vdw_AMBER_parm99.defn"
export SOURCE_FLEX_FILE="$PARAMETER_SOURCE/flex.defn"
export SOURCE_PH4_FILE="$PARAMETER_SOURCE/ph4.defn"
export SOURCE_CHEM_FILE="$DOCK_ROOT/parameters/chem.defn"

# Original 1O86 structure and scoring assets.
export SOURCE_RECEPTOR="$SYSTEM_DIR/1O86.rec.clean.mol2"
export SOURCE_BOX="$SYSTEM_DIR/box.pdb"
export REFERENCE_LIGAND="$SYSTEM_DIR/1O86.lig.am1bcc.mol2"
export ORIGINAL_GRID_PREFIX="$SYSTEM_DIR/1O86.rec"

# MultiGrid generation: 19 selected residues and one remainder.
export MG_ROOT="$WORK_ROOT/zzz.multigrid"
export REFERENCE_MG_ROOT="/gpfs/scratch/iamanor/Development/Similarity_Island/Thesis-Project-Small-Molecule-Clustering-Algorithms-in-DOCK6/zzz.multigrid"
export MG_NUMBER_OF_GRIDS=20

export GRID_SPACING=0.3
export GRID_PARTITION="rn-long-40core"
export GRID_WALLTIME="2-00:00:00"

# Generated and validated inputs for the clustering benchmark.
export REFERENCE_INPUTS="$REFERENCE_MG_ROOT/inputs"
export SOURCE_MANIFEST="$REFERENCE_MG_ROOT/asset_manifest.json"

export RECEPTOR_FILE="$REFERENCE_INPUTS/receptor.mol2"
export BOX_FILE="$REFERENCE_INPUTS/box.pdb"
export GRID_PREFIX="$REFERENCE_MG_ROOT/full/grid"
export GRID_INPUT="$REFERENCE_MG_ROOT/full/grid.in"

export VDW_FILE="$REFERENCE_INPUTS/vdw_AMBER_parm99.defn"
export FLEX_FILE="$REFERENCE_INPUTS/flex.defn"
export PH4_FILE="$REFERENCE_INPUTS/ph4.defn"

export MG_COMPONENTS="$REFERENCE_MG_ROOT/components.json"
export MG_HBMAP="$REFERENCE_MG_ROOT/hbond_map.tsv"
export MG_GRID_DIR="$REFERENCE_MG_ROOT/grids"

# Slurm requests are centralized here, not duplicated in the job script.
export JOB_NAME="SMI_MPI_Performance"
export PARTITION="rn-long-40core"
export WALLTIME="2-00:00:00"
export CORES_PER_NODE=40
export MPI_RANKS=1
export PERFORMANCE_RANKS="1 2 4 8 16 32 40"
export MAX_NODES=1
export CASE_TIMEOUT=86400
export GCC_MODULE="gcc/13.2.0"
export MPI_MODULE="mpich/gcc/3.4.2"
export OMP_NUM_THREADS=1

# Sample memory during execution.
export MEMORY_SAMPLE_SECONDS=2

# Stop before exhausting the allocated memory.
export MEMORY_GUARD_FRACTION=0.70

# Selected method tasks and cutoff indices.
export PERFORMANCE_CASES="1:2 2:10 2:4 3:6 4:5 5:6 6:6 7:5"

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
