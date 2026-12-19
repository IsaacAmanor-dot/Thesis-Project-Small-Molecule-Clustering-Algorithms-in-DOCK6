# Small-Molecule Clustering Algorithms in DOCK6

## Large-scale 1O86 benchmark

This branch benchmarks seven Similarity Island clustering methods
using 2,447,319 de novo generated molecules.

The original 5,282-molecule experiment remains on `main`.

## Configuration

All system paths, executables, grid settings, molecular cutoffs,
and Slurm resources are defined in `000.configuration.sh`.

The MultiGrid calculation uses 20 components: the 19 receptor
residues nearest to the crystallographic ligand, ranked by minimum
heavy-atom distance, and one component containing the remaining residues.

## Generate scoring grids

```bash
python3 000.prepare_multigrid.py prepare

source 000.configuration.sh
mkdir -p "$LOG_ROOT"

sbatch --partition="$GRID_PARTITION" \
       --time="$GRID_WALLTIME" \
       --output="$LOG_ROOT/multigrid-%j.out" \
       --error="$LOG_ROOT/multigrid-%j.err" \
       000.generate_multigrid.slurm

```

## Benchmark

After grid validation and memory/runtime feasibility assessment,
run the following scripts in order:

    python3 001.prepare_benchmark.py
    bash 003.submit.sh
    python3 004.check_results.py
    python3 005.analyze_results.py

The benchmark retains seven methods and ten configurations per method.
Each Slurm array task runs its configurations sequentially.

## Outputs

- zzz.multigrid/: generated scoring grids.
- zzz.inputs/: frozen molecular inputs and experiment manifest.
- zzz.executables/: frozen DOCK executables.
- zzz.results/: clustered molecules and calculation statistics.
- zzz.logs/: execution logs.
- zzz.analysis/: figures and summary tables.

FMS and multi-descriptor results remain preliminary pending
correction and validation of the FMS self-comparison defect.
