# Small-Molecule Clustering Algorithms in DOCK6

## Large-scale Similarity Island benchmarking

This workflow benchmarks six Similarity Island clustering methods
using MPI-enabled DOCK6 and configurable molecular populations.

The current experiment uses 100,000 randomly selected de novo
generated molecules from a population of 2,447,319 molecules
for the 1O86 receptor system.

## Experimental configuration

- DOCK version: 6.14
- Molecular population: 100,000
- Random sampling without replacement
- MPI ranks per calculation: 40
- Concurrent nodes: 6
- Clustering methods: 6
- Cutoffs per method: 10
- Total calculations: 60
- MultiGrid components: 20

The native serial executable and multi-descriptor clustering
are excluded from this experiment.

## Clustering methods

1. HMS Islands
2. Tanimoto Islands
3. Volume Overlap Islands
4. FMS Islands
5. Cartesian FPS Islands
6. MultiGrid FPS Islands

## Software and reproducibility

The MPI executable incorporates the Similarity Island runtime
optimization, automatic MPI worker-log cleanup, pharmacophore
ring-radius correction, and exact HMS cutoff screening.

The molecular dataset, sampling metadata, executable, receptor,
scoring grids, and scoring parameters are preserved with
SHA-256 checksums.

MultiGrid preparation selects the 19 receptor residues nearest
to the crystallographic ligand and creates one additional
component containing the remaining residues.

Generated grids are validated for geometry, energy model,
binary structure, and finite energies. Bytewise identity with
the original supplied grid is recorded separately.

## Workflow

All experimental settings are centralized in
000.configuration.sh.

### Prepare and submit the pilot

    bash 003.submit.sh --pilot

The submission script automatically prepares, generates, and
validates the scoring grids when they are unavailable.

It then prepares all 60 clustering configurations and submits
the MultiGrid FPS calculation with cutoff 5 as a feasibility
pilot using 40 MPI ranks.

### Submit the remaining calculations

After successful pilot validation:

    bash 003.submit.sh --production

Each cutoff is assigned an independent Slurm array task.
The validated pilot is retained as one of the 60 production
calculations.

### Monitor progress

    python3 004.check_results.py

### Analyze completed results

    python3 005.analyze_results.py

The analysis script verifies completed molecular outputs,
collects clustering statistics and runtime measurements,
and generates publication-style individual and combined
figures in PDF and PNG formats.

## Directory structure

    000.configuration.sh
    000.prepare_multigrid.py
    000.generate_multigrid.slurm
    001.prepare_benchmark.py
    002.run_benchmark.slurm
    003.submit.sh
    004.check_results.py
    005.analyze_results.py
    README.md
    zzz.multigrid/
    zzz.inputs/
    zzz.executables/
    zzz.results/
    zzz.logs/
    zzz.analysis/

Generated datasets, executable snapshots, grids, logs,
calculation outputs, and figures are excluded from Git.

## Scientific interpretation

This experiment measures large-population MPI clustering
performance, molecular similarity behavior, island sizes,
and computational workload.

Serial/MPI equivalence and parallel speedup are evaluated
separately using the paired 2ITY benchmark.

The MPI-only experiment does not independently establish
serial/MPI identity or parallel efficiency at 100,000 molecules.
