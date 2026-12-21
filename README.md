# MPI Performance and Memory Benchmarking of Similarity Islands in DOCK6

## Objective

Evaluate MPI strong scaling, memory consumption, computational workload
distribution, and scientific consistency of the Similarity Island
clustering algorithms in DOCK6.

## Experimental design

The current experiment uses the first 100,000 molecular records from
the frozen 1O86 dataset containing 2,447,319 molecules.

Seven clustering methods are evaluated:

- Hungarian Matching Similarity (HMS).
- Tanimoto Similarity (TAN).
- Volume Overlap Similarity (VOL).
- Pharmacophore Matching Similarity (FMS).
- Cartesian Footprint Similarity (FPS).
- MultiGrid Footprint Similarity (FPS).
- Multi-Descriptor Similarity.

Eight selected method/cutoff combinations are evaluated using
1, 2, 4, 8, 16, 32 and 40 MPI ranks, giving 56 prepared calculations.

Each configuration uses identical frozen molecular inputs, scoring
assets and DOCK executable.

## Workflow

| File | Purpose |
| --- | --- |
| 000.configuration.sh | Central experiment configuration |
| 000.prepare_population.py | Reproducible molecular population extraction |
| 000.prepare_multigrid.py | MultiGrid preparation and generation |
| 000.generate_multigrid.slurm | Slurm job for generating scoring grids |
| 001.prepare_benchmark.py | Freeze inputs and prepare rank-specific calculations |
| 002.run_benchmark.slurm | Initialize the MPI module environment |
| 002.run_performance.py | Execute, monitor and validate benchmarks |
| 003.submit.sh | Submit selected MPI rank configurations |
| 004.check_results.py | Report rank-specific calculation progress |
| 005.analyze_results.py | Generate scientific and performance analysis |

## Prepare a new experiment

Configure the source population, DOCK executable, scoring assets and
Slurm resources in 000.configuration.sh before preparing the experiment.

For the current configuration, validated MultiGrid assets are reused
from the original large-scale 1O86 benchmark.

    python3 000.prepare_population.py
    python3 001.prepare_benchmark.py

Verify an existing experiment with:

    python3 001.prepare_benchmark.py --verify

Do not change the configuration or frozen inputs after preparation.
A different experimental configuration requires a separate directory.

## Submit calculations

Run the complete MPI rank sequence for a prepared method and cutoff:

    bash 003.submit.sh TAN_Islands cutoff_0p1 all

The rank argument may also be omitted:

    bash 003.submit.sh TAN_Islands cutoff_0p1

Run selected ranks sequentially:

    bash 003.submit.sh TAN_Islands cutoff_0p1 2 4 8 16

Completed calculations are skipped. Smaller prepared rank counts
must complete before larger rank counts are attempted.

Only one benchmark job is permitted at a time in each experiment
directory. Each job requests one exclusive node.

The workflow stops if a calculation fails, exceeds its timeout,
fails scientific identity validation, or reaches a memory safeguard.
Inspect failed calculations before intentionally archiving and retrying.

An entire rank sequence may require more time than one job allocation.
Submit smaller contiguous batches when necessary.

## Monitor progress

    squeue -u "$USER"
    python3 004.check_results.py

Memory usage is sampled during execution and written to
memory_usage.csv for each calculation.

The memory guard uses a fraction of the effective Slurm memory budget.
Higher rank configurations are screened using the previously measured
summed rank RSS and initial cgroup memory.

The current memory controller implementation requires Slurm cgroup v1
on Linux.

## Scientific validation

The MPI=1 calculation is the reference for each method and cutoff.
Higher rank counts must reproduce its molecular island annotations and
total similarity calculation count.

Full MOL2 file identity is recorded separately.

Each run also undergoes population, island membership, head/member
annotation and MPI diagnostic validation.

## Analysis

    python3 005.analyze_results.py

Requires Matplotlib for figure generation.

For each method and cutoff, speedup is T(1)/T(p), where T is the
measured elapsed DOCK execution time and p is the MPI rank count.

Parallel efficiency is 100 * speedup / p.

Speedup for higher ranks is reported only when scientific identity
passes and the CPU model matches the MPI=1 reference.

Matching CPU models do not guarantee identical hardware conditions.
Node and CPU metadata are retained for interpretation.

Peak cgroup memory includes job memory and cache. Summed rank RSS
may count shared pages more than once. These are distinct metrics,
and sampled maxima may underestimate brief memory peaks.

MPI workload represents candidate evaluations, not per-rank runtime.

## Output directories

- zzz.inputs/: frozen inputs and experiment manifest.
- zzz.executables/: frozen DOCK executables.
- zzz.results/: rank-specific clustered molecules and statistics.
- zzz.logs/: Slurm and MPI diagnostic logs.
- zzz.analysis/: rank-specific progress, CSV datasets and figures.
- zzz.multigrid/: optional locally generated MultiGrid assets.

Rank-specific calculations follow:

    zzz.results/<method>/<configuration>/mpi_<ranks>/

Generated figures follow:

    zzz.analysis/figures/mpi_scaling/<method>/<configuration>/

Generated data, executables, logs and results are excluded from Git.

FMS and multi-descriptor scientific results remain preliminary
pending independent validation of the previously identified FMS
self-comparison defect.

## Memory-optimized MPI benchmark

This branch reuses the original frozen 100,000-molecule inputs and
runs the regression-validated memory-optimized DOCK6 executable.

Exclusive clustering time equals inclusive clustering time minus
root island callback time. Rescoring is nested within the callbacks
and is not subtracted a second time.

The original single-rank annotation digest and similarity calculation
count are used for independent cross-version scientific validation.
Original strict MOL2 identity is recorded separately.

Existing sequential rank execution and memory safety guards are retained.
