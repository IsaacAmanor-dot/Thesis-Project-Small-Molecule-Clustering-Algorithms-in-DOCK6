# Similarity Island Parameter Sweep in DOCK6

## Objective

Evaluate the computational scalability, clustering behavior,
similarity distributions, and runtime of six Similarity Island
clustering methods using the EDS-enabled MPI implementation.

## Experimental configuration

- Receptor system: 1O86
- Original molecular library: 2,447,319 molecules
- Populations: 10k, 50k, 100k, 250k, 500k, and 1M
- MPI ranks: 40
- Methods: 6
- Cutoffs per method: 10
- Calculations per population: 60
- Total calculations: 360
- MultiGrid components: 20

Multi-descriptor and Non-MPI calculations are excluded from this
large-scale parameter sweep.

## Parameter sweep

| Method | Cutoffs |
|---|---|
| HMS | -5, -4, -3, -2, -1, 0, 1, 3, 5, 10 |
| TAN | 1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1 |
| VOL | 1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1 |
| FMS | 0, 1, 2, 3, 4, 5, 7, 10, 15, 20 |
| Cartesian FPS | 0 through 9 |
| MultiGrid FPS | 0 through 9 |

Early Descriptor Screening (EDS) is enabled for HMS and FMS:

    similarity_island_use_early_descriptor_screening yes

The EDS parameter is omitted for TAN, VOL, Cartesian FPS, and
MultiGrid FPS.

## Molecular datasets and scoring grids

The workflow reuses the molecular samples and validated scoring
grids from the original comprehensive benchmark.

The existing nested molecular samples are preserved:

    10k ⊂ 50k ⊂ 100k ⊂ 250k ⊂ 500k ⊂ 1M

Sampling metadata and SHA256 checksums are verified before
individual testset inputs are prepared.

No molecular resampling or scoring-grid regeneration is performed.

## Production executable

The MPI executable is obtained exclusively from:

    /gpfs/projects/rizzo/iamanor/DOCK6_Development/Similarity_Island/010_Similarity_Islands_with_EDS_Parameter_24_12_2026/zzz.build/eds_optimized/executables/dock6.mpi

No additional compilation is required.

Each testset receives a byte-identical executable snapshot verified
against the production build checksum.

Executable provenance, source state at preparation, regression
requirements, and experiment configuration are recorded in the
generated zzz.comprehensive_experiment.json file.

## Scientific validation

The release gate requires all 280 EDS regression calculations for
the 5,282-molecule 2ITY dataset to pass.

These comprise 140 EDS ON and 140 EDS OFF calculations, with
Non-MPI and MPI-40 execution.

The comprehensive sweep can be submitted while regression is
running. Slurm releases the dependent array only after successful
regression completion. Each array task also verifies the release
gate before performing clustering.

The revised HMS cutoff of -4 is included in this parameter sweep
but was not part of the historical cutoff regression.

## Slurm configuration

- Partition: rn-long-40core
- Nodes per array task: 1
- MPI ranks per calculation: 40
- Node allocation: exclusive
- Memory allocation: all available node memory
- Walltime per array task: 8 days and 8 hours
- Array tasks: 60
- Total calculations: 360

Each array task processes one method/cutoff combination across
all six populations sequentially.

Slurm manages concurrency without an artificial array-task limit,
subject to cluster resource availability and accounting policies.

The six calculations in an array task share its walltime allowance.

## Preparation and submission

All paths, cutoffs, populations, and Slurm settings are defined in
000.configuration.sh.

To prepare inputs without submitting:

    bash 003.submit.sh --prepare

To prepare, validate, and submit all 360 calculations:

    bash 003.submit.sh

The submission script verifies the executable, scoring grids,
molecular samples, generated inputs, and EDS parameter settings.

A single Slurm job array is submitted. No separate pilot or
population-specific production submission is required.

## Progress monitoring

    python3 004.check_comprehensive.py

For continuous monitoring:

    watch -n 60 python3 004.check_comprehensive.py

The progress report includes molecular populations, clustering
methods, cutoff configurations, and running calculations.

## Analysis

Run the analysis for each molecular population:

    for TESTSET in 10k 50k 100k 250k 500k 1M; do
        (
            cd "zzz.testset/$TESTSET"
            python3 005.analyze_results.py
        )
    done

The existing clustering statistics, runtime, workload, similarity,
and memory analysis routines are retained.

Slurm memory statistics are array-task measurements across the
sequential calculations and should not be interpreted as isolated
per-population peak memory measurements.

## Directory structure

    000.configuration.sh
    000.prepare_testsets.py
    001.prepare_benchmark.py
    002.run_benchmark.slurm
    002.run_sweep.slurm
    003.verify_eds.py
    003.submit.sh
    004.check_comprehensive.py
    004.check_results.py
    005.analyze_results.py
    README.md
    zzz.comprehensive_experiment.json
    zzz.datasets/
    zzz.multigrid/
    zzz.logs/
    zzz.testset/
        10k/
        50k/
        100k/
        250k/
        500k/
        1M/

Each testset contains its own frozen inputs, executable snapshot,
logs, results, and analysis.

Generated datasets, scoring grids, executables, provenance,
calculation results, and figures are excluded from Git.

The production source code and executable remain in project
storage. Large-scale calculations are performed in scratch.
