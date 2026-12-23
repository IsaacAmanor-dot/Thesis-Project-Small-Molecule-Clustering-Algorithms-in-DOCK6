# Small-Molecule Clustering Algorithms in DOCK6

## Comprehensive Similarity Island MPI Benchmarking

This workflow evaluates the computational scalability, memory
consumption, runtime, and clustering behavior of six Similarity
Island methods implemented in DOCK6.

The experiment uses the scientifically validated Optimization III
MPI implementation.

## Experimental configuration

- Receptor system: 1O86
- Original molecular population: 2,447,319
- Nested molecular populations: 10k, 50k, 100k, 250k, 500k, and 1M
- MPI ranks per calculation: 40
- Clustering methods: 6
- Cutoffs per method: 10
- Calculations per population: 60
- Total calculations: 360
- MultiGrid components: 20

## Clustering methods

1. HMS Islands
2. Tanimoto Islands
3. Volume Overlap Islands
4. FMS Islands
5. Cartesian FPS Islands
6. MultiGrid FPS Islands

Multi-descriptor and Non-MPI calculations are excluded from
this large-scale benchmark.

## Molecular sampling

Molecular populations are sampled without replacement while
preserving the original molecular order and DOCK annotations.

The existing 100k and 500k datasets are retained unchanged.
Additional molecular populations are constructed through nested
random sampling.

    10k ⊂ 50k ⊂ 100k ⊂ 250k ⊂ 500k ⊂ 1M

Sampling metadata contains the random seeds, original record
indices, molecular populations, and SHA256 checksums.

## Workflow preparation

Prepare the independent testset workflows:

    python3 000.prepare_testsets.py

Generate the additional molecular populations:

    python3 000.sample_testsets.py

Each testset contains its own frozen inputs, executable snapshot,
Slurm submission records, results, and analysis.

The canonical workflow scripts remain in the repository root.
Validated MultiGrid assets are shared across all testsets.

## Input generation and submission

Enter the selected molecular testset:

    cd zzz.testset/10k

Prepare and verify the 60 clustering configurations:

    python3 001.prepare_benchmark.py
    python3 001.prepare_benchmark.py --verify

Submit the MultiGrid FPS feasibility pilot:

    bash 003.submit.sh --pilot

After scientific validation of the pilot, submit the remaining
59 calculations:

    bash 003.submit.sh --production

## Monitoring and analysis

    python3 004.check_results.py
    python3 005.analyze_results.py

Performance measurements include complete walltime, clustering
time, computational workload, island statistics, and molecular
similarity distributions.

Memory consumption can be obtained from Slurm accounting for
individual array tasks.

## Directory structure

    zzz.datasets/
    zzz.multigrid/
    zzz.testset/
        10k/
        50k/
        100k/
        250k/
        500k/
        1M/

Generated molecular datasets, scoring grids, executable snapshots,
logs, results, and analysis files are excluded from Git.

Large-scale calculations are performed in scratch storage.
Permanent source code and validated executable builds are
maintained in project storage.

## Scientific validation

The selected MPI executable passed the complete 2ITY regression
benchmark containing 5,282 molecules and 140 scientifically
validated calculations, including 70 MPI calculations.

The production source commit, executable SHA256 checksum, and
regression provenance are recorded in:

    zzz.comprehensive_experiment.json

This experiment evaluates large-scale MPI performance. It does
not independently establish serial/MPI equivalence at every
molecular population.
