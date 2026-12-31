# Comprehensive Similarity Islands Benchmark

## Production DOCK6

Source branch: feature/smi-index-output

Source revision: 4a10959232accec6e24dc923a7b85f32fe55316f

System: 1O86

MPI ranks: 40

MPI output reconstruction threads: 8

## Experimental design

| Population | Serial EDS OFF | Serial EDS ON | MPI EDS OFF | MPI EDS ON | Total |
|---|---:|---:|---:|---:|---:|
| 10k | 60 | 60 | 60 | 60 | 240 |
| 100k | 0 | 60 | 60 | 60 | 180 |
| 500k | 0 | 0 | 0 | 60 | 60 |
| 1M | 0 | 0 | 0 | 60 | 60 |
| Total | 60 | 120 | 120 | 240 | 540 |

All six scoring methods are evaluated across ten cutoffs.

All MPI EDS OFF calculations are excluded at 500k and 1M
because of computational cost. The original 20 HMS exclusions
are extended by 100 cases. Existing excluded results are retained
but omitted from the primary benchmark analysis. Large-scale runs
measure MPI EDS ON scalability, not matched EDS speedup.

The original molecular populations and experimental parameters
are preserved.

All runtime measurements use the optimized production executables.

## Execution

- Partition: rn-long-40core
- MPI ranks: 40
- Exclusive node allocation
- All available node memory
- Array tasks: 90
- Maximum concurrent nodes: 8
- Walltime: 8 days and 8 hours

HMS, VOL and Cartesian FPS use separate array tasks for the
1M population.

TAN, FMS and MultiGrid FPS group all four populations by cutoff.

All execution modes for each population, method and cutoff
are evaluated on the same node.

No pilot calculations or continuation jobs are required.

## Workflow

    bash 001.prepare.sh
    bash 002.run.sh validate
    bash 002.run.sh submit
    bash 003.live_performance_check.sh
    bash 004.analysis.sh --preliminary
    bash 004.analysis.sh

Completed matched configurations are preserved during recovery.
Partial configurations are archived before being rerun.

    bash 002.run.sh resume

Final scientific validation compares the clustered MOL2 outputs
across the applicable execution modes.
