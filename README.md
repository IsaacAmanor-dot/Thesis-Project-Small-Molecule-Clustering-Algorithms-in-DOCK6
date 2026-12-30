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
| 500k | 0 | 0 | 50 | 60 | 110 |
| 1M | 0 | 0 | 50 | 60 | 110 |
| Total | 60 | 120 | 220 | 240 | 640 |

All six scoring methods are evaluated across ten cutoffs.

HMS MPI EDS OFF calculations are excluded at 500k and 1M
because of computational cost.

The original nested molecular populations and historical
experimental parameters are preserved.

All runtime measurements are generated using the new
production executables.

## Execution

Partition: rn-long-40core

Exclusive nodes: 8 maximum concurrently

Array groups: 240

Each group contains all scheduled execution modes for a
single population, scoring method and cutoff.

## Workflow

    bash 001.prepare.sh
    bash 002.run.sh validate
    bash 002.run.sh pilot
    bash 003.live_performance_check.sh
    bash 002.run.sh gate
    bash 002.run.sh submit
    bash 004.analysis.sh --preliminary
    bash 004.analysis.sh

The production pilot contains 27 of the 640 scheduled
calculations. Completed pilot calculations are retained.

Full submission requires byte-identical pilot outputs and
same-node comparisons.

Completed groups are preserved during recovery. Partial
groups are archived and rerun.


## Concurrent pilot and comprehensive execution

If the final 10k HMS serial EDS OFF pilot calculation is
still running, the remaining 613 calculations may be
submitted using:

    bash 002.run.sh parallel

The completed pilot outputs are checked for scientific
identity before submission. All seven pilot groups are
excluded from the new array.

The second array is limited to seven concurrent nodes
while the remaining pilot calculation occupies one node.

After pilot completion, run:

    bash 002.run.sh gate

All submitted arrays are tracked by the performance monitor.
