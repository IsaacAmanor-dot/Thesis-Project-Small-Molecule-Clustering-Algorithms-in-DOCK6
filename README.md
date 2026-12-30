# Similarity Islands Large-Scale MPI EDS Benchmark

Comprehensive evaluation of Early Descriptor Screening (EDS)
and MPI scalability in DOCK6 using the 1O86 molecular system.

## Experimental design

- Populations: 500k and 1M.
- Six clustering methods with ten cutoffs each.
- MPI-40 with EDS ON and OFF.
- 240 calculations and 120 matched comparisons.
- 90 Slurm array tasks with eight concurrent exclusive nodes.
- Partition: rn-long-40core.
- MPI EDS OFF serves as the performance baseline.
- Existing 10k and 100k benchmark results are preserved separately.

## Execution

    bash 001.prepare.sh
    bash 002.run.sh submit
    bash 003.live_performance_check.sh
    bash 004.analysis.sh --preliminary
    bash 004.analysis.sh

## Scheduling

HMS, VOL and Cartesian FPS use separate population pairs.

TAN, FMS and MultiGrid FPS evaluate both populations within
the same array task.

EDS ON calculations precede EDS OFF calculations.
Timed-out calculations are recorded separately and excluded
from completed scientifically validated speedup comparisons.
