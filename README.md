# Similarity Islands full-library stress test (2,447,319 molecules)

System: 1O86. Complete original de novo library: 2,447,319 molecules, in original order. No sampling.
Production revision: 4a10959232accec6e24dc923a7b85f32fe55316f.

| Method | Cutoffs |
|---|---|
| HMS | -5, -3, -1 |
| TAN | 1.0, 0.7, 0.5 |
| VOL | 1.0, 0.9, 0.5 |
| FMS | 0, 3, 10 |
| Cartesian FPS | 0, 5, 9 |
| MultiGrid FPS | 0, 5, 9 |

18 tasks, MPI-40, EDS ON, 8 concurrent exclusive rn-long-40core nodes,
all node memory, 8 days 8 hours walltime, 192-hour application timeout.
No serial or EDS OFF runs. No pilot or continuation jobs.

    bash 002.run.sh validate
    bash 001.prepare.sh
    bash 002.run.sh submit
    bash 003.live_performance_check.sh
    bash 004.analysis.sh

Set STRESS_SOURCE to the original full MOL2 path if it cannot be discovered
from the previous 1M sampling metadata. The source checksum must match.
Preparation requires exactly 2,447,319 records and a byte-identical copy of the original library.
Use bash 002.run.sh resume to recover interrupted cases.
