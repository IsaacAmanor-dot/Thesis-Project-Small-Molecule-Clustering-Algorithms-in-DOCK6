# Similarity Islands MPI and EDS Benchmark

1O86 intermediate-scale benchmark using the regression-validated DOCK6
executables and the original nested molecular samples.

- 10k: serial and MPI-40, EDS ON/OFF (240 calculations).
- 100k: serial EDS ON and MPI-40 EDS ON/OFF (180 calculations).
- Six methods, ten cutoffs each, 60 same-node Slurm array tasks.
- rn-long-40core, up to eight concurrent nodes.
- Per-calculation limits: 12 hours (10k) and 48 hours (100k).

## Execution

    bash 001.prepare.sh
    bash 002.run.sh submit
    bash 003.live_performance_check.sh
    bash 004.analysis.sh --preliminary
    bash 004.analysis.sh

Only scientifically identical same-node groups contribute to speedup
estimates. No serial EDS OFF calculations are scheduled at 100k.
