# Similarity Island MPI EDS Parameter Sweep

Comprehensive evaluation of Early Descriptor Screening (EDS) in DOCK6 using the 1O86 molecular system.

## Experimental Design

- Molecular populations: 10k, 50k, 100k, 500k and 1M.
- Six clustering methods: HMS, TAN, VOL, FMS, Cartesian FPS and MultiGrid FPS.
- Ten cutoffs per clustering method.
- MPI-40 with EDS ON and OFF.
- 600 calculations and 300 matched comparisons.
- MPI with EDS OFF is the performance baseline.
- HMS cutoffs: -5, -4, -3, -2, -1, 0, 1, 3, 5, 10.

## Execution

```bash
bash 001.prepare.sh
bash 002.run.sh submit
bash 003.live_performance_check.sh
bash 004.analysis.sh
```

All commands are executed from the repository root. Internal Python and Slurm scripts are organized under `zzz.scripts/`.

## Computational Resources

- Slurm partition: `rn-long-40core`.
- MPI ranks: 40 per calculation.
- Exclusive node allocation with full node memory.
- 60 Slurm array tasks.
- Maximum concurrency: eight nodes.
- Walltime: 8 days and 8 hours per array task.

Each array task evaluates one clustering method and cutoff across five molecular populations with EDS enabled and disabled. Matched comparisons therefore execute on the same compute node, and all ten calculations share the array task's walltime allocation.

## Scientific Validation and Analysis

The analysis evaluates:

- Preservation of molecular island membership.
- Island population and size statistics.
- Computational efficiency and runtime.
- EDS speedup relative to the MPI EDS-OFF baseline.
- Population-dependent computational scaling.
- MPI communication overhead and performance diagnostics.

Publication-quality individual and combined figures are generated in `zzz.analysis/`.

The workflow preserves the original nested molecular datasets, scoring grids and validated MPI executable. Historical experiments remain unchanged.
