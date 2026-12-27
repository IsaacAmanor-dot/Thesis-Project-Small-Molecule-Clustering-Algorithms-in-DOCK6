# Similarity Island EDS Efficiency and Scalability

1O86, MPI-40, six methods and ten cutoffs each.

| Population | EDS ON | EDS OFF |
| --- | ---: | ---: |
| 10k | 60 | 60 |
| 25k | 60 | 60 |
| 50k | 60 | 60 |
| 100k | 60 | 0 |
| 500k | 60 | 0 |
| 1M | 60 | 0 |

540 calculations, including 180 matched EDS comparisons. EDS OFF is the
baseline only for the paired populations. The larger populations assess
EDS-enabled scalability; no EDS-OFF speedup is inferred for them.

The new 25k sample contains the historical 10k population plus 15k
molecules sampled reproducibly without replacement from the 50k complement.
The original 10k sample is reconstructed byte-for-byte before publishing
25k. All molecular populations retain source order and remain nested.

## Workflow

```bash
bash 001.prepare.sh
bash 002.run.sh submit
bash 003.live_performance_check.sh
bash 004.analysis.sh
```

One native Slurm array (60 tasks, up to 8 concurrent exclusive RN nodes),
40 MPI ranks per calculation. Each array task runs one method and cutoff
across the six populations, with nine calculations sharing its walltime.
The validated binary, regression gate, molecular input assets and
historical runs are preserved. Results include paired identity and
speedup, MPI diagnostics, and EDS-on scaling through 1M.
