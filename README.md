# Small-Molecule Clustering Algorithms in DOCK6

A scientific cutoff benchmark, separate from the regression test suite.
The initial experiment clusters 5,282 molecules from the 2ITY system
using seven methods and ten configurations per method.

## Run

1. Edit `000.configuration.sh` to provide the executable, molecular
   library, scoring assets, cutoffs and MPI/SLURM settings.
2. Run `python3 001.prepare_benchmark.py` to snapshot inputs and executables
   and create 70 independent calculation directories.
3. Submit with `bash 003.submit.sh`.
4. Monitor with `python3 004.check_results.py`.
5. Generate the analysis with `python3 005.analyze_results.py`
   (requires Matplotlib).

The submission script also performs preparation/verification automatically.
Each array task holds one exclusive node and runs its method's ten cutoffs
sequentially. MPI ranks cooperate on one cutoff at a time.

## Results

FPS calculations evaluate molecular footprints internally without exporting footprint data files.

All scientific outputs are under `zzz.results/<method>/<cutoff>/`.
Non-root MPI log files are retained under `zzz.logs/<method>/<cutoff>/<job_id>/`.
The initial input text, cutoff values, configuration and asset checksums
are frozen in `zzz.inputs/experiment.json`. DOCK may rewrite the working
`islands.in`. No existing run outputs are silently overwritten.

Completed calculations are skipped on resubmission. Incomplete or failed
calculations require inspection and intentional archival before retrying.
Changing parameters after preparation requires a separate experiment directory.

Analysis CSV tables and figures are under `zzz.analysis/`. The runtime is
wall time including MPI launch, DOCK initialization, clustering, rescoring
and output. The MPI workload records candidate evaluations, not wall time
per rank. The initial sweep alone does not measure speedup.
