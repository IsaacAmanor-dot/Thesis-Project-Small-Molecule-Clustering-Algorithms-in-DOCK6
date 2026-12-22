# Similarity Island serial versus MPI-40 cutoff benchmark

The 2ITY benchmark uses 5,282 molecules, six single-score methods with ten
cutoffs each, and Multi-Descriptor Cartesian and MultiGrid with five original
combined configurations each (C01, C03, C05, C07, C10). Each configuration is
run with the native serial executable and the MPI executable using 40 ranks:
70 matched pairs, 140 calculations.

## Run

1. Configure paths and verify both cleanup-enabled executables.
2. Run `python3 001.prepare_benchmark.py` to freeze the existing 2ITY inputs,
   both binaries, build provenance and all 140 DOCK inputs.
3. Run `bash 003.submit.sh --smoke` and monitor with
   `python3 004.check_results.py --smoke`. The six validation calculations
   are isolated in `zzz.validation/` and excluded from production statistics.
4. Commit the workflow, then run `bash 003.submit.sh` after validation passes.
   Monitor all 140 new production calculations with `python3 004.check_results.py`.
   The workflow commit, manifest checksum, and script hashes are frozen in
   `zzz.logs/workflow_provenance.json`.
5. Analyze with `python3 005.analyze_results.py`.

Eight array tasks can run on eight exclusive nodes. Each task executes serial
and MPI-40 consecutively at each cutoff, with full scoring and retention.
The primary runtime is complete subprocess walltime including MPI finalization
and worker-log cleanup. Scientific identity is checked by clustered MOL2
checksums within each pair. Non-root output files must be absent on success;
failed calculations retain available diagnostics. The results are stored under
`zzz.results/<method>/<configuration>/<mode>/`. Completed runs are skipped on
resubmission; failed or incomplete runs require inspection before retrying.
Comparative plots and speedup use verified same-allocation pairs only.
