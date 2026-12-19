#!/bin/bash
# Resource requests are passed by 003.submit.sh from 000.configuration.sh.
set -eo pipefail

cd "${SLURM_SUBMIT_DIR}"
source 000.configuration.sh

module purge
unset LD_LIBRARY_PATH LD_RUN_PATH LIBRARY_PATH MPI_HOME
module load "$GCC_MODULE"
module load "$MPI_MODULE"
hash -r

export MPI_HOME="$(dirname "$(dirname "$(command -v mpicxx)")")"
export MPLBACKEND=Agg

# Prevent overlapping jobs for the same method.
exec 9>"$LOG_ROOT/method_${SLURM_ARRAY_TASK_ID}.lock"
flock -n 9

python3 -u - "$SLURM_ARRAY_TASK_ID" <<'PY'
import datetime
import json
import os
from pathlib import Path
import runpy
import shlex
import socket
import subprocess
import sys
import time

root = Path.cwd()
prep = runpy.run_path("001.prepare_benchmark.py")
check = runpy.run_path("004.check_results.py")
manifest = json.loads(prep["MANIFEST"].read_text())
if prep["digest"](prep["CONFIG"]) != manifest["configuration_sha256"]:
    raise RuntimeError("Configuration has changed since submission.")
prep["verify_assets"](manifest)
ranks = manifest["ranks"]
if ranks > min(int(os.environ["SLURM_CPUS_PER_TASK"]), len(os.sched_getaffinity(0))):
    raise RuntimeError("Insufficient allocated CPUs.")

task = int(sys.argv[1])
cases = [c for c in manifest["cases"] if c["task"] == task]
if len(cases) != 10:
    raise RuntimeError("Invalid array task.")
command = [str(Path(os.environ["MPI_HOME"]) / "bin/mpiexec"), "-launcher",
           "fork", "-hosts", socket.gethostname().split(".")[0],
           "-n", str(ranks), str(root / manifest["binary"]),
           "-i", "islands.in", "-o", "islands.out"]

for case in cases:
    directory = root / case["directory"]
    path = directory / "statistics.json"
    if path.exists():
        old = json.loads(path.read_text())
        if old["status"] == "completed":
            print(f"Already completed: {case['directory']}", flush=True)
            continue
        raise RuntimeError(f"Previous incomplete calculation: {directory}")
    if ((directory / "islands.in").read_text() != case["input"]
            or any((directory / name).exists() for name in
                   ("islands.out", "execution.log", "islands_clustered.mol2", "islands_fps.dat"))):
        raise RuntimeError(f"Input changed or existing output: {directory}")

    cpu = next((line.split(":", 1)[1].strip() for line in
                Path("/proc/cpuinfo").read_text().splitlines()
                if line.startswith("model name")), "unknown")
    result = {"status": "running", "cpu_model": cpu, "method": case["method"], "cutoff": case["cutoff"],
              "configuration": case["name"], "population": manifest["population"],
              "mpi_ranks": ranks, "node": socket.gethostname(),
              "array_job_id": os.environ["SLURM_ARRAY_JOB_ID"], "array_task": task,
              "started": datetime.datetime.now().astimezone().isoformat(),
              "command": shlex.join(command)}
    check["write_json"](path, result)
    print(f"[{case['index']}/10] {case['directory']}", flush=True)
    start = time.monotonic()
    try:
        with (directory / "execution.log").open("w") as stream:
            stream.write(shlex.join(command) + "\n")
            stream.flush()
            proc = subprocess.run(
                ["timeout", "--kill-after=15s", str(manifest["case_timeout"])] + command,
                cwd=directory, stdout=stream, stderr=subprocess.STDOUT)
        result["elapsed_seconds"] = time.monotonic() - start

        # DOCK creates one auxiliary .out file for each non-root MPI rank.
        # Preserve those diagnostics under zzz.logs, not the scientific directory.
        rank_errors = []
        rank_directory = root / "zzz.logs" / case["method"] / case["name"] / result["array_job_id"]
        for rank_log in directory.glob("islands.out.*"):
            if not rank_log.suffix[1:].isdigit():
                continue
            rank_directory.mkdir(parents=True, exist_ok=True)
            target = rank_directory / rank_log.name
            if target.exists():
                raise RuntimeError(f"Existing MPI rank log: {target}")
            rank_log.rename(target)
            with target.open(errors="replace") as stream:
                if any("ERROR:" in line for line in stream):
                    rank_errors.append(str(target))
        if rank_errors:
            raise RuntimeError("MPI worker error: " + ", ".join(rank_errors))
        if proc.returncode:
            raise RuntimeError(f"DOCK exit status: {proc.returncode}")
        result.update(check["collect"](case, manifest))
        result["status"] = "completed"
    except Exception as error:
        result.setdefault("elapsed_seconds", time.monotonic() - start)
        result.update(status="failed", error=str(error))
        check["write_json"](path, result)
        raise
    result["finished"] = datetime.datetime.now().astimezone().isoformat()
    check["write_json"](path, result)
    print(f"Completed in {result['elapsed_seconds']:.2f} seconds", flush=True)
PY
