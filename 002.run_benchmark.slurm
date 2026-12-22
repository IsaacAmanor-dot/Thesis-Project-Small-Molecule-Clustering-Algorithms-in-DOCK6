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

python3 -u - "$SLURM_ARRAY_TASK_ID" "${1:-}" <<'PY'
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
if len(cases) != (20 if 1 <= task <= 6 else 10):
    raise RuntimeError("Invalid array task.")
smoke = sys.argv[2] == "--smoke"
workflow_commit = None

if smoke:
    selected = {2: "cutoff_0p7", 7: "configuration_10", 8: "configuration_10"}.get(task)
    cases = [dict(c, directory=c["directory"].replace("zzz.results/", "zzz.validation/", 1))
             for c in cases if c["name"] == selected]
    if len(cases) != 2:
        raise RuntimeError("Expected one validation pair.")
elif sys.argv[2]:
    raise RuntimeError("Unknown execution mode.")
else:
    provenance = json.loads((root / "zzz.logs/workflow_provenance.json").read_text())
    workflow_commit = provenance["workflow_commit"]
    if prep["digest"](prep["MANIFEST"]) != provenance["manifest_sha256"]:
        raise RuntimeError("Frozen experiment manifest changed.")
    for name, expected in provenance["workflow_sha256"].items():
        if prep["digest"](root / name) != expected:
            raise RuntimeError(f"Frozen workflow changed: {name}")

for position, case in enumerate(cases, 1):
    command = [str(root / case["binary"]), "-i", "islands.in", "-o", "islands.out"]
    if case["ranks"] > 0:
        command = [str(Path(os.environ["MPI_HOME"]) / "bin/mpiexec"), "-launcher",
                   "fork", "-hosts", socket.gethostname().split(".")[0],
                   "-n", str(case["ranks"])] + command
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
              "mode": case["mode"], "mpi_ranks": case["ranks"], "node": socket.gethostname(),
              "binary_sha256": manifest["assets"][case["binary"]],
              "experiment_kind": "validation" if smoke else "production",
              "workflow_commit": workflow_commit,
              "array_job_id": os.environ["SLURM_ARRAY_JOB_ID"], "array_task": task,
              "started": datetime.datetime.now().astimezone().isoformat(),
              "command": shlex.join(command)}
    check["write_json"](path, result)
    print(f"[{position}/{len(cases)}] {case['directory']}", flush=True)
    start = time.monotonic()
    try:
        with (directory / "execution.log").open("w") as stream:
            stream.write(shlex.join(command) + "\n")
            stream.flush()
            proc = subprocess.run(
                ["timeout", "--kill-after=15s", str(manifest["case_timeout"])] + command,
                cwd=directory, stdout=stream, stderr=subprocess.STDOUT)
        result["elapsed_seconds"] = time.monotonic() - start

        if proc.returncode:
            raise RuntimeError(f"DOCK exit status: {proc.returncode}")
        rank_logs = [p.name for p in directory.glob("islands.out.*")
                     if p.suffix[1:].isdigit()]
        if rank_logs:
            raise RuntimeError("Worker-log cleanup failed: " + ", ".join(rank_logs))
        result["worker_log_cleanup"] = "PASS"
        result.update(check["collect"](case, manifest))
        result["mol2_sha256"] = prep["digest"](directory / "islands_clustered.mol2")

        # Verify exact scientific output before accepting the second half of each pair.
        peer = next(c for c in cases if
                    c["method"] == case["method"] and c["name"] == case["name"]
                    and c["mode"] != case["mode"])
        peer_path = root / peer["directory"] / "statistics.json"
        if peer_path.is_file():
            comparison = json.loads(peer_path.read_text())
            if comparison["status"] == "completed":
                if comparison["mol2_sha256"] != result["mol2_sha256"]:
                    raise RuntimeError("Serial/MPI clustered MOL2 files differ.")
                result["paired_identity"] = "PASS"
                print("PASS: Serial/MPI clustered MOL2 identity.", flush=True)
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
