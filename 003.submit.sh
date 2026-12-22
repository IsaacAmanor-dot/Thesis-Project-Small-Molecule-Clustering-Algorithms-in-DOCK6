#!/bin/bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source 000.configuration.sh

python3 001.prepare_benchmark.py
mkdir -p "$LOG_ROOT"
VALIDATION="$WORK_ROOT/zzz.validation"

exec 9>"$LOG_ROOT/submission.lock"
flock -n 9

ACTIVE="$(squeue -h -r -u "$USER" -o '%i')"

for RECEIPT in "$LOG_ROOT/submission.txt" "$VALIDATION/logs/submission.txt"; do
    if [[ -s "$RECEIPT" ]]; then
        OLD_JOB="$(cut -d';' -f1 "$RECEIPT")"
        if grep -Eq "^(${OLD_JOB})(_|$)" <<< "$ACTIVE"; then
            echo "ERROR: Benchmark array $OLD_JOB is active."
            exit 1
        fi
    fi
done

ARGS=()

if [[ "$#" == 1 && "$1" == "--smoke" ]]; then
    ARRAY="2,7,8%3"
    WALLTIME="02:00:00"
    JOB_NAME="${JOB_NAME}_Smoke"
    DEST_LOG="$VALIDATION/logs"
    ARGS=(--smoke)

elif [[ "$#" == 0 ]]; then
    ARRAY="1-8%${MAX_NODES}"
    DEST_LOG="$LOG_ROOT"

    if [[ -n "$(git status --porcelain)" ]]; then
        echo "ERROR: Commit the workflow before production submission."
        exit 1
    fi

else
    echo "Usage: bash 003.submit.sh [--smoke]"
    exit 1
fi

mkdir -p "$DEST_LOG"

python3 - "${1:-}" <<'PYTHON'
import datetime
import json
from pathlib import Path
import runpy
import subprocess
import sys

prep = runpy.run_path("001.prepare_benchmark.py")
digest = prep["digest"]
manifest_path = prep["MANIFEST"]
manifest = json.loads(manifest_path.read_text())

selection = {
    2: "cutoff_0p7",
    7: "configuration_10",
    8: "configuration_10"
}

selected = [
    c for c in manifest["cases"]
    if selection.get(c["task"]) == c["name"]
]

if len(selected) != 6:
    raise RuntimeError("Invalid smoke-test selection.")

def folder(case):
    return Path(
        case["directory"].replace(
            "zzz.results/", "zzz.validation/", 1
        )
    )

if sys.argv[1] == "--smoke":

    for c in selected:
        directory = folder(c)
        directory.mkdir(parents=True, exist_ok=True)
        target = directory / "islands.in"

        if not target.exists():
            target.write_text(c["input"])
        elif not (directory / "statistics.json").exists() and target.read_text() != c["input"]:
            raise RuntimeError(f"Validation input changed: {target}")

else:

    for a, b in zip(selected[::2], selected[1::2]):

        pair = [
            json.loads(
                (folder(c) / "statistics.json").read_text()
            )
            for c in (a, b)
        ]

        for case, d in zip((a, b), pair):
            if (
                d["status"] != "completed"
                or d["worker_log_cleanup"] != "PASS"
                or d["binary_sha256"] != manifest["assets"][case["binary"]]
                or digest(folder(case) / "islands_clustered.mol2") != d["mol2_sha256"]
                or any(folder(case).glob("islands.out.[0-9]*"))
            ):
                raise RuntimeError(f"Invalid validation result: {folder(case)}")

        if pair[0]["mol2_sha256"] != pair[1]["mol2_sha256"] or pair[1].get("paired_identity") != "PASS":
            raise RuntimeError("Validation identity failed.")

    print("PASS: All three independent smoke pairs verified.")

    filenames = (
        "000.configuration.sh",
        "001.prepare_benchmark.py",
        "002.run_benchmark.slurm",
        "003.submit.sh",
        "004.check_results.py",
        "005.analyze_results.py"
    )

    provenance = {
        "workflow_commit": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], text=True
        ).strip(),
        "manifest_sha256": digest(manifest_path),
        "workflow_sha256": {
            name: digest(Path(name))
            for name in filenames
        },
    }

    path = Path("zzz.logs/workflow_provenance.json")

    if path.exists():
        previous = json.loads(path.read_text())

        if any(previous.get(k) != v for k, v in provenance.items()):
            raise RuntimeError(
                "Production provenance changed; start a new experiment."
            )

    else:
        provenance["created_at"] = datetime.datetime.now().astimezone().isoformat()
        path.write_text(json.dumps(provenance, indent=2) + "\n")

    print("PASS: Production workflow provenance frozen.")

PYTHON

JOB_ID="$(sbatch --parsable \
    --job-name="$JOB_NAME" \
    --partition="$PARTITION" \
    --array="$ARRAY" \
    --nodes=1 --ntasks=1 \
    --cpus-per-task="$CORES_PER_NODE" \
    --exclusive --mem=0 \
    --time="$WALLTIME" \
    --output="$DEST_LOG/%A_%a.out" \
    --error="$DEST_LOG/%A_%a.err" \
    002.run_benchmark.slurm "${ARGS[@]}")"

printf '%s\n' "$JOB_ID" > "$DEST_LOG/submission.txt"
echo "Submitted benchmark array: $JOB_ID"
