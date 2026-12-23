#!/bin/bash

set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"
source 000.configuration.sh

MODE="${1:---production}"

case "$MODE" in
    --grids-only|--pilot|--production) ;;
    *)
        echo "Usage: bash 003.submit.sh [--grids-only|--pilot|--production]"
        exit 1
        ;;
esac

mkdir -p "$LOG_ROOT"

exec 9>"$LOG_ROOT/submission.lock"
flock -n 9

# Generate scoring grids only when validated assets are unavailable.
if [[ ! -s "$SOURCE_MANIFEST" ]]; then

    if [[ ! -s "$MG_ROOT/generation_inputs.json" ]]; then
        python3 000.prepare_multigrid.py prepare
    fi

    sbatch --wait \
        --partition="$GRID_PARTITION" \
        --time="$GRID_WALLTIME" \
        --job-name="${SYSTEM}_MultiGrid" \
        --output="$LOG_ROOT/multigrid-%j.out" \
        --error="$LOG_ROOT/multigrid-%j.err" \
        000.generate_multigrid.slurm

fi

# Verify the generated scoring assets.
python3 - <<'PY'
import hashlib
import json
import os
from pathlib import Path

root = Path(os.environ["MG_ROOT"])

result = json.loads(
    (root / "logs/generation_result.json").read_text()
)

if result["status"] != "validated":
    raise RuntimeError("Grid generation has not been validated.")

if result["components"] != 20:
    raise RuntimeError("Expected 20 MultiGrid components.")

assets = json.loads(
    (root / "asset_manifest.json").read_text()
)

for name, expected in assets.items():
    h = hashlib.sha256()

    with (root / name).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)

    if h.hexdigest() != expected:
        raise RuntimeError(f"Grid asset checksum mismatch: {name}")

print("PASS: All scoring-grid assets verified.")
PY

if [[ "$MODE" == "--grids-only" ]]; then
    exit 0
fi

python3 001.prepare_benchmark.py

# Prevent overlapping benchmark submissions.
if [[ -s "$LOG_ROOT/submission.txt" ]]; then
    OLD_JOB="$(cut -d';' -f1 "$LOG_ROOT/submission.txt")"
    ACTIVE="$(squeue -h -r -u "$USER" -o '%i')"

    if grep -Eq "^(${OLD_JOB})(_|$)" <<< "$ACTIVE"; then
        echo "ERROR: Benchmark array $OLD_JOB is active."
        exit 1
    fi
fi

# Use MultiGrid FPS cutoff 5 as the large-population pilot.
if [[ "$MODE" == "--pilot" ]]; then
    ARRAY="56"
else
    python3 - <<'PY'
import hashlib
import json
from pathlib import Path

manifest = json.loads(
    Path("zzz.inputs/experiment.json").read_text()
)

case = next(c for c in manifest["cases"] if c["task"] == 56)

directory = Path(case["directory"])
path = directory / "statistics.json"

if not path.is_file():
    raise RuntimeError("Run the testset pilot first.")

data = json.loads(path.read_text())

if (
    data.get("status") != "completed"
    or data.get("worker_log_cleanup") != "PASS"
    or data.get("binary_sha256") !=
       manifest["assets"][manifest["binary"]]
):
    raise RuntimeError("Pilot validation has not passed.")

h = hashlib.sha256()

with (directory / "islands_clustered.mol2").open("rb") as stream:
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        h.update(block)

if h.hexdigest() != data.get("mol2_sha256"):
    raise RuntimeError("Pilot output checksum mismatch.")

print("PASS: Production pilot validated.")
PY

    ARRAY="1-55,57-60%${MAX_NODES}"
fi

JOB_ID="$(sbatch --parsable \
    --job-name="$JOB_NAME" \
    --partition="$PARTITION" \
    --array="$ARRAY" \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task="$CORES_PER_NODE" \
    --exclusive \
    --mem=0 \
    --time="$WALLTIME" \
    --output="$LOG_ROOT/%A_%a.out" \
    --error="$LOG_ROOT/%A_%a.err" \
    002.run_benchmark.slurm)"

printf '%s\n' "$JOB_ID" > "$LOG_ROOT/submission.txt"

echo "Submitted benchmark array: $JOB_ID"
