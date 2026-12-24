#!/bin/bash

set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"

source 000.configuration.sh

if [[ -n "$TESTSET" ]]; then
    echo "Run this launcher from the comprehensive experiment root."
    exit 1
fi

MODE="${1:---submit}"

case "$MODE" in
    --prepare|--submit) ;;
    *)
        echo "Usage: bash 003.submit.sh [--prepare|--submit]"
        exit 1
        ;;
esac

mkdir -p "$LOG_ROOT"

exec 9>"$LOG_ROOT/submission.lock"
flock -n 9

if [[ -s "$LOG_ROOT/submission.txt" ]]; then
    echo "Existing comprehensive submission:"
    cat "$LOG_ROOT/submission.txt"
    exit 1
fi

for ASSET in zzz.datasets zzz.multigrid; do

    test -d "$SHARED_ASSETS/$ASSET"

    if [[ ! -e "$ASSET" && ! -L "$ASSET" ]]; then
        ln -s "$SHARED_ASSETS/$ASSET" "$ASSET"
    fi

    test "$(realpath "$ASSET")" = \
         "$(realpath "$SHARED_ASSETS/$ASSET")"

done

python3 003.verify_eds.py --prepare

python3 000.prepare_testsets.py

for TESTSET in $TESTSETS; do

    echo
    echo "Preparing: $TESTSET"

    (
        cd "$SWEEP_ROOT/zzz.testset/$TESTSET"
        python3 001.prepare_benchmark.py
        python3 001.prepare_benchmark.py --verify
    )

done

python3 - <<'AUDIT'
import os
import json
import hashlib
from pathlib import Path

root = Path(os.environ["SWEEP_ROOT"])

release = json.loads(
    (root / "zzz.comprehensive_experiment.json").read_text()
)

binary = Path(os.environ["DOCK_BIN"])

checksum = hashlib.sha256(binary.read_bytes()).hexdigest()

if release["binary_sha256"] != checksum:
    raise RuntimeError("Release executable checksum mismatch.")

methods = {
    "HMS_Islands": ("hms", "HMS_CUTOFFS"),
    "TAN_Islands": ("tanimoto", "TAN_CUTOFFS"),
    "VOL_Islands": ("volume_overlap", "VOL_CUTOFFS"),
    "FMS_Islands": ("fms", "FMS_CUTOFFS"),
    "FPS_Cartesian_Islands": ("fps", "FPS_CARTESIAN_CUTOFFS"),
    "FPS_MultiGrid_Islands": ("fps", "FPS_MULTIGRID_CUTOFFS"),
}

parameter = "similarity_island_use_early_descriptor_screening"

total = 0
eds_total = 0
control_total = 0
reference_layout = None

for name in os.environ["TESTSETS"].split():

    directory = root / "zzz.testset" / name

    manifest = json.loads(
        (directory / "zzz.inputs/experiment.json").read_text()
    )

    if manifest["population"] != release["testsets"][name]:
        raise RuntimeError(f"Incorrect population: {name}")

    if manifest["ranks"] != 40:
        raise RuntimeError(f"Incorrect MPI allocation: {name}")

    cases = manifest["cases"]

    if len(cases) != 60:
        raise RuntimeError(f"Incorrect case count: {name}")

    if sorted(c["task"] for c in cases) != list(range(1, 61)):
        raise RuntimeError(f"Invalid task identifiers: {name}")

    if manifest["binary"] != "zzz.executables/dock6.mpi":
        raise RuntimeError(f"Unexpected executable: {name}")

    snapshot = directory / manifest["binary"]

    actual = hashlib.sha256(snapshot.read_bytes()).hexdigest()

    if actual != checksum:
        raise RuntimeError(f"Obsolete executable snapshot: {name}")

    if manifest["assets"][manifest["binary"]] != checksum:
        raise RuntimeError(f"Incorrect manifest checksum: {name}")

    layout = []
    eds_count = 0
    control_count = 0

    for method, (metric, cutoff_variable) in methods.items():

        selected = [
            c for c in cases
            if c["method"] == method
        ]

        expected = os.environ[cutoff_variable].split()

        if [str(c["cutoff"]) for c in selected] != expected:
            raise RuntimeError(f"Incorrect cutoff sweep: {name}/{method}")

        for case in selected:

            path = directory / case["directory"] / "islands.in"

            if path.read_text() != case["input"]:
                raise RuntimeError(f"Input mismatch: {path}")

            parameters = dict(
                line.split(None, 1)
                for line in path.read_text().splitlines()
                if line.strip()
                and not line.lstrip().startswith("#")
            )

            if parameters["similarity_island_scoring_type"] != metric:
                raise RuntimeError(f"Incorrect scoring function: {path}")

            if metric in ("hms", "fms"):

                if parameters.get(parameter) != "yes":
                    raise RuntimeError(f"EDS is not enabled: {path}")

                eds_count += 1

            else:

                if parameter in parameters:
                    raise RuntimeError(f"Inapplicable EDS parameter: {path}")

                control_count += 1

            layout.append((
                case["task"],
                case["method"],
                str(case["cutoff"]),
            ))

    if eds_count != 20 or control_count != 40:
        raise RuntimeError(f"Incorrect EDS distribution: {name}")

    if reference_layout is None:
        reference_layout = layout

    elif layout != reference_layout:
        raise RuntimeError(f"Inconsistent task mapping: {name}")

    total += len(cases)
    eds_total += eds_count
    control_total += control_count

    print(f"PASS: {name}: 60 inputs, executable and cutoffs verified.")

if (total, eds_total, control_total) != (360, 120, 240):
    raise RuntimeError("Incomplete comprehensive experiment.")

print()
print("PASS: All 360 DOCK inputs verified.")
print("PASS: 120 EDS-enabled HMS/FMS calculations.")
print("PASS: 240 calculations without an EDS parameter.")
print("PASS: Identical task mapping across all six populations.")
print("PASS: Every executable matches the project-space EDS build.")
AUDIT

if [[ "$MODE" == "--prepare" ]]; then
    echo "PASS: All 360 calculations prepared."
    exit 0
fi

DEPENDENCY=()

if python3 003.verify_eds.py --gate; then

    echo "PASS: EDS regression completed."

else

    STATUS=$?

    if [[ "$STATUS" -ne 3 ]]; then
        echo "ERROR: EDS scientific validation failed." >&2
        exit 1
    fi

    REG_JOB="$(cut -d';' -f1 \
        "$EDS_REGRESSION_SUITE/zzz.logs/eds_submission.txt")"

    [[ "$REG_JOB" =~ ^[0-9]+$ ]]

    DEPENDENCY=(
        "--dependency=afterok:$REG_JOB"
        "--kill-on-invalid-dep=yes"
    )

    echo "Waiting for successful EDS regression: $REG_JOB"

fi

JOB_ID="$(sbatch --parsable \
    "${DEPENDENCY[@]}" \
    --job-name="$JOB_NAME" \
    --partition="$PARTITION" \
    --array="1-$ARRAY_TASKS" \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task="$CORES_PER_NODE" \
    --exclusive \
    --mem=0 \
    --time="$WALLTIME" \
    --chdir="$SWEEP_ROOT" \
    --output="$LOG_ROOT/sweep_%A_%a.out" \
    --error="$LOG_ROOT/sweep_%A_%a.err" \
    "$SWEEP_ROOT/002.run_sweep.slurm")"

printf '%s\n' "$JOB_ID" > "$LOG_ROOT/submission.txt"

for TESTSET in $TESTSETS; do

    printf '%s\n' "$JOB_ID" > \
        "$SWEEP_ROOT/zzz.testset/$TESTSET/zzz.logs/submission.txt"

done

echo
echo "Submitted comprehensive parameter sweep: $JOB_ID"
echo "Array tasks: 60"
echo "Molecular calculations: 360"
echo "Concurrency: Slurm-managed"
