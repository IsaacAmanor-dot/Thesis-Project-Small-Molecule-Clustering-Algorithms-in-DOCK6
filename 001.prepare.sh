#!/bin/bash

set -eo pipefail

cd "$(dirname "$(realpath "$0")")"

source 000.configuration.sh

module purge

unset LD_LIBRARY_PATH LD_RUN_PATH LIBRARY_PATH MPI_HOME

module load "$GCC_MODULE"
module load "$MPI_MODULE"

export MPI_HOME="/gpfs/software/mpich-3.4.2"

export LD_LIBRARY_PATH="$MPI_RUNTIME"
export PATH="$MPI_HOME/bin:$PATH"

unset SMI_MPI_RESULT_EXCHANGE

hash -r


test -x "$DOCK_BIN"

LIBRARIES=$(ldd "$DOCK_BIN")

printf '%s\n' "$LIBRARIES"

if grep -q 'not found' <<< "$LIBRARIES"; then
    exit 1
fi

grep -Fq '/gpfs/software/mpich-3.4.2/lib/libmpi' <<< "$LIBRARIES"

grep -Fq '/gpfs/software/gcc/13.2.0/lib64/libstdc++.so.6' <<< "$LIBRARIES"

mkdir -p zzz.logs

exec 9>zzz.logs/prepare.lock

flock -n 9

"$PYTHON" zzz.scripts/sweep.py prepare

# Generate one array task per method and cutoff.
"$PYTHON" - <<'GROUPS'
from pathlib import Path
import json

plan = json.loads(
    Path("zzz.inputs/experiment.json").read_text()
)

populations = ["10k", "50k", "100k", "500k", "1M"]

groups = {}

for case in plan["cases"]:

    groups.setdefault(
        (case["method"], str(case["cutoff"])),
        []
    ).append(case)

assert len(groups) == 60

rows = []

for cases in groups.values():

    assert len(cases) == 10

    assert {
        (c["testset"], c["eds_setting"])
        for c in cases
    } == {
        (p, e)
        for p in populations
        for e in ("yes", "no")
    }

    cases.sort(
        key=lambda c: (
            populations.index(c["testset"]),
            c["eds_setting"] != "yes"
        )
    )

    rows.append([c["task"] for c in cases])

assert sorted(
    task for row in rows for task in row
) == list(range(1, 601))

content = "\n".join(
    "\t".join(map(str, row))
    for row in rows
) + "\n"

path = Path("zzz.inputs/array_groups.tsv")

if path.exists():
    assert path.read_text() == content
else:
    path.write_text(content)

print("PASS: 60 array tasks covering 600 calculations.")
GROUPS
