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
import sys
sys.path.insert(0, "zzz.scripts")
from sweep import SIZES, eds_settings, NCASES, NPAIRS

plan = json.loads(
    Path("zzz.inputs/experiment.json").read_text()
)

populations = list(SIZES)

groups = {}

for case in plan["cases"]:

    groups.setdefault(
        (case["method"], str(case["cutoff"])),
        []
    ).append(case)

assert len(groups) == 60

rows = []

for cases in groups.values():

    assert len(cases) == sum(len(eds_settings(p)) for p in populations)

    assert {
        (c["testset"], c["eds_setting"])
        for c in cases
    } == {
        (p, e)
        for p in populations
        for e in eds_settings(p)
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
) == list(range(1, NCASES + 1))

content = "\n".join(
    "\t".join(map(str, row))
    for row in rows
) + "\n"

path = Path("zzz.inputs/array_groups.tsv")

if path.exists():
    assert path.read_text() == content
else:
    path.write_text(content)

print(f"PASS: 60 array tasks covering {NCASES} calculations and {NPAIRS} matched pairs.")
GROUPS
