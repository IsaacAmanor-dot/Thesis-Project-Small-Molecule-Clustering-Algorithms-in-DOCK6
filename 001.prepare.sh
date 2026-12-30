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
test -x "$DOCK_SERIAL"
SERIAL_LIBRARIES=$(ldd "$DOCK_SERIAL")
printf '%s\n' "$SERIAL_LIBRARIES"
if grep -Eq 'not found|libmpi(cxx)?\.so' <<< "$SERIAL_LIBRARIES"; then
    echo "Invalid serial executable dependencies." >&2
    exit 1
fi
command -v taskset >/dev/null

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

# Generate the frozen same-node array mapping.
"$PYTHON" - <<'GROUPS'
from pathlib import Path
import sys
sys.path.insert(0, "zzz.scripts")
from sweep import PLAN, read, group_text, NARRAY, NSCHEDULED
content = group_text(read(PLAN))
path = Path("zzz.inputs/array_groups.tsv")
if path.exists():
    assert path.read_text() == content
else:
    path.write_text(content)
print(f"PASS: {NARRAY} array groups covering {NSCHEDULED} scheduled calculations.")
GROUPS
