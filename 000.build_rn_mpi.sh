#!/bin/bash

set -eo pipefail

ROOT=/gpfs/scratch/iamanor/Thesis_Projects/001_Similarity_Islands/002_Comprehensive_Test_on_RN_cores

DEV=/gpfs/projects/rizzo/iamanor/DOCK6_Development/Similarity_Island/009_SMI_HMS_MultiDescriptor_Optimization

SOURCE="$DEV/dock6_dev"

PREVIOUS="$DEV/zzz.build/hms_fms_memory_optimized"

BUILD="$ROOT/zzz.build/rn_opt3"

COMMIT=a83caeef60002a9671d1d769157553ebc2ec8f63

cd "$ROOT"

module purge

unset LD_LIBRARY_PATH LD_RUN_PATH LIBRARY_PATH MPI_HOME

module load gcc/13.2.0
module load mpich/gcc/3.4.2

export MPI_HOME="$(dirname "$(dirname "$(command -v mpicxx)")")"
export OMP_NUM_THREADS=1
export PATH="/cm/shared/apps/slurm/current/bin:$PATH"

test "$(git -C "$SOURCE" rev-parse "$COMMIT")" = "$COMMIT"
test -f "$PREVIOUS/mpi/install/config.h"
test ! -e "$BUILD"

grep -qw avx2 /proc/cpuinfo
grep -qw fma /proc/cpuinfo

mkdir -p \
    "$BUILD/mpi" \
    "$BUILD/executables" \
    "$BUILD/logs" \
    "$BUILD/metadata"

git -C "$SOURCE" archive "$COMMIT" |
    tar -xf - -C "$BUILD/mpi"

mkdir -p "$BUILD/mpi/bin"

cp "$PREVIOUS/mpi/install/config.h" \
    "$BUILD/mpi/install/config.h"

if grep -Fq "$PREVIOUS" "$BUILD/mpi/install/config.h"; then
    echo "ERROR: Build configuration references previous build directory."
    exit 1
fi

printf '%s\n' "$COMMIT" > \
    "$BUILD/metadata/source_commit.txt"

hostname > "$BUILD/metadata/hostname.txt"

lscpu > "$BUILD/metadata/cpu_information.txt"

free -h > "$BUILD/metadata/memory_information.txt"

module list > "$BUILD/metadata/modules.txt" 2>&1

g++ --version > "$BUILD/metadata/compiler.txt"

mpicxx -show > "$BUILD/metadata/mpi_wrapper.txt"

cp "$BUILD/mpi/install/config.h" \
    "$BUILD/metadata/config.h"

JOBS=$(nproc)

if (( JOBS > 12 )); then
    JOBS=12
fi

if [[ "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]]; then
    if (( JOBS > SLURM_CPUS_PER_TASK )); then
        JOBS=$SLURM_CPUS_PER_TASK
    fi
fi

echo
echo "========== RN MPI COMPILATION =========="
echo "Node: $(hostname)"
echo "Source commit: $COMMIT"
echo "Compilation jobs: $JOBS"
echo "MPI_HOME: $MPI_HOME"
echo

grep -E '^(CXX|CXXFLAGS|CC|CFLAGS|LIBS|DOCK_SUFFIX)' \
    "$BUILD/mpi/install/config.h" || true

make -C "$BUILD/mpi/install" -j "$JOBS" dock \
    2>&1 | tee "$BUILD/logs/build_mpi.log"

test -x "$BUILD/mpi/bin/dock6.mpi"

install -m 755 \
    "$BUILD/mpi/bin/dock6.mpi" \
    "$BUILD/executables/dock6.mpi"

(
    cd "$BUILD/executables"
    sha256sum dock6.mpi > SHA256SUMS
    sha256sum -c SHA256SUMS
)

ldd "$BUILD/executables/dock6.mpi" |
    tee "$BUILD/metadata/linked_libraries.txt"

if grep -q 'not found' "$BUILD/metadata/linked_libraries.txt"; then
    echo "ERROR: Missing runtime libraries."
    exit 1
fi

echo
echo "PASS: Exact Opt-III source commit."
echo "PASS: Previous compiler configuration preserved."
echo "PASS: Fresh RN MPI compilation."
echo "PASS: Executable checksum verified."
echo "PASS: Runtime libraries verified."
echo
echo "========== RN BUILD COMPLETE =========="

ls -lh "$BUILD/executables"
