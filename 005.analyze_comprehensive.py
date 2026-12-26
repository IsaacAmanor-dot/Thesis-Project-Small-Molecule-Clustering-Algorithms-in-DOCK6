#!/usr/bin/env python3
"""Run the per-testset analysis for every population and merge the tables."""

import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ANALYSIS = ROOT / "zzz.analysis"

TESTSETS = subprocess.check_output(
    ["bash", "-c",
     'source "$1" && printf "%s" "$TESTSETS"',
     "bash", str(ROOT / "000.configuration.sh")],
    text=True
).split()

TABLES = (
    "clustering_statistics.csv",
    "runtime_statistics.csv",
    "mpi_rank_timings.csv",
    "mpi_workload_statistics.csv",
)


def analyze(testset):
    directory = ROOT / "zzz.testset" / testset
    script = directory / "005.analyze_results.py"

    if not script.is_file():
        return "missing", "no 005.analyze_results.py"

    proc = subprocess.run(
        [sys.executable, str(script)],
        cwd=directory,
        capture_output=True,
        text=True
    )

    tail = (proc.stdout + proc.stderr).strip().splitlines()

    return (
        "ok" if proc.returncode == 0 else "failed",
        tail[-1] if tail else ""
    )


def merge(name):
    columns = None
    rows = []
    seen = []

    for testset in TESTSETS:
        path = ROOT / "zzz.testset" / testset / "zzz.analysis" / name

        if not path.is_file():
            continue

        with path.open(newline="") as stream:
            reader = csv.DictReader(stream)

            if columns is None:
                columns = reader.fieldnames

            elif reader.fieldnames != columns:
                raise RuntimeError(
                    f"Column mismatch in {path}"
                )

            count = 0

            for row in reader:
                rows.append(row)
                count += 1

        seen.append(f"{testset}:{count}")

    if columns is None:
        return None, []

    ANALYSIS.mkdir(parents=True, exist_ok=True)
    target = ANALYSIS / name.replace(".csv", "_all_populations.csv")

    with target.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

    return target, seen


def main():
    print()
    print("COMPREHENSIVE ANALYSIS")
    print()
    print(f"{'Population':<13}{'Status':<10}Last message")
    print("-" * 78)

    failures = 0

    for testset in TESTSETS:
        status, message = analyze(testset)

        if status != "ok":
            failures += 1

        print(f"{testset:<13}{status:<10}{message[:55]}")

    print()
    print("MERGED TABLES")
    print()

    for name in TABLES:
        target, seen = merge(name)

        if target is None:
            print(f"{name:<34}no per-population file found")
            continue

        print(f"{target.name:<42}{sum(int(s.split(':')[1]) for s in seen):>7} rows")
        print(f"{'':<42}{' '.join(seen)}")

    print()

    if failures:
        print(f"{failures} population(s) did not analyze cleanly.")
        raise SystemExit(1)

    print("All populations analyzed.")


if __name__ == "__main__":
    main()
