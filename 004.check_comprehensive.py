#!/usr/bin/env python3

"""Monitor all comprehensive Similarity Island MPI testsets."""

from pathlib import Path
from collections import Counter
from contextlib import redirect_stdout
import io
import runpy
import sys

ROOT = Path(__file__).resolve().parent

TESTSETS = (
    "250k",
    "500k",
    "1M",
)

STATES = (
    "completed",
    "running",
    "pending",
    "ready",
    "failed",
    "incomplete",
    "missing",
)

LABELS = (
    "Done",
    "Running",
    "Waiting",
    "Ready",
    "Failed",
    "Incomplete",
    "Missing",
)

details = "--details" in sys.argv

results = {}
pilots = {}
total = Counter()

for name in TESTSETS:

    directory = ROOT / "zzz.testset" / name

    manifest = directory / "zzz.inputs/experiment.json"

    if not manifest.is_file():

        results[name] = Counter({"missing": 60})

        pilots[name] = "NOT PREPARED"

        total.update(results[name])

        continue

    checker = runpy.run_path(
        str(directory / "004.check_results.py")
    )

    buffer = io.StringIO()

    with redirect_stdout(buffer):

        rows = checker["report"]()

    if details:

        print()
        print(f"========== {name} ==========")
        print(buffer.getvalue())

    counts = Counter(
        row["status"] for row in rows
    )

    if len(rows) != 60:
        raise RuntimeError(f"Unexpected calculation count: {name}")

    results[name] = counts

    total.update(counts)

    pilot = next(
        row for row in rows
        if row["method"] == "FPS_MultiGrid_Islands"
        and row["configuration"] == "cutoff_5"
    )

    pilots[name] = pilot["status"].upper()


print()
print("COMPREHENSIVE SIMILARITY ISLAND MPI BENCHMARK")
print()
print("System              : 1O86")
print(f"Molecular testsets  : {len(TESTSETS)}")
print("MPI ranks           : 40")
print(f"Total calculations  : {60 * len(TESTSETS)}")
print()

header = (
    f"{'Population':<13}"
    + "".join(f"{label:>12}" for label in LABELS)
    + f"{'Progress':>12}"
)

print(header)
print("-" * len(header))


def display(name, counts):

    n = sum(counts.values())

    progress = 100 * counts["completed"] / n if n else 0

    print(
        f"{name:<13}"
        + "".join(
            f"{counts[state]:>12}"
            for state in STATES
        )
        + f"{progress:>11.1f}%"
    )


for name in TESTSETS:

    display(name, results[name])

print("-" * len(header))

display("TOTAL", total)

progress = total["completed"] / (60 * len(TESTSETS))

filled = int(50 * progress)

print()
print(
    "Overall progress: ["
    + "#" * filled
    + "-" * (50 - filled)
    + f"] {100 * progress:.1f}%"
)

print(f"Completed: {total['completed']}/{60 * len(TESTSETS)} calculations")

print()
print("FEASIBILITY PILOTS")
print("-" * 45)

print(f"{'Population':<15}{'Pilot status':<20}")

print("-" * 45)

for name in TESTSETS:

    print(f"{name:<15}{pilots[name]:<20}")

passed = sum(
    state == "COMPLETED"
    for state in pilots.values()
)

print()
print(f"Successful feasibility pilots: {passed}/{len(TESTSETS)}")

