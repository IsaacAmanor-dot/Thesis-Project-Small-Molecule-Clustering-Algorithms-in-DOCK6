#!/usr/bin/env python3

import json
import io
import runpy
import subprocess
from pathlib import Path
from collections import Counter
from contextlib import redirect_stdout

ROOT = Path(__file__).resolve().parent

TESTSETS = subprocess.check_output(
    ["bash", "-c",
     'source "$1" && printf "%s" "$TESTSETS"',
     "bash", str(ROOT / "000.configuration.sh")],
    text=True
).split()

STATES = (
    "completed", "running", "pending",
    "ready", "failed", "incomplete", "missing"
)

LABELS = (
    "Done", "Running", "Waiting",
    "Ready", "Failed", "Incomplete", "Missing"
)

SYMBOLS = dict(zip(STATES, "DRWAFIM"))

total = Counter()
results = {}

print()
print("COMPREHENSIVE EDS PARAMETER SWEEP")
print("System: 1O86 | MPI ranks: 40 | Calculations: 360")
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

    print(
        f"{name:<13}"
        + "".join(f"{counts[s]:>12}" for s in STATES)
        + f"{100*counts['completed']/n:>11.1f}%"
    )


for name in TESTSETS:

    directory = ROOT / "zzz.testset" / name

    manifest = directory / "zzz.inputs/experiment.json"

    if not manifest.exists():

        counts = Counter({"missing": 60})

    else:

        with redirect_stdout(io.StringIO()):

            checker = runpy.run_path(
                str(directory / "004.check_results.py")
            )

            rows = checker["report"]()

        if len(rows) != 60:
            raise RuntimeError(f"Invalid testset size: {name}")

        counts = Counter(r["status"] for r in rows)

        results[name] = (
            json.loads(manifest.read_text()), rows
        )

    total.update(counts)

    display(name, counts)

print("-" * len(header))
display("TOTAL", total)

print()
print(f"Validated calculations: {total['completed']}/360")
print(f"Overall progress: {100*total['completed']/360:.2f}%")

print()
print("D=Done R=Running W=Waiting A=Ready")
print("F=Failed I=Incomplete M=Missing")

active = []

for name, (manifest, rows) in results.items():

    lookup = {
        (row["method"], row["configuration"]): row
        for row in rows
    }

    print()
    print(f"TESTSET: {name}")

    print(
        f"{'Clustering Method':<30}"
        + "".join(f'{i:>9}' for i in range(1, 11))
        + f"{'Done':>9}"
    )

    print("-" * 129)

    methods = dict.fromkeys(
        case["method"] for case in manifest["cases"]
    )

    for method in methods:

        selected = [
            case for case in manifest["cases"]
            if case["method"] == method
        ]

        cells = []
        completed = 0

        for case in selected:

            row = lookup[(method, case["name"])]

            status = row["status"]

            cells.append(
                f"{case['cutoff']}:{SYMBOLS[status]}"
            )

            completed += status == "completed"

            if status == "running":
                active.append((name, row))

        print(
            f"{method:<30}"
            + "".join(f"{cell:>9}" for cell in cells)
            + f"{completed:>6}/10"
        )

if active:

    print()
    print("CURRENTLY RUNNING CALCULATIONS")

    print(
        f"{'Population':<13}"
        f"{'Method':<30}"
        f"{'Configuration':<24}"
        f"{'Array task':<22}"
    )

    for name, row in active:

        print(
            f"{name:<13}"
            f"{row['method']:<30}"
            f"{row['configuration']:<24}"
            f"{row['array_task']:<22}"
        )
