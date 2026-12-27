#!/bin/bash

set -eo pipefail

cd "$(dirname "$(realpath "$0")")"
source 000.configuration.sh

"$PYTHON" - <<'PY'
from pathlib import Path
from collections import Counter
from datetime import datetime
import json
import os
import subprocess
import sys

sys.path.insert(0, "zzz.scripts")
from sweep import SIZES, PAIRED, NCASES, NPAIRS, eds_settings

plan = json.loads(
    Path("zzz.inputs/experiment.json").read_text()
)

mapping = {}

for group, line in enumerate(
    Path("zzz.inputs/array_groups.tsv").read_text().splitlines(),
    1
):
    for task in map(int, line.split()):

        if task in mapping:
            raise RuntimeError(f"Duplicate task {task}")

        mapping[task] = group

assert sorted(mapping) == list(range(1, NCASES + 1))

receipt = Path("zzz.logs/submission.txt")

job = (
    receipt.read_text().strip().split(";")[0]
    if receipt.exists()
    else ""
)

active = {}
available = True

try:

    if job:

        output = subprocess.check_output(
            [
                "squeue", "-h", "-r",
                "-u", os.environ["USER"],
                "-o", "%i|%T|%N"
            ],
            text=True
        )

        for line in output.splitlines():

            identifier, state, node = line.strip().split("|", 2)

            active[identifier] = (state, node)

except (OSError, subprocess.CalledProcessError):

    available = False

populations = list(SIZES)

methods = [
    "HMS_Islands",
    "TAN_Islands",
    "VOL_Islands",
    "FMS_Islands",
    "FPS_Cartesian_Islands",
    "FPS_MultiGrid_Islands",
]

states = {}

summary = {
    population: Counter()
    for population in populations
}

completed = Counter()
running = []


def elapsed(data):

    try:

        start = datetime.fromisoformat(data["started"])
        now = datetime.now(start.tzinfo)

        seconds = max(
            0, int((now - start).total_seconds())
        )

        hours, seconds = divmod(seconds, 3600)
        minutes, seconds = divmod(seconds, 60)

        return f"{hours:02d}:{minutes:02d}:{seconds:02d}"

    except (KeyError, ValueError, TypeError):

        return "-"


for case in plan["cases"]:

    population = case["testset"]
    method = case["method"]
    cutoff = str(case["cutoff"])
    eds = case["eds_setting"]

    folder = Path(case["directory"])
    stats = folder / "statistics.json"

    data = (
        json.loads(stats.read_text())
        if stats.exists()
        else {}
    )

    identifier = f"{job}_{mapping[case['task']]}"

    queue_state, node = active.get(
        identifier, ("", "")
    )

    if data.get("status") == "completed":

        code = (
            "D"
            if (folder / "islands_clustered.mol2").is_file()
            else "I"
        )

    elif data.get("status") == "failed":

        code = "F"

    elif data.get("status") == "running":

        code = (
            ("R" if queue_state == "RUNNING" else "I")
            if available
            else "?"
        )

    elif not (folder / "islands.in").is_file():

        code = "M"

    elif queue_state:

        code = "W"

    elif job and not available:

        code = "?"

    elif any(
        (folder / name).exists()
        for name in (
            "islands.out",
            "execution.log",
            "islands_clustered.mol2"
        )
    ):

        code = "I"

    else:

        code = "A"

    states.setdefault(
        (population, method), {}
    ).setdefault(
        cutoff, {}
    )[eds] = code

    summary[population][code] += 1

    if code == "D":

        completed[population, eds] += 1

    if code == "R":

        running.append((
            population,
            eds,
            method,
            cutoff,
            identifier,
            data.get("node") or node or "-",
            elapsed(data)
        ))

# Population-level progress summary.

print()
print("COMPREHENSIVE MPI EDS PARAMETER SWEEP")
print()
print(f"System: 1O86 | MPI ranks: 40 | Calculations: {NCASES}")
print(f"Array job: {job or 'Not submitted'}")
print("Array tasks: 60 | Maximum concurrent nodes: 8")
print()

header = (
    f"{'Population':<12}"
    f"{'EDS ON':>9}"
    f"{'EDS OFF':>9}"
    f"{'Done':>7}"
    f"{'Running':>9}"
    f"{'Waiting':>9}"
    f"{'Ready':>8}"
    f"{'Failed':>8}"
    f"{'Incomp.':>9}"
    f"{'Missing':>9}"
    f"{'Unknown':>9}"
    f"{'Progress':>11}"
)

print(header)
print("-" * len(header))

total = Counter()

for population in populations:

    counts = summary[population]
    total.update(counts)

    on = completed[population, "yes"]
    off = completed[population, "no"]

    progress = 100 * counts["D"] / (60 * len(eds_settings(population)))
    off_label = f"{off}/60" if population in PAIRED else "N/A"

    print(
        f"{population:<12}"
        f'{str(on) + "/60":>9}'
        f"{off_label:>9}"
        f"{counts['D']:>7}"
        f"{counts['R']:>9}"
        f"{counts['W']:>9}"
        f"{counts['A']:>8}"
        f"{counts['F']:>8}"
        f"{counts['I']:>9}"
        f"{counts['M']:>9}"
        f"{counts['?']:>9}"
        f"{progress:>10.1f}%"
    )

print("-" * len(header))

on = sum(
    completed[p, "yes"]
    for p in populations
)

off = sum(
    completed[p, "no"]
    for p in populations
)

print(
    f"{'TOTAL':<12}"
    f'{str(on) + "/" + str(60*len(SIZES)):>9}'
    f'{str(off) + "/" + str(NPAIRS):>9}'
    f"{total['D']:>7}"
    f"{total['R']:>9}"
    f"{total['W']:>9}"
    f"{total['A']:>8}"
    f"{total['F']:>8}"
    f"{total['I']:>9}"
    f"{total['M']:>9}"
    f"{total['?']:>9}"
    f"{100 * total['D'] / NCASES:>10.1f}%"
)

# Paired EDS cutoff tables.

print()
print("CLUSTERING METHOD AND CUTOFF STATUS")
print()
print("Each cell: cutoff:EDS ON/EDS OFF")
print()
print("D = Done       R = Running    W = Waiting")
print("A = Ready      F = Failed     I = Incomplete")
print("M = Missing    ? = Unknown    - = Not scheduled")

for population in populations:

    print()
    print(f"TESTSET: {population}")
    print()

    header = (
        f"{'Clustering Method':<30}"
        + "".join(
            f"{'Cutoff ' + str(i):>10}"
            for i in range(1, 11)
        )
        + f"{'ON Done':>9}"
        + f"{'OFF Done':>10}"
        + f"{'Progress':>10}"
    )

    print(header)
    print("-" * len(header))

    for method in methods:

        values = states[population, method]

        cells = [
            f"{cutoff}:{status['yes']}/{status.get('no', '-')}"
            for cutoff, status in values.items()
        ]

        on = sum(
            status["yes"] == "D"
            for status in values.values()
        )

        off = sum(
            status.get("no") == "D"
            for status in values.values()
        )

        progress = 100 * (on + off) / (10 * len(eds_settings(population)))
        off_label = f"{off}/10" if population in PAIRED else "N/A"

        print(
            f"{method:<30}"
            + "".join(
                f"{cell:>10}"
                for cell in cells
            )
            + f'{str(on) + "/10":>9}'
            + f"{off_label:>10}"
            + f"{progress:>9.1f}%"
        )

    print("-" * len(header))

# Currently executing calculations.

print()
print("CURRENTLY RUNNING CALCULATIONS")
print()

header = (
    f"{'Population':<12}"
    f"{'EDS':<6}"
    f"{'Clustering Method':<30}"
    f"{'Cutoff':<10}"
    f"{'Array Task':<17}"
    f"{'Node':<12}"
    f"{'Elapsed':>12}"
)

print(header)
print("-" * len(header))

for population, eds, method, cutoff, task, node, duration in running:

    print(
        f"{population:<12}"
        f"{eds.upper():<6}"
        f"{method:<30}"
        f"{cutoff:<10}"
        f"{task:<17}"
        f"{node:<12}"
        f"{duration:>12}"
    )

if not running:

    print("No calculations currently running.")

if not available:

    print("WARNING: Scheduler status unavailable.")

print()
PY
