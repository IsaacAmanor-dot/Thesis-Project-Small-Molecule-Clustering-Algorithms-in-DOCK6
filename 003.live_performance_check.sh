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
from sweep import SIZES, NCASES, MODES, combinations, mode_label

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
    eds = case["execution_mode"]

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

    elif data.get("status") == "timed_out":
        code = "T"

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


print("\nCOMPREHENSIVE SERIAL AND MPI EDS BENCHMARK")
print(f"1O86 | {NCASES} calculations | MPI-40 | Array: {job or 'Not submitted'}")
print("60 tasks | Maximum concurrent nodes: 8\n")
header = f"{'Population':<12}" + "".join(f"{m:>18}" for m in MODES) + f"{'Progress':>12}"
print(header)
print("-" * len(header))
total = Counter()
for pop in populations:
    scheduled = {mode_label(m, e) for m, e in combinations(pop)}
    counts = summary[pop]
    total.update(counts)
    print(f"{pop:<12}" + "".join(
        f"{str(completed[pop,m])+'/60':>18}" if m in scheduled else f"{'N/A':>18}"
        for m in MODES
    ) + f"{100*counts['D']/(60*len(scheduled)):>11.1f}%")
print("-" * len(header))
print(f"Completed: {total['D']}/{NCASES} | Running: {total['R']} | Waiting: {total['W']}")
print(f"Ready: {total['A']} | Failed: {total['F']} | Timeout: {total['T']} | Incomplete: {total['I']}")
print(f"Missing: {total['M']} | Unknown: {total['?']} | Progress: {100*total['D']/NCASES:.2f}%")
print("\nCell order: serial_eds_off / serial_eds_on / mpi_eds_off / mpi_eds_on")
print("D=Done R=Running W=Waiting A=Ready F=Failed T=Timeout I=Incomplete M=Missing ?=Unknown -=Not scheduled")
for pop in populations:
    print(f"\nTESTSET: {pop}")
    header = f"{'Clustering method':<30}" + "".join(f"{'Cutoff '+str(i):>14}" for i in range(1,11))
    print(header)
    print("-"*len(header))
    for method in methods:
        cells = [c+":"+"/".join(v.get(m,"-") for m in MODES)
                 for c,v in states[pop,method].items()]
        print(f"{method:<30}"+"".join(f"{c:>14}" for c in cells))
print("\nCURRENTLY RUNNING CALCULATIONS")
print(f"{'Population':<12}{'Execution mode':<20}{'Method':<28}{'Cutoff':<9}{'Array task':<18}{'Node':<12}{'Elapsed':>12}")
for pop, mode, method, cutoff, task, node, duration in running:
    print(f"{pop:<12}{mode:<20}{method:<28}{cutoff:<9}{task:<18}{node:<12}{duration:>12}")
if not running:
    print("No calculations currently running.")
if not available:
    print("WARNING: Scheduler status unavailable.")
PY
