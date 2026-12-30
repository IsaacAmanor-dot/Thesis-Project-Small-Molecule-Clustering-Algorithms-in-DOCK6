#!/usr/bin/env python3

import argparse
import datetime
import os
import subprocess

import sweep

from recovery import groups, completed
from benchmark_scope import excluded


parser = argparse.ArgumentParser()
parser.add_argument("job")
parser.add_argument("--cancel", action="store_true")

args = parser.parse_args()

receipt = sweep.ROOT / "zzz.logs/submission.txt"

job = receipt.read_text().strip().split(";")[0]

sweep.require(
    args.job.isdigit() and args.job == job,
    "Array ID does not match the current submission."
)

plan = sweep.verify()

sweep.require(
    sum(excluded(c) for c in plan["cases"]) == 20,
    "Unexpected exclusion count."
)

queue = subprocess.check_output(
    ["squeue", "-h", "-r", "-u", os.environ["USER"], "-o", "%i|%T"],
    text=True
)

active = dict(
    line.split("|", 1)
    for line in queue.splitlines() if line
)

targets = []

for group, cases in groups(plan).items():

    off = [c for c in cases if excluded(c)]

    if not off:
        continue

    on = [c for c in cases if not excluded(c)]

    sweep.require(
        len(off) == len(on) == 1,
        "Not a dedicated HMS pair."
    )

    sweep.require(
        on[0]["testset"] == off[0]["testset"]
        and on[0]["method"] == off[0]["method"]
        and str(on[0]["cutoff"]) == str(off[0]["cutoff"])
        and on[0]["execution_mode"] == "mpi_eds_on",
        "Unexpected HMS pair."
    )

    identifier = f"{job}_{group}"

    if active.get(identifier) != "RUNNING":
        continue

    path = sweep.ROOT / off[0]["directory"] / "statistics.json"

    data = sweep.read(path) if path.is_file() else {}

    if (
        data.get("status") == "running"
        and data.get("execution_mode") == "mpi_eds_off"
        and str(data.get("array_job_id")) == job
        and str(data.get("array_task_id")) == str(group)
        and completed(on[0], plan) is not None
    ):

        targets.append(identifier)

        print(
            f"{identifier}: {off[0]['testset']} "
            f"HMS {off[0]['cutoff']}; EDS ON preserved"
        )

    else:

        print(
            f"{identifier}: not cancelled; "
            "OFF run not confirmed with completed ON."
        )

if not targets:

    print("No confirmed running excluded calculations to cancel.")

elif args.cancel:

    logfile = sweep.ROOT / "zzz.logs/excluded_hms_cancellations.tsv"

    for identifier in targets:

        subprocess.run(["scancel", identifier], check=True)

        with logfile.open("a") as f:

            f.write(
                datetime.datetime.now().astimezone().isoformat()
                + "\t" + identifier + "\tHMS EDS OFF excluded\n"
            )

        print(f"Cancellation requested: {identifier}")

else:

    print("Dry run only. Repeat with --cancel to stop the listed tasks.")
