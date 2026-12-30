#!/usr/bin/env python3

import argparse
import datetime
import subprocess
import sys

from collections import defaultdict
from pathlib import Path

import sweep
from benchmark_scope import excluded


ROOT = sweep.ROOT


def groups(plan):

    mapping = sweep.group_text(plan).splitlines()

    return {
        i: [plan["cases"][int(t)-1] for t in line.split()]
        for i, line in enumerate(mapping, 1)
    }


def completed(case, plan):

    folder = ROOT / case["directory"]
    path = folder / "statistics.json"

    if not path.is_file():
        return None

    record = sweep.read(path)

    if record.get("status") != "completed":
        return None

    sweep.require(
        record["task"] == case["task"]
        and record["execution_mode"] == case["execution_mode"]
        and record["binary_sha256"]
            == plan["binaries"][case["mode"]]["sha256"]
        and record["worker_log_cleanup"] == "PASS"
        and (folder / "islands_clustered.mol2").is_file()
        and (folder / "islands.out").is_file()
        and (folder / "execution.log").is_file(),
        f"Invalid completed calculation: {folder}"
    )

    return record


def pairs(cases):

    result = defaultdict(list)

    for case in cases:

        key = (
            case["testset"],
            case["method"],
            str(case["cutoff"])
        )

        result[key].append(case)

    for pair in result.values():

        sweep.require(
            len(pair) == len(
                sweep.combinations(pair[0]["testset"])
            )
            and {(c["mode"], c["eds_setting"]) for c in pair}
                == set(sweep.combinations(pair[0]["testset"])),
            "Invalid execution-mode group."
        )

    return list(result.values())


def preserved(pair, plan):

    records = [completed(c, plan) for c in pair]

    if any(r is None for r in records):
        return False

    # An EDS ON-only configuration needs no matched baseline.
    if len(pair) == 1:
        return True

    # Preserve only comparable same-node timing measurements.

    hosts = {
        (r["node"], r["cpu_model"])
        for r in records
    }

    return (
        len(hosts) == 1
        and records[0]["cpu_model"] != "unknown"
    )


def archive(case, stamp):

    folder = ROOT / case["directory"]

    sweep.require(
        (folder / "islands.in").read_text() == case["input"],
        f"Changed prepared input: {folder}"
    )

    outputs = [
        p for p in folder.iterdir()
        if p.name != "islands.in"
    ]

    if not outputs:
        return

    destination = (
        ROOT / "zzz.logs/recovery_archive"
        / stamp / case["directory"]
    )

    destination.mkdir(parents=True, exist_ok=False)

    for path in outputs:
        path.rename(destination / path.name)

    print(
        f"Archived previous attempt: {case['directory']}",
        file=sys.stderr
    )


def pending(cases, plan):

    keep = set()
    retry = set()

    stamp = datetime.datetime.now().strftime(
        "%Y%m%d_%H%M%S_%f"
    )

    for pair in pairs(cases):

        pair = [case for case in pair if not excluded(case)]

        if not pair:
            continue

        if preserved(pair, plan):

            keep.update(c["task"] for c in pair)

        else:

            for case in pair:

                path = (
                    ROOT / case["directory"]
                    / "statistics.json"
                )

                if path.exists():

                    status = sweep.read(path).get("status")

                    sweep.require(
                        status != "timed_out",
                        f"Time limit reached previously: {path}. "
                        "Review the time budget before retrying."
                    )

            for case in pair:

                archive(case, stamp)
                retry.add(case["task"])

    return keep, retry


PILOT = {
    ("10k", "HMS_Islands", -4),
    ("10k", "VOL_Islands", 1.0),
    ("10k", "TAN_Islands", 0.7),
    ("10k", "FMS_Islands", 0),
    ("10k", "FPS_Cartesian_Islands", 0),
    ("10k", "FPS_MultiGrid_Islands", 5),
    ("100k", "FPS_MultiGrid_Islands", 5),
}


def pilot_groups(plan):
    selected = {}

    for group, cases in groups(plan).items():
        c = cases[0]

        if (
            c["testset"],
            c["method"],
            float(c["cutoff"])
        ) in PILOT:

            selected[group] = cases

    sweep.require(
        len(selected) == 7
        and sum(map(len, selected.values())) == 27,
        "Incorrect production pilot."
    )

    return selected


def gate():
    plan = sweep.verify()

    for group, cases in pilot_groups(plan).items():

        sweep.require(
            preserved(cases, plan),
            f"Pilot group {group} incomplete."
        )

        records = [completed(c, plan) for c in cases]

        for c, record in zip(cases, records):

            sweep.require(
                sweep.digest(
                    ROOT / c["directory"] / "islands_clustered.mol2"
                ) == record["mol2_sha256"],
                f"Changed pilot output: {c['directory']}"
            )

        for key in (
            "mol2_sha256",
            "membership_sha256",
            "total_islands"
        ):
            sweep.require(
                len({r[key] for r in records}) == 1,
                f"Scientific mismatch in pilot group {group}: {key}"
            )

        print(f"PASS: Production pilot group {group} is byte-identical.")

    print("PASS: All 27 production pilot calculations verified.")


def prepare(pilot=False):

    plan = sweep.verify()

    total = sum(not excluded(case) for case in plan["cases"])
    sweep.require(total == sweep.NSCHEDULED, "Unexpected benchmark scope.")

    selected = []
    retained = 0
    scheduled = 0

    selected_groups = pilot_groups(plan) if pilot else groups(plan)

    for group, cases in selected_groups.items():

        keep, retry = pending(cases, plan)

        retained += len(keep)
        scheduled += len(retry)

        if retry:
            selected.append(str(group))

    print(
        f"Preserved calculations: {retained}/{total}",
        file=sys.stderr
    )

    print(
        f"Calculations to run: {scheduled}/{total}",
        file=sys.stderr
    )

    print(
        f"Array tasks required: {len(selected)}/{len(selected_groups)}",
        file=sys.stderr
    )

    print(",".join(selected))


def execute(group):

    plan = sweep.verify()
    cases = groups(plan)[group]

    # Repeat recovery checks after Slurm requeues a node failure.

    keep, retry = pending(cases, plan)

    failed = False

    for case in cases:

        task = case["task"]

        if excluded(case):
            print(f"Excluded by benchmark scope: {task}")
            continue

        if task in keep:

            print(f"Preserving completed calculation: {task}")
            continue

        if task not in retry:
            continue

        print(f"Starting calculation: {task}", flush=True)

        proc = subprocess.run(
            [sys.executable, "-u",
             str(ROOT / "zzz.scripts/sweep.py"),
             "run", str(task)]
        )

        if proc.returncode != 0:
            failed = True

    return int(failed)


if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["prepare", "pilot", "gate", "run"])
    parser.add_argument("group", type=int, nargs="?")

    args = parser.parse_args()

    if args.action in ("prepare", "pilot"):
        prepare(pilot=args.action == "pilot")
    elif args.action == "gate":
        gate()
    else:
        sys.exit(execute(args.group))
