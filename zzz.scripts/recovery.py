#!/usr/bin/env python3

import argparse
import datetime
import subprocess
import shutil
import tempfile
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


def rewritten_input(case, plan):

    folder = ROOT / case["directory"]
    inp = folder / "islands.in"

    if inp.is_file() and inp.read_text() == case["input"]:
        return False

    stats = folder / "statistics.json"

    sweep.require(
        case["mode"] == "serial" and stats.is_file(),
        f"Unexpected prepared input change: {folder}"
    )

    record = sweep.read(stats)

    sweep.require(
        record.get("task") == case["task"]
        and record.get("mode") == case["mode"]
        and record.get("execution_mode") == case["execution_mode"]
        and record.get("binary_sha256")
            == plan["binaries"][case["mode"]]["sha256"],
        f"Cannot verify previous serial attempt: {folder}"
    )

    return True


def archive(case, stamp, plan):

    folder = ROOT / case["directory"]
    inp = folder / "islands.in"

    changed = rewritten_input(case, plan)

    outputs = [
        p for p in folder.iterdir()
        if p.name != "islands.in"
    ]

    if not outputs and not changed:
        return

    destination = (
        ROOT / "zzz.logs/recovery_archive"
        / stamp / case["directory"]
    )

    destination.mkdir(parents=True, exist_ok=False)

    if changed:

        # DOCK serial rewrites its input with the used parameters.
        if inp.is_file():
            shutil.copy2(inp, destination / inp.name)

        # Restore the frozen input before moving the prior attempt.
        with tempfile.NamedTemporaryFile(
            mode="w",
            dir=folder,
            prefix=".islands.in.restore.",
            delete=False
        ) as tmp:
            tmp.write(case["input"])
            tmp_path = Path(tmp.name)

        tmp_path.replace(inp)

        print(
            f"Restored frozen serial input: {case['directory']}",
            file=sys.stderr
        )

    for p in outputs:
        p.rename(destination / p.name)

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

                archive(case, stamp, plan)
                retry.add(case["task"])

    return keep, retry


def prepare():

    plan = sweep.verify()

    total = sum(not excluded(case) for case in plan["cases"])
    sweep.require(total == sweep.NSCHEDULED, "Unexpected benchmark scope.")

    # Validate all prepared inputs before archiving any attempts.
    for case in plan["cases"]:
        if not excluded(case):
            rewritten_input(case, plan)

    selected = []
    retained = 0
    scheduled = 0

    selected_groups = groups(plan)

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
    parser.add_argument("action", choices=["prepare", "run"])
    parser.add_argument("group", type=int, nargs="?")

    args = parser.parse_args()

    if args.action == "prepare":
        prepare()
    else:
        sys.exit(execute(args.group))
