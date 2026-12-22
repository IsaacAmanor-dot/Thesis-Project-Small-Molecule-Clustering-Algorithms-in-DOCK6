#!/usr/bin/env python3
"""Validate completed runs and report the state of the paired calculations."""

import csv
import itertools
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess

ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "zzz.inputs/experiment.json"


def write_json(path, data):
    path = Path(path)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    tmp.replace(path)


def mol2_records(path):
    # DOCK writes score annotations immediately before each MOL2 record.
    fields = {}
    with Path(path).open() as f:
        for line in f:
            match = re.search(r"Similarity_Island_(\w+):\s*(.*?)\s*$", line)
            if match:
                fields[match[1]] = match[2]
            if line.strip() == "@<TRIPOS>MOLECULE":
                yield next(f).strip(), fields
                fields = {}


def collect(case, manifest):
    directory = ROOT / case["directory"]
    log = (directory / "islands.out").read_text()
    console = (directory / "execution.log").read_text()
    if re.search(r"\bERROR:", log + console):
        raise RuntimeError("DOCK reported an error.")
    if log.count("Similarity Island clustering complete.") != 1:
        raise RuntimeError("Missing or duplicate clustering completion.")

    def number(pattern):
        matches = re.findall(pattern, log, re.MULTILINE)
        if len(matches) != 1:
            raise RuntimeError(f"Missing or duplicate summary: {pattern}")
        return int(matches[0])

    n = manifest["population"]
    islands = number(r"^Total Islands:[ \t]*(\d+)[ \t]*$")
    calculations = number(r"^Total [A-Za-z_]+ Calculations:[ \t]*(\d+)[ \t]*$")
    if (number(r"^Molecules Clustered:[ \t]*(\d+)[ \t]*$") != n
            or number(r"^Molecules rescored:[ \t]*(\d+)[ \t]*$") != n):
        raise RuntimeError("Unexpected clustered or rescored population.")

    entries = re.findall(r"^[^\n]+ ISLAND[ \t]+(\d+)[ \t]*\n"
                         r"Island Head:[ \t]*(.*?)\n"
                         r"Island Size:[ \t]*(\d+)[ \t]*$", log, re.MULTILINE)
    sizes = {int(i): (head.strip(), int(s)) for i, head, s in entries}
    if len(entries) != islands or len(sizes) != islands or sum(s for _, s in sizes.values()) != n:
        raise RuntimeError("Inconsistent island summary.")

    counts = {}
    member_scores = {metric: [] for metric in case["metrics"]}
    ranks_seen = set()
    inputs = mol2_records(ROOT / manifest["ligand"])
    outputs = mol2_records(directory / "islands_clustered.mol2")
    count = 0
    for source, output in itertools.zip_longest(inputs, outputs):
        if source is None or output is None or source[0] != output[0]:
            raise RuntimeError("Missing or reordered molecular records.")
        name, f = output
        i, rank, size = map(int, (f["ID"], f["Rank"], f["Cluster_Size"]))
        head, expected_size = sizes[i]
        if (size != expected_size or f["Head"] != head or not 1 <= rank <= size
                or (i, rank) in ranks_seen):
            raise RuntimeError("Inconsistent island annotation.")
        ranks_seen.add((i, rank))
        counts[i] = counts.get(i, 0) + 1
        head_role = rank == 1
        if f["Role"] != ("HEAD" if head_role else "MEMBER") or (head_role and name != head):
            raise RuntimeError("Incorrect island head/member annotation.")
        for metric, values in member_scores.items():
            v = float(f[metric])
            if not math.isfinite(v):
                raise RuntimeError(f"Nonfinite {metric} score.")
            if not head_role:
                values.append(v)
        count += 1
    if count != n or counts != {i: s for i, (_, s) in sizes.items()}:
        raise RuntimeError("Incorrect output population.")

    pairs = re.findall(r"MPI candidate evaluations on rank\s+(\d+):\s*(\d+)", log)
    workload = {int(rank): int(value) for rank, value in pairs}
    ranks = case["ranks"]
    if ranks > 1:
        if (not re.search(rf"Similarity Island MPI processes:\s*{ranks}\b", log)
                or "MPI molecular input agreement: PASS" not in log
                or len(pairs) != ranks
                or set(workload) != set(range(ranks))):
            raise RuntimeError("MPI diagnostics incomplete.")

    lengths = [s for _, s in sizes.values()]
    singletons = lengths.count(1)
    return {
        "population": n, "total_islands": islands, "mean_island_size": n / islands,
        "largest_island": max(lengths), "singletons": singletons,
        "singleton_fraction": singletons / islands,
        "similarity_calculations": calculations,
        "member_scores": {metric: {
            "count": len(values), "mean": statistics.mean(values) if values else None,
            "median": statistics.median(values) if values else None,
        } for metric, values in member_scores.items()},
        "rank_workload": workload,
    }


def report(smoke=False):
    manifest = json.loads(MANIFEST.read_text())
    if smoke:
        selected = {2: "cutoff_0p7", 7: "configuration_10", 8: "configuration_10"}
        manifest["cases"] = [
            dict(c, directory=c["directory"].replace("zzz.results/", "zzz.validation/", 1))
            for c in manifest["cases"] if selected.get(c["task"]) == c["name"]
        ]
    jobs = {}
    try:
        result = subprocess.check_output(
            ["squeue", "-h", "-r", "-u", os.environ["USER"], "-o", "%i|%T"],
            text=True, stderr=subprocess.DEVNULL)
        jobs = dict(line.split("|", 1) for line in result.splitlines())
        scheduler_available = True
    except (OSError, KeyError, subprocess.CalledProcessError):
        scheduler_available = False
    receipt = ROOT / ("zzz.validation/logs/submission.txt" if smoke else "zzz.logs/submission.txt")
    job_id = receipt.read_text().strip().split(";")[0] if receipt.exists() else ""
    rows = []
    for case in manifest["cases"]:
        folder = ROOT / case["directory"]
        file = folder / "statistics.json"
        data = json.loads(file.read_text()) if file.exists() else {}
        array_id = f"{job_id}_{case['task']}"
        state = jobs.get(array_id)
        status = data.get("status")
        if status == "completed":
            if not all((folder / f).is_file() for f in
                       ["islands.in", "islands.out", "islands_clustered.mol2", "execution.log"]):
                status = "missing"
        elif status == "running":
            run_id = f"{data.get('array_job_id')}_{case['task']}"
            if scheduler_available and run_id not in jobs:
                status = "incomplete"
        elif status != "failed":
            status = ("missing" if not (folder / "islands.in").is_file()
                      else "pending" if state else "ready")
        rows.append({"method": case["method"], "configuration": case["name"],
                     "mode": case["mode"],
                     "status": status, "array_task": array_id if job_id else "",
                     "slurm_state": state or "",
                     "error": data.get("error", "")})
    destination = ROOT / ("zzz.validation/calculation_status.csv" if smoke else "zzz.analysis/calculation_status.csv")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    from collections import Counter

    states = (
        "completed", "running", "pending", "ready",
        "failed", "incomplete", "missing"
    )

    labels = (
        "Done", "Running", "Waiting", "Ready",
        "Failed", "Incomplete", "Missing"
    )

    header = (
        f"{'Clustering Method':<38}"
        + "".join(f"{label:>12}" for label in labels)
        + f"{'Progress':>12}"
    )

    separator = "-" * len(header)

    print()
    print("SIMILARITY ISLAND SERIAL / MPI-40 " + ("VALIDATION" if smoke else "CUTOFF BENCHMARK"))
    print(f"Molecular population : {manifest['population']:,}")
    print(f"MPI ranks            : {manifest['ranks']}")
    print(f"Total calculations   : {len(rows)}")
    print(f"Slurm array job      : {job_id or 'Not submitted'}")
    print(header)
    print(separator)

    def print_row(name, selected):
        counts = Counter(row["status"] for row in selected)
        progress = 100 * counts["completed"] / len(selected)

        print(
            f"{name:<38}"
            + "".join(f"{counts[state]:>12}" for state in states)
            + f"{progress:>11.1f}%"
        )

    for method in dict.fromkeys(row["method"] for row in rows):
        selected = [row for row in rows if row["method"] == method]
        print_row(method, selected)
        for mode in dict.fromkeys(row["mode"] for row in selected):
            print_row("  " + mode, [row for row in selected if row["mode"] == mode])

    print(separator)
    print_row("TOTAL", rows)

    completed = sum(row["status"] == "completed" for row in rows)
    progress = completed / len(rows)

    width = 50
    filled = int(width * progress)
    bar = "#" * filled + "-" * (width - filled)

    print()
    print(f"Overall progress: [{bar}] {100 * progress:.1f}%")
    print(f"Completed: {completed}/{len(rows)} calculations")

    # Identify the active cutoff for each running method.
    active = [row for row in rows if row["status"] == "running"]

    if active:
        print()
        print("CURRENTLY RUNNING")
        print("-" * 72)
        print(f"{'Method':<38}{'Configuration':<26}{'Array task':<20}")
        print("-" * 72)

        for row in active:
            print(
                f"{row['method']:<38}"
                f"{row['configuration'] + '/' + row['mode']:<26}"
                f"{row['array_task']:<20}"
            )

    # Report calculations that require attention.
    problems = [
        row for row in rows
        if row["status"] in ("failed", "incomplete", "missing")
    ]

    if problems:
        print()
        print("CALCULATIONS REQUIRING ATTENTION")
        print("-" * 72)

        for row in problems:
            print(
                f"{row['method']}/{row['configuration']}/{row['mode']}: "
                f"{row['status']} -- {row['error']}"
            )

    print()
    print(f"Status report: {destination}")

    return rows


if __name__ == "__main__":
    import sys
    if sys.argv[1:] not in ([], ["--smoke"]):
        raise SystemExit("Usage: python3 004.check_results.py [--smoke]")
    report(smoke=sys.argv[1:] == ["--smoke"])
