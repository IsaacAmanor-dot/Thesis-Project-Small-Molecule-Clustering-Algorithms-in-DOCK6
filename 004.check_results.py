#!/usr/bin/env python3
"""Validate clustering results and report rank-specific MPI progress."""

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



def collect_phase_timing(log, console, ranks):
    number = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"

    labels = {
        "input preparation": "input_preparation_seconds",
        "root clustering copy": "root_clustering_copy_seconds",
        "clustering inclusive": "clustering_inclusive_seconds",
        "root island callbacks": "root_island_callbacks_seconds",
        "root rescoring": "root_rescoring_seconds",
        "root final output": "root_final_output_seconds",
    }

    data = {}

    for label, value in re.findall(
        rf"^[ \t]*SMI timing ([^:\n]+):[ \t]*({number}) seconds[ \t]*$",
        log, re.MULTILINE
    ):
        if label not in labels or labels[label] in data:
            raise RuntimeError(f"Unexpected or duplicate timing: {label}")

        data[labels[label]] = float(value)

    if set(data) != set(labels.values()) or not all(
        math.isfinite(v) and v >= 0 for v in data.values()
    ):
        raise RuntimeError("Missing or invalid root phase timing.")

    inclusive = data["clustering_inclusive_seconds"]
    callbacks = data["root_island_callbacks_seconds"]

    if (
        callbacks > inclusive + 1e-5
        or data["root_rescoring_seconds"] > callbacks + 1e-5
    ):
        raise RuntimeError("Inconsistent nested phase timings.")

    data["clustering_exclusive_seconds"] = max(
        0.0, inclusive - callbacks
    )

    pattern = (
        rf"^[ \t]*SMI MPI timing rank (\d+): evaluate=({number}) "
        rf"exchange=({number}) head_reload=({number}) seconds[ \t]*$"
    )

    matches = re.findall(pattern, log, re.MULTILINE)

    if not matches:
        matches = re.findall(pattern, console, re.MULTILINE)

    rank_timing = {
        int(rank): dict(zip(
            ("evaluate_seconds", "exchange_seconds", "head_reload_seconds"),
            map(float, values)
        ))
        for rank, *values in matches
    }

    if (matches or ranks > 1) and (
        len(matches) != ranks
        or set(rank_timing) != set(range(ranks))
        or any(
            not math.isfinite(v) or v < 0
            for row in rank_timing.values() for v in row.values()
        )
    ):
        raise RuntimeError("Incomplete or invalid MPI timing diagnostics.")

    data["rank_timing"] = rank_timing

    for metric in ("evaluate", "exchange", "head_reload"):
        data[f"mpi_{metric}_max_seconds"] = max(
            (row[f"{metric}_seconds"] for row in rank_timing.values()),
            default=None
        )

    return data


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
    if manifest["ranks"] > 1:
        if (not re.search(rf"Similarity Island MPI processes:\s*{manifest['ranks']}\b", log)
                or "MPI molecular input agreement: PASS" not in log
                or len(pairs) != manifest["ranks"]
                or set(workload) != set(range(manifest["ranks"]))):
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
        **collect_phase_timing(log, console, manifest["ranks"]),
    }


def report():
    from collections import Counter

    manifest = json.loads(MANIFEST.read_text())

    jobs = {}
    scheduler_available = False

    try:
        result = subprocess.check_output(
            [
                "squeue", "-h", "-u", os.environ["USER"],
                "-o", "%i|%T"
            ],
            text=True,
            stderr=subprocess.DEVNULL
        )

        jobs = dict(
            line.split("|", 1)
            for line in result.splitlines()
            if "|" in line
        )

        scheduler_available = True

    except (OSError, KeyError, subprocess.CalledProcessError):
        pass

    receipt = ROOT / "zzz.logs/submission.txt"

    job_id = ""
    requested_method = ""
    requested_configuration = ""
    requested_ranks = set()

    if receipt.exists():
        fields = receipt.read_text().strip().split(";")
        job_id = fields[0]

        if len(fields) == 4:
            requested_method = fields[1]
            requested_configuration = fields[2]
            requested_ranks = {
                int(rank) for rank in fields[3].split()
            }

    rows = []

    for case in manifest["cases"]:
        folder = ROOT / case["directory"]
        file = folder / "statistics.json"

        data = json.loads(file.read_text()) if file.exists() else {}

        ranks = case["ranks"]
        status = data.get("status")

        scheduled = (
            case["method"] == requested_method
            and case["name"] == requested_configuration
            and ranks in requested_ranks
            and job_id in jobs
        )

        run_job = str(data.get("job_id") or "")

        if not run_job and scheduled:
            run_job = job_id

        state = jobs.get(run_job, "")

        if status == "completed":
            required = (
                "islands.in",
                "islands.out",
                "islands_clustered.mol2",
                "execution.log",
                "memory_usage.csv",
            )

            if not all(
                (folder / filename).is_file()
                for filename in required
            ):
                status = "missing"

            elif ranks > 1 and data.get("scientific_identity") != "PASS":
                status = "invalid"

        elif status == "running":
            if scheduler_available and run_job not in jobs:
                status = "incomplete"

        elif status != "failed":
            if not (folder / "islands.in").is_file():
                status = "missing"
            elif any(
                (folder / filename).exists()
                for filename in (
                    "islands.out",
                    "execution.log",
                    "islands_clustered.mol2",
                    "memory_usage.csv",
                )
            ):
                status = "incomplete"
            elif scheduled:
                status = "pending"
            else:
                status = "ready"

        rows.append({
            "method": case["method"],
            "configuration": case["name"],
            "mpi_ranks": ranks,
            "status": status,
            "job_id": run_job,
            "slurm_state": state,
            "elapsed_seconds": data.get("elapsed_seconds"),
            "scientific_identity": data.get("scientific_identity", ""),
            "error": data.get("error", ""),
        })

    destination = ROOT / "zzz.analysis/calculation_status.csv"
    destination.parent.mkdir(parents=True, exist_ok=True)

    if not rows:
        raise RuntimeError("Experiment contains no prepared calculations.")

    with destination.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0])
        )

        writer.writeheader()
        writer.writerows(rows)

    states = (
        "completed", "running", "pending", "ready",
        "failed", "incomplete", "missing", "invalid"
    )

    labels = (
        "Done", "Running", "Waiting", "Ready",
        "Failed", "Incomplete", "Missing", "Invalid"
    )

    header = (
        f"{'Method':<27}"
        + "".join(f"{label:>11}" for label in labels)
        + f"{'Progress':>12}"
    )

    print()
    print("SIMILARITY ISLAND MPI PERFORMANCE BENCHMARK")
    print(f"Population     : {manifest['population']:,}")
    print(f"MPI rank counts: {manifest['rank_counts']}")
    print(f"Calculations   : {len(rows)}")
    print(f"Last Slurm job : {job_id or 'Not submitted'}")
    print(f"Scheduler query: {'Available' if scheduler_available else 'Unavailable'}")
    print(header)
    print("-" * len(header))

    def print_row(name, selected):
        counts = Counter(row["status"] for row in selected)
        progress = 100 * counts["completed"] / len(selected)

        print(
            f"{name:<27}"
            + "".join(f"{counts[state]:>11}" for state in states)
            + f"{progress:>11.1f}%"
        )

    for method in dict.fromkeys(row["method"] for row in rows):
        print_row(
            method,
            [row for row in rows if row["method"] == method]
        )

    print("-" * len(header))
    print_row("TOTAL", rows)

    print()
    print("RANK-SPECIFIC PROGRESS")

    groups = {}

    for row in rows:
        key = (row["method"], row["configuration"])
        groups.setdefault(key, []).append(row)

    for (method, configuration), selected in groups.items():
        print(f"\n{method} / {configuration}")

        for row in sorted(
            selected,
            key=lambda item: item["mpi_ranks"]
        ):
            duration = row["elapsed_seconds"]
            elapsed = f"{duration:.2f} s" if duration is not None else ""

            print(
                f"  MPI {row['mpi_ranks']:>2}: "
                f"{row['status']:<12} "
                f"{elapsed:<14} "
                f"{row['scientific_identity']}"
            )

            if row["error"]:
                print(f"    {row['error']}")

    completed = sum(
        row["status"] == "completed"
        for row in rows
    )

    print()
    print(f"Completed: {completed}/{len(rows)}")
    print(f"Status report: {destination}")

    return rows


if __name__ == "__main__":
    report()
