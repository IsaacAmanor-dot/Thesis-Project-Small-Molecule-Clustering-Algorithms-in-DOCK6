#!/usr/bin/env python3
"""Summarize paired serial/MPI walltimes and validate scientific identity."""

import csv
import hashlib
import json
from pathlib import Path
import runpy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
ANALYSIS = ROOT / "zzz.analysis"
MANIFEST = json.loads((ROOT / "zzz.inputs/experiment.json").read_text())


def write_csv(name, columns, rows):
    with (ANALYSIS / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def main():
    ANALYSIS.mkdir(parents=True, exist_ok=True)
    runpy.run_path(str(ROOT / "004.check_results.py"))["report"]()
    cluster, runtime, workload = [], [], []
    groups = {}
    keys = ["total_islands", "mean_island_size", "largest_island",
            "singletons", "singleton_fraction", "similarity_calculations"]
    scores = ["HMS", "Tanimoto", "Volume_Overlap", "FMS", "FPS"]
    shared = ["method", "configuration", "cutoff", "population", "mode", "mpi_ranks"]
    for case in MANIFEST["cases"]:
        path = ROOT / case["directory"] / "statistics.json"
        if not path.is_file():
            continue
        data = json.loads(path.read_text())
        if data["status"] != "completed":
            continue
        provenance = json.loads((ROOT / "zzz.logs/workflow_provenance.json").read_text())
        if (data.get("experiment_kind") != "production"
                or data.get("workflow_commit") != provenance["workflow_commit"]
                or data.get("binary_sha256") != MANIFEST["assets"][case["binary"]]):
            raise RuntimeError(f"Unverified production record: {path}")
        info = {k: data[k] for k in shared}
        info["cutoff"] = json.dumps(data["cutoff"]) if isinstance(data["cutoff"], dict) else data["cutoff"]
        row = {**info, **{k: data[k] for k in keys}}
        for score in scores:
            for statistic in ("count", "mean", "median"):
                row[f"{score}_{statistic}"] = data["member_scores"].get(score, {}).get(statistic)
        cluster.append(row)
        runtime.append({**info, "elapsed_seconds": data["elapsed_seconds"],
                        "molecules_per_second": data["population"] / data["elapsed_seconds"],
                        "node": data["node"], "cpu_model": data.get("cpu_model", ""), "array_job_id": data["array_job_id"]})
        total = sum(data["rank_workload"].values())
        for rank, count in data["rank_workload"].items():
            workload.append({**info, "rank": rank, "candidate_evaluations": count,
                             "work_fraction": count / total if total else None})
        groups.setdefault(data["method"], []).append((case, data))

    write_csv("clustering_statistics.csv", shared + keys +
              [f"{m}_{s}" for m in scores for s in ("count", "mean", "median")], cluster)
    write_csv("runtime_statistics.csv", shared + ["elapsed_seconds", "molecules_per_second",
              "node", "cpu_model", "array_job_id"], runtime)
    write_csv("mpi_workload_statistics.csv", shared +
              ["rank", "candidate_evaluations", "work_fraction"], workload)

    paired = []
    for method, records in groups.items():
        configurations = {}
        for case, data in records:
            configurations.setdefault(case["name"], {})[case["mode"]] = (case, data)
        for name, modes in configurations.items():
            if set(modes) != {"serial", f"mpi_{MANIFEST['ranks']}"}:
                continue
            case, serial = modes["serial"]
            mpi_case, mpi = modes[f"mpi_{MANIFEST['ranks']}"]
            def mol2_digest(c):
                h = hashlib.sha256()
                with (ROOT / c["directory"] / "islands_clustered.mol2").open("rb") as stream:
                    for block in iter(lambda: stream.read(1024 * 1024), b""):
                        h.update(block)
                return h.hexdigest()
            identical = (mol2_digest(case) == serial["mol2_sha256"]
                         == mpi["mol2_sha256"] == mol2_digest(mpi_case))
            same_node = serial["node"] == mpi["node"]
            same_allocation = same_node and (
                serial["array_job_id"], serial["array_task"]) == (
                mpi["array_job_id"], mpi["array_task"])
            ts, tm = serial["elapsed_seconds"], mpi["elapsed_seconds"]
            paired.append({
                "method": method, "configuration": name, "index": case["index"],
                "cutoff": json.dumps(case["cutoff"]) if isinstance(case["cutoff"], dict) else case["cutoff"],
                "serial_seconds": ts, "mpi_seconds": tm,
                "speedup": ts / tm if identical and same_allocation and tm > 0 else None,
                "efficiency_percent": 100 * ts / (MANIFEST["ranks"] * tm)
                    if identical and same_allocation and tm > 0 else None,
                "identity": "PASS" if identical else "FAIL",
                "same_allocation": same_allocation,
                "serial_node": serial["node"], "mpi_node": mpi["node"],
            })

    columns = ["method", "configuration", "index", "cutoff", "serial_seconds",
               "mpi_seconds", "speedup", "efficiency_percent", "identity",
               "same_allocation", "serial_node", "mpi_node"]
    write_csv("paired_performance.csv", columns, paired)
    if any(row["identity"] != "PASS" for row in paired):
        raise RuntimeError("Serial/MPI scientific identity failure. Inspect paired_performance.csv.")
    valid = [row for row in paired if row["same_allocation"]]
    if len(valid) != len(paired):
        print("WARNING: Cross-allocation pairs excluded from comparative plots.")
    if not valid:
        print("No validated same-allocation pairs to plot.")
        return

    figures = ANALYSIS / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    overview, axes = plt.subplots(2, 4, figsize=(19, 9), constrained_layout=True)
    methods = list(dict.fromkeys(c["method"] for c in MANIFEST["cases"]))

    for ax, method in zip(axes.flat, methods):
        multi = method.startswith("Multi_Descriptor_")
        rows = sorted((r for r in valid if r["method"] == method),
                      key=lambda r: r["index"] if multi else float(r["cutoff"]))
        if not rows:
            ax.set_visible(False)
            continue
        x = [r["index"] if multi else float(r["cutoff"]) for r in rows]

        def draw(axis):
            axis.plot(x, [r["serial_seconds"] for r in rows], "o-",
                      color="#2166ac", label="Native serial")
            axis.plot(x, [r["mpi_seconds"] for r in rows], "s-",
                      color="#e66101", label=f"MPI ({MANIFEST['ranks']} ranks)")
            axis.set(title=method.replace("_", " "),
                     xlabel="Combined cutoff configuration" if multi else "Cutoff",
                     ylabel="Complete walltime (s)")
            if multi:
                axis.set_xticks(x)
                axis.set_xticklabels([f"C{i:02d}" for i in x])
            axis.grid(alpha=.2)
            axis.legend()

        draw(ax)
        fig, panel = plt.subplots(figsize=(8, 5), constrained_layout=True)
        draw(panel)
        directory = figures / method
        directory.mkdir(exist_ok=True)
        for ext in ("png", "pdf"):
            fig.savefig(directory / f"runtime_vs_cutoff.{ext}", dpi=200)
        plt.close(fig)

    overview.suptitle(f"{MANIFEST['system']} | {MANIFEST['population']:,} molecules | "
                      f"{len(valid)}/{len(MANIFEST['cases']) // 2} validated pairs")
    for ext in ("png", "pdf"):
        overview.savefig(figures / f"all_methods_runtime.{ext}", dpi=200)
    plt.close(overview)
    print(f"Analyzed {len(cluster)}/{len(MANIFEST['cases'])} calculations.")
    print(f"Scientific identity: {len(paired)} paired comparisons passed.")
    print(f"Same-allocation performance comparisons: {len(valid)}.")


if __name__ == "__main__":
    main()
