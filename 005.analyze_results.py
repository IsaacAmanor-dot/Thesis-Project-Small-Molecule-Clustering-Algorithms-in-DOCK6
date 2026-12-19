#!/usr/bin/env python3
"""Summarize completed MPI calculations and generate cutoff-dependent figures."""

import csv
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
    shared = ["method", "configuration", "cutoff", "population", "mpi_ranks"]
    for case in MANIFEST["cases"]:
        path = ROOT / case["directory"] / "statistics.json"
        if not path.is_file():
            continue
        data = json.loads(path.read_text())
        if data["status"] != "completed":
            continue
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

    if not cluster:
        print("No completed calculations to plot.")
        return

    figures = ANALYSIS / "figures"
    comparison = figures / "comparison"
    comparison.mkdir(parents=True, exist_ok=True)
    overview, axes = plt.subplots(3, 3, figsize=(14, 10), constrained_layout=True)
    for ax in axes.flat:
        ax.set_visible(False)

    for j, method in enumerate(dict.fromkeys(c["method"] for c in MANIFEST["cases"])):
        directory = figures / method
        directory.mkdir(parents=True, exist_ok=True)
        pairs = groups.get(method, [])
        if not pairs:
            continue
        multi = method == "Multi_Descriptor_Islands"
        x = [case["index"] if multi else float(case["cutoff"]) for case, _ in pairs]
        rows = [d for _, d in pairs]
        xlabel = "Cutoff configuration" if multi else "Similarity cutoff"

        def draw(ax, key, title, ylabel):
            ax.plot(x, [r[key] for r in rows], "o-", color="#2166ac")
            ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
            ax.set_xticks(x)
            if multi:
                ax.set_xticklabels([f"C{int(v)}" for v in x])
            ax.grid(alpha=.2)

        fig, ps = plt.subplots(2, 3, figsize=(13, 7), constrained_layout=True)
        fig.suptitle(f"{method.replace('_', ' ')} | N = {MANIFEST['population']:,} | {MANIFEST['ranks']} MPI ranks")
        for ax, (key, title, ylabel) in zip(ps.flat, [
            ("elapsed_seconds", "Runtime", "Seconds"),
            ("mean_island_size", "Mean island size", "Molecules / island"),
            ("singletons", "Singleton islands", "Count"),
            ("total_islands", "Total islands", "Count"),
            ("largest_island", "Largest island", "Molecules"),
            ("similarity_calculations", "Similarity evaluations", "Count"),
        ]):
            draw(ax, key, title, ylabel)
        fig.savefig(directory / "clustering_performance.png", dpi=200)
        plt.close(fig)

        metrics = pairs[0][0]["metrics"]
        fig, ps = plt.subplots(len(metrics), 1, figsize=(8, 3.2 * len(metrics)),
                               squeeze=False, constrained_layout=True)
        fig.suptitle(f"Head–member scores | N = {MANIFEST['population']:,}")
        for ax, metric in zip(ps.flat, metrics):
            for stat, marker in [("mean", "o"), ("median", "s")]:
                ax.plot(x, [r["member_scores"][metric][stat] if
                            r["member_scores"][metric][stat] is not None else float("nan")
                            for r in rows], marker=marker, label=stat.title())
            ax.set(title=metric, xlabel=xlabel, ylabel="Score")
            ax.set_xticks(x)
            ax.legend()
            ax.grid(alpha=.2)
        fig.savefig(directory / "head_member_scores.png", dpi=200)
        plt.close(fig)

        if any(r["rank_workload"] for r in rows):
            fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
            for case, r in pairs:
                work = sorted((int(k), v) for k, v in r["rank_workload"].items())
                if work:
                    total = sum(v for _, v in work)
                    if total:
                        ax.plot([k for k, _ in work], [100 * v / total for _, v in work],
                                ".-", label=case["name"])
            ax.axhline(100 / MANIFEST["ranks"], color="black", linestyle=":", label="Equal count")
            ax.set(title=f"MPI workload | N = {MANIFEST['population']:,}",
                   xlabel="MPI rank", ylabel="Candidate evaluations (%)")
            ax.legend(fontsize=8, ncol=2)
            fig.savefig(directory / "mpi_workload.png", dpi=200)
            plt.close(fig)

        ax = axes.flat[j]
        ax.set_visible(True)
        draw(ax, "elapsed_seconds", method.replace("_", " "), "Seconds")

    overview.suptitle(f"Runtime by method | N = {MANIFEST['population']:,} | {MANIFEST['ranks']} MPI ranks")
    overview.savefig(comparison / "runtime_by_method.png", dpi=200)
    plt.close(overview)
    print(f"Analyzed {len(cluster)}/{len(MANIFEST['cases'])} calculations.")


if __name__ == "__main__":
    main()
