#!/usr/bin/env python3
"""Summarize completed MPI calculations and generate cutoff-dependent figures."""

import csv
import hashlib
import re
import math
import json
from pathlib import Path
import runpy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.titlesize": 12,
    "legend.fontsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "lines.linewidth": 1.8,
    "lines.markersize": 5,
})

ROOT = Path(__file__).resolve().parent
ANALYSIS = ROOT / "zzz.analysis"
MANIFEST_PATH = ROOT / "zzz.inputs/experiment.json"

if not MANIFEST_PATH.is_file():
    print()
    print("005.analyze_results.py is a per-testset script; no manifest at")
    print(f"  {MANIFEST_PATH}")
    print()
    print("Run it from inside one population directory, for example")
    print(f"  cd {ROOT}/zzz.testset/1M && python3 005.analyze_results.py")
    print()
    print("For all populations at once, from the sweep root, run")
    print("  python3 005.analyze_comprehensive.py")
    print()
    raise SystemExit(1)

MANIFEST = json.loads(MANIFEST_PATH.read_text())


def write_csv(name, columns, rows):
    with (ANALYSIS / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


PHASES = {
    "input_preparation_seconds": "input preparation",
    "root_clustering_copy_seconds": "root clustering copy",
    "clustering_inclusive_seconds": "clustering inclusive",
    "root_callbacks_seconds": "root island callbacks",
    "root_rescoring_seconds": "root rescoring",
    "root_final_output_seconds": "root final output",
}

PHASE_COLUMNS = list(PHASES) + [
    "clustering_exclusive_seconds",
    "dock_elapsed_seconds",
    "root_physical_memory_gib",
]


def digest(path):
    h = hashlib.sha256()

    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)

    return h.hexdigest()


def timing_statistics(path):
    log = path.read_text()

    result = {}

    for key, label in PHASES.items():
        matches = re.findall(
            rf"SMI timing {label}:\s*([0-9.eE+-]+)\s*seconds",
            log
        )
        result[key] = float(matches[-1]) if matches else None

    inclusive = result["clustering_inclusive_seconds"]
    callbacks = result["root_callbacks_seconds"]

    result["clustering_exclusive_seconds"] = (
        inclusive - callbacks
        if inclusive is not None
        and callbacks is not None
        and inclusive >= callbacks
        else None
    )

    elapsed = re.findall(
        r"Total elapsed time:\s*([0-9.eE+-]+)\s*seconds",
        log
    )

    result["dock_elapsed_seconds"] = (
        float(elapsed[-1]) if elapsed else None
    )

    memory = re.findall(
        r"Physical memory used for this process:\s*(\d+)\s*kilobytes",
        log
    )

    result["root_physical_memory_gib"] = (
        int(memory[-1]) / 1024**2 if memory else None
    )

    ranks = re.findall(
        r"SMI MPI timing rank (\d+):\s*"
        r"evaluate=([0-9.eE+-]+)\s+"
        r"exchange=([0-9.eE+-]+)\s+"
        r"head_reload=([0-9.eE+-]+)\s*seconds",
        log
    )

    return result, ranks


def main():
    ANALYSIS.mkdir(parents=True, exist_ok=True)
    runpy.run_path(str(ROOT / "004.check_results.py"))["report"]()
    cluster, runtime, workload = [], [], []
    groups = {}
    rank_timings = []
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
        if (
            data.get("binary_sha256")
            != MANIFEST["assets"][MANIFEST["binary"]]
            or data.get("worker_log_cleanup") != "PASS"
        ):
            raise RuntimeError(f"Unverified calculation: {path}")

        output = ROOT / case["directory"] / "islands_clustered.mol2"

        if digest(output) != data.get("mol2_sha256"):
            raise RuntimeError(f"MOL2 checksum mismatch: {output}")

        phases, timings = timing_statistics(
            ROOT / case["directory"] / "islands.out"
        )

        data.update(phases)

        data["molecules_per_second"] = (
            data["population"] / data["elapsed_seconds"]
        )

        info = {k: data[k] for k in shared}

        for rank, evaluate, exchange, reload in timings:
            rank_timings.append({
                **info,
                "rank": int(rank),
                "evaluation_seconds": float(evaluate),
                "exchange_seconds": float(exchange),
                "head_reload_seconds": float(reload),
            })
        info["cutoff"] = json.dumps(data["cutoff"]) if isinstance(data["cutoff"], dict) else data["cutoff"]
        row = {**info, **{k: data[k] for k in keys}}
        for score in scores:
            for statistic in ("count", "mean", "median"):
                row[f"{score}_{statistic}"] = data["member_scores"].get(score, {}).get(statistic)
        cluster.append(row)
        runtime.append({**info,
                        **phases,
                        "elapsed_seconds": data["elapsed_seconds"],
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
              "node", "cpu_model", "array_job_id"]
              + PHASE_COLUMNS, runtime)

    write_csv(
        "mpi_rank_timings.csv",
        shared + [
            "rank",
            "evaluation_seconds",
            "exchange_seconds",
            "head_reload_seconds",
        ],
        rank_timings
    )
    write_csv("mpi_workload_statistics.csv", shared +
              ["rank", "candidate_evaluations", "work_fraction"], workload)

    if not cluster:
        print("No completed calculations to plot.")
        return

    figures = ANALYSIS / "figures"
    figures.mkdir(parents=True, exist_ok=True)

    methods = list(dict.fromkeys(
        c["method"] for c in MANIFEST["cases"]
    ))

    titles = {
        "HMS_Islands": "HMS Islands",
        "TAN_Islands": "Tanimoto Islands",
        "VOL_Islands": "Volume Overlap Islands",
        "FMS_Islands": "FMS Islands",
        "FPS_Cartesian_Islands": "Cartesian FPS Islands",
        "FPS_MultiGrid_Islands": "MultiGrid FPS Islands",
    }

    specs = [
        ("elapsed_seconds", "runtime", "Complete walltime (s)", 1),
        ("clustering_exclusive_seconds", "exclusive_clustering",
         "Exclusive clustering time (s)", 1),
        ("total_islands", "island_count", "Number of islands", 1),
        ("mean_island_size", "mean_island_size",
         "Mean island size", 1),
        ("largest_island", "largest_island",
         "Largest island (molecules)", 1),
        ("singletons", "singleton_count", "Singleton islands", 1),
        ("singleton_fraction", "singleton_fraction",
         "Singleton islands (%)", 100),
        ("similarity_calculations", "similarity_calculations",
         "Similarity evaluations", 1),
        ("molecules_per_second", "throughput",
         "Molecules per second", 1),
        ("root_physical_memory_gib", "root_memory",
         "Rank-0 physical memory (GiB)", 1),
    ]

    mpi_label = f"MPI ({MANIFEST['ranks']} ranks)"

    header = (
        f"{MANIFEST['system']} | "
        f"{MANIFEST['population']:,} molecules | "
        f"{len(cluster)}/{len(MANIFEST['cases'])} "
        "validated calculations"
    )

    def save(fig, prefix):
        for ext in ("png", "pdf"):
            fig.savefig(
                prefix.with_suffix("." + ext),
                dpi=600,
                bbox_inches="tight",
                facecolor="white"
            )
        plt.close(fig)

    def ordered(method):
        completed = {
            case["name"]: data
            for case, data in groups.get(method, [])
        }

        cases = sorted(
            (c for c in MANIFEST["cases"] if c["method"] == method),
            key=lambda c: float(c["cutoff"])
        )

        return [
            (case, completed.get(case["name"], {}))
            for case in cases
        ]

    def values(pairs, key, factor=1):
        return [
            row[key] * factor
            if row.get(key) is not None
            else math.nan
            for _, row in pairs
        ]

    def draw(ax, method, key, ylabel, factor):
        pairs = ordered(method)

        x = [float(case["cutoff"]) for case, _ in pairs]
        y = values(pairs, key, factor)

        ax.set_xlabel("Cutoff")
        ax.set_ylabel(ylabel)

        if not any(math.isfinite(v) for v in y):
            ax.text(
                0.5, 0.5, "No validated data",
                transform=ax.transAxes,
                ha="center", va="center"
            )
            return False

        ax.plot(
            x, y, "o-",
            color="#0072B2",
            label=mpi_label
        )

        ax.grid(axis="y", alpha=0.25)

        positive = [v for v in y if math.isfinite(v) and v > 0]

        if (
            positive
            and all(v > 0 for v in y if math.isfinite(v))
            and max(positive) / min(positive) >= 100
        ):
            ax.set_yscale("log")

        return True

    for key, stem, ylabel, factor in specs:

        if not any(
            row.get(key) is not None
            for pairs in groups.values()
            for _, row in pairs
        ):
            continue

        overview, axes = plt.subplots(
            2, 3, figsize=(14, 8),
            constrained_layout=True
        )

        overview.suptitle(header)

        for j, method in enumerate(methods):
            ax = axes.flat[j]

            ax.set_title(titles[method])

            ax.text(
                -0.1, 1.06, f"({chr(97 + j)})",
                transform=ax.transAxes
            )

            if draw(ax, method, key, ylabel, factor):
                ax.legend(frameon=False)

            directory = figures / method
            directory.mkdir(exist_ok=True)

            fig, panel = plt.subplots(
                figsize=(7, 5),
                constrained_layout=True
            )

            if draw(panel, method, key, ylabel, factor):
                panel.legend(frameon=False)

                save(
                    fig,
                    directory / f"{stem}_vs_cutoff"
                )
            else:
                plt.close(fig)

        save(overview, figures / f"all_methods_{stem}")

    for method in methods:

        pairs = ordered(method)

        if not groups.get(method):
            continue

        directory = figures / method
        directory.mkdir(exist_ok=True)

        metric = pairs[0][0]["metrics"][0]
        x = [float(case["cutoff"]) for case, _ in pairs]

        fig, ax = plt.subplots(
            figsize=(7, 5),
            constrained_layout=True
        )

        for stat, color, marker in (
            ("mean", "#0072B2", "o"),
            ("median", "#D55E00", "s")
        ):
            scores = []

            for _, row in pairs:
                value = (
                    row.get("member_scores", {})
                    .get(metric, {}).get(stat)
                )
                scores.append(
                    value if value is not None else math.nan
                )

            ax.plot(
                x, scores, marker=marker,
                color=color, label=stat.title()
            )

        ax.set_xlabel("Cutoff")
        ax.set_ylabel("Head-member similarity score")
        ax.grid(axis="y", alpha=0.25)
        ax.legend(frameon=False)

        save(fig, directory / "head_member_scores")

        fig, ax = plt.subplots(
            figsize=(8, 5),
            constrained_layout=True
        )

        for case, row in pairs:
            work = sorted(
                (int(rank), count)
                for rank, count in
                row.get("rank_workload", {}).items()
            )

            total = sum(count for _, count in work)

            if total:
                ax.plot(
                    [rank for rank, _ in work],
                    [
                        100 * count / total
                        for _, count in work
                    ],
                    ".-",
                    label=f"Cutoff {case['cutoff']}"
                )

        ax.axhline(
            100 / MANIFEST["ranks"],
            color="black",
            linestyle=":",
            label="Equal workload"
        )

        ax.set_xlabel("MPI rank")
        ax.set_ylabel("Candidate evaluations (%)")
        ax.legend(frameon=False, ncol=2, fontsize=9)
        ax.grid(axis="y", alpha=0.25)

        save(fig, directory / "mpi_workload")

    print(f"Analyzed {len(cluster)}/{len(MANIFEST['cases'])} calculations.")


if __name__ == "__main__":
    main()
