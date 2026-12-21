#!/usr/bin/env python3
"""Analyze MPI scaling, memory, workload and clustering identity."""

import csv
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
ANALYSIS = ROOT / "zzz.analysis"

MANIFEST = json.loads(
    (ROOT / "zzz.inputs/experiment.json").read_text()
)

GIB = 1024 ** 3


def write_csv(name, columns, rows):
    destination = ANALYSIS / name

    with destination.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns
        )

        writer.writeheader()
        writer.writerows(rows)

    print(f"CSV: {destination}")


def main():
    ANALYSIS.mkdir(parents=True, exist_ok=True)

    status_rows = runpy.run_path(
        str(ROOT / "004.check_results.py")
    )["report"]()

    completed = {
        (
            row["method"],
            row["configuration"],
            row["mpi_ranks"]
        )
        for row in status_rows
        if row["status"] == "completed"
    }

    shared = [
        "method", "configuration", "cutoff",
        "population", "mpi_ranks"
    ]

    cluster_keys = [
        "total_islands",
        "mean_island_size",
        "largest_island",
        "singletons",
        "singleton_fraction",
        "similarity_calculations",
    ]

    score_metrics = [
        "HMS", "Tanimoto", "Volume_Overlap", "FMS", "FPS"
    ]

    score_columns = [
        f"{metric}_{statistic}"
        for metric in score_metrics
        for statistic in ("count", "mean", "median")
    ]

    timing_columns = [
        "input_preparation_seconds",
        "root_clustering_copy_seconds",
        "clustering_inclusive_seconds",
        "clustering_exclusive_seconds",
        "root_island_callbacks_seconds",
        "root_rescoring_seconds",
        "root_final_output_seconds",
        "mpi_evaluate_max_seconds",
        "mpi_exchange_max_seconds",
        "mpi_head_reload_max_seconds",
    ]

    performance_columns = shared + timing_columns + [
        "elapsed_seconds",
        "clustering_exclusive_speedup",
        "clustering_exclusive_efficiency_percent",
        "original_scientific_identity",
        "original_strict_mol2_identity",
        "molecules_per_second",
        "speedup",
        "parallel_efficiency_percent",
        "peak_cgroup_memory_GiB",
        "initial_cgroup_memory_GiB",
        "peak_rank_rss_sum_GiB",
        "peak_individual_rank_rss_GiB",
        "memory_budget_GiB",
        "memory_threshold_GiB",
        "max_active_mpi_ranks",
        "workload_max_to_mean",
        "scientific_identity",
        "strict_mol2_identity",
        "same_cpu_as_mpi1",
        "same_node_as_mpi1",
        "node",
        "cpu_model",
        "job_id",
    ]

    cluster = []
    performance = []
    workloads = []
    groups = {}

    # Group only validated, completed calculations.
    for case in MANIFEST["cases"]:
        key = (
            case["method"], case["name"], case["ranks"]
        )

        if key not in completed:
            continue

        data = json.loads(
            (
                ROOT / case["directory"] / "statistics.json"
            ).read_text()
        )

        groups.setdefault(key[:2], []).append(data)

    plot_groups = {}

    for key, calculations in groups.items():
        calculations.sort(key=lambda data: data["mpi_ranks"])

        baseline = next(
            (
                data for data in calculations
                if data["mpi_ranks"] == 1
            ),
            None
        )

        plot_groups[key] = []

        for data in calculations:
            info = {name: data[name] for name in shared}

            if isinstance(info["cutoff"], dict):
                info["cutoff"] = json.dumps(info["cutoff"])

            ranks = data["mpi_ranks"]
            elapsed = data["elapsed_seconds"]

            same_cpu = bool(
                baseline
                and baseline.get("cpu_model")
                and baseline["cpu_model"] != "unknown"
                and baseline["cpu_model"] == data.get("cpu_model")
            )

            same_node = bool(
                baseline
                and baseline.get("node") == data.get("node")
            )

            identity = data.get("scientific_identity", "")

            comparable = (
                baseline is not None
                and baseline["elapsed_seconds"] > 0
                and elapsed > 0
                and (
                    ranks == 1
                    or (same_cpu and identity == "PASS")
                )
            )

            speedup = (
                baseline["elapsed_seconds"] / elapsed
                if comparable else None
            )

            efficiency = (
                100 * speedup / ranks
                if speedup is not None else None
            )

            workload = data.get("rank_workload", {})
            total_work = sum(workload.values())

            imbalance = (
                max(workload.values()) / (total_work / ranks)
                if workload and total_work > 0 else None
            )

            def gib(field):
                value = data.get(field)
                return value / GIB if value is not None else None

            exclusive = data.get("clustering_exclusive_seconds")
            base_exclusive = (
                baseline.get("clustering_exclusive_seconds")
                if baseline else None
            )
            exclusive_speedup = (
                base_exclusive / exclusive
                if comparable and exclusive and base_exclusive else None
            )

            row = {
                **info,
                **{field: data.get(field) for field in timing_columns},
                "elapsed_seconds": elapsed,
                "clustering_exclusive_speedup": exclusive_speedup,
                "clustering_exclusive_efficiency_percent": (
                    100 * exclusive_speedup / ranks
                    if exclusive_speedup is not None else None
                ),
                "original_scientific_identity":
                    data.get("original_scientific_identity"),
                "original_strict_mol2_identity":
                    data.get("original_strict_mol2_identity"),
                "molecules_per_second": (
                    data["population"] / elapsed
                    if elapsed > 0 else None
                ),
                "speedup": speedup,
                "parallel_efficiency_percent": efficiency,
                "peak_cgroup_memory_GiB":
                    gib("peak_cgroup_memory_bytes"),
                "initial_cgroup_memory_GiB":
                    gib("initial_cgroup_memory_bytes"),
                "peak_rank_rss_sum_GiB":
                    gib("peak_rank_rss_sum_bytes"),
                "peak_individual_rank_rss_GiB":
                    gib("peak_individual_rank_rss_bytes"),
                "memory_budget_GiB":
                    gib("memory_budget_bytes"),
                "memory_threshold_GiB":
                    gib("memory_threshold_bytes"),
                "max_active_mpi_ranks":
                    data.get("max_active_mpi_ranks"),
                "workload_max_to_mean": imbalance,
                "scientific_identity": identity,
                "strict_mol2_identity":
                    data.get("strict_mol2_identity"),
                "same_cpu_as_mpi1": same_cpu,
                "same_node_as_mpi1": same_node,
                "node": data.get("node"),
                "cpu_model": data.get("cpu_model"),
                "job_id": data.get("job_id"),
            }

            performance.append(row)
            plot_groups[key].append((row, workload))

            clustering = {
                **info,
                **{name: data[name] for name in cluster_keys},
            }

            for metric in score_metrics:
                for statistic in ("count", "mean", "median"):
                    clustering[f"{metric}_{statistic}"] = (
                        data["member_scores"]
                        .get(metric, {})
                        .get(statistic)
                    )

            cluster.append(clustering)

            for rank, count in sorted(
                workload.items(),
                key=lambda item: int(item[0])
            ):
                workloads.append({
                    **info,
                    "rank": int(rank),
                    "candidate_evaluations": count,
                    "work_fraction": (
                        count / total_work if total_work else None
                    ),
                })

    write_csv(
        "clustering_statistics.csv",
        shared + cluster_keys + score_columns,
        cluster
    )

    write_csv(
        "runtime_statistics.csv",
        performance_columns,
        performance
    )

    write_csv(
        "mpi_workload_statistics.csv",
        shared + [
            "rank", "candidate_evaluations", "work_fraction"
        ],
        workloads
    )

    if not performance:
        print("No completed calculations to analyze.")
        return

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figures = ANALYSIS / "figures" / "mpi_scaling"

    def values(rows, field):
        return [
            row[field] if row[field] is not None else float("nan")
            for row in rows
        ]

    for (method, configuration), pairs in plot_groups.items():
        directory = figures / method / configuration
        directory.mkdir(parents=True, exist_ok=True)

        rows = [row for row, _ in pairs]
        ranks = [row["mpi_ranks"] for row in rows]

        fig, axes = plt.subplots(
            2, 3,
            figsize=(15, 8),
            constrained_layout=True
        )

        fig.suptitle(
            f"{method} | {configuration} | "
            f"N = {MANIFEST['population']:,}"
        )

        panels = [
            ("elapsed_seconds", "Runtime", "Seconds"),
            ("speedup", "MPI speedup", "Speedup"),
            (
                "parallel_efficiency_percent",
                "Parallel efficiency", "Efficiency (%)"
            ),
            (
                "peak_cgroup_memory_GiB",
                "Peak job memory", "GiB"
            ),
            (
                "peak_rank_rss_sum_GiB",
                "Peak summed rank RSS", "GiB"
            ),
            (
                "workload_max_to_mean",
                "MPI load imbalance", "Maximum / mean"
            ),
        ]

        for ax, (field, title, ylabel) in zip(axes.flat, panels):
            ax.plot(
                ranks,
                values(rows, field),
                "o-",
                color="#2166ac",
                label="Measured"
            )

            ax.set(
                title=title,
                xlabel="MPI ranks",
                ylabel=ylabel
            )

            ax.set_xticks(ranks)
            ax.grid(alpha=0.25)

            if field == "speedup":
                ax.plot(
                    ranks, ranks,
                    "--",
                    color="gray",
                    label="Ideal"
                )
                ax.legend()

            if field == "parallel_efficiency_percent":
                ax.axhline(
                    100,
                    linestyle=":",
                    color="gray"
                )

            if field == "workload_max_to_mean":
                ax.axhline(
                    1,
                    linestyle=":",
                    color="gray"
                )

            if field == "peak_cgroup_memory_GiB":
                ax.plot(
                    ranks,
                    values(rows, "memory_threshold_GiB"),
                    "--",
                    color="red",
                    label="Memory guard"
                )
                ax.legend()

        destination = directory / "mpi_scaling.png"
        fig.savefig(destination, dpi=200)
        plt.close(fig)

        print(f"Figure: {destination}")


        # Separate clustering scalability from end-to-end execution.
        fig, axes = plt.subplots(
            1, 2, figsize=(12, 5), constrained_layout=True
        )

        for field, label in (
            ("elapsed_seconds", "End-to-end"),
            ("clustering_inclusive_seconds", "Clustering inclusive"),
            ("clustering_exclusive_seconds", "Clustering exclusive"),
        ):
            axes[0].plot(ranks, values(rows, field), "o-", label=label)

        axes[0].set(title="Runtime decomposition",
                    xlabel="MPI ranks", ylabel="Seconds")
        axes[0].legend()

        for field, label in (
            ("speedup", "End-to-end"),
            ("clustering_exclusive_speedup", "Clustering exclusive"),
        ):
            axes[1].plot(ranks, values(rows, field), "o-", label=label)

        axes[1].plot(ranks, ranks, "--", color="gray", label="Ideal")
        axes[1].set(title="Runtime speedup",
                    xlabel="MPI ranks", ylabel="Speedup")
        axes[1].legend()

        for ax in axes:
            ax.set_xticks(ranks)
            ax.grid(alpha=0.25)

        fig.savefig(directory / "clustering_runtime.png", dpi=200)
        plt.close(fig)

        # Show the workload distribution for each MPI configuration.
        for row, workload in pairs:
            total = sum(workload.values())

            if not workload or not total:
                continue

            count_ranks = row["mpi_ranks"]

            work = sorted(
                (int(rank), count)
                for rank, count in workload.items()
            )

            fig, ax = plt.subplots(
                figsize=(9, 5),
                constrained_layout=True
            )

            ax.bar(
                [rank for rank, _ in work],
                [100 * count / total for _, count in work],
                color="#2166ac"
            )

            ax.axhline(
                100 / count_ranks,
                color="black",
                linestyle="--",
                label="Equal candidate workload"
            )

            ax.set(
                title=f"{method} | {configuration} | MPI {count_ranks}",
                xlabel="MPI rank",
                ylabel="Candidate evaluations (%)"
            )

            ax.legend()
            ax.grid(axis="y", alpha=0.25)

            fig.savefig(
                directory / f"workload_mpi_{count_ranks}.png",
                dpi=200
            )

            plt.close(fig)

    print()
    print(
        f"Analyzed {len(performance)}/"
        f"{len(MANIFEST['cases'])} calculations."
    )


if __name__ == "__main__":
    main()
