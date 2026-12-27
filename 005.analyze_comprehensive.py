#!/usr/bin/env python3
"""Run the per-testset analysis for every population and merge the tables."""

import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ANALYSIS = ROOT / "zzz.analysis"

TESTSETS = subprocess.check_output(
    ["bash", "-c",
     'source "$1" && printf "%s" "$TESTSETS"',
     "bash", str(ROOT / "000.configuration.sh")],
    text=True
).split()

TABLES = (
    "clustering_statistics.csv",
    "runtime_statistics.csv",
    "mpi_rank_timings.csv",
    "mpi_workload_statistics.csv",
)


def analyze(testset):
    directory = ROOT / "zzz.testset" / testset
    script = directory / "005.analyze_results.py"

    if not script.is_file():
        return "missing", "no 005.analyze_results.py"

    proc = subprocess.run(
        [sys.executable, str(script)],
        cwd=directory,
        capture_output=True,
        text=True
    )

    tail = (proc.stdout + proc.stderr).strip().splitlines()

    return (
        "ok" if proc.returncode == 0 else "failed",
        tail[-1] if tail else ""
    )


def merge(name):
    columns = None
    rows = []
    seen = []

    for testset in TESTSETS:
        path = ROOT / "zzz.testset" / testset / "zzz.analysis" / name

        if not path.is_file():
            continue

        with path.open(newline="") as stream:
            reader = csv.DictReader(stream)

            if columns is None:
                columns = reader.fieldnames

            elif reader.fieldnames != columns:
                raise RuntimeError(
                    f"Column mismatch in {path}"
                )

            count = 0

            for row in reader:
                rows.append(row)
                count += 1

        seen.append(f"{testset}:{count}")

    if columns is None:
        return None, []

    ANALYSIS.mkdir(parents=True, exist_ok=True)
    target = ANALYSIS / name.replace(".csv", "_all_populations.csv")

    with target.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

    return target, seen


def main():
    print()
    print("COMPREHENSIVE ANALYSIS")
    print()
    print(f"{'Population':<13}{'Status':<10}Last message")
    print("-" * 78)

    failures = 0

    for testset in TESTSETS:
        status, message = analyze(testset)

        if status != "ok":
            failures += 1

        print(f"{testset:<13}{status:<10}{message[:55]}")

    print()
    print("MERGED TABLES")
    print()

    for name in TABLES:
        target, seen = merge(name)

        if target is None:
            print(f"{name:<34}no per-population file found")
            continue

        print(f"{target.name:<42}{sum(int(s.split(':')[1]) for s in seen):>7} rows")
        print(f"{'':<42}{' '.join(seen)}")

    print()

    if failures:
        print(f"{failures} population(s) did not analyze cleanly.")
        raise SystemExit(1)

    print("All populations analyzed.")
    plot_comprehensive()



def plot_comprehensive():

    import math
    from collections import defaultdict

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 12,
        "font.weight": "bold",
        "axes.labelweight": "bold",
        "axes.titleweight": "bold",
        "axes.linewidth": 1.4,
        "lines.linewidth": 2.2,
        "lines.markersize": 6,
        "legend.fontsize": 10,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    populations = [
        10000, 50000, 100000,
        250000, 500000, 1000000
    ]

    labels = [
        "10k", "50k", "100k",
        "250k", "500k", "1M"
    ]

    methods = {
        "HMS_Islands": "HMS",
        "TAN_Islands": "TAN",
        "VOL_Islands": "VOL",
        "FMS_Islands": "FMS",
        "FPS_Cartesian_Islands": "Cartesian FPS",
        "FPS_MultiGrid_Islands": "MultiGrid FPS",
    }

    colors = [
        "#0072B2", "#D55E00", "#009E73",
        "#CC79A7", "#E69F00", "#222222"
    ]

    markers = ["o", "s", "^", "D", "v", "P"]

    def rows(name):

        source = (
            ANALYSIS / f"{name}_all_populations.csv"
        )

        with source.open(newline="") as stream:
            return list(csv.DictReader(stream))

    def key(row):

        return (
            int(row["population"]),
            row["method"],
            float(row["cutoff"])
        )

    def number(row, column):

        value = row.get(column, "")

        return (
            float(value)
            if value not in ("", None)
            else math.nan
        )

    # Combine the verified clustering and runtime records.

    cluster = rows("clustering_statistics")
    runtime = rows("runtime_statistics")

    data = {
        key(row): dict(row)
        for row in cluster
    }

    assert len(cluster) == len(data) == 360

    assert len(runtime) == 360
    assert {key(row) for row in runtime} == set(data)

    for row in runtime:
        data[key(row)].update(row)

    cutoffs = {}

    for method in methods:

        for population in populations:

            values = sorted(
                cutoff
                for n, m, cutoff in data
                if n == population and m == method
            )

            assert len(values) == 10, (population, method)

            if method in cutoffs:
                assert values == cutoffs[method]
            else:
                cutoffs[method] = values

    # Derive MPI diagnostics from the 40 individual rank records.

    for table, columns in (
        (
            "mpi_rank_timings",
            {
                "evaluation_seconds":
                    "max_rank_evaluation_seconds",
                "exchange_seconds":
                    "max_rank_exchange_seconds",
                "head_reload_seconds":
                    "max_rank_reload_seconds",
            }
        ),
        (
            "mpi_workload_statistics",
            {
                "work_fraction":
                    "max_rank_work_fraction",
            }
        ),
    ):

        grouped = defaultdict(list)

        for row in rows(table):
            grouped[key(row)].append(row)

        assert set(grouped) == set(data), table

        for k, group in grouped.items():

            assert len(group) == 40, k

            assert {
                int(row["rank"])
                for row in group
            } == set(range(40)), k

            for source, target in columns.items():

                values = [
                    number(row, source)
                    for row in group
                ]

                data[k][target] = (
                    max(values)
                    if all(math.isfinite(v) for v in values)
                    else math.nan
                )

    print("PASS: All 360 calculations verified.")
    print("PASS: Complete MPI rank records verified.")

    specs = [
        (
            "elapsed_seconds", "runtime",
            "Walltime (s)", 1
        ),
        (
            "clustering_exclusive_seconds",
            "exclusive_clustering",
            "Exclusive clustering time (s)", 1
        ),
        (
            "molecules_per_second", "throughput",
            "Molecules per second", 1
        ),
        (
            "total_islands", "island_count",
            "Number of islands", 1
        ),
        (
            "mean_island_size", "mean_island_size",
            "Mean island size", 1
        ),
        (
            "largest_island", "largest_island",
            "Largest island (molecules)", 1
        ),
        (
            "singletons", "singleton_count",
            "Singleton islands", 1
        ),
        (
            "singleton_fraction", "singleton_fraction",
            "Singleton islands (%)", 100
        ),
        (
            "similarity_calculations",
            "similarity_calculations",
            "Similarity evaluations", 1
        ),
        (
            "root_physical_memory_gib", "root_memory",
            "Rank-0 physical memory (GiB)", 1
        ),
        (
            "max_rank_evaluation_seconds",
            "mpi_evaluation",
            "Maximum rank evaluation time (s)", 1
        ),
        (
            "max_rank_exchange_seconds",
            "mpi_exchange",
            "Maximum rank exchange time (s)", 1
        ),
        (
            "max_rank_reload_seconds",
            "mpi_reload",
            "Maximum rank head reload time (s)", 1
        ),
        (
            "max_rank_work_fraction",
            "mpi_workload",
            "Maximum rank workload (%)", 100
        ),
    ]

    output = ANALYSIS / "figures"
    output.mkdir(parents=True, exist_ok=True)

    def save(fig, path):

        path.parent.mkdir(parents=True, exist_ok=True)

        for extension in ("png", "pdf"):

            fig.savefig(
                path.with_suffix("." + extension),
                dpi=600,
                bbox_inches="tight",
                facecolor="white"
            )

        plt.close(fig)

    def draw(ax, method, column, ylabel, factor, scaling):

        all_y = []

        if scaling:

            for i, cutoff in enumerate(cutoffs[method]):

                y = [
                    number(
                        data[p, method, cutoff], column
                    ) * factor
                    for p in populations
                ]

                all_y.extend(y)

                ax.plot(
                    populations,
                    y,
                    marker=markers[i % 6],
                    color=plt.get_cmap("tab10")(i),
                    label=f"{cutoff:g}"
                )

            ax.set_xscale("log")
            ax.set_xticks(populations)
            ax.set_xticklabels(labels)
            ax.set_xlabel("Molecular population")

        else:

            x = cutoffs[method]

            for i, population in enumerate(populations):

                y = [
                    number(
                        data[population, method, cutoff],
                        column
                    ) * factor
                    for cutoff in x
                ]

                all_y.extend(y)

                ax.plot(
                    x,
                    y,
                    color=colors[i],
                    marker=markers[i],
                    label=labels[i]
                )

            ax.set_xlabel(f"{methods[method]} cutoff")

        ax.set_ylabel(ylabel)

        ax.grid(
            axis="y",
            alpha=0.25,
            linestyle=":"
        )

        finite = [
            value
            for value in all_y
            if math.isfinite(value)
        ]

        if (
            finite
            and min(finite) > 0
            and max(finite) / min(finite) >= 100
        ):
            ax.set_yscale("log")

        if not finite:

            ax.text(
                0.5, 0.5,
                "No validated data",
                transform=ax.transAxes,
                ha="center",
                va="center"
            )

        if scaling:

            ax.legend(
                title="Cutoff",
                frameon=False,
                ncol=2,
                fontsize=8
            )

    for column, stem, ylabel, factor in specs:

        if not any(
            math.isfinite(number(row, column))
            for row in data.values()
        ):

            print(f"Skipping unavailable metric: {column}")
            continue

        scaling_options = (
            [False, True]
            if stem in (
                "runtime",
                "exclusive_clustering",
                "similarity_calculations"
            )
            else [False]
        )

        for scaling in scaling_options:

            suffix = (
                "vs_population"
                if scaling
                else "vs_cutoff"
            )

            fig, axes = plt.subplots(
                2, 3,
                figsize=(15, 8)
            )

            for i, (method, title) in enumerate(methods.items()):

                ax = axes.flat[i]

                draw(
                    ax, method, column,
                    ylabel, factor, scaling
                )

                ax.set_title(
                    f"({chr(97 + i)}) {title}"
                )

                individual, panel = plt.subplots(
                    figsize=(7, 5)
                )

                draw(
                    panel, method, column,
                    ylabel, factor, scaling
                )

                if not scaling:

                    panel.legend(
                        frameon=False,
                        ncol=2
                    )

                save(
                    individual,
                    output / method / f"{stem}_{suffix}"
                )

            fig.suptitle(
                "1O86 | MPI-40",
                fontweight="bold"
            )

            if not scaling:

                handles, names = (
                    axes.flat[0].get_legend_handles_labels()
                )

                fig.legend(
                    handles,
                    names,
                    loc="upper center",
                    bbox_to_anchor=(0.5, 0.94),
                    ncol=6,
                    frameon=False
                )

            fig.tight_layout(
                rect=(0, 0, 1, 0.88 if not scaling else 0.95)
            )

            save(
                fig,
                output / f"all_methods_{stem}_{suffix}"
            )

            print(f"PASS: {stem}_{suffix}")

    print()
    print(f"Figures: {output}")
    print("PASS: Comprehensive plots generated.")


if __name__ == "__main__":

    if sys.argv[1:] == ["--plots-only"]:
        plot_comprehensive()

    elif not sys.argv[1:]:
        main()

    else:
        raise SystemExit(
            "Usage: python3 005.analyze_comprehensive.py [--plots-only]"
        )
