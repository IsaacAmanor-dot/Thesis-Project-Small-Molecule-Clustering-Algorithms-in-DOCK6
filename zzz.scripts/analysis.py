#!/usr/bin/env python3

import argparse
import csv
import hashlib
import math
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sweep import ROOT, METHODS, SIZES, read, require, verify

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


TITLES = {
    "HMS_Islands": "HMS",
    "TAN_Islands": "TAN",
    "VOL_Islands": "VOL",
    "FMS_Islands": "FMS",
    "FPS_Cartesian_Islands": "Cartesian FPS",
    "FPS_MultiGrid_Islands": "MultiGrid FPS",
}

plt.rcParams.update({
    "font.family": "serif",
    "font.weight": "bold",
    "font.size": 12,
    "axes.labelweight": "bold",
    "axes.titleweight": "bold",
    "axes.linewidth": 1.4,
    "lines.linewidth": 2.3,
    "lines.markersize": 6,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

OUT = ROOT / "zzz.analysis"


def csvfile(path, rows):

    path.parent.mkdir(parents=True, exist_ok=True)

    if not rows:
        return

    fields = list(dict.fromkeys(
        key for row in rows for key in row
    ))

    with path.open("w", newline="") as f:

        writer = csv.DictWriter(f, fieldnames=fields)

        writer.writeheader()
        writer.writerows(rows)


def save(fig, path):

    path.parent.mkdir(parents=True, exist_ok=True)

    for ext in ("png", "pdf"):

        fig.savefig(
            path.with_suffix("." + ext),
            dpi=600,
            bbox_inches="tight",
            facecolor="white"
        )

    plt.close(fig)


def main(preliminary=False, same_node=False):

    plan = verify(full=True)

    rows = []
    ranks = []
    pairs = {}

    keys = (
        "total_islands",
        "mean_island_size",
        "largest_island",
        "singletons",
        "singleton_fraction",
        "similarity_calculations",
        "membership_sha256",
        "mol2_sha256",
    )

    for case in plan["cases"]:

        folder = ROOT / case["directory"]

        path = folder / "statistics.json"

        if not path.is_file():
            continue

        record = read(path)

        if record["status"] != "completed":
            continue

        require(
            record["binary_sha256"] == plan["binary_sha256"]
            and record["worker_log_cleanup"] == "PASS"
            and record["task"] == case["task"]
            and record["eds_setting"] == case["eds_setting"]
            and record["population"] == SIZES[case["testset"]]
            and digest(folder / "islands_clustered.mol2")
                == record["mol2_sha256"],
            f"Invalid calculation: {path}"
        )

        shared = {
            key: record[key]
            for key in (
                "testset", "method", "configuration",
                "cutoff", "eds_setting", "population",
                "node", "cpu_model", "elapsed_seconds",
            )
        }

        require(
            math.isfinite(shared["elapsed_seconds"])
            and shared["elapsed_seconds"] > 0,
            "Invalid walltime."
        )

        phases, timings = timing_statistics(
            folder / "islands.out"
        )

        log = "\n".join(
            (folder / name).read_text()
            for name in ("islands.out", "execution.log")
        )

        for key, label in (
            ("root_count_gather_seconds", "MPI root count gather"),
            ("root_result_payload_seconds", "MPI root result payload"),
        ):

            found = re.findall(
                rf"SMI timing {re.escape(label)}:\s*([0-9.eE+-]+)\s*seconds",
                log
            )

            phases[key] = float(found[-1]) if found else None

        for rank, evaluate, exchange, reload in timings:

            ranks.append({
                **shared,
                "rank": int(rank),
                "evaluate_seconds": float(evaluate),
                "exchange_seconds": float(exchange),
                "head_reload_seconds": float(reload),
                "candidate_evaluations": record["rank_workload"][rank],
            })

        phases["max_rank_exchange_seconds"] = max(
            (float(t[2]) for t in timings),
            default=None
        )

        row = {
            **shared,
            **{key: record[key] for key in keys},
            **phases,
        }

        rows.append(row)

        pairs.setdefault((
            case["testset"],
            case["method"],
            case["name"]
        ), {})[case["eds_setting"]] = row

    compared = []

    for (pop, method, name), pair in pairs.items():

        if set(pair) != {"yes", "no"}:
            continue

        on, off = pair["yes"], pair["no"]

        identity = all(
            on[key] == off[key]
            for key in (
                "population",
                "membership_sha256",
                "total_islands",
                "largest_island",
                "singletons",
            )
        )

        same_cpu = (
            on["cpu_model"] == off["cpu_model"] != "unknown"
        )

        compared.append({
            "testset": pop,
            "population": on["population"],
            "method": method,
            "configuration": name,
            "cutoff": on["cutoff"],
            "identity": "PASS" if identity else "FAIL",
            "byte_identity": on["mol2_sha256"] == off["mol2_sha256"],
            "same_node": on["node"] == off["node"],
            "same_cpu_model": same_cpu,
            "on_node": on["node"],
            "off_node": off["node"],
            "on_seconds": on["elapsed_seconds"],
            "off_seconds": off["elapsed_seconds"],
            "speedup": (
                off["elapsed_seconds"] / on["elapsed_seconds"]
                if identity and same_cpu else None
            ),
            **{
                f"{key}_{setting}": record[key]
                for key in (
                    "clustering_exclusive_seconds",
                    "max_rank_exchange_seconds",
                    "root_count_gather_seconds",
                    "root_result_payload_seconds",
                )
                for setting, record in (
                    ("on", on), ("off", off)
                )
            },
        })

    csvfile(OUT / "run_statistics.csv", rows)
    csvfile(OUT / "mpi_rank_timings.csv", ranks)
    csvfile(OUT / "paired_statistics.csv", compared)

    failed = sum(
        r["identity"] != "PASS"
        for r in compared
    )

    usable = [
        r for r in compared
        if r["speedup"] is not None
        and (not same_node or r["same_node"])
    ]

    print(f"Validated calculations: {len(rows)}/600")

    print(
        f"Scientifically identical pairs: "
        f"{len(compared)-failed}/300"
    )

    print(f"Eligible runtime pairs: {len(usable)}/300")

    if not preliminary:

        require(
            len(rows) == 600
            and len(compared) == 300
            and failed == 0,
            "Scientific validation incomplete."
        )

    figures = OUT / (
        "figures_same_node" if same_node else "figures"
    )

    specs = (
        ("seconds", "Walltime (s)", "runtime"),
        ("clustering_exclusive_seconds",
         "Exclusive clustering time (s)", "clustering"),
        ("max_rank_exchange_seconds",
         "Maximum rank exchange time (s)", "mpi_exchange"),
        ("root_count_gather_seconds",
         "Rank-0 count gather time (s)", "mpi_count_gather"),
        ("root_result_payload_seconds",
         "Rank-0 payload exchange time (s)", "mpi_payload"),
    )

    def draw(ax, group, method, key, label):

        x = [float(r["cutoff"]) for r in group]

        available = False

        for setting, color, style in (
            ("off", "#D55E00", "s--"),
            ("on", "#0072B2", "o-"),
        ):

            values = [
                r[f"{setting}_seconds"]
                if key == "seconds"
                else r[f"{key}_{setting}"]
                for r in group
            ]

            if any(v is not None for v in values):

                available = True

                ax.plot(
                    x,
                    [v if v is not None else math.nan for v in values],
                    style,
                    color=color,
                    label=f"MPI-40, EDS {setting.upper()}"
                )

        ax.set(
            xlabel=f"{TITLES[method]} cutoff",
            ylabel=label
        )

        ax.grid(alpha=0.2)

        if available:

            ax.legend(frameon=False)

            if key == "seconds":

                ax.set_yscale("log")

        return available

    for pop in SIZES:

        for method, _, _, _ in METHODS:

            group = sorted(
                [
                    r for r in usable
                    if r["testset"] == pop
                    and r["method"] == method
                ],
                key=lambda r: float(r["cutoff"])
            )

            if not group:
                continue

            path = figures / pop / method

            for key, label, stem in specs:

                fig, ax = plt.subplots(
                    figsize=(7, 5),
                    constrained_layout=True
                )

                if draw(ax, group, method, key, label):

                    save(fig, path / stem)

                else:

                    plt.close(fig)

            fig, ax = plt.subplots(
                figsize=(7, 5),
                constrained_layout=True
            )

            ax.plot(
                [float(r["cutoff"]) for r in group],
                [r["speedup"] for r in group],
                "o-",
                color="#0072B2"
            )

            ax.axhline(1, color="gray", ls=":")

            ax.set(
                xlabel=f"{TITLES[method]} cutoff",
                ylabel="EDS speedup (OFF / ON)"
            )

            ax.grid(alpha=0.2)

            save(fig, path / "eds_speedup")

        # Combined six-method runtime panels.

        fig, axes = plt.subplots(
            2, 3, figsize=(15, 8),
            constrained_layout=True
        )

        for ax, (method, _, _, _) in zip(axes.flat, METHODS):

            group = sorted(
                [
                    r for r in usable
                    if r["testset"] == pop
                    and r["method"] == method
                ],
                key=lambda r: float(r["cutoff"])
            )

            ax.set_title(TITLES[method])

            draw(ax, group, method, "seconds", "Walltime (s)")

        fig.suptitle(
            f"1O86 | {SIZES[pop]:,} molecules",
            fontweight="bold"
        )

        save(fig, figures / pop / "all_methods_runtime")

    # Scaling of each scoring function and cutoff with population.

    for method, _, _, _ in METHODS:

        cutoffs = sorted(
            {r["cutoff"] for r in usable if r["method"] == method},
            key=float
        )

        for cutoff in cutoffs:

            group = sorted(
                [
                    r for r in usable
                    if r["method"] == method
                    and r["cutoff"] == cutoff
                ],
                key=lambda r: r["population"]
            )

            fig, ax = plt.subplots(
                figsize=(7, 5),
                constrained_layout=True
            )

            x = [r["population"] for r in group]

            for setting, color, style in (
                ("off", "#D55E00", "s--"),
                ("on", "#0072B2", "o-"),
            ):

                ax.plot(
                    x,
                    [r[f"{setting}_seconds"] for r in group],
                    style,
                    color=color,
                    label=f"MPI-40, EDS {setting.upper()}"
                )

            ax.set(
                xlabel="Molecular population",
                ylabel="Walltime (s)",
                title=f"{TITLES[method]} cutoff {cutoff}",
                xscale="log",
                yscale="log"
            )

            ax.grid(alpha=0.2)
            ax.legend(frameon=False)

            save(
                fig,
                figures / "scaling" / method
                / group[0]["configuration"]
            )


if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument("--preliminary", action="store_true")
    parser.add_argument("--same-node", action="store_true")

    args = parser.parse_args()

    main(args.preliminary, args.same_node)
