#!/usr/bin/env python3

import argparse
import csv
import hashlib
import math
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sweep import case_timeout, ROOT, METHODS, SIZES, MODES, NCASES, NGROUPS, combinations, mode_label, read, require, verify
from benchmark_scope import excluded, REASON
from scientific_identity import capture, generate

PHASES = {
    "input_preparation_seconds": "input preparation",
    "root_clustering_copy_seconds": "root clustering copy",
    "clustering_inclusive_seconds": "clustering inclusive",
    "root_callbacks_seconds": "root island callbacks",
    "root_rescoring_seconds": "root rescoring",
    "root_final_output_seconds": "root final output",
    "mpi_output_reload_seconds": "MPI output reload within final output",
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


def main(preliminary=False, same_node=False, identity_only=False):

    plan = verify(full=True)

    # Determine the scheduled modes of every experimental configuration.
    expected = {}

    for case in plan["cases"]:

        if not excluded(case):

            key = (case["testset"], case["method"], case["name"])

            expected.setdefault(key, set()).add(case["execution_mode"])

    scheduled_count = sum(map(len, expected.values()))
    matched_count = sum(len(modes) > 1 for modes in expected.values())

    rows = []
    statuses = []
    ranks = []
    pairs = {}
    identity_data = {}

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

        if identity_only and case["testset"] not in ("10k", "100k"):
            continue

        folder = ROOT / case["directory"]

        path = folder / "statistics.json"

        record = read(path) if path.is_file() else {}

        if excluded(case):

            statuses.append({
                "testset": case["testset"],
                "method": case["method"],
                "cutoff": case["cutoff"],
                "execution_mode": case["execution_mode"],
                "status": "excluded",
                "exclusion_reason": REASON,
                "previous_status": record.get("status", "not_started"),
            })

            continue

        statuses.append({
            "testset": case["testset"],
            "method": case["method"],
            "cutoff": case["cutoff"],
            "execution_mode": case["execution_mode"],
            "status": record.get("status", "not_completed"),
            "elapsed_seconds": record.get("elapsed_seconds"),
            "timeout_seconds": case_timeout(plan, case),
            "node": record.get("node"),
            "error": record.get("error"),
        })

        if record.get("status") != "completed":
            continue

        require(
            record["binary_sha256"] == plan["binaries"][case["mode"]]["sha256"]
            and record["execution_mode"] == case["execution_mode"]
            and record["mode"] == case["mode"]
            and record["mpi_ranks"] == (1 if case["mode"] == "serial" else 40)
            and record["worker_log_cleanup"] == "PASS"
            and record["task"] == case["task"]
            and record["eds_setting"] == case["eds_setting"]
            and record["population"] == SIZES[case["testset"]]
            and digest(folder / "islands_clustered.mol2")
                == record["mol2_sha256"],
            f"Invalid calculation: {path}"
        )

        if case["testset"] in ("10k", "100k"):
            require(record["testset"] == case["testset"]
                    and record["method"] == case["method"]
                    and record["configuration"] == case["name"]
                    and float(record["cutoff"]) == float(case["cutoff"]),
                    f"Identity metadata mismatch: {path}")
            key = (case["testset"], case["method"], case["name"])
            identity_data.setdefault(key, {})[case["execution_mode"]] = capture(record)

        if identity_only:
            continue

        shared = {
            key: record[key]
            for key in (
                "testset", "method", "configuration",
                "cutoff", "eds_setting", "population",
                "node", "cpu_model", "elapsed_seconds",
                "mode", "execution_mode", "mpi_ranks", "array_job_id", "array_task_id",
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

        # Parse diagnostic counters emitted by the optimized MPI implementation.
        for label, value in re.findall(r"^SMI MPI ([^:\n]+):\s*(\d+)\s*$", log, re.MULTILINE):
            phases["mpi_" + label.lower().replace(" ", "_").replace("-", "_")] = int(value)
        rounds = phases.get("mpi_clustering_rounds")
        empty = phases.get("mpi_empty_remote_payload_rounds")
        phases["mpi_empty_payload_pct"] = 100*empty/rounds if rounds and empty is not None else None
        workload = list(record["rank_workload"].values())
        phases["mpi_workload_balance"] = sum(workload)/(len(workload)*max(workload)) if workload and max(workload) else None
        phases["max_rank_evaluate_seconds"] = max((float(t[1]) for t in timings), default=None)
        for label, key in (
            ("evaluation", "max_rank_evaluate_seconds"),
            ("exchange", "max_rank_exchange_seconds")
        ):
            found = re.findall(
                rf"SMI MPI {label} min/mean/max seconds:\s*"
                r"([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)",
                log
            )

            if found:
                phases[key] = float(found[-1][2])

        a, b = phases["root_count_gather_seconds"], phases["root_result_payload_seconds"]
        phases["root_exchange_seconds"] = a+b if a is not None and b is not None else None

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
        ), {})[case["execution_mode"]] = row

    definitions = {
        "serial_eds_speedup": ("serial_eds_off", "serial_eds_on"),
        "mpi_eds_speedup": ("mpi_eds_off", "mpi_eds_on"),
        "mpi_speedup_eds_off": ("serial_eds_off", "mpi_eds_off"),
        "mpi_speedup_eds_on": ("serial_eds_on", "mpi_eds_on"),
        "combined_speedup": ("serial_eds_off", "mpi_eds_on"),
    }

    compared = []
    for (pop, method, name), group in pairs.items():
        modes = expected[(pop, method, name)]

        if len(modes) < 2 or set(group) != modes:
            continue
        values = list(group.values())
        identity = all(len({r[k] for r in values}) == 1 for k in (
            "population", "membership_sha256", "total_islands", "largest_island", "singletons"))
        byte_identity = len({r["mol2_sha256"] for r in values}) == 1
        same_host = len({(r["node"],r["cpu_model"]) for r in values}) == 1 and values[0]["cpu_model"] != "unknown"
        eligible = identity and byte_identity and same_host
        result = dict(testset=pop, method=method, configuration=name, cutoff=values[0]["cutoff"],
                      identity="PASS" if identity else "FAIL", byte_identity=byte_identity,
                      same_node=same_host, eligible=eligible)
        for mode in MODES:
            result[mode+"_seconds"] = group[mode]["elapsed_seconds"] if mode in group else None
        for key, (base,target) in definitions.items():
            result[key] = (group[base]["elapsed_seconds"]/group[target]["elapsed_seconds"]
                           if eligible and base in group and target in group else None)
        e = result["mpi_speedup_eds_on"]
        result["mpi_parallel_efficiency_eds_on"] = e/40 if e is not None else None
        compared.append(result)

    out = OUT / "revised_scope" / ("preliminary" if preliminary else "final")
    passed, total = generate(plan, identity_data, out / "identity",
                             csvfile, save, TITLES)

    if identity_only:
        require(preliminary or passed == total,
                "Identity validation incomplete or mismatched; see identity CSVs.")
        return

    csvfile(out / "case_status.csv", statuses)
    csvfile(out / "run_statistics.csv", rows)
    csvfile(out / "mpi_rank_timings.csv", ranks)
    csvfile(out / "matched_statistics.csv", compared)
    usable = [r for r in compared if r["eligible"]]
    print(f"Validated calculations: {len(rows)}/{scheduled_count}")
    print(f"Excluded calculations: {len(plan['cases'])-scheduled_count}")
    print(f"Scientifically identical same-node groups: {len(usable)}/{matched_count}")

    if not preliminary:
        require(len(rows) == scheduled_count and len(usable) == matched_count
                and passed == total,
                "Final validation incomplete. Inspect matched_statistics.csv.")

    styles = {
        "serial_eds_off": ("#0072B2","o","--"),
        "serial_eds_on": ("#0072B2","o","-"),
        "mpi_eds_off": ("#D55E00","s","--"),
        "mpi_eds_on": ("#D55E00","s","-"),
    }
    specs = {
        "elapsed_seconds": "Walltime (s)",
        "dock_elapsed_seconds": "DOCK elapsed time (s)",
        "clustering_inclusive_seconds": "Inclusive clustering time (s)",
        "root_final_output_seconds": "Final output time (s)",
        "mpi_output_reload_seconds": "MPI output reload time (s)",
        "root_rescoring_seconds": "Root rescoring time (s)",
        "clustering_exclusive_seconds": "Exclusive clustering time (s)",
        "similarity_calculations": "Similarity evaluations",
        "total_islands": "Number of islands",
        "mean_island_size": "Mean island size",
        "largest_island": "Largest island",
        "singleton_fraction": "Singleton island fraction",
        "root_physical_memory_gib": "Root physical memory (GiB)",
        "max_rank_evaluate_seconds": "Maximum rank evaluation time (s)",
        "max_rank_exchange_seconds": "Maximum rank exchange time (s)",
        "root_count_gather_seconds": "Root count gather time (s)",
        "root_result_payload_seconds": "Root payload exchange time (s)",
        "root_exchange_seconds": "Root count + payload time (s)",
        "mpi_empty_payload_pct": "Empty remote payload rounds (%)",
        "mpi_remote_payload_bytes": "Remote payload (bytes)",
        "mpi_workload_balance": "Mean / maximum rank workload",
        "mpi_hungarian_calls": "Hungarian calls",
        "mpi_fms_completed_scores": "Completed FMS scores",
        "mpi_tan_completed_scores": "Completed TAN scores",
        "mpi_vol_geometric_first_rejects": "VOL geometric rejects",
    }

    def draw(ax, pop, method, key):
        ax.set(xlabel=f"{TITLES[method]} cutoff",
               ylabel=specs.get(key, "Computational speedup"))
        ax.grid(alpha=0.2)
        plotted = []
        if key == "speedup":
            for label in definitions:
                g = sorted([r for r in usable if r["testset"] == pop and r["method"] == method
                            and r[label] is not None], key=lambda r: float(r["cutoff"]))
                if g:
                    ax.plot([float(r["cutoff"]) for r in g], [r[label] for r in g],
                            marker="o", label=label.replace("_"," "))
                    plotted.extend(r[label] for r in g)
            if plotted:
                ax.axhline(1, color="gray", ls=":")
            elif not any(
                p == pop and m == method and len(modes) > 1
                for (p, m, _), modes in expected.items()
            ):
                ax.text(0.5, 0.5, "No scheduled baseline",
                        transform=ax.transAxes, ha="center", va="center")
        else:
            for mode, (color,marker,ls) in styles.items():
                g = sorted([r for r in rows if r["testset"] == pop and r["method"] == method
                            and r["execution_mode"] == mode and r.get(key) is not None],
                           key=lambda r: float(r["cutoff"]))
                if g:
                    y = [r[key] for r in g]
                    ax.plot([float(r["cutoff"]) for r in g], y, color=color, marker=marker,
                            ls=ls, markerfacecolor="none" if mode.endswith("off") else color,
                            label=mode)
                    plotted.extend(y)
        if plotted:
            if min(plotted)>0 and (key in ("elapsed_seconds","speedup") or max(plotted)/min(plotted)>=100):
                ax.set_yscale("log")
            ax.legend(frameon=False, fontsize=8)
        return bool(plotted)

    for pop in SIZES:
        for key in list(specs) + ["speedup"]:
            if key != "speedup" and not any(r["testset"] == pop and r.get(key) is not None for r in rows):
                continue
            fig, axes = plt.subplots(2,3,figsize=(15,8),constrained_layout=True)
            for ax, (method, _, _, _) in zip(axes.flat, METHODS):
                ax.set_title(TITLES[method])
                draw(ax, pop, method, key)
                single, panel = plt.subplots(figsize=(7,5),constrained_layout=True)
                panel.set_title(f"{TITLES[method]} | {pop}")
                if draw(panel, pop, method, key):
                    save(single, out/"figures"/pop/method/key)
                else:
                    plt.close(single)
            fig.suptitle(f"1O86 | {SIZES[pop]:,} molecules")
            save(fig, out/"figures"/pop/f"all_methods_{key}")

    for method, _, _, _ in METHODS:
        for cutoff in sorted({float(r["cutoff"]) for r in rows if r["method"] == method}):
            fig, ax = plt.subplots(figsize=(7,5),constrained_layout=True)
            for mode, (color,marker,ls) in styles.items():
                g = sorted([r for r in rows if r["method"] == method and float(r["cutoff"]) == cutoff
                            and r["execution_mode"] == mode], key=lambda r: r["population"])
                if g:
                    ax.plot([r["population"] for r in g], [r["elapsed_seconds"] for r in g],
                            color=color, marker=marker, ls=ls, label=mode)
            ax.set(xlabel="Molecular population", ylabel="Walltime (s)", xscale="log", yscale="log",
                   title=f"{TITLES[method]} cutoff {cutoff:g}")
            ax.set_xticks(list(SIZES.values()))
            ax.set_xticklabels(list(SIZES))
            ax.grid(alpha=0.2)
            ax.legend(frameon=False)
            save(fig, out/"figures"/"scaling"/method/f"cutoff_{cutoff:g}")


if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument("--preliminary", action="store_true")
    parser.add_argument("--same-node", action="store_true")
    parser.add_argument("--identity-only", action="store_true")

    args = parser.parse_args()

    main(args.preliminary, args.same_node, args.identity_only)
