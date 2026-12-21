#!/usr/bin/env python3

"""Execute rank-specific Similarity Island performance benchmarks."""

import argparse
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import runpy
import shlex
import signal
import socket
import subprocess
import time

ROOT = Path(__file__).resolve().parent

prep = runpy.run_path(str(ROOT / "001.prepare_benchmark.py"))
check = runpy.run_path(str(ROOT / "004.check_results.py"))

MANIFEST = json.loads(prep["MANIFEST"].read_text())
BINARY = (ROOT / MANIFEST["binary"]).resolve()

GIB = 1024 ** 3


def now():
    return datetime.datetime.now().astimezone().isoformat()


def meminfo():
    data = {}

    for line in Path("/proc/meminfo").read_text().splitlines():
        key, value = line.split(":", 1)
        data[key] = int(value.split()[0]) * 1024

    return data


def get_memory_cgroup():
    job = os.environ.get("SLURM_JOB_ID")

    if not job:
        raise RuntimeError("Run inside a Slurm allocation.")

    for line in Path("/proc/self/cgroup").read_text().splitlines():

        _, controllers, group = line.split(":", 2)

        if "memory" not in controllers.split(","):
            continue

        cg = Path("/sys/fs/cgroup/memory") / group.lstrip("/")

        if f"job_{job}" not in cg.parts:
            raise RuntimeError("Memory cgroup is not job-specific.")

        if not (cg / "memory.usage_in_bytes").is_file():
            raise RuntimeError(f"Memory controller unavailable: {cg}")

        return cg

    raise RuntimeError("Slurm memory cgroup v1 was not found.")


def memory_stats(cg):
    return dict(
        (key, int(value))
        for key, value in (
            line.split()
            for line in (cg / "memory.stat").read_text().splitlines()
        )
    )


def memory_budget(cg):
    limits = [
        meminfo()["MemTotal"],
        int((cg / "memory.limit_in_bytes").read_text())
    ]

    hierarchical = memory_stats(cg).get(
        "hierarchical_memory_limit"
    )

    if hierarchical:
        limits.append(hierarchical)

    requested = os.environ.get("SLURM_MEM_PER_NODE", "0")

    if requested.isdecimal() and int(requested) > 0:
        limits.append(int(requested) * 1024 ** 2)

    return min(limits)


def rank_pids(cg):
    pids = set()

    for file in cg.rglob("cgroup.procs"):
        try:
            pids.update(map(int, file.read_text().split()))
        except (FileNotFoundError, ProcessLookupError):
            continue

    result = []

    for pid in pids:
        try:
            executable = Path(
                os.readlink(f"/proc/{pid}/exe")
            )

            if executable == BINARY:
                result.append(pid)

        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue

    return result


def rank_memory(pid):
    try:
        with open(f"/proc/{pid}/status") as handle:

            for line in handle:

                if line.startswith("VmRSS:"):
                    return int(line.split()[1]) * 1024

    except (FileNotFoundError, ProcessLookupError):
        pass

    return 0


def sample(cg, start):
    stats = memory_stats(cg)
    pids = rank_pids(cg)
    rss = [rank_memory(pid) for pid in pids]
    memory = meminfo()

    return {
        "elapsed_seconds": round(time.monotonic() - start, 3),
        "cgroup_memory_bytes": int(
            (cg / "memory.usage_in_bytes").read_text()
        ),
        "cgroup_rss_bytes": stats.get("total_rss", 0),
        "cgroup_cache_bytes": stats.get("total_cache", 0),
        "rank_rss_sum_bytes": sum(rss),
        "max_rank_rss_bytes": max(rss, default=0),
        "active_mpi_ranks": len(pids),
        "node_available_bytes": memory["MemAvailable"],
    }


def stop_processes(proc, cg):
    # Terminate the launcher and any remaining DOCK ranks.
    for sig in (signal.SIGTERM, signal.SIGKILL):

        try:
            os.killpg(proc.pid, sig)
        except ProcessLookupError:
            pass

        for pid in rank_pids(cg):
            try:
                os.kill(pid, sig)
            except ProcessLookupError:
                pass

        if sig == signal.SIGTERM:
            time.sleep(3)

    proc.wait(timeout=20)


def annotation_digest(path):
    digest = hashlib.sha256()

    for name, fields in check["mol2_records"](path):
        record = json.dumps(
            [name, fields],
            sort_keys=True,
            separators=(",", ":")
        )

        digest.update(record.encode())
        digest.update(b"\n")

    return digest.hexdigest()


def statistics_file(case):
    return ROOT / case["directory"] / "statistics.json"


def read_statistics(case):
    file = statistics_file(case)

    if not file.is_file():
        return {}

    return json.loads(file.read_text())


def selected_cases(method, configuration, ranks):

    cases = {
        case["ranks"]: case
        for case in MANIFEST["cases"]
        if case["method"] == method
        and case["name"] == configuration
    }

    if not cases:
        raise RuntimeError("Unknown method or configuration.")

    if ranks != sorted(set(ranks)):
        raise RuntimeError("Ranks must be unique and increasing.")

    for rank in ranks:

        if rank not in cases:
            raise RuntimeError(f"Rank count not prepared: {rank}")

        for previous in sorted(cases):

            if previous >= rank:
                break

            if previous not in ranks:
                if read_statistics(cases[previous]).get(
                    "status"
                ) != "completed":
                    raise RuntimeError(
                        f"Complete MPI {previous} before MPI {rank}."
                    )

    return cases, [cases[rank] for rank in ranks]


def run_case(case, all_cases, cg, budget):
    ranks = case["ranks"]
    directory = ROOT / case["directory"]
    destination = statistics_file(case)

    previous = read_statistics(case)

    if previous.get("status") == "completed":
        print(f"Already completed: {case['directory']}", flush=True)
        return

    if destination.exists():
        raise RuntimeError(
            f"Previous incomplete calculation: {directory}"
        )

    if (directory / "islands.in").read_text() != case["input"]:
        raise RuntimeError("Prepared DOCK input changed.")

    for name in [
        "islands.out",
        "islands_clustered.mol2",
        "execution.log",
        "memory_usage.csv"
    ]:
        if (directory / name).exists():
            raise RuntimeError(f"Existing output: {directory / name}")

    if rank_pids(cg):
        raise RuntimeError("Another DOCK MPI calculation is active.")

    if ranks > len(os.sched_getaffinity(0)):
        raise RuntimeError("Insufficient allocated CPU cores.")

    threshold = int(
        budget * MANIFEST["memory_guard_fraction"]
    )

    initial = sample(cg, time.monotonic())

    if initial["cgroup_memory_bytes"] >= threshold:
        raise RuntimeError("Initial job memory exceeds safety limit.")

    lower = [
        r for r in all_cases
        if r < ranks
        and read_statistics(all_cases[r]).get("status") == "completed"
    ]

    if lower:
        previous_rank = max(lower)
        prior = read_statistics(all_cases[previous_rank])

        projected = (
            prior["peak_rank_rss_sum_bytes"] * ranks / previous_rank
            + initial["cgroup_memory_bytes"]
        )

        if projected >= threshold:
            raise RuntimeError(
                f"MPI {ranks} blocked by conservative memory projection: "
                f"{projected / GIB:.2f} GiB"
            )

    command = [
        str(Path(os.environ["MPI_HOME"]) / "bin/mpiexec"),
        "-launcher", "fork",
        "-hosts", socket.gethostname().split(".")[0],
        "-n", str(ranks),
        str(BINARY),
        "-i", "islands.in",
        "-o", "islands.out"
    ]

    cpu = next(
        (
            line.split(":", 1)[1].strip()
            for line in Path("/proc/cpuinfo").read_text().splitlines()
            if line.startswith("model name")
        ),
        "unknown"
    )

    result = {
        "status": "running",
        "method": case["method"],
        "configuration": case["name"],
        "cutoff": case["cutoff"],
        "population": MANIFEST["population"],
        "mpi_ranks": ranks,
        "job_id": os.environ["SLURM_JOB_ID"],
        "node": socket.gethostname(),
        "cpu_model": cpu,
        "started": now(),
        "memory_cgroup": str(cg),
        "memory_budget_bytes": budget,
        "memory_threshold_bytes": threshold,
        "initial_cgroup_memory_bytes": initial["cgroup_memory_bytes"],
        "command": shlex.join(command)
    }

    check["write_json"](destination, result)

    print(
        f"Running {case['method']} {case['name']} | MPI {ranks}",
        flush=True
    )

    print(
        f"Memory guard: {threshold / GIB:.2f} GiB",
        flush=True
    )

    peaks = {
        "peak_cgroup_memory_bytes": 0,
        "peak_rank_rss_sum_bytes": 0,
        "peak_individual_rank_rss_bytes": 0,
        "max_active_mpi_ranks": 0
    }

    proc = None
    start = time.monotonic()

    try:
        with (
            (directory / "execution.log").open("w") as log,
            (directory / "memory_usage.csv").open("w", newline="") as stream
        ):
            log.write(shlex.join(command) + "\n")
            log.flush()

            writer = csv.DictWriter(
                stream,
                fieldnames=list(initial)
            )

            writer.writeheader()

            proc = subprocess.Popen(
                command,
                cwd=directory,
                stdout=log,
                stderr=subprocess.STDOUT,
                start_new_session=True
            )

            while True:
                row = sample(cg, start)

                writer.writerow(row)
                stream.flush()

                for key, metric in [
                    ("peak_cgroup_memory_bytes", "cgroup_memory_bytes"),
                    ("peak_rank_rss_sum_bytes", "rank_rss_sum_bytes"),
                    ("peak_individual_rank_rss_bytes", "max_rank_rss_bytes"),
                    ("max_active_mpi_ranks", "active_mpi_ranks")
                ]:
                    peaks[key] = max(peaks[key], row[metric])

                if row["cgroup_memory_bytes"] >= threshold:
                    raise RuntimeError("Memory safety threshold reached.")

                if row["node_available_bytes"] < 0.15 * meminfo()["MemTotal"]:
                    raise RuntimeError("Insufficient available node memory.")

                if proc.poll() is not None:
                    break

                remaining = (
                    MANIFEST["case_timeout"]
                    - (time.monotonic() - start)
                )

                if remaining <= 0:
                    raise RuntimeError("Calculation exceeded its timeout.")

                try:
                    proc.wait(
                        timeout=min(
                            MANIFEST["memory_sample_seconds"],
                            remaining
                        )
                    )
                except subprocess.TimeoutExpired:
                    pass

        result["elapsed_seconds"] = time.monotonic() - start
        result.update(peaks)

        if proc.returncode:
            raise RuntimeError(f"DOCK exit status: {proc.returncode}")

        if rank_pids(cg):
            raise RuntimeError("DOCK MPI processes remain after execution.")

        if peaks["max_active_mpi_ranks"] != ranks:
            raise RuntimeError("MPI rank monitoring was incomplete.")

        rank_directory = (
            ROOT / "zzz.logs" / case["method"] / case["name"]
            / f"mpi_{ranks}" / result["job_id"]
        )

        for file in directory.glob("islands.out.*"):

            if not file.suffix[1:].isdigit():
                continue

            rank_directory.mkdir(parents=True, exist_ok=True)

            target = rank_directory / file.name

            if target.exists():
                raise RuntimeError(f"Existing rank log: {target}")

            file.rename(target)

            with target.open(errors="replace") as handle:
                if any("ERROR:" in line for line in handle):
                    raise RuntimeError(f"MPI worker error: {target}")

        validation_manifest = dict(MANIFEST, ranks=ranks)

        result.update(
            check["collect"](case, validation_manifest)
        )

        output = directory / "islands_clustered.mol2"

        result["output_sha256"] = prep["digest"](output)
        result["annotation_sha256"] = annotation_digest(output)

        if ranks == 1:
            result["scientific_identity"] = "reference"

        else:
            baseline = read_statistics(all_cases[1])

            result["scientific_identity"] = (
                "PASS"
                if (
                    result["annotation_sha256"]
                    == baseline["annotation_sha256"]
                    and result["similarity_calculations"]
                    == baseline["similarity_calculations"]
                )
                else "FAIL"
            )

            result["strict_mol2_identity"] = (
                result["output_sha256"] == baseline["output_sha256"]
            )

            if result["scientific_identity"] != "PASS":
                raise RuntimeError("Serial/MPI scientific identity failed.")


        key = f"{case['method']}/{case['name']}"
        original = MANIFEST["original_references"][key]

        result["original_scientific_identity"] = (
            "PASS"
            if (
                result["annotation_sha256"] == original["annotation_sha256"]
                and result["similarity_calculations"]
                == original["similarity_calculations"]
            )
            else "FAIL"
        )

        result["original_strict_mol2_identity"] = (
            result["output_sha256"] == original["output_sha256"]
        )

        if result["original_scientific_identity"] != "PASS":
            raise RuntimeError("Original/optimized scientific identity failed.")

        result["status"] = "completed"

    except BaseException as error:

        if proc is not None:
            try:
                stop_processes(proc, cg)
            except Exception as cleanup_error:
                result["cleanup_error"] = str(cleanup_error)

        result.setdefault(
            "elapsed_seconds",
            time.monotonic() - start
        )

        result.update(peaks)
        result.update(status="failed", error=str(error), finished=now())

        check["write_json"](destination, result)

        raise

    result["finished"] = now()

    check["write_json"](destination, result)

    print(
        f"Completed: {ranks} ranks | "
        f"{result['elapsed_seconds']:.2f} seconds | "
        f"{peaks['peak_cgroup_memory_bytes'] / GIB:.2f} GiB",
        flush=True
    )


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--plan", action="store_true")
    parser.add_argument("method")
    parser.add_argument("configuration")
    parser.add_argument("ranks", nargs="+", type=int)

    args = parser.parse_args()

    all_cases, cases = selected_cases(
        args.method,
        args.configuration,
        args.ranks
    )

    if prep["digest"](prep["CONFIG"]) != MANIFEST["configuration_sha256"]:
        raise RuntimeError("Configuration changed after preparation.")

    if args.plan:
        for case in cases:
            data = read_statistics(case)
            folder = ROOT / case["directory"]

            if data.get("status") == "completed":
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
                    raise RuntimeError(
                        f"Completed calculation has missing outputs: {folder}"
                    )

                continue

            if statistics_file(case).exists():
                raise RuntimeError(
                    f"Previous incomplete calculation: {folder}"
                )

            for filename in (
                "islands.out",
                "islands_clustered.mol2",
                "execution.log",
                "memory_usage.csv",
            ):
                if (folder / filename).exists():
                    raise RuntimeError(
                        f"Existing output: {folder / filename}"
                    )

            if (folder / "islands.in").read_text() != case["input"]:
                raise RuntimeError(
                    f"Prepared DOCK input changed: {folder}"
                )

            print(case["directory"])

        return

    prep["verify"]()

    cg = get_memory_cgroup()
    budget = memory_budget(cg)

    print(f"Memory controller: {cg}")
    print(f"Effective memory budget: {budget / GIB:.2f} GiB")

    for case in cases:
        run_case(case, all_cases, cg, budget)


if __name__ == "__main__":
    main()
