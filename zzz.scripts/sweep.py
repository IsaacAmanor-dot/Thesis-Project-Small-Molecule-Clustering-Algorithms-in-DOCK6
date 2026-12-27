#!/usr/bin/env python3
"""Prepare, execute and monitor the MPI EDS parameter sweep."""

import argparse
import datetime
import hashlib
import itertools
import json
import math
import os
import re
import shutil
import socket
import statistics
import subprocess
import time

from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "000.configuration.sh"
PLAN = ROOT / "zzz.inputs/experiment.json"

SIZES = {
    "10k": 10000,
    "50k": 50000,
    "100k": 100000,
    "500k": 500000,
    "1M": 1000000,
}

PARAM = "similarity_island_use_early_descriptor_screening"

METHODS = [
    ("HMS_Islands", "hms", "HMS_CUTOFFS", ["HMS"]),
    ("TAN_Islands", "tanimoto", "TAN_CUTOFFS", ["Tanimoto"]),
    ("VOL_Islands", "volume_overlap", "VOL_CUTOFFS", ["Volume_Overlap"]),
    ("FMS_Islands", "fms", "FMS_CUTOFFS", ["FMS"]),
    ("FPS_Cartesian_Islands", "fps", "FPS_CARTESIAN_CUTOFFS", ["FPS"]),
    ("FPS_MultiGrid_Islands", "fps", "FPS_MULTIGRID_CUTOFFS", ["FPS"]),
]

def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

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

    membership = hashlib.sha256()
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
        membership.update(
            json.dumps(
                [name, i, rank, size, head],
                separators=(",", ":")
            ).encode() + b"\n"
        )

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
        "membership_sha256": membership.hexdigest(),
        "island_size_histogram": dict(Counter(lengths)),
    }


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def read(path):
    return json.loads(Path(path).read_text())


def signature(path):

    s = path.stat()

    return [s.st_size, s.st_mtime_ns, s.st_ino]


def gate(binary_sha):

    explicit = os.environ.get("REGRESSION_DIR")

    if explicit:

        candidates = [
            Path(explicit) / "execution_plan.json"
        ]

    else:

        base = Path(os.environ["THESIS_ROOT"])

        patterns = (
            "*/zzz.validation/2ITY_full_eds/execution_plan.json",
            "*/*/zzz.validation/2ITY_full_eds/execution_plan.json",
        )

        candidates = sorted({
            path
            for pattern in patterns
            for path in base.glob(pattern)
        })

    errors = []

    for path in candidates:

        try:

            plan = read(path)

            if plan["checksums"]["dock6.mpi"] != binary_sha:
                continue

            require(
                plan["system"] == "2ITY"
                and plan["population"] == 5282
                and plan["ranks"] == 40
                and len(plan["cases"]) == 140
                and plan["validation_calculations"] == 280,
                "Incorrect regression design."
            )

            keys = set()

            for case in plan["cases"]:

                mode = case["mode"]

                key = (
                    case["method"],
                    case["name"],
                    mode,
                )

                require(key not in keys, "Duplicate case.")
                keys.add(key)

                require(
                    mode in ("serial", "mpi_40"),
                    "Incorrect regression mode."
                )

                name = (
                    "dock6.serial" if mode == "serial"
                    else "dock6.mpi"
                )

                for setting in ("yes", "no"):

                    folder = (
                        "eds_on" if setting == "yes"
                        else "eds_off"
                    )

                    directory = (
                        path.parent / folder / case["directory"]
                    )

                    record = read(
                        directory / "validation.json"
                    )

                    require(
                        record["identity"] == "PASS"
                        and record["worker_log_cleanup"] == "PASS"
                        and record["eds_setting"] == setting
                        and record["mode"] == mode
                        and record["method"] == case["method"]
                        and record["configuration"] == case["name"]
                        and record["population"] == 5282
                        and record["binary_sha256"] == plan["checksums"][name]
                        and record["reference_sha256"] == record["optimized_sha256"]
                        and digest(directory / "islands_clustered.mol2")
                            == record["optimized_sha256"],
                        f"Invalid regression: {directory}"
                    )

            require(
                len({(m,n) for m,n,_ in keys}) == 70
                and all(
                    (m,n,"serial") in keys
                    and (m,n,"mpi_40") in keys
                    for m,n,_ in keys
                ),
                "Incomplete four-way regression."
            )

            return {
                "directory": str(path.parent),
                "plan_sha256": digest(path),
            }

        except (OSError, ValueError, KeyError, RuntimeError) as error:

            errors.append(f"{path}: {error}")

    raise RuntimeError(
        "No complete regression matches this MPI executable. "
        "Set REGRESSION_DIR if necessary. "
        + "; ".join(errors)
    )


def prepare():

    if PLAN.exists():
        verify(full=True)
        return

    require(
        os.environ["SYSTEM"] == "1O86"
        and os.environ["TESTSETS"].split() == list(SIZES)
        and int(os.environ["MPI_RANKS"]) == 40,
        "Unexpected experiment design."
    )

    old = Path(os.environ["OLD_RUN"])
    binary = Path(os.environ["DOCK_BIN"])

    sha = digest(binary)

    expected = [
        line.split()[0]
        for line in (
            binary.parent / "SHA256SUMS"
        ).read_text().splitlines()
        if line.split()[-1].lstrip("*") == "dock6.mpi"
    ]

    require(
        expected == [sha]
        and os.access(binary, os.X_OK)
        and PARAM.encode() in binary.read_bytes(),
        "Incorrect production executable."
    )

    regression = gate(sha)

    print("PASS: Matching scientific regression verified.")

    manifests = {}
    metadata = {}
    output_bytes = 0

    for name in SIZES:

        folder = old / "zzz.testset" / name

        m = read(folder / "zzz.inputs/experiment.json")

        require(
            m["system"] == "1O86"
            and m["population"] == SIZES[name]
            and m["ranks"] == 40
            and len(m["cases"]) == 60,
            f"Invalid historical manifest: {name}"
        )

        manifests[name] = m

        sample = read(folder / "zzz.inputs/sampling.json")

        require(
            sample["sample_population"] == SIZES[name]
            and sample["sample_sha256"] == m["assets"][m["ligand"]]
            and sample["original_relative_order_preserved"],
            f"Invalid molecular sample: {name}"
        )

        metadata[name] = sample

        for case in m["cases"]:

            p = folder / case["directory"] / "islands_clustered.mol2"

            if p.is_file():
                output_bytes += 2 * p.stat().st_size

    print(
        f"Estimated new MOL2 output: "
        f"{output_bytes / 1024**4:.2f} TiB"
    )

    require(
        shutil.disk_usage(ROOT).free > output_bytes,
        "Insufficient filesystem free space."
    )

    assets = {}

    def snapshot(source, dest, expected, executable=False):

        target = ROOT / dest

        require(
            not target.is_symlink(),
            f"Symlink snapshot: {target}"
        )

        target.parent.mkdir(parents=True, exist_ok=True)

        if not target.exists():

            tmp = target.with_suffix(target.suffix + ".tmp")

            shutil.copyfile(source, tmp)

            require(
                digest(tmp) == expected,
                f"Input checksum mismatch: {source}"
            )

            tmp.chmod(0o555 if executable else 0o444)

            tmp.replace(target)

        require(
            digest(target) == expected,
            f"Snapshot mismatch: {target}"
        )

        assets[str(dest)] = {
            "sha256": expected,
            "signature": signature(target),
        }

    snapshot(
        binary,
        Path("zzz.executables/dock6.mpi"),
        sha,
        True
    )

    for meta in sorted(
        (binary.parent.parent / "metadata").glob("*")
    ):

        if meta.is_file():

            snapshot(
                meta,
                Path("zzz.executables/metadata") / meta.name,
                digest(meta)
            )

    cases = []
    populations = {}

    for name in SIZES:

        m = manifests[name]

        source = old / "zzz.testset" / name

        base = Path("zzz.testset") / name

        ligand = base / m["ligand"]

        files = []

        for rel, checksum in m["assets"].items():

            p = Path(rel)

            if not p.parts or p.parts[0] != "zzz.inputs":
                continue

            require(
                not p.is_absolute() and ".." not in p.parts,
                f"Invalid frozen asset: {p}"
            )

            snapshot(source / p, base / p, checksum)

            files.append(str(base / p))

        require(
            str(ligand) in assets,
            f"Missing ligand snapshot: {name}"
        )

        populations[name] = {
            "population": SIZES[name],
            "ligand": str(ligand),
            "assets": files,
        }

        for method, metric, cutoff_env, scores in METHODS:

            selected = [
                c for c in m["cases"]
                if c["method"] == method
            ]

            require(
                [str(c["cutoff"]) for c in selected]
                == os.environ[cutoff_env].split(),
                f"Incorrect historical cutoffs: {name}/{method}"
            )

            for template in selected:

                params = dict(
                    line.split(None, 1)
                    for line in template["input"].splitlines()
                    if line.strip()
                    and not line.lstrip().startswith("#")
                )

                require(
                    params["similarity_island_scoring_type"] == metric
                    and params[f"similarity_island_{metric}_cutoff"]
                        == str(template["cutoff"]),
                    "Historical parameter mismatch."
                )

                params.pop(PARAM, None)

                for setting in ("yes", "no"):

                    mode = (
                        "EDS_ON" if setting == "yes"
                        else "EDS_OFF"
                    )

                    dest = (
                        base / "zzz.results" / mode
                        / method / template["name"]
                    )

                    p = dict(params)

                    # Recalculate paths because EDS adds a directory level.

                    for key, value in tuple(p.items()):

                        if value.startswith("../"):

                            old_path = (
                                source / template["directory"] / value
                            ).resolve()

                            relative = old_path.relative_to(
                                source.resolve()
                            )

                            require(
                                relative.parts[0] == "zzz.inputs",
                                f"Unexpected input: {value}"
                            )

                            target = base / relative

                            require(
                                str(target) in assets
                                or all(
                                    str(target) + suffix in assets
                                    for suffix in (".bmp", ".nrg")
                                ),
                                f"Unverified input path: {target}"
                            )

                            p[key] = os.path.relpath(
                                ROOT / target,
                                ROOT / dest
                            )

                        elif value.startswith("/"):

                            raise RuntimeError(
                                f"Unexpected absolute input: {value}"
                            )

                    # All six scoring methods now support EDS.

                    p[PARAM] = setting

                    text = "".join(
                        f"{key:<65} {value}\n"
                        for key, value in p.items()
                    )

                    folder = ROOT / dest

                    folder.mkdir(parents=True, exist_ok=True)

                    require(
                        not any(
                            (folder / f).exists()
                            for f in (
                                "statistics.json",
                                "islands.out",
                                "execution.log",
                                "islands_clustered.mol2",
                            )
                        ),
                        f"Existing calculation: {folder}"
                    )

                    (folder / "islands.in").write_text(text)

                    cases.append({
                        **template,
                        "directory": str(dest),
                        "input": text,
                        "testset": name,
                        "eds_setting": setting,
                        "metrics": scores,
                    })

        print(f"PASS: {name}: 120 calculations prepared.")

    previous = set()

    reference = metadata["10k"]["source_sha256"]

    for name, n in SIZES.items():

        data = metadata[name]
        indices = data["selected_record_indices_1_based"]
        current = set(indices)

        require(
            data["source_sha256"] == reference
            and len(current) == len(indices) == n
            and indices == sorted(indices)
            and previous <= current,
            f"Nested molecular population violation: {name}"
        )

        previous = current

    order = {
        name: i for i, name in enumerate(SIZES)
    }

    cases.sort(
        key=lambda c: (
            order[c["testset"]],
            c["task"],
            c["eds_setting"] != "yes",
        )
    )

    for task, case in enumerate(cases, 1):

        case["task"] = task

    require(
        len(cases) == 600
        and len({c["directory"] for c in cases}) == 600,
        "Invalid experiment size."
    )

    PLAN.parent.mkdir(parents=True, exist_ok=True)

    write_json(PLAN, {
        "system": "1O86",
        "ranks": 40,
        "binary": "zzz.executables/dock6.mpi",
        "binary_sha256": sha,
        "configuration_sha256": digest(CONFIG),
        "code_sha256": digest(Path(__file__)),
        "regression": regression,
        "assets": assets,
        "populations": populations,
        "cases": cases,
        "case_timeout": int(os.environ["CASE_TIMEOUT"]),
    })

    print("PASS: Five nested molecular populations preserved.")
    print("PASS: 600 independent calculations prepared.")


def verify(full=False, task=None):

    plan = read(PLAN)

    require(
        plan["configuration_sha256"] == digest(CONFIG)
        and plan["code_sha256"] == digest(Path(__file__)),
        "Frozen configuration or execution code changed."
    )

    require(
        len(plan["cases"]) == 600
        and [c["task"] for c in plan["cases"]]
            == list(range(1, 601)),
        "Invalid array mapping."
    )

    selected = None

    if task is not None:

        name = plan["cases"][task - 1]["testset"]

        selected = set(
            plan["populations"][name]["assets"]
        ) | {plan["binary"]}

    for rel, record in plan["assets"].items():

        if selected is not None and rel not in selected:
            continue

        p = ROOT / rel

        require(
            signature(p) == record["signature"],
            f"Snapshot changed: {p}"
        )

        if full:

            require(
                digest(p) == record["sha256"],
                f"Checksum mismatch: {p}"
            )

    return plan


def run(task):

    require(
        1 <= task <= 600
        and len(os.sched_getaffinity(0)) >= 40,
        "Incorrect CPU allocation or task identifier."
    )

    plan = verify(task=task)

    require(
        digest(ROOT / plan["binary"]) == plan["binary_sha256"],
        "MPI executable checksum mismatch."
    )

    case = plan["cases"][task - 1]

    folder = ROOT / case["directory"]

    stats = folder / "statistics.json"

    require(not stats.exists(), f"Existing status: {stats}")

    require(
        (folder / "islands.in").read_text() == case["input"],
        "Prepared input changed."
    )

    require(
        not any(
            (folder / name).exists()
            for name in (
                "islands.out",
                "execution.log",
                "islands_clustered.mol2",
            )
        ),
        "Existing calculation output."
    )

    cpu = next((
        s.split(":", 1)[1].strip()
        for s in Path("/proc/cpuinfo").read_text().splitlines()
        if s.startswith("model name")
    ), "unknown")

    population = plan["populations"][case["testset"]]

    cmd = [
        str(Path(os.environ["MPI_HOME"]) / "bin/mpiexec"),
        "-launcher", "fork",
        "-hosts", socket.gethostname().split(".")[0],
        "-n", "40",
        str(ROOT / plan["binary"]),
        "-i", "islands.in",
        "-o", "islands.out",
    ]

    data = {
        "status": "running",
        "testset": case["testset"],
        "method": case["method"],
        "configuration": case["name"],
        "cutoff": case["cutoff"],
        "eds_setting": case["eds_setting"],
        "population": population["population"],
        "mpi_ranks": 40,
        "node": socket.gethostname(),
        "cpu_model": cpu,
        "task": task,
        "array_job_id": os.environ["SLURM_ARRAY_JOB_ID"],
        "binary_sha256": plan["binary_sha256"],
        "started": datetime.datetime.now().astimezone().isoformat(),
    }

    write_json(stats, data)

    start = time.monotonic()

    try:

        with (folder / "execution.log").open("x") as log:

            proc = subprocess.run(
                [
                    "timeout", "--kill-after=15s",
                    str(plan["case_timeout"]),
                ] + cmd,
                cwd=folder,
                stdout=log,
                stderr=subprocess.STDOUT
            )

        data["elapsed_seconds"] = time.monotonic() - start

        require(
            proc.returncode == 0,
            f"DOCK exit status: {proc.returncode}"
        )

        require(
            not any(
                p.suffix[1:].isdigit()
                for p in folder.glob("islands.out.*")
            ),
            "Residual MPI worker logs."
        )

        data.update(
            collect(case, {**population, "ranks": 40})
        )

        data["mol2_sha256"] = digest(
            folder / "islands_clustered.mol2"
        )

        data["worker_log_cleanup"] = "PASS"
        data["status"] = "completed"

    except Exception as error:

        data.setdefault(
            "elapsed_seconds",
            time.monotonic() - start
        )

        data.update(status="failed", error=str(error))

        write_json(stats, data)

        raise

    data["finished"] = (
        datetime.datetime.now().astimezone().isoformat()
    )

    write_json(stats, data)


def report():

    plan = read(PLAN)

    receipt = ROOT / "zzz.logs/submission.txt"

    job = (
        receipt.read_text().strip().split(";")[0]
        if receipt.exists() else ""
    )

    jobs = {}
    available = False

    if job:

        try:

            text = subprocess.check_output(
                [
                    "squeue", "-h", "-r", "-u",
                    os.environ["USER"], "-o", "%i|%T"
                ],
                text=True,
                stderr=subprocess.DEVNULL
            )

            jobs = dict(
                line.split("|", 1)
                for line in text.splitlines()
            )

            available = True

        except (OSError, subprocess.CalledProcessError):
            pass

    total = Counter()

    symbols = {
        "completed": "D",
        "running": "R",
        "waiting": "W",
        "ready": "A",
        "failed": "F",
        "incomplete": "I",
    }

    print("1O86 | MPI-40 | EDS ON/OFF | 600 calculations")

    for name in SIZES:

        for setting in ("yes", "no"):

            counts = Counter()
            methods = {}

            print()
            print(f"TESTSET: {name} | EDS: {setting.upper()}")

            for case in plan["cases"]:

                if (
                    case["testset"],
                    case["eds_setting"]
                ) != (name, setting):
                    continue

                folder = ROOT / case["directory"]
                file = folder / "statistics.json"

                data = read(file) if file.exists() else {}

                state = data.get("status", "ready")

                task_state = jobs.get(
                    f"{job}_{case['task']}"
                )

                if state == "running" and available and not task_state:

                    state = "incomplete"

                elif state == "completed" and not (
                    folder / "islands_clustered.mol2"
                ).is_file():

                    state = "incomplete"

                elif state == "ready" and task_state:

                    state = "waiting"

                counts[state] += 1

                methods.setdefault(case["method"], []).append(
                    f"{case['cutoff']}:{symbols[state]}"
                )

            for method, states in methods.items():

                print(
                    f"{method:<30}" + "".join(
                        f"{state:>9}" for state in states
                    )
                )

            print(
                f"Completed: {counts['completed']}/60"
                f" | Running: {counts['running']}"
                f" | Waiting: {counts['waiting']}"
                f" | Failed: {counts['failed']}"
                f" | Incomplete: {counts['incomplete']}"
            )

            total.update(counts)

    print()
    print("D=Done R=Running W=Waiting A=Ready F=Failed I=Incomplete")

    print(
        f"Overall: {total['completed']}/600 "
        f"({100 * total['completed']/600:.2f}%)"
    )

    if job and not available:

        print("Scheduler unavailable; running states are unverified.")


if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "action",
        choices=("prepare", "verify", "run", "status")
    )

    parser.add_argument("task", nargs="?", type=int)

    args = parser.parse_args()

    if args.action == "prepare":
        prepare()

    elif args.action == "verify":
        verify(full=True)

    elif args.action == "run":
        run(args.task)

    else:
        report()
