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

SIZES = {"500k": 500000, "1M": 1000000}
PAIRED = ()
NCASES = 240
NGROUPS = 120
NARRAY = 90
MODES = ("mpi_eds_off", "mpi_eds_on")

DEDICATED = {
    "HMS_Islands",
    "VOL_Islands",
    "FPS_Cartesian_Islands",
}

def combinations(population):
    if population not in SIZES:
        raise ValueError(population)

    return (("mpi_40", "yes"), ("mpi_40", "no"))

def case_timeout(plan, case):
    kind = "dedicated" if case["method"] in DEDICATED else "shared"
    return plan["case_timeout"][kind][case["eds_setting"]]

def mode_label(mode, setting):
    return ("serial" if mode == "serial" else "mpi") + "_eds_" + (
        "on" if setting == "yes" else "off"
    )

def group_text(plan):
    groups = {}
    configurations = {}

    for c in plan["cases"]:
        key = (c["method"], str(c["cutoff"]))
        configurations.setdefault(key, len(configurations))

        population = c["testset"] if c["method"] in DEDICATED else ""

        groups.setdefault((*key, population), []).append(c)

    require(len(groups) == NARRAY, "Incorrect number of array groups.")

    rows = []

    # Interleave methods to avoid starting only expensive HMS calculations.
    def scheduling_order(key):
        position = configurations[key[:2]]
        return (
            position % 10,
            position // 10,
            list(SIZES).index(key[2]) if key[2] else 0
        )

    for key in sorted(groups, key=scheduling_order):
        cases = groups[key]
        sizes = [key[2]] if key[2] else list(SIZES)

        expected = {
            (p, m, e)
            for p in sizes
            for m, e in combinations(p)
        }

        require(len(cases) == len(expected) and {
            (c["testset"], c["mode"], c["eds_setting"])
            for c in cases
        } == expected, "Incorrect array group.")

        # Complete EDS ON before attempting the expensive OFF baseline.
        cases.sort(key=lambda c: (
            combinations(c["testset"]).index((c["mode"], c["eds_setting"])),
            list(SIZES).index(c["testset"])
        ))

        rows.append([c["task"] for c in cases])

    require(
        sorted(t for row in rows for t in row)
        == list(range(1, NCASES+1)),
        "Duplicate or missing tasks."
    )

    return "".join("\t".join(map(str, row)) + "\n" for row in rows)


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

    require(re.search(rf"Early Descriptor Screening:\s*{case['eds_setting']}\b",
                      log + "\n" + console) is not None, "Unexpected EDS setting.")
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


def gate(binary_shas):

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

            if any(plan["checksums"][n] != v for n, v in binary_shas.items()):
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
        "No complete regression matches both production executables. "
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
        and os.environ["PAIRED_TESTSETS"].split() == list(PAIRED)
        and int(os.environ["MPI_RANKS"]) == 40,
        "Unexpected experiment design."
    )

    old = Path(os.environ["OLD_RUN"])
    binaries = {
        "serial": Path(os.environ["DOCK_SERIAL"]),
        "mpi_40": Path(os.environ["DOCK_BIN"]),
    }
    binary_shas = {}
    for binary in binaries.values():
        sha = digest(binary)
        expected = [
            line.split()[0]
            for line in (binary.parent / "SHA256SUMS").read_text().splitlines()
            if line.split()[-1].lstrip("*") == binary.name
        ]
        require(expected == [sha] and os.access(binary, os.X_OK)
                and PARAM.encode() in binary.read_bytes(),
                f"Incorrect production executable: {binary}")
        binary_shas[binary.name] = sha

    previous_plan = read(
        Path(os.environ["PREVIOUS_RUN"]) / "zzz.inputs/experiment.json"
    )

    require(
        previous_plan["system"] == "1O86"
        and previous_plan["ranks"] == 40
        and len(previous_plan["cases"]) == 420
        and all(
            previous_plan["binaries"][mode]["sha256"]
            == binary_shas[binary.name]
            for mode, binary in binaries.items()
        ),
        "Previous experiment or executable provenance differs."
    )

    regression = gate(binary_shas)

    print("PASS: Matching scientific regression verified.")

    manifests = {}
    metadata = {}
    output_bytes = 0

    for name in SIZES:

        parent_name = name
        folder = old / "zzz.testset" / parent_name

        m = read(folder / "zzz.inputs/experiment.json")

        require(
            m["system"] == "1O86"
            and m["population"] == SIZES[parent_name]
            and m["ranks"] == 40
            and len(m["cases"]) == 60,
            f"Invalid historical manifest: {name}"
        )

        manifests[name] = m

        sample = read(folder / "zzz.inputs/sampling.json")

        require(
            sample["sample_population"] == SIZES[parent_name]
            and sample["sample_sha256"] == m["assets"][m["ligand"]]
            and sample["original_relative_order_preserved"],
            f"Invalid molecular sample: {name}"
        )

        metadata[name] = sample

        for case in m["cases"]:

            p = folder / case["directory"] / "islands_clustered.mol2"

            if p.is_file():
                output_bytes += len(combinations(name)) * p.stat().st_size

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

    frozen_binaries = {}
    for mode, binary in binaries.items():
        dest = Path("zzz.executables") / binary.name
        snapshot(binary, dest, binary_shas[binary.name], True)
        frozen_binaries[mode] = {"path": str(dest), "sha256": binary_shas[binary.name]}

    binary = binaries["mpi_40"]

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

                for mode, setting in combinations(name):
                    label = mode_label(mode, setting)
                    dest = base / "zzz.results" / label / method / template["name"]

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

                            target = (
                                ligand if relative == Path(m["ligand"])
                                else base / relative
                            )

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
                        "mode": mode,
                        "execution_mode": label,
                        "metrics": scores,
                    })

        print(f"PASS: {name}: {60 * len(combinations(name))} calculations prepared.")

    sample = read(
        old / "zzz.testset/100k/zzz.inputs/sampling.json"
    )

    previous_ligand = previous_plan["populations"]["100k"]["ligand"]

    require(
        sample["sample_sha256"]
        == previous_plan["assets"][previous_ligand]["sha256"]
        and sample["sample_population"] == 100000
        and sample["original_relative_order_preserved"],
        "Previous 100k sample differs."
    )

    previous = set(sample["selected_record_indices_1_based"])

    require(
        len(previous) == 100000,
        "Invalid 100k sample indices."
    )

    reference = sample["source_sha256"]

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
            combinations(c["testset"]).index((c["mode"], c["eds_setting"])),
        )
    )

    for task, case in enumerate(cases, 1):

        case["task"] = task

    require(
        len(cases) == NCASES
        and len({c["directory"] for c in cases}) == NCASES,
        "Invalid experiment size."
    )

    PLAN.parent.mkdir(parents=True, exist_ok=True)

    write_json(PLAN, {
        "system": "1O86",
        "ranks": 40,
        "binaries": frozen_binaries,
        "configuration_sha256": digest(CONFIG),
        "code_sha256": digest(Path(__file__)),
        "regression": regression,
        "assets": assets,
        "populations": populations,
        "paired_testsets": list(PAIRED),
        "cases": cases,
        "case_timeout": {
            kind: {
                setting: int(os.environ[
                    f"CASE_TIMEOUT_{kind.upper()}_{label}"
                ])
                for setting, label in (("yes", "ON"), ("no", "OFF"))
            }
            for kind in ("dedicated", "shared")
        },
    })

    print("PASS: Nested 100k, 500k and 1M populations verified.")
    print(f"PASS: {NCASES} calculations and {NGROUPS} matched configurations prepared.")


def verify(full=False, task=None):

    plan = read(PLAN)

    require(
        plan["configuration_sha256"] == digest(CONFIG)
        and plan["code_sha256"] == digest(Path(__file__)),
        "Frozen configuration or execution code changed."
    )

    require(
        len(plan["cases"]) == NCASES
        and [c["task"] for c in plan["cases"]]
            == list(range(1, NCASES + 1))
        and plan["paired_testsets"] == list(PAIRED)
        and Counter((c["testset"], c["mode"], c["eds_setting"]) for c in plan["cases"])
            == Counter({(p, m, e): 60 for p in SIZES for m, e in combinations(p)}),
        "Invalid array mapping."
    )

    limits = plan["case_timeout"]

    require(
        all(
            0 < limits[k][e]
            for k in ("dedicated", "shared")
            for e in ("yes", "no")
        )
        and sum(limits["dedicated"].values()) <= 192*3600
        and 2*sum(limits["shared"].values()) <= 192*3600,
        "Invalid array-task time budget."
    )

    mapping = ROOT / "zzz.inputs/array_groups.tsv"
    if mapping.exists():
        require(mapping.read_text() == group_text(plan), "Array mapping changed.")
    elif task is not None:
        raise RuntimeError("Missing array mapping.")

    selected = None

    if task is not None:

        name = plan["cases"][task - 1]["testset"]

        selected = set(
            plan["populations"][name]["assets"]
        ) | {plan["binaries"][plan["cases"][task-1]["mode"]]["path"]}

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
        1 <= task <= NCASES
        and len(os.sched_getaffinity(0)) >= 40,
        "Incorrect CPU allocation or task identifier."
    )

    plan = verify(task=task)

    case = plan["cases"][task - 1]
    binary = plan["binaries"][case["mode"]]
    require(digest(ROOT / binary["path"]) == binary["sha256"],
            "Executable checksum mismatch.")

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

    ranks = 1 if case["mode"] == "serial" else 40
    application = [str(ROOT / binary["path"]), "-i", "islands.in", "-o", "islands.out"]
    if ranks == 1:
        cmd = ["taskset", "-c", str(min(os.sched_getaffinity(0)))] + application
    else:
        cmd = [str(Path(os.environ["MPI_HOME"]) / "bin/mpiexec"),
               "-launcher", "fork", "-hosts", socket.gethostname().split(".")[0],
               "-n", "40"] + application

    data = {
        "status": "running",
        "testset": case["testset"],
        "method": case["method"],
        "configuration": case["name"],
        "cutoff": case["cutoff"],
        "eds_setting": case["eds_setting"],
        "population": population["population"],
        "mpi_ranks": ranks,
        "mode": case["mode"],
        "execution_mode": case["execution_mode"],
        "array_task_id": os.environ["SLURM_ARRAY_TASK_ID"],
        "node": socket.gethostname(),
        "cpu_model": cpu,
        "task": task,
        "array_job_id": os.environ["SLURM_ARRAY_JOB_ID"],
        "binary_sha256": binary["sha256"],
        "started": datetime.datetime.now().astimezone().isoformat(),
    }

    write_json(stats, data)

    start = time.monotonic()

    try:

        with (folder / "execution.log").open("x") as log:

            proc = subprocess.run(
                [
                    "timeout", "--kill-after=15s",
                    str(case_timeout(plan, case)),
                ] + cmd,
                cwd=folder,
                stdout=log,
                stderr=subprocess.STDOUT
            )

        data["elapsed_seconds"] = time.monotonic() - start

        data["exit_code"] = proc.returncode
        if proc.returncode == 124:
            raise TimeoutError("Per-calculation time limit reached.")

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
            collect(case, {**population, "ranks": ranks})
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

        data.update(status="timed_out" if isinstance(error, TimeoutError) else "failed",
                    error=str(error), finished=datetime.datetime.now().astimezone().isoformat())

        write_json(stats, data)

        raise

    data["finished"] = (
        datetime.datetime.now().astimezone().isoformat()
    )

    write_json(stats, data)


def report():
    subprocess.run(
        ["bash", str(ROOT / "003.live_performance_check.sh")],
        cwd=ROOT, check=True
    )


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
