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
from benchmark_scope import excluded

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "000.configuration.sh"
PLAN = ROOT / "zzz.inputs/experiment.json"

SIZES = {"2p45M": 2447319}

PAIRED = ()
NCASES = NSCHEDULED = NGROUPS = NARRAY = 18

MODES = ("mpi_eds_on",)

STRESS_CUTOFFS = {
    "HMS_Islands": ("-5", "-3", "-1"),
    "TAN_Islands": ("1.0", "0.7", "0.5"),
    "VOL_Islands": ("1.0", "0.9", "0.5"),
    "FMS_Islands": ("0", "3", "10"),
    "FPS_Cartesian_Islands": ("0", "5", "9"),
    "FPS_MultiGrid_Islands": ("0", "5", "9"),
}


def combinations(population):
    if population not in SIZES:
        raise ValueError(population)
    return (("mpi_40", "yes"),)


def case_timeout(plan, case):
    return plan["case_timeout"]["2p45M"]


def mode_label(mode, setting):
    return ("serial" if mode == "serial" else "mpi") + "_eds_" + (
        "on" if setting == "yes" else "off"
    )


def group_text(plan):

    expected = [
        (method, values[i])
        for i in range(3)
        for method, values in STRESS_CUTOFFS.items()
    ]

    cases = plan["cases"]

    require(
        len(cases) == NCASES
        and [(c["method"], str(c["cutoff"])) for c in cases] == expected
        and [c["task"] for c in cases] == list(range(1, 19))
        and all(
            c["testset"] == "2p45M"
            and c["mode"] == "mpi_40"
            and c["eds_setting"] == "yes"
            and c["execution_mode"] == "mpi_eds_on"
            for c in cases
        )
        and 0 < plan["case_timeout"]["2p45M"] <= 192*3600,
        "Incorrect stress-test array mapping."
    )

    return "".join(str(c["task"]) + "\n" for c in cases)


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


def production(binary_shas):
    expected = {
        "dock6.serial": "db69c38a3ce1a96f38e07e2e095da557792ad802697f3e741140c94c953c55b1",
        "dock6.mpi": "fa27bc59161cf7c23c06a9bfe125e9965fd553f3adb96b097b57bca159c82b57",
    }

    require(
        binary_shas == expected,
        "Incorrect production binary checksums."
    )

    return {
        "source_revision": "4a10959232accec6e24dc923a7b85f32fe55316f",
        "validation": "Production checksums and final matched-output comparisons",
        "mpi_output_readers": 8,
    }






def prepare_full_library(ligand, sample, target, metadata):
    n = SIZES["2p45M"]

    require(
        digest(ligand) == sample["sample_sha256"],
        "1M sample changed."
    )

    indices = sample["selected_record_indices_1_based"]

    require(
        sample["sample_population"] == 1000000
        and sample["original_relative_order_preserved"]
        and len(indices) == 1000000
        and indices == sorted(set(indices))
        and 1 <= indices[0] <= indices[-1] <= n,
        "Invalid original 1M sampling metadata."
    )

    explicit = os.environ.get("STRESS_SOURCE", "")

    if explicit:
        source = Path(explicit).resolve()
    else:
        candidates = {
            Path(v).resolve()
            for k, v in sample.items()
            if "source" in k.lower()
            and isinstance(v, str)
            and v.lower().endswith(".mol2")
            and Path(v).is_file()
        }

        require(
            len(candidates) == 1,
            "Set STRESS_SOURCE to the original full MOL2 library."
        )

        source = candidates.pop()

    require(
        source.is_file(),
        f"Missing original library: {source}"
    )

    require(
        source != target.resolve()
        and not target.is_symlink(),
        "Invalid full-library destination."
    )

    target.parent.mkdir(parents=True, exist_ok=True)

    tmp = target.with_suffix(".mol2.tmp")

    require(
        not tmp.exists(),
        f"Unfinished copy exists: {tmp}"
    )

    def inspect(path):
        h = hashlib.sha256()
        total = 0

        with path.open("rb") as stream:
            for line in stream:
                h.update(line)
                total += line.strip() == b"@<TRIPOS>MOLECULE"

        require(
            total == n,
            f"Expected {n:,} records; found {total:,}."
        )

        require(
            h.hexdigest() == sample["source_sha256"],
            "Full-library checksum differs from original source."
        )

    if not target.exists():

        require(
            not metadata.exists(),
            "Metadata exists without library."
        )

        stamp = signature(source)

        try:

            with source.open("rb") as inp, tmp.open("xb") as out:
                shutil.copyfileobj(inp, out, 8*1024*1024)

            require(
                signature(source) == stamp,
                "Source changed during copy."
            )

            inspect(tmp)

            tmp.chmod(0o444)
            tmp.replace(target)

        finally:

            if tmp.exists():
                tmp.unlink()

    else:

        inspect(target)

    record = {
        "selection": "complete_original_library",
        "source": str(source),
        "source_sha256": sample["source_sha256"],
        "source_population": n,
        "sample_population": n,
        "sample_sha256": sample["source_sha256"],
        "parent_sample_sha256": sample["sample_sha256"],
        "parent_population": 1000000,
        "original_relative_order_preserved": True,
        "selected_record_range_1_based": [1, n],
    }

    if metadata.exists():

        require(
            read(metadata) == record,
            "Full-library metadata changed."
        )

    else:

        write_json(metadata, record)
        metadata.chmod(0o444)

    print(f"PASS: All {n:,} original molecular records retained.")
    print("PASS: Full library is byte-identical to the original source.")
    print("PASS: No sampling or reordering performed.")


def prepare():

    if PLAN.exists():
        verify(full=True)
        return

    require(
        os.environ["SYSTEM"] == "1O86"
        and os.environ["TESTSETS"].split() == list(SIZES)
        and not os.environ["PAIRED_TESTSETS"].split()
        and int(os.environ["MPI_RANKS"]) == 40
        and int(os.environ["CASE_TIMEOUT"]) == 691200,
        "Incorrect stress-test configuration."
    )

    for method, _, env, _ in METHODS:

        require(
            tuple(os.environ[env].split()) == STRESS_CUTOFFS[method],
            f"Unexpected stress cutoffs: {method}"
        )

    previous = Path(os.environ["PREVIOUS_RUN"]).resolve()

    prior = read(
        previous / "zzz.inputs/experiment.json"
    )

    pop = prior["populations"]["1M"]

    require(
        prior["system"] == "1O86"
        and prior["ranks"] == 40
        and pop["population"] == 1000000
        and prior["production"]["source_revision"]
            == "4a10959232accec6e24dc923a7b85f32fe55316f",
        "Unexpected completed benchmark."
    )

    old_base = Path("zzz.testset/1M")
    base = Path("zzz.testset/2p45M")

    ligand = base / "zzz.inputs/ligands_2p45M.mol2"
    sampling = base / "zzz.inputs/sampling.json"

    old_ligand = Path(pop["ligand"])

    sample = read(
        Path(os.environ["OLD_RUN"])
        / old_base / "zzz.inputs/sampling.json"
    )

    require(
        prior["assets"][str(old_ligand)]["sha256"]
            == sample["sample_sha256"],
        "1M manifest and sample metadata differ."
    )

    templates = {}
    estimated = 0

    for method, cutoffs in STRESS_CUTOFFS.items():

        for cutoff in cutoffs:

            match = [
                c for c in prior["cases"]
                if c["testset"] == "1M"
                and c["method"] == method
                and str(c["cutoff"]) == cutoff
                and c["execution_mode"] == "mpi_eds_on"
            ]

            require(
                len(match) == 1,
                f"Missing frozen template: {method}/{cutoff}"
            )

            case = match[0]
            folder = previous / case["directory"]
            record = read(folder / "statistics.json")

            require(
                record["status"] == "completed"
                and record["population"] == 1000000
                and record["binary_sha256"]
                    == prior["binaries"]["mpi_40"]["sha256"],
                f"Incomplete source configuration: {folder}"
            )

            templates[method, cutoff] = case

            estimated += sum(
                (folder / f).stat().st_size
                for f in (
                    "islands_clustered.mol2",
                    "islands.out",
                    "execution.log"
                )
            )

    needed = int(
        1.25 * (SIZES["2p45M"] / 1000000) * (
            estimated
            + (previous / old_ligand).stat().st_size
        )
    )

    print(
        f"Estimated filesystem requirement: {needed/1024**3:.1f} GiB"
    )

    require(
        shutil.disk_usage(ROOT).free > needed,
        "Insufficient filesystem free space."
    )

    assets = {}

    def register(dest, sha):

        target = ROOT / dest

        require(
            not target.is_symlink()
            and digest(target) == sha,
            f"Asset checksum mismatch: {target}"
        )

        assets[str(dest)] = {
            "sha256": sha,
            "signature": signature(target)
        }

    def snapshot(source, dest, sha, executable=False):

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
                digest(tmp) == sha,
                f"Invalid copied asset: {source}"
            )

            tmp.chmod(0o555 if executable else 0o444)
            tmp.replace(target)

        register(dest, sha)

    binaries = {
        "serial": Path(os.environ["DOCK_SERIAL"]),
        "mpi_40": Path(os.environ["DOCK_BIN"])
    }

    shas = {
        p.name: digest(p)
        for p in binaries.values()
    }

    regression = production(shas)

    frozen_binaries = {}

    for mode, binary in binaries.items():

        require(
            os.access(binary, os.X_OK)
            and PARAM.encode() in binary.read_bytes(),
            f"Invalid production executable: {binary}"
        )

        dest = Path("zzz.executables") / binary.name

        snapshot(binary, dest, shas[binary.name], True)

        frozen_binaries[mode] = {
            "path": str(dest),
            "sha256": shas[binary.name]
        }

    prepare_full_library(
        previous / old_ligand,
        sample,
        ROOT / ligand,
        ROOT / sampling
    )

    m = read(ROOT / sampling)

    register(ligand, m["sample_sha256"])
    register(sampling, digest(ROOT / sampling))

    for rel in pop["assets"]:

        rel = Path(rel)

        if rel == old_ligand or rel.name == "sampling.json":
            continue

        relative = rel.relative_to(old_base)

        require(
            relative.parts[0] == "zzz.inputs"
            and ".." not in relative.parts,
            f"Unexpected source asset: {rel}"
        )

        snapshot(
            previous / rel,
            base / relative,
            prior["assets"][str(rel)]["sha256"]
        )

    for meta in sorted(
        (binaries["mpi_40"].parent.parent / "metadata").glob("*")
    ):

        if meta.is_file():

            snapshot(
                meta,
                Path("zzz.executables/metadata") / meta.name,
                digest(meta)
            )

    cases = []

    for i in range(3):

        for method, cutoffs in STRESS_CUTOFFS.items():

            cutoff = cutoffs[i]
            template = templates[method, cutoff]

            dest = (
                base / "zzz.results/mpi_eds_on"
                / method / template["name"]
            )

            params = dict(
                line.split(None, 1)
                for line in template["input"].splitlines()
                if line.strip()
                and not line.lstrip().startswith("#")
            )

            require(
                params[PARAM] == "yes",
                "EDS template not enabled."
            )

            for key, value in tuple(params.items()):

                if value.startswith("../"):

                    rel = (
                        previous / template["directory"] / value
                    ).resolve().relative_to(previous)

                    target = (
                        ligand if rel == old_ligand
                        else base / rel.relative_to(old_base)
                    )

                    require(
                        str(target) in assets
                        or all(
                            str(target)+ext in assets
                            for ext in (".bmp", ".nrg")
                        ),
                        f"Unverified asset: {target}"
                    )

                    params[key] = os.path.relpath(
                        ROOT / target, ROOT / dest
                    )

                elif value.startswith("/"):

                    raise RuntimeError(
                        f"Unexpected absolute input: {value}"
                    )

            text = "".join(
                f"{k:<65} {v}\n"
                for k, v in params.items()
            )

            folder = ROOT / dest

            folder.mkdir(parents=True, exist_ok=True)

            require(
                not any(
                    p.name != "islands.in"
                    for p in folder.iterdir()
                ),
                f"Existing calculation output: {folder}"
            )

            (folder / "islands.in").write_text(text)

            cases.append({
                **template,
                "task": len(cases)+1,
                "testset": "2p45M",
                "directory": str(dest),
                "input": text
            })

    manifest = {
        "system": "1O86",
        "ranks": 40,
        "binaries": frozen_binaries,
        "configuration_sha256": digest(CONFIG),
        "code_sha256": digest(Path(__file__)),
        "scope_sha256": digest(ROOT / "zzz.scripts/benchmark_scope.py"),
        "production": regression,
        "assets": assets,
        "populations": {
            "2p45M": {
                "population": SIZES["2p45M"],
                "ligand": str(ligand),
                "assets": [
                    r for r in assets
                    if r.startswith(str(base)+"/")
                ]
            }
        },
        "paired_testsets": [],
        "cases": cases,
        "case_timeout": {
            "2p45M": int(os.environ["CASE_TIMEOUT"])
        },
    }

    group_text(manifest)

    PLAN.parent.mkdir(parents=True, exist_ok=True)

    write_json(PLAN, manifest)

    print("PASS: 18 independent MPI-40 EDS ON stress-test configurations.")


def verify(full=False, task=None):

    plan = read(PLAN)

    require(
        plan["configuration_sha256"] == digest(CONFIG)
        and plan["code_sha256"] == digest(Path(__file__))
        and plan["scope_sha256"] == digest(ROOT / "zzz.scripts/benchmark_scope.py"),
        "Frozen configuration or execution code changed."
    )

    require(
        len(plan["cases"]) == NCASES
        and [c["task"] for c in plan["cases"]]
            == list(range(1, NCASES + 1))
        and plan["paired_testsets"] == list(PAIRED)
        and sum(not excluded(c) for c in plan["cases"]) == NSCHEDULED
        and plan["production"] == production({
            Path(v["path"]).name: v["sha256"]
            for v in plan["binaries"].values()
        })
        and Counter((c["testset"], c["mode"], c["eds_setting"]) for c in plan["cases"])
            == Counter({(p, m, e): 18 for p in SIZES for m, e in combinations(p)}),
        "Invalid array mapping."
    )

    content = group_text(plan)

    mapping = ROOT / "zzz.inputs/array_groups.tsv"
    if mapping.exists():
        require(mapping.read_text() == content, "Array mapping changed.")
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

    require(not excluded(case), "Excluded calculation must not run.")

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
               "-bind-to", "none", "-n", "40"] + application

    env = os.environ.copy()

    env.pop("SMI_OUTPUT_THREADS", None)

    if ranks > 1:
        env["SMI_OUTPUT_THREADS"] = str(
            plan["production"]["mpi_output_readers"]
        )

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
                env=env,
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

        if ranks > 1:
            log = (folder / "islands.out").read_text()

            require(
                re.search(
                    r"^SMI output readers:\s*8\s*$",
                    log,
                    re.MULTILINE
                ),
                "Optimized MPI output readers not confirmed."
            )

            data["output_readers"] = 8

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
