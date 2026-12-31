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

SIZES = {
    "10k": 10000,
    "100k": 100000,
    "500k": 500000,
    "1M": 1000000,
}

PAIRED = ("10k",)
NCASES = 660
NSCHEDULED = 540
NGROUPS = NARRAY = 90

MODES = (
    "serial_eds_off",
    "serial_eds_on",
    "mpi_eds_off",
    "mpi_eds_on",
)

DEDICATED = {
    "HMS_Islands",
    "VOL_Islands",
    "FPS_Cartesian_Islands",
}

def combinations(population):
    if population not in SIZES:
        raise ValueError(population)

    modes = [("mpi_40", "yes"), ("mpi_40", "no")]

    if population in ("10k", "100k"):
        modes.insert(0, ("serial", "yes"))

    if population == "10k":
        modes.append(("serial", "no"))

    return tuple(modes)


def case_timeout(plan, case):
    population = case["testset"]

    if population in ("10k", "100k"):
        return plan["case_timeout"]["small"][population]

    kind = "dedicated" if case["method"] in DEDICATED else "shared"

    return plan["case_timeout"][population][kind][case["eds_setting"]]


def mode_label(mode, setting):
    return ("serial" if mode == "serial" else "mpi") + "_eds_" + (
        "on" if setting == "yes" else "off"
    )

def group_text(plan):
    groups = {}
    positions = {}

    for case in plan["cases"]:
        method = case["method"]
        cutoff = str(case["cutoff"])
        population = case["testset"]

        positions.setdefault((method, cutoff), len(positions))

        bucket = ""

        if method in DEDICATED:
            bucket = "1M" if population == "1M" else "500k"

        groups.setdefault((method, cutoff, bucket), []).append(case)

    require(
        len(groups) == NARRAY,
        "Incorrect number of array groups."
    )

    rows = []

    for key in sorted(groups, key=lambda k: (
            positions[k[:2]] % 10,
            positions[k[:2]] // 10,
            k[2] == "1M")):

        method, cutoff, bucket = key
        cases = groups[key]

        if bucket == "500k":
            populations = ("10k", "100k", "500k")
        elif bucket == "1M":
            populations = ("1M",)
        else:
            populations = tuple(SIZES)

        expected = {
            (p, m, e)
            for p in populations
            for m, e in combinations(p)
        }

        require(
            len(cases) == len(expected)
            and {
                (c["testset"], c["mode"], c["eds_setting"])
                for c in cases
            } == expected,
            f"Incorrect array group: {key}"
        )

        included = [
            c for c in cases
            if not excluded(c)
        ]

        limits = [
            case_timeout(plan, c)
            for c in included
        ]

        require(
            all(t > 0 for t in limits)
            and sum(limits) <= 192*3600,
            f"Array time budget exceeded: {key}"
        )

        cases.sort(key=lambda c: (
            list(SIZES).index(c["testset"]),
            combinations(c["testset"]).index(
                (c["mode"], c["eds_setting"])
            )
        ))

        rows.append([c["task"] for c in cases])

    require(
        sorted(t for row in rows for t in row)
        == list(range(1, NCASES + 1)),
        "Duplicate or missing tasks."
    )

    return "".join(
        "\t".join(map(str, row)) + "\n"
        for row in rows
    )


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

    historical = {}

    for variable, populations, count in (
        ("PREVIOUS_RUN", ("10k", "100k"), 420),
        ("LARGE_RUN", ("500k", "1M"), 240),
    ):
        previous = read(
            Path(os.environ[variable]) / "zzz.inputs/experiment.json"
        )

        require(
            previous["system"] == "1O86"
            and previous["ranks"] == 40
            and len(previous["cases"]) == count,
            f"Invalid historical manifest: {variable}"
        )

        for pop in populations:
            historical[pop] = previous

    regression = production(binary_shas)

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

        history = historical[name]
        old_ligand = history["populations"][name]["ligand"]

        require(
            history["assets"][old_ligand]["sha256"]
            == sample["sample_sha256"],
            f"Historical sample changed: {name}"
        )

        count = 60 * len(combinations(name))

        if name in ("500k", "1M"):
            count -= 10

        output_bytes += count * (folder / m["ligand"]).stat().st_size

    print(
        f"Approximate MOL2 output (input-size proxy): "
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

            require(
                historical[name]["assets"][str(base / p)]["sha256"]
                == checksum,
                f"Historical input differs: {base / p}"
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

                    prior = next(
                        c for c in historical[name]["cases"]
                        if c["testset"] == name
                        and c["directory"] == str(dest)
                    )

                    require(
                        prior["input"] == text,
                        f"Historical calculation parameters differ: {dest}"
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

        scheduled = sum(
            not excluded(c)
            for c in cases
            if c["testset"] == name
        )

        print(f"PASS: {name}: {scheduled} scheduled calculations prepared.")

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
        "scope_sha256": digest(ROOT / "zzz.scripts/benchmark_scope.py"),
        "production": regression,
        "assets": assets,
        "populations": populations,
        "paired_testsets": list(PAIRED),
        "cases": cases,
        "case_timeout": {
            "small": {
                p: int(os.environ["CASE_TIMEOUT_" + p.upper()])
                for p in ("10k", "100k")
            },
            **{
                p: {
                    kind: {
                        setting: int(os.environ[
                            f"CASE_TIMEOUT_{p.upper()}_{kind.upper()}_{label}"
                        ])
                        for setting, label in (
                            ("yes", "ON"),
                            ("no", "OFF")
                        )
                    }
                    for kind in ("dedicated", "shared")
                }
                for p in ("500k", "1M")
            }
        },
    })

    print("PASS: All four nested molecular populations verified.")
    print(f"PASS: {NSCHEDULED} scheduled calculations, {NCASES-NSCHEDULED} exclusions, {NGROUPS} groups.")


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
            == Counter({(p, m, e): 60 for p in SIZES for m, e in combinations(p)}),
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
