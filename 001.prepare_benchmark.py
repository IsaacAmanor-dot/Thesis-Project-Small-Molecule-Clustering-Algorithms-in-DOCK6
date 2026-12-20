#!/usr/bin/env python3
"""Freeze inputs for MPI performance and memory benchmarking."""

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from decimal import Decimal

ROOT = Path(__file__).resolve().parent
CONFIG = ROOT / "000.configuration.sh"
MANIFEST = ROOT / "zzz.inputs/experiment.json"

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


def settings():
    raw = subprocess.check_output(
        ["bash", "-c", 'source "$1" && env -0', "bash", str(CONFIG)]
    )
    return dict(item.split("=", 1) for item in
                raw.decode().split("\0") if "=" in item)


def parameters(text):
    return dict(line.split(None, 1) for line in text.splitlines()
                if line.strip() and not line.lstrip().startswith("#"))


def label(value):
    return value.replace("-", "minus_").replace(".", "p")


def verify_assets(manifest):
    for name, expected in manifest["assets"].items():
        if digest(ROOT / name) != expected:
            raise RuntimeError(f"Snapshot checksum mismatch: {name}")


def verify():
    manifest = json.loads(MANIFEST.read_text())
    if digest(CONFIG) != manifest["configuration_sha256"]:
        raise RuntimeError("Configuration changed after preparation.")
    verify_assets(manifest)
    for case in manifest["cases"]:
        folder = ROOT / case["directory"]
        # DOCK may rewrite its working input after a calculation starts.
        if not (folder / "statistics.json").exists():
            if (folder / "islands.in").read_text() != case["input"]:
                raise RuntimeError(f"Prepared input changed: {folder}")
    print("Frozen benchmark inputs and pending calculations verified.")
    return manifest


def prepare():
    c = settings()
    if MANIFEST.exists():
        verify()
        return

    ranks, cores, nodes = map(int, (c["MPI_RANKS"],
                                   c["CORES_PER_NODE"], c["MAX_NODES"]))
    if not (1 <= ranks <= cores and 1 <= nodes <= 7 and int(c["CASE_TIMEOUT"]) > 0):
        raise RuntimeError("Invalid MPI or node allocation.")

    for key in ("INPUT_ROOT", "EXEC_ROOT", "LOG_ROOT",
                "RESULT_ROOT", "ANALYSIS_ROOT"):
        Path(c[key]).mkdir(parents=True, exist_ok=True)

    # Require a validated system-specific grid generation.
    if not Path(c["SOURCE_MANIFEST"]).is_file():
        raise RuntimeError(
            "MultiGrid preparation incomplete. "
            "Run the grid generation workflow first."
        )

    # Validate that this is the full ordered molecular population.
    with Path(c["LIGAND_FILE"]).open("rb") as f:
        population = sum(line.strip() == b"@<TRIPOS>MOLECULE" for line in f)
    if population != int(c["POPULATION"]):
        raise RuntimeError(f"Expected {c['POPULATION']} molecules, found {population}")

    assets = {}
    source_manifest = Path(c["SOURCE_MANIFEST"]) if c["SOURCE_MANIFEST"] else None
    expected = json.loads(source_manifest.read_text()) if source_manifest else {}
    reference_root = Path(c["REFERENCE_INPUTS"]).parent

    def snapshot(source, destination, reference=False):
        source, target = Path(source), ROOT / destination
        checksum = digest(source)
        if reference and source_manifest:
            key = os.path.relpath(source, reference_root)
            if expected.get(key) != checksum:
                raise RuntimeError(f"Reference asset checksum mismatch: {source}")
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.is_symlink():
            raise RuntimeError(f"Snapshot target must be a real file: {target}")
        if target.exists():
            if digest(target) != checksum:
                raise RuntimeError(f"Existing snapshot differs: {target}")
        else:
            shutil.copy2(source, target)
        if digest(target) != checksum:
            raise RuntimeError(f"Snapshot copy failed: {target}")
        assets[destination] = checksum

    ligand = f"zzz.inputs/ligands_{population}.mol2"
    snapshot(c["LIGAND_FILE"], ligand)
    snapshot(c["DOCK_BIN"], "zzz.executables/dock6.mpi")
    if c["BASELINE"]:
        snapshot(c["BASELINE"], "zzz.executables/dock6.baseline")

    for key, name in [
        ("RECEPTOR_FILE", "receptor.mol2"), ("BOX_FILE", "box.pdb"),
        ("GRID_INPUT", "grid.in"), ("VDW_FILE", "parameters/vdw_AMBER_parm99.defn"),
        ("FLEX_FILE", "parameters/flex.defn"), ("PH4_FILE", "parameters/ph4.defn"),
        ("MG_COMPONENTS", "multigrid_20/components.json"),
        ("MG_HBMAP", "multigrid_20/hbond_map.tsv"),
    ]:
        snapshot(c[key], "zzz.inputs/" + name, reference=True)

    for suffix in (".bmp", ".nrg"):
        snapshot(c["GRID_PREFIX"] + suffix, "zzz.inputs/grid" + suffix, True)
    prefixes = json.loads(Path(c["MG_COMPONENTS"]).read_text())["prefixes"]
    if not prefixes or len(set(prefixes)) != len(prefixes):
        raise RuntimeError("Invalid MultiGrid prefix list.")
    for prefix in prefixes:
        if Path(prefix).name != prefix:
            raise RuntimeError(f"Invalid grid prefix: {prefix}")
        for suffix in (".bmp", ".nrg"):
            name = prefix + suffix
            snapshot(Path(c["MG_GRID_DIR"]) / name,
                     "zzz.inputs/multigrid_20/grids/" + name, True)

    if not os.access(ROOT / "zzz.executables/dock6.mpi", os.X_OK):
        raise RuntimeError("MPI binary is not executable.")

    cutoffs = [c[key].split() for _, _, key, _ in METHODS]
    for values in cutoffs:
        numbers = [Decimal(v) for v in values]
        if len(numbers) != 10 or len(set(numbers)) != 10 or not all(
                n.is_finite() for n in numbers):
            raise RuntimeError("Each method requires ten distinct finite cutoffs.")

    for i in (1, 2):
        if not all(Decimal(0) <= Decimal(v) <= Decimal(1) for v in cutoffs[i]):
            raise RuntimeError("Tanimoto and Volume Overlap cutoffs must be in [0,1].")

    common = parameters(c["DOCK_COMMON_PARAMETERS"])
    if any(common.get(k) != v for k, v in {
        "conformer_search_type": "analysis", "cluster_by_similarity_island": "yes",
        "similarity_island_retention_mode": "all", "score_molecules": "yes"
    }.items()):
        raise RuntimeError("The benchmark requires Analysis, clustering, scoring, and full retention.")
    rank_counts = [
        int(value)
        for value in c["PERFORMANCE_RANKS"].split()
    ]

    if (
        not rank_counts
        or rank_counts[0] != 1
        or rank_counts != sorted(set(rank_counts))
        or max(rank_counts) > cores
    ):
        raise RuntimeError("Invalid performance MPI rank sequence.")

    selected = {}

    for value in c["PERFORMANCE_CASES"].split():
        task_id, index = map(int, value.split(":"))

        if not 1 <= task_id <= 7 or not 1 <= index <= 10:
            raise RuntimeError(f"Invalid performance case: {value}")

        indexes = selected.setdefault(task_id, [])

        if index - 1 in indexes:
            raise RuntimeError(f"Duplicate performance case: {value}")

        indexes.append(index - 1)

    cases = []
    for task in range(1, 8):
        multi = task == 7
        if multi:
            method, metric, metrics = "Multi_Descriptor_Islands", None, [
                "HMS", "Tanimoto", "Volume_Overlap", "FMS", "FPS"]
        else:
            method, metric, _, metrics = METHODS[task - 1]
        for index, rank_count in (
            (index, rank_count)
            for index in selected.get(task, [])
            for rank_count in rank_counts
        ):
            value = cutoffs[task - 1][index] if not multi else None
            cutoff = ({key: cutoffs[i][index] for i, key in enumerate(
                ("hms", "tanimoto", "volume_overlap", "fms", "fps"))}
                if multi else value)
            name = f"configuration_{index+1:02d}" if multi else "cutoff_" + label(value)
            directory = f"zzz.results/{method}/{name}/mpi_{rank_count}"
            folder = ROOT / directory
            folder.mkdir(parents=True, exist_ok=True)
            if any((folder / f).exists() for f in
                   ("statistics.json", "islands.out", "execution.log", "islands_clustered.mol2")):
                raise RuntimeError(f"Existing calculation results: {folder}")

            def rel(path):
                return os.path.relpath(ROOT / path, folder)

            p = dict(common)
            p.update({
                "ligand_atom_file": rel(ligand),
                "descriptor_grid_score_grid_prefix": rel("zzz.inputs/grid"),
                "vdw_defn_file": rel("zzz.inputs/parameters/vdw_AMBER_parm99.defn"),
                "flex_defn_file": rel("zzz.inputs/parameters/flex.defn"),
                "ligand_outfile_prefix": "islands",
                "similarity_island_clustering_type": "multi_descriptor" if multi else "single_score",
            })
            if multi:
                for descriptor in ("hms", "tanimoto", "volume", "fms", "fps"):
                    p[f"similarity_island_descriptor_use_{descriptor}"] = "yes"
                for key, threshold in cutoff.items():
                    p[f"similarity_island_{key}_cutoff"] = threshold
            else:
                p["similarity_island_scoring_type"] = metric
                p[f"similarity_island_{metric}_cutoff"] = value
            if "FMS" in metrics:
                p["pharmacophore_defn_file"] = rel("zzz.inputs/parameters/ph4.defn")
            if "FPS" in metrics:
                p.update(parameters(c["DOCK_FPS_PARAMETERS"]))
                p["similarity_island_fps_receptor_filename"] = rel("zzz.inputs/receptor.mol2")
                if task == 6:
                    p["similarity_island_fps_type"] = "multigrid"
                    p["similarity_island_fps_number_of_grids"] = len(prefixes)
                    p["similarity_island_fps_hbond_grid_map"] = rel("zzz.inputs/multigrid_20/hbond_map.tsv")
                    for j, prefix in enumerate(prefixes):
                        p[f"similarity_island_fps_grid_prefix{j}"] = rel(
                            "zzz.inputs/multigrid_20/grids/" + prefix)
                else:
                    p["similarity_island_fps_type"] = "cartesian"
                    p.update(parameters(c["DOCK_CARTESIAN_PARAMETERS"]))
                    p["similarity_island_fps_grid_prefix"] = rel("zzz.inputs/grid")
            text = "".join(f"{key:<65} {val}\n" for key, val in p.items())
            (folder / "islands.in").write_text(text)
            cases.append({"task": task, "index": index + 1, "method": method,
                          "cutoff": cutoff, "name": name, "directory": directory,
                          "metrics": metrics, "input": text, "ranks": rank_count})

    source_repo = Path(c["DOCK_BIN"]).parent.parent
    commit = subprocess.run(["git", "-C", str(source_repo), "rev-parse", "HEAD"],
                            capture_output=True, text=True)
    manifest = {
        "source_commit_at_preparation": commit.stdout.strip() if commit.returncode == 0 else None,
        "system": c["SYSTEM"], "population": population,
        "rank_counts": rank_counts,
        "memory_sample_seconds": float(c["MEMORY_SAMPLE_SECONDS"]),
        "memory_guard_fraction": float(c["MEMORY_GUARD_FRACTION"]),
        "case_timeout": int(c["CASE_TIMEOUT"]), "ligand": ligand,
        "binary": "zzz.executables/dock6.mpi",
        "configuration_sha256": digest(CONFIG),
        "configuration": CONFIG.read_text(), "assets": assets, "cases": cases
    }
    tmp = MANIFEST.with_suffix(".tmp")
    tmp.write_text(json.dumps(manifest, indent=2) + "\n")
    tmp.replace(MANIFEST)
    print(f"Prepared {len(cases)} calculations for {population} molecules.")

if __name__ == "__main__":
    verify() if sys.argv[1:] == ["--verify"] else prepare()
