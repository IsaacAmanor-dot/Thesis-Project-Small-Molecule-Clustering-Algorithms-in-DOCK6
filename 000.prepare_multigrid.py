#!/usr/bin/env python3
"""Generate matched full-receptor and MultiGrid scoring grids."""

from pathlib import Path
from collections import Counter
import array
import csv
import hashlib
import json
import math
import os
import re
import runpy
import shlex
import shutil
import struct
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parent

helpers = runpy.run_path(str(ROOT / "001.prepare_benchmark.py"))
C = helpers["settings"]()
digest = helpers["digest"]

MG = Path(C["MG_ROOT"])
INPUTS = MG / "inputs"
SOFTWARE = MG / "software"
GRIDS = MG / "grids"
FULL = MG / "full"
LOGS = MG / "logs"

MANIFEST = MG / "generation_inputs.json"
ASSETS = Path(C["SOURCE_MANIFEST"])


def write_json(path, data):
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(data, indent=2) + "\n")
    temp.replace(path)


def mol2_atoms(path):
    """Read one MOL2 molecule and retain original residue identifiers."""
    lines = path.read_text().splitlines()

    if lines.count("@<TRIPOS>MOLECULE") != 1:
        raise RuntimeError(f"Expected one molecule: {path}")

    marker = lines.index("@<TRIPOS>MOLECULE")
    expected = int(lines[marker + 2].split()[0])

    atoms = []
    active = False

    for line in lines:
        if line.startswith("@<TRIPOS>"):
            active = line.strip() == "@<TRIPOS>ATOM"
            continue

        if not active or not line.strip():
            continue

        fields = line.split()

        if len(fields) < 9:
            raise RuntimeError(f"Invalid atom record: {path}")

        atom = {
            "id": int(fields[0]),
            "type": fields[5],
            "resid": int(fields[6]),
            "resname": fields[7],
            "xyz": tuple(map(float, fields[2:5])),
        }

        if not all(math.isfinite(v) for v in atom["xyz"]):
            raise RuntimeError(f"Invalid coordinates: {path}")

        atoms.append(atom)

    if len(atoms) != expected:
        raise RuntimeError(f"Incorrect atom count: {path}")

    return atoms


def heavy(atom):
    return atom["type"].split(".")[0].upper() not in {
        "H", "DU", "LP"
    }


def select_residues(receptor, ligand):
    """Rank receptor residues by minimum heavy-atom ligand distance."""
    ligand_xyz = [a["xyz"] for a in ligand if heavy(a)]

    if not ligand_xyz:
        raise RuntimeError("Reference ligand has no heavy atoms.")

    distances = {}
    names = {}
    counts = Counter(a["resid"] for a in receptor)

    if [a["id"] for a in receptor] != list(
        range(1, len(receptor) + 1)
    ):
        raise RuntimeError(
            "Native splitter requires sequential receptor atom IDs."
        )

    for atom in receptor:
        resid = atom["resid"]
        names[resid] = atom["resname"]

        if not heavy(atom):
            continue

        x, y, z = atom["xyz"]

        d2 = min(
            (x-lx)**2 + (y-ly)**2 + (z-lz)**2
            for lx, ly, lz in ligand_xyz
        )

        distances[resid] = min(
            distances.get(resid, math.inf), d2
        )

    n = int(C["MG_NUMBER_OF_GRIDS"]) - 1

    if not 1 <= n < len(counts) or len(distances) < n:
        raise RuntimeError("Invalid number of MultiGrid components.")

    ranked = sorted(distances, key=lambda r: (distances[r], r))

    # The native generator requires increasing residue identifiers.
    selected = sorted(ranked[:n])
    remainder = sorted(set(counts) - set(selected))

    if min(counts) < 1 or not remainder:
        raise RuntimeError("Invalid receptor residue identifiers.")

    return selected, remainder, ranked, distances, names, counts


def grid_input(component):
    """Use the established DOCK energy-grid calculation settings."""
    return f"""allow_non_integral_charges {'yes' if component else 'no'}
compute_grids yes
grid_spacing {C['GRID_SPACING']}
output_molecule {'yes' if component else 'no'}
contact_score no
chemical_score no
energy_score yes
energy_cutoff_distance 9999
atom_model a
attractive_exponent 6
repulsive_exponent 9
distance_dielectric yes
dielectric_factor 4
bump_filter yes
bump_overlap 0.75
receptor_file {'temp.mol2' if component else '../inputs/receptor.mol2'}
box_file ../inputs/box.pdb
vdw_definition_file ../inputs/vdw_AMBER_parm99.defn
chemical_definition_file ../inputs/chem.defn
score_grid_prefix {'temp.rec' if component else 'grid'}
""" + ("receptor_out_file temp.rec.grid.mol2\n" if component else "")


def prepare():
    if MANIFEST.exists() or ASSETS.exists():
        raise RuntimeError(
            "Existing MultiGrid preparation found; refusing to overwrite."
        )

    for directory in (INPUTS, SOFTWARE, GRIDS, FULL, LOGS):
        directory.mkdir(parents=True, exist_ok=True)

    if any(GRIDS.glob("*.nrg")) or any(FULL.glob("*.nrg")):
        raise RuntimeError("Existing scoring grids found.")

    sources = {
        "receptor.mol2": C["SOURCE_RECEPTOR"],
        "reference_ligand.mol2": C["REFERENCE_LIGAND"],
        "box.pdb": C["SOURCE_BOX"],
        "vdw_AMBER_parm99.defn": C["SOURCE_VDW_FILE"],
        "flex.defn": C["SOURCE_FLEX_FILE"],
        "ph4.defn": C["SOURCE_PH4_FILE"],
        "chem.defn": C["SOURCE_CHEM_FILE"],
    }

    for source in sources.values():
        if not Path(source).is_file():
            raise FileNotFoundError(source)

    dock = Path(C["DOCK_ROOT"])
    native = {}

    for name in ("grid", "multigrid_fp_gen.py", "mol2.py"):
        source = dock / "bin" / name

        if not source.is_file() and name.endswith(".py"):
            source = dock / "src/accessories" / name

        if not source.is_file():
            raise FileNotFoundError(source)

        native[name] = source

    if not os.access(native["grid"], os.X_OK):
        raise RuntimeError("GRID is not executable.")

    # Preserve fingerprints of original supplied grids for comparison.
    original = {}

    for ext in (".nrg", ".bmp"):
        path = Path(C["ORIGINAL_GRID_PREFIX"] + ext)
        original[str(path)] = digest(path)

    for name, source in sources.items():
        shutil.copy2(source, INPUTS / name)

    for name, source in native.items():
        shutil.copy2(source, SOFTWARE / name)

    receptor = mol2_atoms(INPUTS / "receptor.mol2")
    ligand = mol2_atoms(INPUTS / "reference_ligand.mol2")

    selected, remainder, ranked, distances, names, counts = (
        select_residues(receptor, ligand)
    )

    prefixes = [f"resid_{r:03d}" for r in selected]
    prefixes.append("resid_remaining")
    groups = [[r] for r in selected] + [remainder]

    write_json(MG / "components.json", {
        "prefixes": prefixes,
        "groups": groups
    })

    # Map original receptor residue IDs to the corresponding grid.
    with (MG / "hbond_map.tsv").open("w") as f:
        f.write("grid_index\tmol2_residue_id\n")

        for index, group in enumerate(groups):
            for resid in group:
                f.write(f"{index}\t{resid}\n")

    with (MG / "residue_selection.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t")

        writer.writerow([
            "residue_id", "residue_name", "distance_angstrom",
            "selected", "atom_count"
        ])

        for resid in ranked:
            writer.writerow([
                resid, names[resid],
                f"{math.sqrt(distances[resid]):.4f}",
                "yes" if resid in selected else "no",
                counts[resid]
            ])

    (GRIDS / "grid.in").write_text(grid_input(True))
    (FULL / "grid.in").write_text(grid_input(False))

    # Reuse the native splitting and generation functions.
    # Make only a local wrapper with checked shell commands.
    wrapper = (SOFTWARE / "multigrid_fp_gen.py").read_text()

    pattern = r"(?m)^([ \t]*)gridpath[ \t]*=.*$"

    if len(re.findall(pattern, wrapper)) != 1:
        raise RuntimeError("Unexpected native gridpath assignment.")

    wrapper = re.sub(
        pattern,
        lambda m: m.group(1) + "gridpath = " +
        repr(shlex.quote(str(SOFTWARE / "grid"))),
        wrapper
    )

    if "os.system(" not in wrapper:
        raise RuntimeError("Unexpected native generator structure.")

    wrapper = wrapper.replace("os.system(", "checked_system(")

    anchor = "from __future__ import print_function"

    if wrapper.count(anchor) != 1:
        raise RuntimeError("Unexpected native generator import.")

    wrapper = wrapper.replace(anchor, anchor + """

import subprocess

def checked_system(command):
    print("Executing:", command, flush=True)
    subprocess.run(command, shell=True, check=True)

""", 1)

    checked = SOFTWARE / "multigrid_fp_gen_checked.py"
    compile(wrapper, str(checked), "exec")
    checked.write_text(wrapper)

    tracked = [
        *INPUTS.iterdir(),
        *SOFTWARE.iterdir(),
        GRIDS / "grid.in",
        FULL / "grid.in",
        MG / "components.json",
        MG / "hbond_map.tsv",
        MG / "residue_selection.tsv"
    ]

    write_json(MANIFEST, {
        "configuration_sha256": digest(ROOT / "000.configuration.sh"),
        "generator_sha256": digest(Path(__file__).resolve()),
        "selected": selected,
        "receptor_atoms": len(receptor),
        "residue_atom_counts": dict(counts),
        "original_grids": original,
        "assets": {
            str(p.relative_to(MG)): digest(p)
            for p in tracked
        }
    })

    print(f"System: {C['SYSTEM']}")
    print(f"Receptor atoms: {len(receptor):,}")
    print(f"Receptor residues: {len(counts)}")
    print(f"Selected residues: {selected}")
    print(f"Remainder residues: {len(remainder)}")
    print(f"Total MultiGrid components: {len(groups)}")
    print("MultiGrid preparation completed.")


def validate_grid(prefix):
    """Validate binary grid dimensions, geometry and finite energies."""
    energy = Path(str(prefix) + ".nrg")
    bump = Path(str(prefix) + ".bmp")

    with energy.open("rb") as f:
        energy_header = f.read(16)

    with bump.open("rb") as f:
        geometry = f.read(32)

    if len(energy_header) != 16 or len(geometry) != 32:
        raise RuntimeError(f"Incomplete grid header: {prefix}")

    size, model, attractive, repulsive = struct.unpack(
        "=4i", energy_header
    )

    bsize, spacing, ox, oy, oz, nx, ny, nz = struct.unpack(
        "=if3f3i", geometry
    )

    if (
        size <= 0
        or size != bsize
        or size != nx * ny * nz
        or min(nx, ny, nz) < 4
        or (attractive, repulsive) != (6, 9)
        or not math.isclose(
            spacing, float(C["GRID_SPACING"]), abs_tol=1e-6
        )
        or not all(math.isfinite(v) for v in (ox, oy, oz))
        or energy.stat().st_size != 16 + 12 * size
        or bump.stat().st_size != 32 + size
    ):
        raise RuntimeError(f"Invalid grid file: {prefix}")

    with energy.open("rb") as f:
        f.seek(16)

        while True:
            chunk = f.read(4 * 262144)

            if not chunk:
                break

            values = array.array("f")
            values.frombytes(chunk)

            if not all(math.isfinite(v) for v in values):
                raise RuntimeError(f"Nonfinite energy: {prefix}")

    return energy_header, geometry


def generate():
    if ASSETS.exists():
        raise RuntimeError("Validated generation already exists.")

    if any(GRIDS.glob("*.nrg")) or any(FULL.glob("*.nrg")):
        raise RuntimeError(
            "Previous grids exist; inspect and archive before retrying."
        )

    prepared = json.loads(MANIFEST.read_text())

    if digest(ROOT / "000.configuration.sh") != (
        prepared["configuration_sha256"]
    ):
        raise RuntimeError("Configuration changed after preparation.")

    if digest(Path(__file__).resolve()) != prepared["generator_sha256"]:
        raise RuntimeError("Generator changed after preparation.")

    for name, expected in prepared["assets"].items():
        if digest(MG / name) != expected:
            raise RuntimeError(f"Generation input changed: {name}")

    for name, expected in prepared["original_grids"].items():
        if digest(name) != expected:
            raise RuntimeError(f"Original grid changed: {name}")

    components = json.loads((MG / "components.json").read_text())

    started = time.perf_counter()
    result = {"status": "running"}

    try:
        # Generate the complete receptor using the same scoring model.
        with (LOGS / "full_grid.log").open("w") as f:
            subprocess.run(
                [str(SOFTWARE / "grid"), "-i", "grid.in",
                 "-o", "grid.out"],
                cwd=FULL, stdout=f,
                stderr=subprocess.STDOUT, check=True
            )

        signature = validate_grid(FULL / "grid")

        original_signature = validate_grid(
            Path(C["ORIGINAL_GRID_PREFIX"])
        )

        if signature != original_signature:
            raise RuntimeError(
                "Generated full grid differs from original grid geometry "
                "or energy model. Inspect before continuing."
            )

        # Generate the 19 individual residues and remainder.
        command = [
            sys.executable, "-u",
            str(SOFTWARE / "multigrid_fp_gen_checked.py"),
            str(INPUTS / "receptor.mol2"),
            "resid", "grid.in",
            *map(str, prepared["selected"])
        ]

        with (LOGS / "multigrid_generation.log").open("w") as f:
            subprocess.run(
                command, cwd=GRIDS,
                stdout=f, stderr=subprocess.STDOUT,
                check=True
            )

        counts = prepared["residue_atom_counts"]

        for prefix, group in zip(
            components["prefixes"], components["groups"]
        ):
            expected = sum(counts[str(r)] for r in group)

            actual = len(mol2_atoms(GRIDS / f"{prefix}.mol2"))

            if actual != expected:
                raise RuntimeError(
                    f"Incorrect component atom count: {prefix}"
                )

            if validate_grid(GRIDS / prefix) != signature:
                raise RuntimeError(f"Inconsistent geometry: {prefix}")

            print(f"PASS: {prefix} ({actual:,} atoms)", flush=True)

        assets = [
            Path(C[key]) for key in (
                "RECEPTOR_FILE", "BOX_FILE", "GRID_INPUT",
                "VDW_FILE", "FLEX_FILE", "PH4_FILE",
                "MG_COMPONENTS", "MG_HBMAP"
            )
        ]

        for ext in (".nrg", ".bmp"):
            assets.append(FULL / ("grid" + ext))

            for prefix in components["prefixes"]:
                assets.append(GRIDS / (prefix + ext))

        write_json(ASSETS, {
            str(p.relative_to(MG)): digest(p)
            for p in assets
        })

        result["status"] = "validated"
        result["components"] = len(components["prefixes"])

        # Record whether the newly generated full grid is bitwise identical.
        result["original_grid_identity"] = {
            ext: digest(FULL / ("grid" + ext)) ==
            prepared["original_grids"][
                C["ORIGINAL_GRID_PREFIX"] + ext
            ]
            for ext in (".nrg", ".bmp")
        }

        print("Original grid identity:", result["original_grid_identity"])
        print("Full grid and all MultiGrid components validated.")

    except Exception as error:
        result["status"] = "failed"
        result["error"] = str(error)
        raise

    finally:
        result["elapsed_seconds"] = time.perf_counter() - started
        write_json(LOGS / "generation_result.json", result)


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"]:
        prepare()
    elif sys.argv[1:] == ["generate"]:
        generate()
    else:
        raise SystemExit(
            "Usage: python3 000.prepare_multigrid.py prepare|generate"
        )
