#!/usr/bin/env python3

"""Extract a reproducible molecular population for MPI benchmarking."""

from pathlib import Path
import hashlib
import json
import os
import runpy
import tempfile

prep = runpy.run_path("001.prepare_benchmark.py")
config = prep["settings"]()

source = Path(config["SOURCE_LIGAND_FILE"])
destination = Path(config["LIGAND_FILE"])
population = int(config["POPULATION"])

destination.parent.mkdir(parents=True, exist_ok=True)

metadata = destination.parent / "population_manifest.json"


def digest(path):
    h = hashlib.sha256()

    with path.open("rb") as handle:
        for block in iter(
            lambda: handle.read(1024 * 1024), b""
        ):
            h.update(block)

    return h.hexdigest()


if destination.exists():
    if not metadata.is_file():
        raise RuntimeError("Existing population has no manifest.")

    existing = json.loads(metadata.read_text())

    if (
        existing["population"] == population
        and existing["source"] == str(source)
        and existing["sha256"] == digest(destination)
    ):
        print("Existing molecular population verified.")
        raise SystemExit(0)

    raise RuntimeError("Existing population does not match.")

original = json.loads(
    Path(config["SOURCE_EXPERIMENT_MANIFEST"]).read_text()
)

if original["population"] <= population:
    raise RuntimeError("Source population is too small.")

print(f"Source: {source}", flush=True)
print(f"Extracting: {population:,} molecular records", flush=True)

count = 0
next_record_found = False
marker = b"@<TRIPOS>MOLECULE"

with tempfile.NamedTemporaryFile(
    mode="wb",
    dir=destination.parent,
    prefix=".population_",
    delete=False
) as output:

    temporary = Path(output.name)

    try:
        with source.open("rb") as handle:

            pending = []

            for line in handle:

                if line.strip() == marker:

                    if count == population:
                        next_record_found = True
                        break

                    count += 1

                    if count % 10000 == 0:
                        print(
                            f"Extracted {count:,} records",
                            flush=True
                        )

                # Avoid retaining the next molecule's annotations.
                if count == population and (
                    not line.strip()
                    or line.lstrip().startswith(b"#")
                ):
                    pending.append(line)
                    continue

                if pending:
                    output.writelines(pending)
                    pending.clear()

                output.write(line)

        if count != population or not next_record_found:
            raise RuntimeError(
                f"Population extraction incomplete: {count}"
            )

        output.flush()

    except BaseException:
        temporary.unlink(missing_ok=True)
        raise

checksum = digest(temporary)

os.replace(temporary, destination)

metadata.write_text(
    json.dumps({
        "source": str(source),
        "source_population": original["population"],
        "selection": "first_n_mol2_records",
        "population": count,
        "file": str(destination),
        "sha256": checksum,
    }, indent=2) + "\n"
)

print(f"Population: {count:,}")
print(f"SHA256: {checksum}")
print(f"Output: {destination}")
print("Population preparation: PASS")
