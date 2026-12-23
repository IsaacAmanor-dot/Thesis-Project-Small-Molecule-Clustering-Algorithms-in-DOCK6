#!/usr/bin/env python3

"""Generate reproducible nested molecular testsets."""

from contextlib import ExitStack
from pathlib import Path
import hashlib
import json
import mmap
import os
import random
import tempfile

ROOT = Path(__file__).resolve().parent

DATASET = Path(
    "/gpfs/projects/rizzo/iamanor/Systems_and_Library_Files/"
    "005_Clustering_Dataset"
)

OUTPUT = ROOT / "zzz.datasets"

SOURCE = DATASET / "All_DN_Generated.mol2"

POPULATION = 2447319

EXPECTED_SOURCE_SHA = (
    "80d5dd4916ee047bc33eb60b9d59c097f"
    "45b60595bcd5c3e2cb3db90c3a8a38e"
)

MARKER = b"@<TRIPOS>MOLECULE"
BLOCK = 64 * 1024 * 1024

SIZES = {
    "10k": 10000,
    "50k": 50000,
    "100k": 100000,
    "250k": 250000,
    "500k": 500000,
    "1M": 1000000,
}

SEEDS = {
    "10k": 20261225,
    "50k": 20261224,
    "250k": 20261226,
    "1M": 20261227,
}

EXISTING = {
    "100k": DATASET / "All_DN_Generated_random_100000.mol2",
    "500k": DATASET / "All_DN_Generated_random_500k.mol2",
}

EXPECTED_PARENT_SHA = {
    "100k": (
        "c33c82826e56f2c267e047de57e8ee0afe"
        "9c8815f54975a046942f8c47d43e76"
    ),
    "500k": (
        "97d841f59936295df01df63f771168ae2"
        "87b1734c9cd351b7f81ead7bd86fdea"
    ),
}


def digest(path):

    h = hashlib.sha256()

    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(BLOCK), b""):
            h.update(block)

    return h.hexdigest()


def signature(path):

    stat = path.stat()

    return (
        stat.st_dev,
        stat.st_ino,
        stat.st_size,
        stat.st_mtime_ns,
        stat.st_ctime_ns,
    )


def header_start(mm, position):

    # Preserve preceding DOCK annotations and blank lines.
    start = position

    while start > 0:

        end = start - 1
        previous = mm.rfind(b"\n", 0, end) + 1

        line = mm[previous:end].strip()

        if line and not line.startswith(b"#"):
            break

        start = previous

    return start


def metadata_path(path):
    return path.with_suffix(".sampling.json")


def sample_path(name):
    return OUTPUT / f"All_DN_Generated_random_{name}.mol2"


def verify_parent(name):

    path = EXISTING[name]
    data = json.loads(metadata_path(path).read_text())

    indices = data["selected_record_indices_1_based"]

    if (
        data["source_population"] != POPULATION
        or data["source_sha256"] != EXPECTED_SOURCE_SHA
        or data["sample_population"] != SIZES[name]
        or data["sample_sha256"] != EXPECTED_PARENT_SHA[name]
        or len(indices) != SIZES[name]
        or len(set(indices)) != SIZES[name]
        or indices != sorted(indices)
        or not data["original_relative_order_preserved"]
        or not all(1 <= i <= POPULATION for i in indices)
    ):
        raise RuntimeError(f"Invalid existing sample: {name}")

    if digest(path) != EXPECTED_PARENT_SHA[name]:
        raise RuntimeError(f"Existing sample changed: {name}")

    print(f"PASS: Existing {name} molecular library verified.")

    return data, set(indices)


def select(population, n, seed):

    return set(
        random.Random(seed).sample(sorted(population), n)
    )


def main():

    OUTPUT.mkdir(parents=True, exist_ok=True)

    if not SOURCE.is_file():
        raise RuntimeError(f"Missing original library: {SOURCE}")

    new_names = tuple(SEEDS)

    for name in new_names:

        path = sample_path(name)

        if path.exists() or metadata_path(path).exists():
            raise RuntimeError(f"Output already exists: {path}")

    before = signature(SOURCE)

    parent100, sample100 = verify_parent("100k")
    parent500, sample500 = verify_parent("500k")

    if not sample100 <= sample500:
        raise RuntimeError("Existing datasets are not nested.")

    samples = {
        "100k": sample100,
        "500k": sample500,
    }

    samples["50k"] = select(
        sample100,
        SIZES["50k"],
        SEEDS["50k"]
    )

    samples["10k"] = select(
        samples["50k"],
        SIZES["10k"],
        SEEDS["10k"]
    )

    samples["250k"] = sample100 | select(
        sample500 - sample100,
        150000,
        SEEDS["250k"]
    )

    remaining = [
        i for i in range(1, POPULATION + 1)
        if i not in sample500
    ]

    samples["1M"] = sample500 | set(
        random.Random(SEEDS["1M"]).sample(
            remaining,
            500000
        )
    )

    del remaining

    order = list(SIZES)

    for name in order:

        if len(samples[name]) != SIZES[name]:
            raise RuntimeError(f"Incorrect sample size: {name}")

    for small, large in zip(order, order[1:]):

        if not samples[small] <= samples[large]:
            raise RuntimeError(
                f"Nested sampling violation: {small}, {large}"
            )

    print("PASS: All six nested molecular selections verified.")

    source_hash = hashlib.sha256()

    hashes = {
        name: hashlib.sha256()
        for name in order
    }

    counts = {
        name: 0
        for name in order
    }

    temporary = {}
    publications = []

    count = 0

    try:

        with ExitStack() as stack:

            streams = {}

            for name in new_names:

                stream = stack.enter_context(
                    tempfile.NamedTemporaryFile(
                        mode="wb",
                        dir=OUTPUT,
                        prefix=f".{name}_",
                        suffix=".tmp",
                        delete=False
                    )
                )

                temporary[name] = Path(stream.name)
                streams[name] = stream

            source = stack.enter_context(
                SOURCE.open("rb")
            )

            mm = stack.enter_context(
                mmap.mmap(
                    source.fileno(),
                    0,
                    access=mmap.ACCESS_READ
                )
            )

            view = stack.enter_context(memoryview(mm))

            def emit(start, end, selected):

                record = view[start:end]

                try:

                    for name in selected:

                        hashes[name].update(record)

                        if name in streams:
                            streams[name].write(record)

                        counts[name] += 1

                finally:
                    record.release()

            position = 0
            hashed = 0
            previous_start = None
            previous_selected = ()

            print()
            print("Scanning original molecular library...")

            while True:

                p = mm.find(MARKER, position)

                if p == -1:
                    break

                position = p + len(MARKER)

                if p and mm[p - 1] != 10:
                    continue

                if mm[position:position + 1] not in (
                    b"\n", b"\r", b""
                ):
                    continue

                count += 1

                selected = tuple(
                    name for name in order
                    if count in samples[name]
                )

                if selected or previous_selected:

                    boundary = header_start(mm, p)

                    if previous_selected:
                        emit(
                            previous_start,
                            boundary,
                            previous_selected
                        )

                    previous_start = boundary if selected else None

                previous_selected = selected

                if p - hashed >= BLOCK:

                    source_hash.update(view[hashed:p])

                    hashed = p

                if count % 250000 == 0:

                    print(
                        f"Scanned: {count:>10,} | "
                        f"1M sampled: {counts['1M']:>10,}",
                        flush=True
                    )

            if previous_selected:

                emit(
                    previous_start,
                    len(mm),
                    previous_selected
                )

            source_hash.update(view[hashed:])

            for stream in streams.values():

                stream.flush()
                os.fsync(stream.fileno())

        if signature(SOURCE) != before:
            raise RuntimeError("Source library changed during scan.")

        if count != POPULATION:
            raise RuntimeError(
                f"Expected {POPULATION:,} molecules; found {count:,}."
            )

        if source_hash.hexdigest() != EXPECTED_SOURCE_SHA:
            raise RuntimeError("Original library checksum mismatch.")

        for name in order:

            if counts[name] != SIZES[name]:
                raise RuntimeError(
                    f"Incorrect molecular count: {name}"
                )

        for name in EXISTING:

            if hashes[name].hexdigest() != EXPECTED_PARENT_SHA[name]:
                raise RuntimeError(
                    f"Failed to reconstruct existing sample: {name}"
                )

        print()
        print("PASS: Original source checksum verified.")
        print("PASS: Existing 100k sample reconstructed exactly.")
        print("PASS: Existing 500k sample reconstructed exactly.")

        parent_details = {
            "10k": {
                "parent_population": 50000,
                "selection": "uniform_subset_of_50k",
            },
            "50k": {
                "parent_population": 100000,
                "selection": "uniform_subset_of_100k",
            },
            "250k": {
                "parent_population": 100000,
                "additional_population": 150000,
                "selection": "100k_plus_uniform_subset_of_500k_excluding_100k",
            },
            "1M": {
                "parent_population": 500000,
                "additional_population": 500000,
                "selection": "500k_plus_uniform_subset_of_source_complement",
            },
        }

        for name in new_names:

            path = sample_path(name)

            if digest(temporary[name]) != hashes[name].hexdigest():
                raise RuntimeError(
                    f"Written sample checksum mismatch: {name}"
                )

            metadata = {
                "source": str(SOURCE),
                "source_population": POPULATION,
                "source_sha256": source_hash.hexdigest(),
                "sample": str(path),
                "sample_population": counts[name],
                "sample_sha256": hashes[name].hexdigest(),
                "random_seed": SEEDS[name],
                "selection_method": "nested_random_without_replacement",
                "original_relative_order_preserved": True,
                "selected_record_indices_1_based":
                    sorted(samples[name]),
                **parent_details[name],
            }

            with tempfile.NamedTemporaryFile(
                mode="w",
                dir=OUTPUT,
                prefix=f".{name}_metadata_",
                suffix=".tmp",
                delete=False
            ) as stream:

                key = f"{name}_metadata"

                temporary[key] = Path(stream.name)

                json.dump(metadata, stream, indent=2)

                stream.write("\n")
                stream.flush()

                os.fsync(stream.fileno())

        # Publish only verified datasets without overwriting files.
        for path in temporary.values():
            path.chmod(0o644)

        for name in new_names:

            for source, target in (
                (temporary[name], sample_path(name)),
                (
                    temporary[f"{name}_metadata"],
                    metadata_path(sample_path(name))
                ),
            ):

                os.link(source, target)

                publications.append(target)

    except Exception:

        for path in reversed(publications):
            path.unlink(missing_ok=True)

        raise

    finally:

        for path in temporary.values():
            path.unlink(missing_ok=True)

    print()
    print("COMPREHENSIVE MOLECULAR DATASETS")
    print()

    print(
        f"{'Testset':<12}"
        f"{'Population':>14}"
        f"{'Size (MiB)':>15}"
        f"{'Status':>12}"
    )

    print("-" * 53)

    for name in order:

        path = (
            EXISTING[name]
            if name in EXISTING
            else sample_path(name)
        )

        print(
            f"{name:<12}"
            f"{counts[name]:>14,}"
            f"{path.stat().st_size / 1024**2:>15.2f}"
            f"{'PASS':>12}"
        )

    print()
    print("PASS: All six molecular populations verified.")
    print("PASS: Complete nested sampling verified.")
    print("PASS: No duplicate source indices.")
    print("PASS: Original molecular ordering preserved.")
    print("PASS: Existing molecular samples unchanged.")
    print("PASS: Four additional molecular libraries published.")


if __name__ == "__main__":
    main()

