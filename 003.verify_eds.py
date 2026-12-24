#!/usr/bin/env python3

import json
import hashlib
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(os.environ["SWEEP_ROOT"])
REGRESSION = Path(os.environ["EDS_REGRESSION"])
BUILD = Path(os.environ["BUILD_ROOT"])
DEV = Path(os.environ["EDS_DEV"])

PARAMETER = b"similarity_island_use_early_descriptor_screening"

release_path = ROOT / "zzz.comprehensive_experiment.json"


def digest(path):

    h = hashlib.sha256()

    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)

    return h.hexdigest()


def binary_checksums():

    checksums = {}

    for line in (
        BUILD / "executables/SHA256SUMS"
    ).read_text().splitlines():

        checksum, name = line.split(maxsplit=1)
        name = name.lstrip("*")

        if name in ("dock6.serial", "dock6.mpi"):

            path = BUILD / "executables" / name

            if (
                not os.access(path, os.X_OK)
                or digest(path) != checksum
                or PARAMETER not in path.read_bytes()
            ):
                raise RuntimeError(f"Invalid EDS executable: {path}")

            checksums[name] = checksum

    if set(checksums) != {"dock6.serial", "dock6.mpi"}:
        raise RuntimeError("Missing EDS binary checksums.")

    return checksums


def prepare_release():

    checksums = binary_checksums()

    grid = Path(os.environ["SHARED_ASSETS"]) / "zzz.multigrid"

    result = json.loads(
        (grid / "logs/generation_result.json").read_text()
    )

    if result["status"] != "validated" or result["components"] != 20:
        raise RuntimeError("Invalid MultiGrid generation.")

    assets = json.loads(
        (grid / "asset_manifest.json").read_text()
    )

    for name, expected in assets.items():

        if digest(grid / name) != expected:
            raise RuntimeError(f"Grid checksum mismatch: {name}")

    source = DEV / "dock6_dev"

    commit = subprocess.check_output(
        ["git", "-C", str(source), "rev-parse", "HEAD"],
        text=True
    ).strip()

    diff = subprocess.check_output(
        ["git", "-C", str(source), "diff", "--binary", "HEAD"]
    )

    status = subprocess.check_output(
        ["git", "-C", str(source), "status", "--porcelain"],
        text=True
    )

    sizes = {
        "10k": 10000,
        "50k": 50000,
        "100k": 100000,
        "250k": 250000,
        "500k": 500000,
        "1M": 1000000,
    }

    data = {
        "source_commit": commit,
        "source_status_at_preparation": status,
        "source_diff_sha256_at_preparation":
            hashlib.sha256(diff).hexdigest(),
        "binary": os.environ["DOCK_BIN"],
        "binary_sha256": checksums["dock6.mpi"],
        "binary_checksums": checksums,
        "eds_setting": os.environ["EDS_SETTING"],
        "regression_directory": str(REGRESSION),
        "expected_regression_calculations": 280,
        "testsets": sizes,
        "mpi_ranks": int(os.environ["MPI_RANKS"]),
        "partition": os.environ["PARTITION"],
        "calculations_per_testset": 60,
        "total_calculations": 360,
        "walltime": os.environ["WALLTIME"],
        "release_gate": "All 280 matched validations must pass",
    }

    if release_path.exists():

        if json.loads(release_path.read_text()) != data:
            raise RuntimeError("Existing release provenance differs.")

    else:

        temporary = release_path.with_suffix(".tmp")

        temporary.write_text(
            json.dumps(data, indent=2) + "\n"
        )

        temporary.replace(release_path)

    print("PASS: EDS executable identity verified.")
    print("PASS: Scoring-grid assets verified.")
    print("PASS: Release provenance recorded.")


def gate():

    release = json.loads(release_path.read_text())

    manifest = json.loads(
        Path(os.environ["REFERENCE_MANIFEST"]).read_text()
    )

    cases = manifest["cases"]

    if (
        len(cases) != 140
        or len({c["directory"] for c in cases}) != 140
    ):
        raise RuntimeError("Unexpected reference manifest.")

    passed = 0
    pending = 0

    for case in cases:

        mode = case["mode"]

        binary = {
            "serial": "dock6.serial",
            "mpi_40": "dock6.mpi",
        }[mode]

        records = []

        for folder, setting in (
            ("eds_on", "yes"),
            ("eds_off", "no"),
        ):

            directory = (
                REGRESSION / folder / case["directory"]
            )

            path = directory / "validation.json"

            if not path.is_file():

                if (directory / "failure.json").exists():
                    raise RuntimeError(f"Failed regression: {directory}")

                pending += 1
                continue

            data = json.loads(path.read_text())

            if (
                data["identity"] != "PASS"
                or data["method"] != case["method"]
                or data["mode"] != mode
                or data["configuration"] != case["name"]
                or str(data["eds_setting"]).lower() != setting
                or data["population"] != 5282
                or data["binary_sha256"] !=
                   release["binary_checksums"][binary]
                or data["reference_sha256"] != data["optimized_sha256"]
            ):
                raise RuntimeError(f"Regression verification failed: {path}")

            records.append(data)
            passed += 1

        if (
            len(records) == 2
            and records[0]["optimized_sha256"]
                != records[1]["optimized_sha256"]
        ):
            raise RuntimeError(
                f"EDS ON/OFF scientific mismatch: {case['directory']}"
            )

    print(f"EDS scientific validation: {passed}/280")

    if pending:
        print(f"Pending regression calculations: {pending}")
        sys.exit(3)

    if passed != 280:
        raise RuntimeError("Incomplete comprehensive EDS regression.")

    print("PASS: Comprehensive EDS release gate.")


if __name__ == "__main__":

    if sys.argv[1:] == ["--prepare"]:
        prepare_release()

    elif sys.argv[1:] == ["--gate"]:
        gate()

    else:
        raise SystemExit("Use --prepare or --gate.")
