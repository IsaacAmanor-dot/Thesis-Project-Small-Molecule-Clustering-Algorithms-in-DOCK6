#!/usr/bin/env python3

import argparse
import importlib.util
import os

from pathlib import Path

import sweep
import analysis


OLD_ROOT = Path(os.environ["PREVIOUS_RUN"]).resolve()


def load_previous():

    spec = importlib.util.spec_from_file_location(
        "previous_sweep",
        OLD_ROOT / "zzz.scripts/sweep.py"
    )

    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    return module


previous = load_previous()


def combined_verify(full=True):

    small = previous.verify(full=full)
    large = sweep.verify(full=full)

    sweep.require(
        small["system"] == large["system"] == "1O86"
        and small["ranks"] == large["ranks"] == 40,
        "Incompatible experimental systems."
    )

    for mode in ("serial", "mpi_40"):

        sweep.require(
            small["binaries"][mode]["sha256"]
                == large["binaries"][mode]["sha256"],
            f"Executable mismatch: {mode}"
        )

    # Verify that all four populations belong to one nested sample.

    parent = set()
    source_sha = None

    for population, directory, plan, size in (
        ("10k", OLD_ROOT, small, 10000),
        ("100k", OLD_ROOT, small, 100000),
        ("500k", sweep.ROOT, large, 500000),
        ("1M", sweep.ROOT, large, 1000000),
    ):

        metadata = sweep.read(
            directory / "zzz.testset"
            / population / "zzz.inputs/sampling.json"
        )

        indices = metadata["selected_record_indices_1_based"]

        current = set(indices)

        if source_sha is None:
            source_sha = metadata["source_sha256"]

        ligand = plan["populations"][population]["ligand"]

        sweep.require(
            metadata["source_sha256"] == source_sha
            and metadata["sample_sha256"]
                == plan["assets"][ligand]["sha256"]
            and len(current) == len(indices) == size
            and indices == sorted(indices)
            and parent <= current,
            f"Invalid nested sample: {population}"
        )

        parent = current

        print(f"PASS: {population} molecular sample verified.")

    cases = []

    # Preserve original task identifiers and source directories.

    for directory, plan in (
        (OLD_ROOT, small),
        (sweep.ROOT, large)
    ):

        for original in plan["cases"]:

            case = dict(original)

            case["directory"] = str(
                directory / original["directory"]
            )

            if directory == OLD_ROOT:

                case["analysis_timeout_seconds"] = (
                    plan["case_timeout"][case["testset"]]
                )

            else:

                case["analysis_timeout_seconds"] = (
                    sweep.case_timeout(plan, original)
                )

            cases.append(case)

    sweep.require(
        len(cases) == 660
        and len({c["directory"] for c in cases}) == 660,
        "Incorrect combined experiment size."
    )

    print("PASS: Identical executable provenance.")
    print("PASS: Four nested molecular populations.")
    print("PASS: 660 original manifest entries; 640 scheduled calculations.")

    return {
        **large,
        "cases": cases
    }


def combinations(population):

    if population in previous.SIZES:
        return previous.combinations(population)

    return sweep.combinations(population)


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--preliminary",
        action="store_true"
    )

    args = parser.parse_args()

    # Reuse existing scientific validation and plotting routines.

    analysis.verify = combined_verify

    analysis.case_timeout = (
        lambda plan, case:
        case["analysis_timeout_seconds"]
    )

    analysis.SIZES = {
        **previous.SIZES,
        **sweep.SIZES
    }

    analysis.MODES = previous.MODES
    analysis.NCASES = 660
    analysis.NGROUPS = 240
    analysis.combinations = combinations

    analysis.OUT = (
        sweep.ROOT / "zzz.analysis/combined"
    )

    analysis.main(
        preliminary=args.preliminary
    )


if __name__ == "__main__":
    main()
