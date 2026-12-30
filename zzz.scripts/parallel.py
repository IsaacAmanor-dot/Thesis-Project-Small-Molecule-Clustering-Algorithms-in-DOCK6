#!/usr/bin/env python3

import os
import subprocess
import sys

from pathlib import Path

import recovery
import sweep

from benchmark_scope import excluded


def main():

    pilot_job = sys.argv[1]

    plan = sweep.verify()

    pilot = recovery.pilot_groups(plan)
    groups = recovery.groups(plan)

    queue = subprocess.check_output(
        ["squeue", "-h", "-r", "-u", os.environ["USER"],
         "-o", "%i|%T"],
        text=True
    )

    active = dict(
        line.split("|", 1)
        for line in queue.splitlines()
        if line.startswith(pilot_job + "_")
    )

    deferred = 0

    for group, cases in pilot.items():

        records = []

        for case in cases:

            record = recovery.completed(case, plan)

            if record is None:

                sweep.require(
                    case["testset"] == "10k"
                    and case["method"] == "HMS_Islands"
                    and float(case["cutoff"]) == -4
                    and case["execution_mode"] == "serial_eds_off"
                    and active.get(f"{pilot_job}_{group}") == "RUNNING",
                    f"Unexpected incomplete pilot case: {case['directory']}"
                )

                deferred += 1
                continue

            output = (
                sweep.ROOT / case["directory"] /
                "islands_clustered.mol2"
            )

            sweep.require(
                sweep.digest(output) == record["mol2_sha256"],
                f"Invalid output checksum: {output}"
            )

            records.append(record)

        for key in (
            "mol2_sha256",
            "membership_sha256",
            "total_islands"
        ):

            sweep.require(
                len({r[key] for r in records}) == 1,
                f"Scientific mismatch in pilot group {group}: {key}"
            )

        sweep.require(
            len({(r["node"], r["cpu_model"]) for r in records}) == 1,
            f"Different execution hosts in pilot group {group}"
        )

        print(
            f"PASS: Pilot group {group}: "
            f"{len(records)}/{len(cases)} identical outputs.",
            file=sys.stderr
        )

    sweep.require(deferred <= 1, "Unexpected deferred pilot scope.")

    remaining = {
        group: cases
        for group, cases in groups.items()
        if group not in pilot
    }

    count = 0

    for cases in remaining.values():

        for case in cases:

            if excluded(case):
                continue

            folder = sweep.ROOT / case["directory"]

            sweep.require(
                not any(
                    (folder / name).exists()
                    for name in (
                        "statistics.json",
                        "islands_clustered.mol2",
                        "islands.out",
                        "execution.log"
                    )
                ),
                f"Non-pilot calculation already started: {folder}"
            )

            count += 1

    sweep.require(
        len(remaining) == 233 and count == 613,
        "Incorrect remaining experimental scope."
    )

    print(
        "PASS: 233 untouched groups, 613 calculations.",
        file=sys.stderr
    )

    print(
        f"Deferred pilot calculations: {deferred}",
        file=sys.stderr
    )

    print(",".join(map(str, sorted(remaining))))


if __name__ == "__main__":
    main()
