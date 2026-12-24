#!/usr/bin/env python3

"""Prepare independent molecular-population benchmark workflows."""

from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent

TESTSETS = subprocess.check_output(
    ["bash", "-c",
     'source "$1" && printf "%s" "$TESTSETS"',
     "bash", str(ROOT / "000.configuration.sh")],
    text=True
).split()

SCRIPTS = (
    "000.configuration.sh",
    "001.prepare_benchmark.py",
    "002.run_benchmark.slurm",
    "004.check_results.py",
    "005.analyze_results.py",
)

for script in SCRIPTS:

    if not (ROOT / script).is_file():
        raise RuntimeError(f"Missing workflow script: {script}")

for name in TESTSETS:

    directory = ROOT / "zzz.testset" / name

    for script in SCRIPTS:

        target = directory / script

        if target.exists():

            if target.read_bytes() != (ROOT / script).read_bytes():
                raise RuntimeError(f"Existing workflow differs: {target}")

for name in TESTSETS:

    directory = ROOT / "zzz.testset" / name

    directory.mkdir(parents=True, exist_ok=True)

    for script in SCRIPTS:

        target = directory / script

        if not target.exists():
            shutil.copy2(ROOT / script, target)

        if target.suffix == ".py":
            compile(target.read_text(), str(target), "exec")
        else:
            subprocess.run(
                ["bash", "-n", str(target)],
                check=True
            )

    print(f"PASS: Testset prepared: {name}")

print()
print("PASS: All six independent RN MPI workflows prepared.")

