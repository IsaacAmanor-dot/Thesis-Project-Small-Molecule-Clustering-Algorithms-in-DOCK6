#!/bin/bash

set -eo pipefail

cd "$(dirname "$(realpath "$0")")"
source 000.configuration.sh

case "${1:-submit}" in

    validate)
        "$PYTHON" -m py_compile zzz.scripts/*.py

        for FILE in *.sh zzz.scripts/*.slurm; do
            bash -n "$FILE"
        done

        exit 0
        ;;

    pilot)
        exec bash zzz.scripts/resume.sh pilot
        ;;

    parallel)
        exec bash zzz.scripts/resume.sh parallel
        ;;

    submit|resume)
        exec bash zzz.scripts/resume.sh full
        ;;

    gate)
        exec "$PYTHON" zzz.scripts/recovery.py gate
        ;;

    *)
        echo "Usage: bash 002.run.sh [pilot|parallel|gate|submit|resume|validate]"
        exit 1
        ;;

esac
