#!/bin/bash

set -eo pipefail

cd "$(dirname "$(realpath "$0")")"
source 000.configuration.sh

case "${1:-submit}" in

    validate)
        "$PYTHON" -m py_compile zzz.scripts/*.py

        for FILE in *.sh zzz.scripts/*.sh zzz.scripts/*.slurm; do
            bash -n "$FILE"
        done
        ;;

    submit|resume)
        exec bash zzz.scripts/resume.sh
        ;;

    *)
        echo "Usage: bash 002.run.sh [submit|resume|validate]"
        exit 1
        ;;

esac
