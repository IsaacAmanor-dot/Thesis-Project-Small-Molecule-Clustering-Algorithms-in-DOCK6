#!/bin/bash

set -eo pipefail

cd "$(dirname "$(realpath "$0")")"

source 000.configuration.sh

if [[ "${1:-}" == "--large-only" ]]; then

    shift
    exec "$PYTHON" zzz.scripts/analysis.py "$@"

fi

exec "$PYTHON" zzz.scripts/combined_analysis.py "$@"
