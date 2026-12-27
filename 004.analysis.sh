#!/bin/bash

set -eo pipefail

cd "$(dirname "$(realpath "$0")")"

source 000.configuration.sh

exec "$PYTHON" zzz.scripts/analysis.py "$@"
