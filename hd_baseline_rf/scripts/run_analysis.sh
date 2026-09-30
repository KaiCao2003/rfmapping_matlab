#!/bin/bash
set -euo pipefail
export HD_BASELINE_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$HD_BASELINE_ROOT"
export MPLCONFIGDIR="$HD_BASELINE_ROOT/runtime/matplotlib"
exec python3 scripts/correct_saved_tuning.py "$@"
