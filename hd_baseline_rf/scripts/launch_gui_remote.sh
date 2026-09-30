#!/bin/bash
set -euo pipefail
task_root="$(cd "$(dirname "$0")/.." && pwd)"
run_name="$(basename "$(cat "$task_root/qa/latest_run.txt")")"
exec "$task_root/runtime/gui-python/bin/python" "$task_root/gui/hd_baseline_gui.py" --run-dir "$task_root/runs/$run_name"
