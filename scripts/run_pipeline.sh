#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

mkdir -p results
LOG_FILE="results/last_run.log"

{
    echo "[pipeline] Running make -s test..."
    make -s test
    echo "[pipeline] Running make -s sim..."
    make -s sim
} >"$LOG_FILE" 2>&1 || {
    echo "[pipeline] FAILED. Last 25 lines of $LOG_FILE:" >&2
    tail -n 25 "$LOG_FILE" >&2
    exit 1
}

python3 scripts/analyze_results.py --update-docs --compact
