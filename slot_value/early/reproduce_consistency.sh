#!/usr/bin/env bash
# Recreate the consistency tests only. Earlier baseline: reproduce.sh.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest -v test_consistency
if [[ "${1:-}" == "--quick" ]]; then
    tmp="$(mktemp -d)"
    trap 'rm -rf "$tmp"' EXIT
    python sweep.py --quick --output "$tmp/quick.csv"
    test "$(wc -l < "$tmp/quick.csv")" -eq 229
    exit 0
fi
python sweep.py
python confirm.py
python normalize_check.py
if [[ -n "${CPU:-}" ]]; then
    taskset -c "$CPU" python prefix_time.py
else
    python prefix_time.py
fi
python plot_consistency.py
