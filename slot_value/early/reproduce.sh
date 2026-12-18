#!/usr/bin/env bash
# Run from anywhere. All intermediate files are contained in a temporary directory.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
python checks.py
python information.py
pids=()
for i in 0 1 2 3; do
    python study.py "$i" 1536 81103 "$tmp" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
python merge.py "$tmp" ''
pids=()
for name in base weak change; do
    python extensive.py "$name" 234005 1024 "$tmp" &
    pids+=("$!")
done
python guarded.py &
pids+=("$!")
for pid in "${pids[@]}"; do wait "$pid"; done
python - "$tmp" <<'PY'
import csv,sys
from study import write
write('extensive.csv',[r for name in ['base','weak','change']
                       for r in csv.DictReader(open(f'{sys.argv[1]}/{name}.csv'))])
PY
python transfer.py
if [[ -n "${CPU:-}" ]]; then
    taskset -c "$CPU" python timing.py
else
    python timing.py
fi
python summarize.py
