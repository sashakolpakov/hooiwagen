#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
mkdir -p archive
R="$(cat remote-path.txt)"
ssh -o BatchMode=yes ubuntu@68.209.104.164 bash -s -- "$R" <<'REMOTE' | tar -xf - -C archive
set -euo pipefail
cd "$1"
shopt -s nullglob
members=(closed-ball.sha256 compile.time capacity.txt checked-inputs.log supervisor-start.utc)
for folder in lane-*/slice-*; do
    if test -f "$folder/receipt.json"; then members+=("$folder"); fi
done
for marker in lane-*/status.json lane-*/new-hall-*.json lane-*/partial-*/nonreceipt.json; do
    if test -f "$marker"; then members+=("$marker"); fi
done
if test -d initial-round; then
    members+=(initial-round resume-inputs.log resume-capacity.txt resume.json RESUME-SHA256SUMS)
fi
if test -f supervisor-clocks.json; then
    members+=(supervisor-clocks.json setup-key-retry)
    for log in supervisor.log resume-supervisor.log; do if test -f "$log"; then members+=("$log"); fi; done
    if test -f supervisor-end.utc; then members+=(supervisor-end.utc); fi
    for log in lane-*.log; do members+=("$log"); done
fi
tar -cf - "${members[@]}"
REMOTE
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B audit.py
python3 -B stage.py --hall-only
