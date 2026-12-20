#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum -c INPUT-SHA256SUMS > resume-inputs.log
sha256sum -c RESUME-SHA256SUMS >> resume-inputs.log
sha256sum -c closed-ball.sha256 >> resume-inputs.log
../venv/bin/python -B "$PWD/resume_guard.py" >> resume-inputs.log
mkdir initial-round
mv supervisor-start.utc supervisor-end.utc supervisor-clocks.json supervisor.log checked-inputs.log initial-round/
for n in 0 1 2 3; do
  mv "lane-$n/status.json" "initial-round/lane-$n.status.json"
  mv "lane-$n.log" "initial-round/lane-$n.log"
done
exec bash launch.sh 720
