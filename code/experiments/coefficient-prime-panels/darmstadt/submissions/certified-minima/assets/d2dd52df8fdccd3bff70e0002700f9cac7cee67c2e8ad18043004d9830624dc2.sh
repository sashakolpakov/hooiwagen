#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
test "$(ps -p $$ -o nice= | tr -d ' ')" = 19
sha256sum -c INPUT-SHA256SUMS > checked-inputs.log
if test ! -f closed-ball; then
    /usr/bin/time -f '%e %U %S %x' -o compile.time c++ -O3 -std=c++17 closed_ball_resumable.cpp -o closed-ball.part
    mv closed-ball.part closed-ball
    sha256sum closed-ball > closed-ball.sha256
else
    sha256sum -c closed-ball.sha256
fi
date -u +%FT%TZ > supervisor-start.utc
../venv/bin/python -B "$PWD/run.py" --seconds "${1:-900}"
date -u +%FT%TZ > supervisor-end.utc
