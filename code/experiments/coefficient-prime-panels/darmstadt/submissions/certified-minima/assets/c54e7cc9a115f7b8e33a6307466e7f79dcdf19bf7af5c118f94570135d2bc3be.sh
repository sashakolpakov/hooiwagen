#!/bin/sh
set -eu
umask 077
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
date -u +%Y-%m-%dT%H:%M:%S.%NZ > started.utc
sha256sum -c expected.sha256 > hash-checks.txt
set +e
/usr/bin/time -f '%e %U %S %x' -o worker-clock.txt /home/ubuntu/hooiwagen-homework-20261217/venv/bin/python -B count_panel.py --worker project --instance original.hnf --basis basis.txt --cap 3998138 --fplll-ball /bin/false --project-ball ./capture-worker --vectors words.json --output report.json >worker.json 2>worker.stderr
rc=$?
date -u +%Y-%m-%dT%H:%M:%S.%NZ > ended.utc
echo "$rc" >terminal.exit
exit "$rc"
