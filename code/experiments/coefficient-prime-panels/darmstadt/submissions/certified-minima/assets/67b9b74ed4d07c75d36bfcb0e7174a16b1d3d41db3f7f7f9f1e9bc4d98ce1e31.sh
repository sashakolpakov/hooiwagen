#!/bin/sh
set -eu
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python=/home/ubuntu/hooiwagen-homework-20261217/venv/bin/python
/usr/bin/time -f '%e %U %S %x' -o compiler-clock.txt c++ -O3 -std=c++17 closed_ball.cpp -o closed_ball.native
sha256sum closed_ball.cpp closed_ball.native count_panel.py public_forms.py original.hnf basis.txt capture-worker > run-files.sha256
set +e
/usr/bin/time -f '%e %U %S %x' -o worker-clock.txt "$python" -B count_panel.py --worker project --fplll-ball /bin/false --instance original.hnf --basis basis.txt --cap 3467699 --project-ball ./capture-worker --vectors words.json --output report.json >worker.json 2>worker.stderr
rc=$?
echo "$rc" >terminal.tmp
mv terminal.tmp terminal.exit
exit "$rc"
