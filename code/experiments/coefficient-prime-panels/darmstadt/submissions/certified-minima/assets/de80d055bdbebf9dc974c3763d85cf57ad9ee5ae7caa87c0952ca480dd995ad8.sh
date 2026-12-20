#!/bin/bash
set -eu
umask 077
cd '/home/ubuntu/hooiwagen-exact-52-53-3-40b.W3K9RN'
cp '/home/ubuntu/hooiwagen-exact-52-53-3.eQLQst'/{closed_ball.native,closed_ball.cpp,public_forms.py,count_panel.py,original.hnf,input.hnf.gz,basis.txt,paid-prepare.json,paid-proposal.json} .
cp '/home/ubuntu/hooiwagen-exact-52-53-3.eQLQst'/worker-input.txt prior-descriptor.txt
echo "$$" > launcher.pid
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
set +e
/usr/bin/time -f '%e %U %S %x' -o worker-clock.txt /home/ubuntu/hooiwagen-homework-20261217/venv/bin/python -B count_panel.py --worker project --fplll-ball /bin/false --instance original.hnf --basis basis.txt --cap 3268970 --project-ball ./capture-worker --vectors words.json --output report.json > worker.json 2> worker.stderr
rc=$?
printf '%s\n' "$rc" > terminal.tmp
mv terminal.tmp terminal.exit
exit "$rc"
