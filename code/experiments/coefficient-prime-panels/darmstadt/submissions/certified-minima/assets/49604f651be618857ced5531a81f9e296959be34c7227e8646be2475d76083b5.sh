#!/bin/sh
set -eu
umask 077
cd -- "$(dirname -- "$0")"
test ! -e started.utc
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python="$HOME/hooiwagen-homework-20261217/venv/bin/python"
community="$HOME/hooiwagen-community-small-2139"
src="$community/known-archived-scores-2337"
paid="$src/results/60-93-1"
published="$community/known-score-56-87-5"
for name in public_forms.py count_panel.py closed_ball.cpp closed_ball.native capture-worker
do
    cp "$published/$name" "$name"
    awk -v name="$name" '$2 == name' "$published/run-files.sha256" | sha256sum -c -
done
cp "$src/inputs/60-93-1.hnf.gz" input.hnf.gz
gzip -dc input.hnf.gz >original.hnf
cp "$paid/result.json" paid-result.json
cp "$paid/initial.basis" initial.basis
cp "$paid/svp/width-52/best-approx.basis" basis.txt
for width in 30 42 52
do
    cp "$paid/svp/width-$width/trace.log" "width-$width.trace"
    if [ "$width" -ne 52 ]; then
        cp "$paid/svp/width-$width/terminal.basis" "width-$width.basis"
    fi
done
date -u >started.utc
"$python" -B check.py source .
set +e
/usr/bin/time -f '%e %U %S %x' -o worker-clock.txt "$python" -B count_panel.py --worker project --fplll-ball /bin/false --instance original.hnf --basis basis.txt --cap 3484727 --project-ball ./capture-worker --vectors words.json --output report.json >worker.json 2>worker.stderr
status=$?
set -e
printf '%s\n' "$status" >terminal.tmp
mv terminal.tmp terminal.exit
"$python" -B check.py readback .
