#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
p="$HOME/hooiwagen-homework-20261217"
py="$p/venv/bin/python"
ulimit -c 0
"$py" -B proof66.py prepare
cd inclusive
sha256sum -c INPUT-SHA256SUMS
/usr/bin/time -o compile.time -f '%U %S %e %x %M' /usr/bin/g++ -std=c++17 -O3 orbit66-progress.cpp -o worker
sha256sum worker > worker.sha256
mkdir .run-once
date -u '+%FT%TZ' > started.utc
code=0
/usr/bin/time -o kernel.time -f '%U %S %e %x %M' /usr/bin/timeout --foreground -k 3s 900s stdbuf -oL -eL ./worker <worker-input.txt >kernel.stdout 2>kernel.stderr || code=$?
printf '%s\n' "$code" > kernel.exit
date -u '+%FT%TZ' > finished.utc
cd ..
"$py" -B proof66.py finish
cd inclusive
sha256sum compile.time kernel.time kernel.exit kernel.stdout kernel.stderr started.utc finished.utc worker.sha256 worker-input.txt orbit66-progress.cpp preflight.json verified-readback.json > TERMINAL-SHA256SUMS
