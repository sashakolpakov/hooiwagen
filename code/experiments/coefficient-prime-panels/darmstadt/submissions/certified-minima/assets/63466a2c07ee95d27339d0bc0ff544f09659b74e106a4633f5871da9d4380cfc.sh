#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
sha256sum -c INPUT-SHA256SUMS >pinned-inputs.log
date -u +%FT%TZ >started.utc
/usr/bin/time -o compiler-clock.txt -f '%e %U %S %x' c++ -O3 -std=c++17 closed_ball_resumable.cpp -o worker >compiler.stdout 2>compiler.stderr
sha256sum worker >worker.sha256
set +e
/usr/bin/time -o native-clock.txt -f '%e %U %S %x' timeout --kill-after=5s 175s ./worker --slice cursor.txt <worker-input.txt >kernel.stdout 2>kernel.stderr
status=$?
set -e
printf '%s\n' "$status" >native.exit
sha256sum INPUT-SHA256SUMS pinned-inputs.log worker.sha256 compiler-clock.txt compiler.stdout compiler.stderr native-clock.txt native.exit kernel.stdout kernel.stderr >terminal-SHA256SUMS.tmp
mv terminal-SHA256SUMS.tmp terminal-SHA256SUMS
exit "$status"
