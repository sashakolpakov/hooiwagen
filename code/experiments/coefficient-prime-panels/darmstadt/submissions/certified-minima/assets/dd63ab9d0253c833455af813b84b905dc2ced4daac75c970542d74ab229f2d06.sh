#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
R="$(cat remote-path.txt)"
ssh -o BatchMode=yes ubuntu@68.209.104.164 bash -s -- "$R" <<'REMOTE'
set -euo pipefail
cd "$1"
test "$(nproc)" -ge 28
awk '{exit !($1 < 21)}' /proc/loadavg
test -f supervisor-clocks.json
test -f supervisor-end.utc
test ! -e initial-round
uptime > resume-capacity.txt
nproc >> resume-capacity.txt
date -u +%FT%TZ >> resume-capacity.txt
REMOTE
bash collect.sh
python3 -B prepare_resume.py
shasum -a 256 resume.json resume_guard.py resume.sh > RESUME-SHA256SUMS
tar -cf - RESUME-SHA256SUMS resume.json resume_guard.py resume.sh |
    ssh -o BatchMode=yes ubuntu@68.209.104.164 "tar -xf - -C '$R'"
mkdir -p archive/initial-round
for file in supervisor-clocks.json supervisor-start.utc supervisor-end.utc supervisor.log checked-inputs.log; do
    mv "archive/$file" archive/initial-round/
done
for n in 0 1 2 3; do
    mv "archive/lane-$n/status.json" "archive/initial-round/lane-$n.status.json"
done
ssh -o BatchMode=yes ubuntu@68.209.104.164 bash -s -- "$R" <<'REMOTE'
set -euo pipefail
cd "$1"
nohup nice -n19 flock -n solver.lock bash resume.sh </dev/null >resume-supervisor.log 2>&1 &
pid=$!
printf '%s\n' "$pid" > resume-supervisor.pid
printf 'resume supervisor %s\n' "$pid"
REMOTE
