#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
mkdir .launch
printf '%s  %s\n' b8cfe0debe677708f02c4a1ea5f4c5f820487d5e52abde9f7da7fa3a3c8c5ddf worker-input.txt 3ebf5510b3e2b6639ad985b74508ffde446ebfafc597517fe9c48cc109f2a0a4 orbit.cpp | sha256sum -c -
/usr/bin/g++ -dumpfullversion > compiler.version
uname -m > machine.txt
/usr/bin/time -o compile.time -f '%U %S %e %x %M' /usr/bin/g++ -std=c++17 -O3 orbit.cpp -o orbit
set +e
/usr/bin/time -o kernel.time -f '%U %S %e %x %M' /usr/bin/timeout -k 10s 900s ./orbit < worker-input.txt > kernel.stdout 2> kernel.stderr
code=$?
set -e
printf '%s\n' "$code" > kernel.exit
sha256sum orbit orbit.cpp worker-input.txt compile.time kernel.stdout kernel.stderr kernel.time kernel.exit compiler.version machine.txt run-ubuntu.sh > remote.sha256.partial
mv -T remote.sha256.partial remote.sha256
