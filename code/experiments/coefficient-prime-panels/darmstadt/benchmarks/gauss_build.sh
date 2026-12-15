#!/bin/sh
# Build the author's pinned source in a fresh directory, retaining its license.
set -eu
if [ "$#" -ne 1 ]; then
    echo 'usage: sh gauss_build.sh NEW_BUILD_DIRECTORY' >&2
    exit 2
fi
srcdir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
mkdir "$1"
cd "$1"
curl -fsSL https://cseweb.ucsd.edu/~pvoulgar/files/GSieve_beta_0_1.tar.bz2 -o upstream.tar.bz2
python3 - <<'PY'
from pathlib import Path
from hashlib import sha256
if sha256(Path("upstream.tar.bz2").read_bytes()).hexdigest() != "61088fdf4dfc4dba0a2494f59031c260cb995f1fd440c4d0c555e44ec2316705":
    raise SystemExit("Unexpected upstream archive digest")
PY
tar -xjf upstream.tar.bz2
python3 "$srcdir/gauss_port.py" GSieve_beta_0_1
cd GSieve_beta_0_1
if [ "$(uname -s)" = Darwin ] && command -v brew >/dev/null; then
    prefix=$(brew --prefix)
    set -- "-I$prefix/include" "-L$prefix/lib"
else
    set --
fi
"${CXX:-clang++}" -O3 -std=c++17 -fsanitize=signed-integer-overflow,float-cast-overflow -fno-sanitize-recover=all "$@" common.cc sampler.cc gsieve.cc gsieve_main.cc -lntl -lgmp -o bin/gsieve
printf '%s\n' "$PWD/bin/gsieve"
