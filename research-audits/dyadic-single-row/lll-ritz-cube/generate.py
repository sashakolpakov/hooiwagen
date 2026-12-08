"""Reproduce the 128-dimensional integer seed using python-flint.

Run `python3 generate.py /tmp/cube128.txt.gz`, then `python3 verify.py
/tmp/cube128.txt.gz`. The frozen basis itself only needs standard Python.
"""

import gzip
import random
import sys
from pathlib import Path

from flint import fmpz_mat


def make_basis():
    dimension = 128
    half = dimension // 2
    rng = random.Random(12345)
    identity = fmpz_mat([[int(i == j) for j in range(half)] for i in range(half)])

    def random_block():
        return fmpz_mat([[rng.randint(-8, 8) for _ in range(half)] for _ in range(half)])

    a, b, c = (random_block() for _ in range(3))
    upper_left = identity + a * b
    upper_right = a + upper_left * c
    lower_right = identity + b * c
    rows = []
    for left, right in [(upper_left, upper_right), (b, lower_right)]:
        for i in range(half):
            rows.append([int(left[i, j]) for j in range(half)]
                        + [int(right[i, j]) for j in range(half)])
    rng.shuffle(rows)
    return fmpz_mat(rows).lll(delta=0.995, eta=0.50000000001)


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 generate.py OUTPUT.txt.gz")
    basis = make_basis()
    raw = "".join(" ".join(str(basis[i, j]) for j in range(basis.ncols())) + "\n"
                  for i in range(basis.nrows())).encode("ascii")
    Path(sys.argv[1]).write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))


if __name__ == "__main__":
    main()
