"""Exact degree-512 source checks for QUATERNIONIC_SIX_GENUS.md."""

from math import isqrt
from pathlib import Path
from runpy import run_path


def negative_source():
    degree, prime, root = 512, 1_038_337, 880_230
    assert all(prime % i for i in range(2, isqrt(prime) + 1))
    residues = [pow(root, i, prime) for i in range(2 * degree)]
    group = set(residues)
    assert len(group) == 2 * degree and residues[degree] == prime - 1
    assert not any((-1 - u) % prime in group for u in group)
    assert prime**16 < 2**degree
    signed_sites = [(1, 186), (1, 0), (-1, 143), (-1, 108)]
    assert len({site for _, site in signed_sites}) == 4
    assert sum(sign * residues[site] for sign, site in signed_sites) % prime == 0
    print(f"n={degree} p={prime} order={len(group)} anchored_triples=0 "
          "minimum_squared=4 witness=1+X^186-X^143-X^108")


if __name__ == "__main__":
    directory = Path(__file__).resolve().parents[1]
    positive = directory / "research-audits/sparse-prime-charts/exceptional_minima.py"
    run_path(str(positive))["certify"](512, 34303)
    negative_source()
