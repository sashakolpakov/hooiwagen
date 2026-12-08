"""Check the frozen cubic seed and the strict LLL inequalities using standard Python.

Run `python3 verify.py`. An optional path selects another gzip-compressed
text basis in the same format. The content hash pins the published seed.
"""

import gzip
import hashlib
import sys
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
DIGEST = "d0db0a57692e4eb8bede2376c4c22c461d59e49036f6868c4039a1a43dc7f712"


def read_basis(path):
    raw = gzip.decompress(path.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == DIGEST, "changed integer basis"
    rows = [list(map(int, line.split())) for line in raw.splitlines()]
    assert len(rows) == 128 and all(len(row) == 128 for row in rows)
    return rows


def gram(rows):
    return [[sum(a * b for a, b in zip(x, y)) for y in rows] for x in rows]


def check_lll(matrix):
    """Fraction-free Schur complements. Only the upper triangle is needed."""
    upper = [row[:] for row in matrix]
    n = len(upper)
    previous = 1
    max_size = Fraction(0)
    min_lovasz = None
    for k in range(n):
        pivot_row = upper[k]
        pivot = pivot_row[k]
        assert pivot > 0
        for j in range(k + 1, n):
            size = Fraction(abs(pivot_row[j]), pivot)
            assert 2 * abs(pivot_row[j]) < pivot
            max_size = max(max_size, size)
        if k + 1 < n:
            ratio = Fraction(upper[k + 1][k + 1], pivot)
            assert 100 * upper[k + 1][k + 1] > 99 * pivot
            min_lovasz = ratio if min_lovasz is None else min(ratio, min_lovasz)
        for i in range(k + 1, n):
            row = upper[i]
            for j in range(i, n):
                entry, remainder = divmod(
                    pivot * row[j] - pivot_row[i] * pivot_row[j], previous
                )
                assert remainder == 0
                row[j] = entry
        last_orthogonal_norm = Fraction(pivot, previous)
        previous = pivot
    return previous, last_orthogonal_norm, max_size, min_lovasz


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "cube128.txt.gz"
    rows = read_basis(path)
    matrix = gram(rows)
    diagonal = [row[i] for i, row in enumerate(matrix)]
    det, last, size, lovasz = check_lll(matrix)
    assert det == 1
    assert (diagonal[0], min(diagonal), max(diagonal)) == (207, 163, 453)
    assert last == Fraction(1, 218)
    assert Fraction(499959, 10**6) < size < Fraction(499960, 10**6)
    assert Fraction(998788, 10**6) < lovasz < Fraction(998789, 10**6)
    site = [[3, 1, 0, -1], [1, 3, 1, 0], [0, 1, 3, 1], [-1, 0, 1, 3]]
    assert check_lll(site) == (49, Fraction(7, 3), Fraction(3, 8), Fraction(1))
    centered = [[x - 3 * (i == j) for j, x in enumerate(row)]
                for i, row in enumerate(site)]
    assert gram(centered) == [[2 * (i == j) for j in range(4)] for i in range(4)]
    c = [1, -1, 0, 1]
    assert sum(c[i] * site[i][j] * c[j] for i in range(4) for j in range(4)) == 5
    assert sum(abs(x) for row in site for x in row) == 20
    print("dimension 128; Gram determinant 1; cube basis unimodular")
    print("minimum/maximum row energy 163/453; first/last GS energy 207 and 1/218")
    print("0.499959 < maximum absolute GS coefficient < 0.499960")
    print("0.998788 < minimum Lovasz ratio < 0.998789")
    print("four-coordinate site: min Lovasz ratio 1; odd probe Rayleigh quotient 5/3")
    print(f"uncompressed integer basis sha256 {DIGEST}")


if __name__ == "__main__":
    main()
