"""Check the signed-int range in fplll 5.5.0's default enumlib rank-64 run.

Usage: python3 verify_enumlib_range.py selected.basis

The adapter's empty-ball error estimate on this basis at 2,800,000 was
152.067 (printed to six significant figures). Its exact bound is below 153.
In fplll_ball.cpp, error_bound is a sum of nonnegative terms. Once the
coefficient bound X is positive, these imply er < 3 and emu < 3e-7.
At the largest tested cap 4,906,283 the dual bound X grows by at most 3.
Thus A and dy each grow by at most 3 and the radius error grows by at most 9.

For the bundled enumlib's binary64 recursion, suppose the accepted suffix
coordinates are at most 512 in absolute value. Its at most 64 center terms
have total exact-to-stored mu error below 64*512*3e-7. Including all
binary64 operations leaves error below 0.011. A step below the padded
radius therefore has exact triangular residual below 7. Back substitution
with L inverse bounds each coefficient by 7 times its column one-norm:
this reestablishes 512 at the next level. The rounded center and first
rejected integer are below 33,000, and alternate-side steps are below 16.
The suffix-cost test selects exactly one sign for the first nonzero digit.
Each four-level queue has at most 13^4 descendants per start. Its batches
of 1024 and the row indices fit the signed-int counters as well.

Kernel: https://github.com/fplll/fplll/blob/5.5.0/fplll/enum-parallel/enumeration.h
"""
import argparse
import hashlib
import re
from pathlib import Path

from flint import fmpq, fmpz_mat


def verify(path):
    raw = path.read_bytes()
    expected = 'd83ed033c7b80ba6e48c8a7335196fbebef6eeaac61b8fc45e2eca4b202a4113'
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError('This certificate requires the recorded rank-64 BKZ-40 basis')
    rows = [list(map(int, re.findall(rb'-?\d+', line))) for line in raw.splitlines() if re.search(rb'\d', line)]
    basis = fmpz_mat(rows)
    n = basis.nrows()
    assert n == basis.ncols() == 64
    gram = basis * basis.transpose()
    lower = [[fmpq(0)] * n for _ in range(n)]
    inverse = [[fmpq(0)] * n for _ in range(n)]
    diag = []
    for i in range(n):
        for j in range(i):
            prior = sum(lower[i][k] * diag[k] * lower[j][k] for k in range(j))
            lower[i][j] = (fmpq(gram[i, j]) - prior) / diag[j]
        diag.append(fmpq(gram[i, i]) - sum(lower[i][k]**2 * diag[k] for k in range(i)))
        lower[i][i] = inverse[i][i] = fmpq(1)
        for j in range(i):
            inverse[i][j] = -sum(lower[i][k] * inverse[k][j] for k in range(j, i))
    assert min(diag) > 172844 and max(diag) == 4906283
    assert max(abs(lower[j][i]) for i in range(n) for j in range(i + 1, n)) < 1
    inverse_norm = max(sum(abs(inverse[j][i]) for j in range(i, n)) for i in range(n))
    assert inverse_norm < 68 and 7 * inverse_norm < 512
    assert min(diag) < 2800000  # ||dual_j||^2 >= 1/diag[j] establishes X >= 1.
    assert 4906283 + 9*153 + 1 < 36*(min(diag) - 3)
    print('Verified enumlib integer ranges on the recorded rank-64 basis through squared cap 4906283.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('basis', type=Path)
    verify(parser.parse_args().basis)
