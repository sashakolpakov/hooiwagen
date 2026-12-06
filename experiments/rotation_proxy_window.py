"""Certify a complete orbit window on native basis coefficients, then unrank it."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from math import isqrt

from flint import fmpq_mat, fmpz_mat

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_ordered_moments import CASES


def rotation(word):
    return (-word[-1], *word[:-1])


def strictly_positive(matrix):
    """Sylvester's criterion, with no rounded eigenvalues."""
    n = matrix.nrows()
    for k in range(1, n + 1):
        corner = fmpz_mat([[matrix[i, j] for j in range(k)] for i in range(k)])
        if corner.det() <= 0:
            return False
    return True


def coefficient_window(rows, incumbent):
    # Rows are physical vectors. A physical row x has coordinate row x B^-1.
    n = len(rows)
    inverse = fmpq_mat(rows).inv()
    metric = inverse * inverse.transpose()
    shift = fmpz_mat([[int(j == i+1) - int(i == n-1 and j == 0)
                       for j in range(n)] for i in range(n)])
    total = fmpq_mat(n, n)
    for _ in range(n):
        total += metric
        metric = shift * metric * shift.transpose()
    scaled, denominator = (incumbent * total / n).numer_denom()
    eye = fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])

    def covers(cap):
        return strictly_positive((cap+1)*denominator*eye - scaled)

    lo, hi = -1, 1
    while not covers(hi):
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if covers(mid):
            hi = mid
        else:
            lo = mid
    return hi


@lru_cache(maxsize=None)
def population(dim, cap):
    if dim == 0:
        return 1
    return sum(population(dim-1, cap-k*k)
               for k in range(-isqrt(cap), isqrt(cap)+1))


def digit_record(dim, cap, index):
    digits = []
    for left in range(dim-1, -1, -1):
        for k in range(-isqrt(cap), isqrt(cap)+1):
            mass = population(left, cap-k*k)
            if index < mass:
                digits.append(k)
                cap -= k*k
                break
            index -= mass
    return tuple(digits)


def run(case, limit, rational_lll=False):
    n, p, root = CASES[case]
    basis = native_basis(n, p, root)
    if rational_lll:
        from native_full_lane_join import lll_basis, matmul, transpose
        change = transpose(lll_basis(matmul(basis, transpose(basis))))
        rows = matmul(change, basis)
    else:
        rows = reduce_rows(basis, .99)
    assert abs(fmpz_mat(rows).det()) == p
    assert all(evaluate(row, root, p) == 0 for row in rows)
    incumbent = min(map(energy, rows))
    cap = coefficient_window(rows, incumbent)
    size = population(n, cap)-1
    report = dict(dimension=n, prime=p, incumbent=incumbent, coefficient_cap=cap,
                  native_words=size)
    if size > limit:
        return report
    # The symmetric order puts zero at the center. Give every nonzero word
    # exactly one index before measuring any G-energy.
    scores = Counter()
    best = None
    ground = set()
    for i in range(size):
        digits = digit_record(n, cap, i + int(i >= size//2))
        word = tuple(sum(k*a for k, a in zip(digits, col)) for col in zip(*rows))
        assert any(word) and evaluate(word, root, p) == 0
        value = energy(word)
        scores[value] += 1
        if best is None or value < best:
            best = value
            ground.clear()
        if value == best:
            ground.add(word)
    restored = set()
    for word in ground:
        for _ in range(2*n):
            restored.add(word)
            word = rotation(word)
    assert best <= incumbent
    report.update(minimum=best, initial_ground_labels=scores[best],
                  restored_minimum_shell=len(restored))
    return report


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES, default='small', nargs='?')
    parser.add_argument('--limit', type=int, default=100000)
    parser.add_argument('--rational-lll', action='store_true')
    args = parser.parse_args()
    print(run(args.case, args.limit, args.rational_lll))
