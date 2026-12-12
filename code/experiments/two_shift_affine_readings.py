"""Exact finite-field interpolation and translated native CVP multiplicity checks."""

from itertools import combinations

import numpy as np


def div(a, b, p):
    return a * pow(b % p, -1, p) % p


def rank_mod(rows, p):
    basis = {}
    for row in rows:
        row = [v % p for v in row]
        for i in sorted(basis):
            f = row[i]
            row = [(v - f * u) % p for u, v in zip(basis[i], row)]
        if any(row):
            i = next(j for j, v in enumerate(row) if v)
            basis[i] = [div(v, row[i], p) for v in row]
    return len(basis)


def check_interpolation():
    p = 101
    # h_s=(2(A-s)+3(B-s))/(5(A-s)+7(B-s)). Its unknown value
    # at s=infinity is 5/12. Construct the table from the two h's alone.
    t = div(5, 12, p)
    coeff_rows = []
    lifted_rows = []
    for a, b in [(2, 3), (7, 4), (11, 9), (0, 12), (23, 0), (14, 15), (19, 18)]:
        assert a != b
        outputs = [
            div(2 * (a - s) + 3 * (b - s), 5 * (a - s) + 7 * (b - s), p) for s in (0, 1)
        ]
        h, j = outputs
        d = j - h
        rows = [div(v, d, p) for v in (1, h + j, h * j)]
        offset = div(j, d, p)
        coeff_rows.append(rows)
        lifted_rows.append(rows + [(a - offset) % p])
        assert h != t and j != t
    assert rank_mod(coeff_rows, p) == rank_mod(lifted_rows, p) == 3
    assert all(rank_mod(subset, p) <= 3 for subset in combinations(lifted_rows, 4))
    print(
        "F101 scalar pairs",
        len(lifted_rows),
        "three-column rank",
        rank_mod(coeff_rows, p),
        "rank after adjoining hidden values",
        rank_mod(lifted_rows, p),
    )


def check_centered_phase_count():
    n, p, omega = 32, 257, 11
    m = n // 2
    assert pow(omega, n, p) == p - 1
    bits = (np.arange(1 << m, dtype=np.int64)[:, None] >> np.arange(m)) & 1
    native_weights = np.array([pow(omega, 2 * j, p) for j in range(m)])
    native = bits[bits @ native_weights % p == 0]
    # Center = (1+X^2+...+X^30)/2 + (257/1025) X. Every one of its
    # integer nearest neighbors is an even binary word. For both signs
    # of each square root, twice its residual reduces to the same 2h.
    evaluations = np.array(
        [[pow(omega, 2 * j * (2 * i + 1), p) for i in range(n)] for j in range(m)]
    )
    nonunits = np.count_nonzero(((2 * native - 1) @ evaluations) % p == 0, axis=1)
    values, counts = np.unique(nonunits, return_counts=True)
    missing = dict(zip(values.tolist(), counts.tolist()))
    assert len(native) == 255 and missing == {0: 242, 2: 13}
    # Cross-multiplication gives 2*(257/1025)*X*(h-h') when comparing
    # exact phases, so all the different binary words give different phases.
    print("n32 native closest words", len(native), "zero-site histogram", missing)


if __name__ == "__main__":
    check_interpolation()
    check_centered_phase_count()
