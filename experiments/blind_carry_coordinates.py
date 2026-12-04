"""Find unknown bounded-degree rational coordinates of a carry polynomial.

The blind pass uses Euler jets of a written digit transfer and a determinant
over F_p[A]. Nonzero specialized determinants give necessary candidate lists.
The replays certify their lists by separate, exact global checks. Requires
python-flint. The large binary product is a calibration, with no p-entry array.
"""

from collections import Counter
from itertools import pairwise, product
from math import comb, isqrt

from flint import fmpz_mod_poly_ctx


def digit_jets(p, x, order, sites, target):
    """At one nonzero x compute (E^j F)(x), E=X d/dX, at the specified grade."""
    binom = [[comb(j, k) for k in range(j + 1)] for j in range(order + 1)]
    zero = [0] * (order + 1)
    states = {0: [1] + [0] * order}
    for site in sites:
        next_states = {}
        for weight, grade in site:
            values = [pow(x, weight, p)]
            for _ in range(order):
                values.append(weight * values[-1] % p)
            for before, prev in states.items():
                total = before + grade
                if total > target:
                    continue
                result = next_states.setdefault(total, zero.copy())
                for j, row in enumerate(binom):
                    result[j] += sum(
                        c * prev[k] * values[j - k] for k, c in enumerate(row)
                    )
                    result[j] %= p
        states = next_states
    return states.get(target, zero)


def det(matrix, ctx):
    """Fraction-free determinant over F_p[A], including zero pivots."""
    a = [row[:] for row in matrix]
    prev, sign = ctx(1), 1
    for j in range(len(a) - 1):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return ctx(0)
        if pivot != j:
            sign = -sign
            a[j], a[pivot] = a[pivot], a[j]
        new = a[j][j]
        for i in range(j + 1, len(a)):
            for k in range(j + 1, len(a)):
                num = new * a[i][k] - a[i][j] * a[j][k]
                quotient, remainder = divmod(num, prev)
                assert not remainder
                a[i][k] = quotient
        prev = new
    return sign * a[-1][-1]


def obstruction(jets, d, ctx):
    """Factors X^(j A) have been removed from the individual jet columns."""
    a = ctx.gen()
    matrix = []
    for r in range(2 * d + 2):
        left = [
            sum(
                (comb(r, u) * jets[u] * (j * a) ** (r - u) for u in range(r + 1)),
                ctx(0),
            )
            for j in range(d + 1)
        ]
        matrix.append(left + [(j * a) ** r for j in range(d + 1)])
    return det(matrix, ctx)


def discover(p, sites, grade, d, samples):
    if d < 1 or (d + 1) ** 2 > p:
        raise ValueError("require 1 <= d and (d+1)^2 <= p")
    ctx = fmpz_mod_poly_ctx(p)
    common = ctx(0)
    diagnostics = []
    for x in samples:
        if x % p == 0:
            raise ValueError("a regular Laurent-polynomial sample is nonzero")
        F = digit_jets(p, x, 2 * d + 1, sites, grade)
        ob = obstruction(F, d, ctx)
        diagnostics.append((x, ob.degree()))
        common = common.gcd(ob)
    if not common:
        # No surviving assertion for these samples, including E F == 0.
        return None, diagnostics
    assert common.degree() <= (2 * d + 1) * (d + 1)
    return sorted(int(root) for root, _ in common.roots() if root), diagnostics


def explicit_words(sites, cap):
    terms = Counter()
    for row in product(*sites):
        if sum(g for _, g in row) == cap:
            terms[sum(s for s, _ in row)] += 1
    return terms


def independent_fit(p, terms, a, d):
    """Exact rank over F_p(X^p) from explicit short-support Laurent input.

    Residues index independent powers of X, and the small carries in these
    controls are stored as ordinary polynomials. Not used on the large case.
    """
    ctx = fmpz_mod_poly_ctx(p)
    cols = []
    for poly in [terms, {0: 1}]:
        for j in range(d + 1):
            entries = Counter()
            for exponent, c in poly.items():
                q, r = divmod(exponent + j * a, p)
                entries[r, q] += c
            cols.append(entries)
    offset = min(c for col in cols for _, c in col)
    keys = sorted({r for col in cols for r, _ in col})
    rows = [[ctx(0) for _ in cols] for _ in keys]
    index = {r: i for i, r in enumerate(keys)}
    for j, col in enumerate(cols):
        for (r, carry), c in col.items():
            rows[index[r]][j] += (c % p) * ctx.gen() ** (carry - offset)
    rank = 0
    for j in range(len(cols)):
        ptr = next((k for k in range(rank, len(rows)) if rows[k][j]), None)
        if ptr is None:
            continue
        rows[rank], rows[ptr] = rows[ptr], rows[rank]
        for k in range(rank + 1, len(rows)):
            if rows[k][j]:
                c, b = rows[k][j], rows[rank][j]
                g = c.gcd(b)
                rows[k] = [
                    (b // g) * x - (c // g) * y for x, y in zip(rows[k], rows[rank])
                ]
        rank += 1
    return rank < len(cols)


def small_controls():
    checked = 0
    extras = 0
    for p in [11, 17, 31]:
        for weights in [(1, 2, 4), (3, -1, 7), (2, 2, -4), (p + 1, 2 - p, p + 4)]:
            sites = [[(0, 0), (w, 1)] for w in weights]
            for grade in [1, 2]:
                for d in [1, 2]:
                    terms = explicit_words(sites, grade)
                    if not any(c % p and exp % p for exp, c in terms.items()):
                        continue
                    truth = {a for a in range(1, p) if independent_fit(p, terms, a, d)}
                    candidates, _ = discover(p, sites, grade, d, range(1, p))
                    assert candidates is not None and truth <= set(candidates)
                    exact = {a for a in candidates if independent_fit(p, terms, a, d)}
                    assert exact == truth
                    checked += p - 1
                    extras += len(candidates) - len(exact)
    none, _ = discover(17, [[(0, 0), (17, 0)]], 0, 2, [1, 3])
    assert none is None
    print(
        "small exhaustive global gauge checks",
        checked,
        "specialization extras",
        extras,
        "constant-field control unresolved",
    )


def big_product():
    p, h = 2**127 - 1, 2**109 + 20903
    # The written binary input omits its smallest dyadic weight h.
    weights = [h * (1 << j) for j in range(1, 127)]
    sites = [[(0, 0), (w, 0)] for w in reversed(weights)]
    candidates, diag = discover(p, sites, 0, 2, [3, 5, 7])
    # Independent certificate from the written weights. Their geometric product
    # equals (1-X^(2^127 h))/(1-X^(2h))=(1-(X^p)^h Y)/(1-Y^2).
    # The reciprocal coordinate has the same bound after clearing Y^-2.
    assert all(b == 2 * a for a, b in pairwise(weights))
    assert weights[0] == 2 * h and 2 * weights[-1] == (p + 1) * h
    assert candidates == sorted([h, p - h]), candidates
    print(
        "127-bit planted binary transfer, physical words",
        2 ** len(weights),
        "samples",
        diag,
        "all degree-two gauges",
        candidates,
    )


def native():
    p, n, omega = 65537, 16, 2
    d, grade = 4, 1
    # Last two consecutive original coordinates, with their own signed grade.
    weights = [pow(omega, n - 2, p), pow(omega, n - 1, p)]
    sites = [
        [(v * w, v * v) for v in range(-isqrt(grade), isqrt(grade) + 1)]
        for w in weights
    ]
    candidates, diag = discover(p, sites, grade, d, [3, 5, 7])
    assert candidates is not None
    terms = explicit_words(sites, grade)
    exact = [a for a in candidates if independent_fit(p, terms, a, d)]
    assert exact and set(exact) <= set(candidates)
    print(
        "native n,p,root",
        n,
        p,
        omega,
        "two input rows",
        weights,
        "grade",
        grade,
        "samples",
        diag,
        "candidates",
        candidates,
        "verified",
        exact,
    )


if __name__ == "__main__":
    small_controls()
    big_product()
    native()
