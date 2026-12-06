"""Small exact replay of near-minimum row recovery in a fixed free basis."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import isqrt

from generator_filter_svp import invert_filter, shift
from row_comparison_search import integer_ball, mul, positive_definite, row_matrix


def signed_shifts(x):
    for j in range(len(x)):
        y = shift(x, j)
        yield y
        yield tuple(-c for c in y)


def candidate_set(n):
    """A metric-independent subset of the theorem's probe/output choices."""
    factors = [None] + [(j, sign) for j in range(1, n) for sign in (-1, 1)]
    outputs = list(integer_ball(n, 4))
    result = set()
    # Solve F F' a = v and b - U a = 0 in the two unknowns (a,b).
    for left, right in combinations_with_replacement(factors, 2):
        for v in outputs:
            if not any(v):
                continue
            y = invert_filter(v, left)
            if y is None:
                continue
            a = invert_filter(y, right)
            if a is not None:
                result.update(a + b for b in signed_shifts(a))
    return result


def form(rows, weights):
    d = len(rows[0][0])
    return [[sum(w * sum(row[i] * row[j] for row in block)
                 for w, block in zip(weights, rows))
             for j in range(d)] for i in range(d)]


def score(H, x):
    return sum(a * sum(b * c for b, c in zip(row, x)) for a, row in zip(x, H))


def exact_shell(H, cap):
    """Enumerate the entire integer ellipsoid by independent rational LDL."""
    d = len(H)
    L = [[Fraction(i == j) for j in range(d)] for i in range(d)]
    D = []
    for j in range(d):
        D.append(H[j][j] - sum(L[j][k] ** 2 * D[k] for k in range(j)))
        assert D[j] > 0
        for i in range(j + 1, d):
            L[i][j] = Fraction(H[i][j] - sum(L[i][k] * L[j][k] * D[k]
                                              for k in range(j)), D[j])
    result = {}
    x = [0] * d

    def visit(i, remaining):
        if i == -1:
            if any(x):
                assert score(H, x) == cap - remaining
                result[tuple(x)] = cap - remaining
            return
        center = -sum((L[j][i] * x[j] for j in range(i + 1, d)), Fraction())
        den, num = center.denominator, center.numerator
        radius = Fraction(remaining, D[i])
        step = isqrt(radius.numerator * den**2 // radius.denominator)
        for value in range(-((step - num) // den), (num + step) // den + 1):
            x[i] = value
            visit(i - 1, remaining - D[i] * (value - center) ** 2)

    visit(d - 1, Fraction(cap))
    return result


def main():
    n = 4
    zero, one, X = (0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0)
    g, h = (2, -1, 0, 1), (3, 1, -1, 1)
    minus_hX = tuple(-z for z in mul(h, X))
    rows = [row_matrix((g, zero), n), row_matrix((minus_hX, h), n)]
    H0 = form(rows, [1, 49])
    # H1/16 = H0 plus a positive invariant perturbation.
    H1 = form(rows + [row_matrix((one, one), n)], [16, 16 * 49, 1])
    assert positive_definite([[32 * a - b for a, b in zip(row, other)]
                              for row, other in zip(H0, H1)])
    candidates = candidate_set(n)
    print(f"universal test subset: {len(candidates)} nonzero tuples")
    for name, H in (("filtered", H0), ("perturbed", H1)):
        minimum = min(score(H, x) for x in candidates)
        cap = 2 * minimum
        recovered = {x: score(H, x) for x in candidates if score(H, x) <= cap}
        reference = exact_shell(H, cap)
        assert recovered == reference
        assert min(reference.values()) == minimum
        print(f"{name}: squared minimum {minimum}, "
              f"{sum(v == minimum for v in reference.values())} minimizers, "
              f"{len(reference)} nonzero tuples through {cap}")


if __name__ == "__main__":
    main()
