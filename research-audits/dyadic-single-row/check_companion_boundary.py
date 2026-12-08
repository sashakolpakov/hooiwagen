"""Exhaustive small controls for a single companion-column correction. Python 3."""

from collections import Counter
from itertools import product
from math import gcd


def multiply(x, y, q):
    n = len(x)
    result = [0] * n
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            pos = i + j
            if pos < n:
                result[pos] += a * b
            else:
                result[pos - n] -= a * b
    return tuple(a % q for a in result)


def scale_add(x, c, y, q):
    return tuple((a + c * b) % q for a, b in zip(x, y))


def apply_matrix(columns, x, q):
    return tuple(sum(a * b for a, b in zip(row, x)) % q for row in zip(*columns))


def solve(columns, rhs, q):
    """All matrices here are the identity mod 2, so every diagonal pivot is odd."""
    rows = [list(row) + [a] for row, a in zip(zip(*columns), rhs)]
    for i, row in enumerate(rows):
        assert row[i] % 2
        unit = pow(row[i], -1, q)
        rows[i] = [(unit * a) % q for a in row]
        for j, other in enumerate(rows):
            if i != j and other[i]:
                rows[j] = list(scale_add(other, -other[i], rows[i], q))
    return tuple(row[-1] for row in rows)


def all_control(n, q):
    zero = (0,) * n
    one = (1,) + zero[1:]
    x = (0, 1) + zero[2:]
    model = scale_add(one, 2, x, q)
    counts = Counter()
    for raw in product(range(q // 2), repeat=n):
        t = scale_add(x, 2, raw, q)
        h = scale_add(one, 2, t, q)
        columns = [one]
        for _ in range(1, n):
            columns.append(multiply(t, columns[-1], q))
        tn = multiply(t, columns[-1], q)
        error = tuple((2 * (a + b)) % q for a, b in zip(tn, one))
        d = solve(columns, error, q)
        for j in range(n):
            basis = zero[:j] + (1,) + zero[j + 1:]
            child_column = multiply(model, basis, q)
            if j == n - 1:
                child_column = scale_add(child_column, 1, d, q)
            assert apply_matrix(columns, child_column, q) == multiply(h, columns[j], q)
        order = q // gcd(q, *d)
        assert q // gcd(q, 4 * n) % order == 0
        assert (order == 1) == all((a + b) % (q // 2) == 0 for a, b in zip(tn, one))
        ring_map = all((a + b) % q == 0 for a, b in zip(tn, one))
        if q <= 2 * n:
            assert ring_map
        counts[order, ring_map] += 1
    print(f"n={n} Q={q} lifts={sum(counts.values())} "
          f"(boundary order, ring substitution, count)="
          f"{[(order, ring, count) for (order, ring), count in sorted(counts.items())]}")


def independent_conjugators(q):
    """Compare against every invertible 2-by-2 matrix, without the power basis."""
    obtained = set()
    invertibles = 0
    for a, b, c, d in product(range(q), repeat=4):
        det = a * d - b * c
        if not det % 2:
            continue
        invertibles += 1
        # First conjugate J=[0,-1;1,0] by [a,b;c,d], then add I+2*.
        inv_det = pow(det, -1, q)
        h11 = (b * d + a * c) * inv_det
        h12 = (-b * b - a * a) * inv_det
        h21 = (d * d + c * c) * inv_det
        h22 = -h11
        if 2 * (h11 - h22) % q == 0 and 2 * (h12 + h21) % q == 0:
            obtained.add(((1 + 2 * h11) % q, (2 * h21) % q))
    expected = set()
    allowed = set()
    for i, j in product(range(0, q, 2), range(1, q, 2)):
        h = ((1 + 2 * i) % q, (2 * j) % q)
        allowed.add(h)
        tn = multiply((i, j), (i, j), q)
        if (tn[0] + 1) % (q // 2) == 0 and tn[1] % (q // 2) == 0:
            expected.add(h)
    assert obtained & allowed == expected
    print(f"n=2 Q={q} all invertible conjugators={invertibles}; "
          f"conjugate allowed slopes={len(expected)}/{len(allowed)}")


def sharp(n):
    q = 8 * n
    one = (1,) + (0,) * (n - 1)
    x = (0, 1) + (0,) * (n - 2)
    t = multiply(x, scale_add(one, 2, x, q), q)
    tn = one
    for _ in range(n):
        tn = multiply(t, tn, q)
    delta = scale_add(tn, 1, one, q)
    assert gcd(q, *delta) == 2 * n
    print(f"n={n} T=X(1+2X) gcd(8n, coefficients(T^n+1))={2*n}")


if __name__ == "__main__":
    for n, qs in [(2, (4, 8, 16, 32)), (4, (4, 8, 16, 32))]:
        for q in qs:
            all_control(n, q)
    for q in (4, 8, 16):
        independent_conjugators(q)
    for n in (2, 4, 8, 16):
        sharp(n)
