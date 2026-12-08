"""Exact replay of a unit-orbit failure for the affine-orbit selector."""

from fractions import Fraction
from math import isqrt


BASE = [100, 4, -42, 20, 15, -23, 19, 40]
BASE_DEGREE = 16
GRADE = 90


def gram(n):
    e = n // BASE_DEGREE
    row = BASE + [0] + [-c for c in reversed(BASE[1:])]
    return [[row[abs(i - j) // e] if (i - j) % e == 0 else 0
             for j in range(n)] for i in range(n)]


def shifted(x):
    return (-x[-1],) + x[:-1]


def negate(x):
    return tuple(-v for v in x)


def orbit(x):
    result = []
    for _ in x:
        result.append(x)
        x = shifted(x)
    assert x == negate(result[0])
    return result


def energy(g, x):
    support = [(i, v) for i, v in enumerate(x) if v]
    return sum(a * g[i][j] * b for i, a in support for j, b in support)


def ldl(g):
    n = len(g)
    lower = [[Fraction(i == j) for j in range(n)] for i in range(n)]
    pivots = []
    for i in range(n):
        for j in range(i):
            residual = Fraction(g[i][j]) - sum(
                lower[i][k] * lower[j][k] * pivots[k] for k in range(j))
            lower[i][j] = residual / pivots[j]
        pivots.append(Fraction(g[i][i]) -
                      sum(lower[i][j]**2 * pivots[j] for j in range(i)))
    return lower, pivots


def fixed_point(lower, pivots):
    n = len(pivots)
    size = max(abs(lower[i][j]) for i in range(n) for j in range(i))
    adjacent = [pivots[i] / pivots[i - 1] for i in range(1, n)]
    lovasz = min(a + lower[i][i - 1]**2 for i, a in enumerate(adjacent, start=1))
    assert min(pivots) > 0 and size < Fraction(1, 2) and lovasz > Fraction(3, 4)
    return size, lovasz, min(adjacent)


def ball(lower, pivots, cap):
    n = len(pivots)
    z = [0] * n
    result = {}
    nodes = 0

    def visit(j, cost):
        nonlocal nodes
        nodes += 1
        if j < 0:
            result[tuple(z)] = cost
            return
        center = -sum((lower[i][j] * z[i] for i in range(j + 1, n)), Fraction(0))
        remainder = (cap - cost) / pivots[j]
        d, a = center.denominator, center.numerator
        radius = isqrt((remainder.numerator * d**2) // remainder.denominator)
        lo, hi = -((radius - a) // d), (radius + a) // d
        for value in range(lo, hi + 1):
            z[j] = value
            visit(j - 1, cost + (value - center)**2 * pivots[j])

    visit(n - 1, Fraction(0))
    return result, nodes


def nonzero_axis(x):
    entries = [(i, c) for i, c in enumerate(x) if c]
    assert len(entries) == 1 and abs(entries[0][1]) == 1
    return entries[0]


def babai_residual(target, signed_permutation, lower):
    # In orbit coordinates the basis change is just a signed permutation.
    actual = [sign * target[i] for i, sign in signed_permutation]
    rounded = [0] * len(target)
    for i in reversed(range(len(target))):
        center = Fraction(actual[i])
        for j in range(i + 1, len(target)):
            if actual[j] != rounded[j]:
                center += lower[j][i] * (actual[j] - rounded[j])
        rounded[i] = (2 * center.numerator + center.denominator) // (2 * center.denominator)
    residual = list(target)
    for coefficient, (j, sign) in zip(rounded, signed_permutation):
        residual[j] -= coefficient * sign
    return tuple(residual)


def check(n):
    g = gram(n)
    lower, pivots = ldl(g)
    size, lovasz, bare = fixed_point(lower, pivots)
    units = [tuple(int(j == i) for j in range(n)) for i in range(n)]
    targets = units + [tuple(a + s * b for a, b in zip(units[i], units[j]))
                       for i in range(n) for j in range(i + 1, n) for s in [1, -1]]
    assert set(energy(g, u) for u in units) == {100}
    pair_min = min(energy(g, x) for x in targets[n:])
    assert len(targets) == n**2 and pair_min == 116

    keys = {min(o + [negate(u) for u in o]) for o in map(orbit, units)}
    assert len(keys) == 1
    anchor = min(units)  # all column grades equal
    axes = [nonzero_axis(v) for v in orbit(anchor)]
    assert sorted(i for i, _ in axes) == list(range(n))
    assert [[si * sj * g[i][j] for j, sj in axes] for i, si in axes] == g
    zero = (0,) * n
    corrected = [babai_residual(v, axes, lower) for v in targets]
    assert all(v == zero for v in corrected)

    e = n // BASE_DEGREE
    w = [0] * n
    for j, sign in [(0, 1), (2, 1), (6, -1), (10, 1), (12, 1)]:
        w[j * e] = sign
    assert energy(g, w) == GRADE
    rotations = orbit(tuple(w))
    first = set(rotations + [negate(v) for v in rotations])
    points, nodes = ball(lower, pivots, GRADE)
    assert points.pop(zero) == 0 and len(first) == 2 * n and first == set(points)
    assert all(cost == energy(g, v) == GRADE for v, cost in points.items())

    print(f"degree {n}: raw columns {n} at 100; signed pairs {len(targets)-n}, minimum {pair_min}")
    print(f"max abs(GS) {size}; min Lovasz ratio {lovasz}; min bare pivot ratio {bare}")
    print(f"least LDL pivot {min(pivots)}; one distinct anchor at column {units.index(anchor)} (zero based)")
    print(f"zero Babai residuals {len(corrected)}/{len(targets)}; selector value 100")
    print(f"closed ball through 90: zero and {len(points)} signed rotations of w, {nodes} partial nodes")


if __name__ == "__main__":
    check(16)
    check(32)
