"""Exact Gaussian shell checks using holomorphic quadratics, determinants and one anchor."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, lcm


def ball(cap):
    bound = isqrt(cap)
    return [(a, b) for a, b in product(range(-bound, bound + 1), repeat=2) if a*a + b*b <= cap]


def times(z, w):
    a, b = z
    c, d = w
    return a*c - b*d, a*d + b*c


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def transpose(a):
    return tuple(zip(*a))


def matmul(a, b):
    return tuple(tuple(dot(row, col) for col in transpose(b)) for row in a)


def inverse(a):
    n = len(a)
    rows = [[Fraction(x) for x in row] + [Fraction(i == j) for j in range(n)]
            for i, row in enumerate(a)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if rows[i][j]), None)
        if pivot is None:
            return None
        rows[pivot], rows[j] = rows[j], rows[pivot]
        denom = rows[j][j]
        rows[j] = [x / denom for x in rows[j]]
        for i in range(n):
            if i != j:
                c = rows[i][j]
                rows[i] = [x - c*y for x, y in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def group(generators):
    identity = ((1, 0), (0, 1))
    elements, queue = {identity}, [identity]
    while queue:
        g = queue.pop()
        for h in generators:
            gh = matmul(g, h)
            if gh not in elements:
                elements.add(gh)
                queue.append(gh)
    return sorted(elements)


def quadratic_rows(gram, elements):
    rows = []
    for g in elements:
        a = matmul(transpose(g), gram)
        rows.append((a[0][0], a[0][1] + a[1][0], a[1][1]))
    return rows


def determinant_rows(elements):
    # Coefficients of det(gX,hX) in a free basis.
    rows = []
    for g, h in combinations(elements, 2):
        a, b = g
        c, d = h
        rows.append((a[0]*d[0] - b[0]*c[0],
                     a[0]*d[1] + a[1]*d[0] - b[0]*c[1] - b[1]*c[0],
                     a[1]*d[1] - b[1]*c[1]))
    return rows


def energy(z, gram):
    return sum(v * dot(x, y) for row, x in zip(gram, z) for v, y in zip(row, z))


def recover(rows, readings, gram, cap):
    selection, inv = next((subset, a) for subset in combinations(rows, 3)
                          if (a := inverse(subset)) is not None)
    denom = lcm(*(x.denominator for row in inv for x in row))
    num = [[int(x*denom) for x in row] for row in inv]
    # Inverse Gram bounds give finite exact square-root lookup tables.
    inverse_gram = inverse(gram)
    roots = []
    for i in (0, 1):
        table = {}
        for z in ball(int(cap*inverse_gram[i][i])):
            a, b = times(z, z)
            table.setdefault((denom*a, denom*b), []).append(z)
        roots.append(table)
    menus = []
    for row in selection:
        content = gcd(*row)
        menus.append([(a, b) for a, b in readings if a % content == b % content == 0])
    seen, tested = set(), 0
    for values in product(*menus):
        tested += 1
        re, im = transpose(values)
        first = (dot(num[0], re), dot(num[0], im))
        if first not in roots[0]:
            continue
        last = (dot(num[2], re), dot(num[2], im))
        cross = (dot(num[1], re), dot(num[1], im))
        for x, y in product(roots[0][first], roots[1].get(last, [])):
            a, b = times(x, y)
            if (denom*a, denom*b) == cross and 0 < energy((x, y), gram) <= cap:
                seen.add((x, y))
    return seen, tested


def test_quadratics_and_volume():
    # A2 over Z[i] at twice its usual Gram, in a sheared input basis.
    g0 = ((4, -2), (-2, 4))
    shear, undo = ((1, 2), (0, 1)), ((1, -2), (0, 1))
    gram = matmul(matmul(transpose(shear), g0), shear)
    generators = [((-1, 1), (0, 1)), ((1, 0), (1, -1))]
    elements = group([matmul(matmul(undo, g), shear) for g in generators])
    assert len(elements) == 6
    assert all(matmul(matmul(transpose(g), gram), g) == gram for g in elements)
    # The real group matrices commute with coefficient conjugation, an isometry.
    cap = 8
    via_q, qtested = recover(quadratic_rows(gram, elements), ball(cap*cap), gram, cap)
    assert gram[0][0]*gram[1][1] - gram[1][0]*gram[0][1] == 12
    via_d, dtested = recover(determinant_rows(elements), ball(cap*cap//12), gram, cap)
    # The independent original-basis enumeration uses its least eigenvalue 2.
    expected = {matmul(undo, z) for z in product(ball(cap//2), repeat=2)
                if 0 < energy(z, g0) <= cap}
    assert expected == via_q == via_d
    counts = {e: sum(energy(z, gram) == e for z in expected) for e in (4, 8)}
    assert sum(counts.values()) == len(expected)
    print(f"Gaussian 2A2: q=4: {counts[4]}, q=8: {counts[8]}; "
          f"{qtested:,} quadratic tuples, {dtested:,} determinant tuples")


def test_one_vector():
    # Gram 4I, volume embedding 4 det, nonminimum anchor (1,i) of energy 8.
    cap, anchor_energy = 8, 8
    # The normalized readings are t/4=x0-i*x1, d/4=i*x0-x1.
    menu = ball(cap*anchor_energy//16)
    decoded = set()
    for (a, b), (c, d) in product(menu, repeat=2):
        twice_coordinates = (a+d, b-c, -b-c, a-d)
        if any(j % 2 for j in twice_coordinates):
            continue
        x0, y0, x1, y1 = (j//2 for j in twice_coordinates)
        z = ((x0, y0), (x1, y1))
        if 0 < 4*sum(dot(u, u) for u in z) <= cap:
            decoded.add(z)
    expected = {z for z in product(ball(cap//4), repeat=2)
                if 0 < 4*sum(dot(u, u) for u in z) <= cap}
    assert decoded == expected
    print(f"One anchor of energy {anchor_energy}: {len(menu)**2} linear-reading pairs; "
          f"all {len(decoded)} nonzero vectors through {cap}")


if __name__ == "__main__":
    test_quadratics_and_volume()
    test_one_vector()
