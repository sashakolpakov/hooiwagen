#!/usr/bin/env python3
"""Build an exact graph majorant through an incumbent. Requires SymPy and NetworkX."""

from itertools import product
from math import gcd, isqrt, lcm

from sympy import Matrix, Rational, eye, gcdex

from superbase_layers import Instance, budgeted_cuts, level_words, minimum_extension


def row_reduction(row):
    """Unimodular U with row*U = (nonnegative gcd, 0, ...)."""
    entries = list(map(int, row))
    transform = eye(len(entries))
    a = entries[0]
    for j, b in enumerate(entries[1:], 1):
        if b:
            s, t, g = gcdex(a, b)
            left, right = transform[:, 0], transform[:, j]
            transform[:, 0] = s * left + t * right
            transform[:, j] = -(b // g) * left + (a // g) * right
            a = g
    if a < 0:
        transform[:, 0] = -transform[:, 0]
    return transform


def energy(gram, x):
    return (x.T * gram * x)[0]


def majorant(gram, anchor):
    """Anchor is primitive in the given integer basis. Return chart U, Q and graph."""
    n = gram.rows
    if n < 3 or gcd(*map(int, anchor)) != 1:
        raise ValueError("Use a primitive word in dimension at least three.")
    scale = lcm(*(int(entry.q) for entry in gram))
    integral = scale * gram
    basis = row_reduction(anchor).T.inv()
    pairings = anchor.T * integral * basis[:, 1:]
    basis[:, 1:] = basis[:, 1:] * row_reduction(pairings)
    basis[:, 2] += anchor
    basis[:, 1:] = basis[:, 1:] * row_reduction(anchor.T * integral * basis[:, 1:])
    basis[:, 1] = -basis[:, 1]
    changed = basis.T * integral * basis
    h = gcd(*map(int, anchor.T * integral))
    assert basis[:, 0] == anchor and abs(basis.det()) == 1
    assert list(changed[0, :]) == [changed[0, 0], -h] + [0] * (n - 2)

    q = changed.copy()
    for i in range(1, n):
        for j in range(i + 1, n):
            w = q[i, j]
            if w > 0:
                q[i, i] += w
                q[j, j] += w
                q[i, j] = q[j, i] = 0
    for i in range(1, n):
        q[i, i] += max(0, -sum(q[i, :]))
    edges = [(0, i + 1, sum(q[i, :]) / scale) for i in range(n) if sum(q[i, :]) > 0]
    edges += [(i + 1, j + 1, -q[i, j] / scale)
              for i in range(n) for j in range(i + 1, n) if q[i, j] < 0]
    graph = Instance.make("anchor", edges, (), [()] * n)
    correction = q - changed
    assert correction[:, 0].is_zero_matrix
    assert all(sum(correction[i, :]) >= 0 for i in range(n))
    assert all(correction[i, j] <= 0 for i in range(n) for j in range(i))
    return basis, q / scale, graph


def neighborhood(lattice, metric, physical_anchor, gamma):
    """Return all true minimizers in the final bounded chart and its halving history."""
    if gamma < 1:
        raise ValueError("The final radius multiplier must be at least one.")
    inverse = lattice.inv()
    gram = lattice.T * metric * lattice
    anchor = inverse * physical_anchor
    if not any(anchor) or any(not v.is_Integer for v in anchor):
        raise ValueError("The incumbent must be a nonzero original lattice word.")
    anchor /= gcd(*map(int, anchor))
    history = []
    while True:
        basis, q, graph = majorant(gram, anchor)
        incumbent = energy(gram, anchor)
        cut = min(minimum_extension(graph, 1, 1 << i) for i in range(1, graph.vertices))
        lam = Rational(cut, graph.denominator)
        history.append((incumbent, lam))
        if 2 * lam > incumbent:
            break
        masks, _ = budgeted_cuts(graph, cut)
        mask = min(masks)
        root_bit = mask & 1
        y = Matrix([((mask >> i) & 1) - root_bit for i in range(1, graph.vertices)])
        anchor = basis * y
        assert any(anchor) and inverse * (lattice * anchor) == anchor
        assert energy(gram, anchor) <= lam

    cap = gamma * incumbent
    ball = {}
    for z, scaled_cost in level_words(graph, cap * graph.denominator):
        y = Matrix(z[1:])
        x = lattice * basis * y
        coordinates = inverse * x
        assert all(v.is_Integer for v in coordinates)
        assert energy(q, y) == Rational(scaled_cost, graph.denominator)
        cost = energy(metric, x)
        assert cost <= energy(q, y) and tuple(x) not in ball
        ball[tuple(x)] = cost
    best = min(cost for point, cost in ball.items() if any(point))
    winners = {point for point, cost in ball.items() if cost == best}
    return history, cap, basis, q, ball, best, winners


def reference_ball(lattice, basis, q, cap):
    """Independent integer-box check in original lattice coordinates."""
    chart_inverse = basis.inv()
    pulled_back = chart_inverse.T * q * chart_inverse
    inverse = pulled_back.inv()
    radii = [isqrt(int(cap * inverse[i, i])) for i in range(q.rows)]
    result = set()
    for values in product(*(range(-r, r + 1) for r in radii)):
        x = Matrix(values)
        if energy(pulled_back, x) <= cap:
            result.add(tuple(lattice * x))
    return result


def main():
    fixtures = [
        ("halving", Matrix.diag(3, 1, 2), eye(3), Matrix([3, 0, 0]), Rational(2)),
        ("true-score", Matrix.diag(1, 1, 2), eye(3), Matrix([3, 1, 0]), Rational(2)),
        ("rational", eye(3), Matrix([[3, 1, 1], [1, 2, 0], [1, 0, Rational(5, 2)]]),
         Matrix([1, 0, 0]), Rational(3, 2)),
    ]
    for name, lattice, metric, anchor, gamma in fixtures:
        history, cap, basis, q, ball, best, winners = neighborhood(lattice, metric, anchor, gamma)
        ref = reference_ball(lattice, basis, q, cap)
        assert set(ball) == ref
        expected = min(energy(metric, Matrix(x)) for x in ref if any(x))
        assert winners == {x for x in ref if energy(metric, Matrix(x)) == expected}
        if name == "halving":
            assert history == [(9, 1), (1, 1)] and best == 1
        if name == "true-score":
            assert history == [(10, 10)] and best == 5
            assert all(energy(q, basis.inv() * lattice.inv() * Matrix(x)) > 10
                       for x in winners)
        print(f"{name}: (anchor, mincut)={history}, cap={cap}, points={len(ball)}, "
              f"least original energy={best}, ties={len(winners)}")
    print("PASS: full graph balls and exact minimizers match original-coordinate enumeration.")


if __name__ == "__main__":
    main()
