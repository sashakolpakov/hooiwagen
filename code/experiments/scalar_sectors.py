"""Exact finite operator checks for the proposed scalar-sector quantum route.

This enumerates small finite modules for research, not an efficient SVP solver.
M_s is a scalar-sector compression of translation by s. Matrices use orbit
indicator bases, so their adjoint is taken with the orbit-size metric.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import random


def rotate(v, q):
    return ((-v[-1]) % q,) + v[:-1]


def orbit(v, q):
    result = []
    w = v
    for _ in range(2 * len(v)):
        result.append(w)
        w = rotate(w, q)
    assert w == v
    return tuple(result)


def matmul(a, b):
    size = len(a)
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(size))
                       for j in range(size)) for i in range(size))


def check_case(n, q):
    points = tuple(product(range(q), repeat=n))
    representatives = sorted({min(orbit(v, q)) for v in points})
    index = {v: i for i, v in enumerate(representatives)}
    point_index = {v: index[min(orbit(v, q))] for v in points}
    sizes = tuple(sum(point_index[v] == i for v in points)
                  for i in range(len(representatives)))
    m = 2 * n
    zero = (0,) * n
    lengths = sorted({len(set(orbit(v, q))) for v in points})
    assert all(m % length == 0 for length in lengths)
    if q % 2:
        assert all(len(set(orbit(v, q))) == m for v in points if v != zero)
    cache = {}

    def matrix(s):
        if s in cache:
            return cache[s]
        shifts = orbit(s, q)
        rows = []
        for x in representatives:
            counts = Counter(point_index[tuple((a - b) % q for a, b in zip(x, h))]
                             for h in shifts)
            rows.append(tuple(Fraction(counts[j], m) for j in range(len(representatives))))
        result = tuple(rows)
        cache[s] = result
        return result

    for s in points:
        a = matrix(s)
        assert all(sum(row) == 1 for row in a)
        assert matrix(tuple((-x) % q for x in s)) == a
        assert all(matrix(h) == a for h in orbit(s, q))
        assert all(sizes[i] * a[i][j] == sizes[j] * a[j][i]
                   for i in range(len(a)) for j in range(len(a)))

    rng = random.Random(20261130 + n + q)
    pairs = [(rng.choice(points), rng.choice(points)) for _ in range(32)]
    failure_witness = None
    for s, t in pairs:
        lhs = matmul(matrix(s), matrix(t))
        rhs_terms = [matrix(tuple((a + b) % q for a, b in zip(s, h)))
                     for h in orbit(t, q)]
        rhs = tuple(tuple(sum(term[i][j] for term in rhs_terms) / m
                          for j in range(len(lhs))) for i in range(len(lhs)))
        assert lhs == rhs
        assert lhs == matmul(matrix(t), matrix(s))
        ordinary = matrix(tuple((a + b) % q for a, b in zip(s, t)))
        if failure_witness is None and lhs != ordinary:
            i, j = next((i, j) for i in range(len(lhs)) for j in range(len(lhs))
                        if lhs[i][j] != ordinary[i][j])
            failure_witness = {"s": s, "t": t, "entry": [i, j],
                               "product_entry": str(lhs[i][j]),
                               "single_translation_entry": str(ordinary[i][j])}
    assert failure_witness is not None
    return {"degree": n, "modulus": q, "module_size": len(points),
            "scalar_group_size": m, "sector_dimension": len(representatives),
            "orbit_lengths": lengths,
            "projection_probability_for_maximally_mixed_position_state": str(Fraction(len(representatives), len(points))),
            "orbit_invariance": True, "weighted_self_adjoint": True,
            "commuting_compressions": True, "orbit_convolution": True,
            "checked_products": len(pairs), "ordinary_group_law_counterexample": failure_witness,
            "example_matrix": [[str(x) for x in row] for row in matrix(representatives[1])]
            if n == 2 and q == 3 else None}


def main():
    cases = [check_case(n, q) for n, q in ((2, 2), (2, 3), (2, 4), (2, 5), (4, 2), (4, 3))]
    result = {"cases": cases, "all_checks_passed": True,
              "quantum_state_factory_implemented": False,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"cases": len(cases), "products": sum(x["checked_products"] for x in cases),
                      "all_checks_passed": True, "results": str(target)}))


if __name__ == "__main__":
    main()
