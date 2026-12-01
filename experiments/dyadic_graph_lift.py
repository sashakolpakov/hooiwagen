"""Exact finite replay of the unscaled unit systematic dyadic graph lift.

Only standard-library arithmetic and the repository's exact Gram-LLL/LDL
helpers are used. Full reduced-lattice sphere enumeration certifies every
graph vector below the threshold, including on NO instances. This checks
finite fixtures; it does not optimize general dyadic graphs.
"""
from fractions import Fraction as F
from math import isqrt
import json
import time

from deterministic_gram_lll import lll_basis
from exact_svp import (NodeLimit, energy, enumerate_minimum, ldl, matmul,
                       matrix_vector, transpose)
from sunit_probe import determinant


def identity(d):
    return tuple(tuple(int(i == j) for j in range(d)) for i in range(d))


def conv(a, x):
    n = len(a)
    out = [F(0)] * n
    for i, ai in enumerate(a):
        for j, xj in enumerate(x):
            out[(i + j) % n] += ai * xj * (1 if i + j < n else -1)
    return tuple(out)


def expand(rows):
    """Expand a square matrix of negacyclic polynomials in block order."""
    r, n = len(rows), len(rows[0][0])
    columns = []
    for j in range(r * n):
        x = [tuple(int(k == j % n) for k in range(n)) if i == j // n
             else (0,) * n for i in range(r)]
        columns.append(tuple(sum(conv(rows[i][k], x[k])[h] for k in range(r))
                             for i in range(r) for h in range(n)))
    return transpose(columns)


def ball(d, bound, prefix=()):
    if d == 0:
        yield prefix
    else:
        for z in range(-isqrt(bound), isqrt(bound) + 1):
            yield from ball(d - 1, bound - z * z, prefix + (z,))


def source_member(u, x):
    return all(F(z).denominator == 1 for z in matrix_vector(u, x))


def rank_mod(rows, p):
    a = [[int(z) % p for z in row] for row in rows]
    rank = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][j], -1, p)
        a[rank] = [z * inv % p for z in a[rank]]
        for i in range(len(a)):
            if i != rank:
                c = a[i][j]
                a[i] = [(v - c * w) % p for v, w in zip(a[i], a[rank])]
        rank += 1
    return rank


def source_index(u):
    """Independent index certificate for these squarefree-prime checks."""
    primes = sorted({F(z).denominator for row in u for z in row} - {1})
    result, ranks = 1, {}
    for p in primes:
        assert p >= 2 and all(p % a for a in range(2, isqrt(p) + 1))
        rows = [row for row in u if any(F(z).denominator == p for z in row)]
        assert all(F(z).denominator in (1, p) for row in rows for z in row)
        rank = rank_mod([[int(p * z) for z in row] for row in rows], p)
        ranks[p] = rank
        result *= p ** rank
    return result, ranks


def parity_round(z, parity):
    y = (F(z) - parity) / 2 + F(1, 2)
    return parity + 2 * (y.numerator // y.denominator)


def inverse_mod(h, modulus):
    d, current = len(h), 2
    inv = identity(d)
    while current < modulus:
        current = min(current * current, modulus)
        product = matmul(h, inv)
        correction = tuple(tuple(2 * int(i == j) - product[i][j]
                                 for j in range(d)) for i in range(d))
        inv = tuple(tuple(z % current for z in row) for row in matmul(inv, correction))
    assert all(z % modulus == int(i == j)
               for i, row in enumerate(matmul(h, inv)) for j, z in enumerate(row))
    assert all(z % modulus == int(i == j)
               for i, row in enumerate(matmul(inv, h)) for j, z in enumerate(row))
    return inv


def sphere_ball(g, bound, node_limit=200000):
    """Complete exact LDL ball, with a fixed bound and no best-value pruning."""
    lower, diagonal = ldl(g)
    x, out, nodes = [0] * len(g), [], 0

    def visit(i, used):
        nonlocal nodes
        nodes += 1
        if nodes > node_limit:
            raise NodeLimit("Full graph ball exceeded its node limit")
        if i < 0:
            assert energy(g, x) == used
            out.append(tuple(x))
            return
        center = sum(lower[j][i] * x[j] for j in range(i + 1, len(g)))
        radius_sq = (bound - used) / diagonal[i]
        if radius_sq < 0:
            return
        den, num = center.denominator, center.numerator
        radius = isqrt((radius_sq.numerator * den * den) // radius_sq.denominator)
        lo, hi = -((radius + num) // den), (radius - num) // den
        if hi - lo + 1 > node_limit - nodes:
            raise NodeLimit("One graph-ball interval exceeded its node limit")
        for z in range(lo, hi + 1):
            x[i] = z
            visit(i - 1, used + diagonal[i] * (F(z) + center) ** 2)
        x[i] = 0

    visit(len(g) - 1, F(0))
    assert len(out) == len(set(out))
    return tuple(out), nodes


def graph_data(rows, index, B):
    r, n = len(rows), len(rows[0][0])
    C, a = r * n, 1
    while a < 16 * C * (B + 2):
        a *= 2
    K, Q = 1 + a * a, 1
    T = F(K * (2 * B + 1), 2)
    rhs = index ** 2 * ((1 + a + C) ** 2 * K * (2 * B + 1)) ** n
    while (2 * Q * Q) ** n <= rhs:
        Q *= 2
    A = tuple(tuple(tuple(parity_round(Q * z, int(i == j and k == 0))
                          for k, z in enumerate(entry))
                    for j, entry in enumerate(row)) for i, row in enumerate(rows))
    H = tuple(tuple(tuple(z + (a if i == j and k == 0 else 0)
                          for k, z in enumerate(entry))
                    for j, entry in enumerate(row)) for i, row in enumerate(A))
    u = expand(rows)
    aa = tuple(tuple(int(z) for z in row) for row in expand(A))
    h = tuple(tuple(int(z) for z in row) for row in expand(H))
    error = tuple(tuple(aa[i][j] - Q * u[i][j] for j in range(r * n))
                  for i in range(r * n))
    assert all(abs(z) <= 1 for row in error for z in row)
    assert max(sum(abs(z) for z in row) for row in error) <= C
    assert max(sum(abs(z) for z in col) for col in transpose(error)) <= C
    assert all(z % 2 == int(i == j) for i, row in enumerate(h) for j, z in enumerate(row))
    inverse_mod(h, Q)
    delta = 2 * a * C + C * C
    assert 2 * delta * (B + 1) < K
    assert (2 * Q * Q) ** n > rhs and Q * Q > T
    d = r * n
    basis = tuple(tuple(int(i == j) if i < d else
                        h[i - d][j] if j < d else Q * int(i - d == j - d)
                        for j in range(2 * d)) for i in range(2 * d))
    assert determinant(basis) == Q ** d
    return u, error, h, basis, a, K, Q, T


def audit(name, rows, index, source_witness, B, expected_minimum):
    started = time.monotonic()
    n, r = len(rows[0][0]), len(rows)
    u = expand(rows)
    actual_index, ranks = source_index(u)
    assert actual_index == index
    assert any(source_witness) and source_member(u, source_witness)
    source_upper = sum(z * z for z in source_witness)
    source_points = tuple(x for x in ball(r * n, source_upper)
                          if any(x) and source_member(u, x))
    source_minimum = min(sum(z * z for z in x) for x in source_points)
    assert source_minimum == expected_minimum
    source_minima = {x for x in source_points
                     if sum(z * z for z in x) == source_minimum}

    u, error, h, basis, a, K, Q, T = graph_data(rows, index, B)
    graph_gram = matmul(transpose(basis), basis)
    reduction = lll_basis(graph_gram)
    reduced_gram = matmul(transpose(reduction), matmul(graph_gram, reduction))
    upper = min(reduced_gram[i][i] for i in range(len(reduced_gram)))
    graph_minimum, reduced_minima, minimum_nodes = enumerate_minimum(
        reduced_gram, upper, node_limit=200000)
    physical_basis = matmul(basis, reduction)
    graph_minima = tuple(matrix_vector(physical_basis, x) for x in reduced_minima)
    assert all(sum(z * z for z in x) == graph_minimum for x in graph_minima)

    # This independently enumerates the full ordinary graph ball, including
    # potential bad x much longer than the source threshold would permit.
    reduced_ball, ball_nodes = sphere_ball(reduced_gram, T)
    graph_points = tuple(matrix_vector(physical_basis, z)
                         for z in reduced_ball if any(z))
    expected_points = set()
    examined_source = 0
    for x in ball(r * n, B):
        if not any(x):
            continue
        examined_source += 1
        hx = matrix_vector(h, x)
        e = tuple(int((z + Q // 2) % Q - Q // 2) for z in hx)
        graph_energy = sum(z * z for z in x + e)
        member = source_member(u, x)
        assert (graph_energy <= T) == member
        if member:
            lifted = tuple(a * xi + ei for xi, ei in zip(x, matrix_vector(error, x)))
            assert all(F(z).denominator == 1 for z in lifted)
            assert tuple(map(int, lifted)) == e
            assert abs(graph_energy - K * sum(z * z for z in x)) < F(K, 2)
            expected_points.add(x + e)
    assert set(graph_points) == expected_points
    for point in graph_points:
        x, e = point[:r * n], point[r * n:]
        assert any(x) and source_member(u, x)
        assert sum(z * z for z in x) <= B
        assert all((ei - hi) % Q == 0 for ei, hi in zip(e, matrix_vector(h, x)))
        rounded_energy = (2 * sum(z * z for z in point) + K) // (2 * K)
        assert rounded_energy == sum(z * z for z in x)

    original_yes = source_minimum <= B
    graph_yes = graph_minimum <= T
    assert graph_yes == original_yes == bool(graph_points)
    recovered = None
    if original_yes:
        projected = {point[:r * n] for point in graph_minima}
        assert projected and projected <= source_minima
        recovered = (2 * graph_minimum + K) // (2 * K)
        assert recovered == source_minimum
    return {
        "case": name, "degree": n, "ring_rank": r, "index": index,
        "modular_ranks": ranks, "threshold_B": B, "a": a, "Q": Q,
        "K": K, "T": str(T), "source_minimum": source_minimum,
        "graph_minimum": graph_minimum, "original_yes": original_yes,
        "graph_yes": graph_yes, "recovered_minimum_on_yes": recovered,
        "complete_graph_ball_nonzero_points": len(graph_points),
        "source_vectors_checked_below_B": examined_source,
        "minimum_enumeration_nodes": minimum_nodes, "ball_enumeration_nodes": ball_nodes,
        "exact_lll_and_full_graph_enumeration": True,
        "unit_H_mod_Q_verified": True,
        "seconds": round(time.monotonic() - started, 4),
    }


def main():
    p, omega, n = 17, 2, 4
    assert pow(omega, n, p) == p - 1
    beta = tuple(F(((pow(omega, -j, p) + p // 2) % p) - p // 2, p)
                 for j in range(n))
    prime = ((beta,),)
    # x+i*y=0 mod 3 and y(2)=0 mod 5 in Z[i]^2.
    two_rows = (((F(1, 3), 0), (0, F(1, 3))),
                ((0, 0), (F(1, 5), F(-2, 5))))
    records = []
    for B in (4, 5):
        records.append(audit("one_prime", prime, 17, (2, -1, 0, 0), B, 5))
    for B in (6, 7):
        records.append(audit("two_rows", two_rows, 45, (-1, -1, 1, 2), B, 7))
    assert any(not x["original_yes"] for x in records)
    assert all(x["original_yes"] == x["graph_yes"] for x in records)
    print(json.dumps({"all_checks_passed": True, "fixtures": records,
                      "dependencies": "Python standard library and local exact helpers; no PARI",
                      "scope": "finite exact transfer replay, including infeasible B"}, indent=2))


if __name__ == "__main__":
    main()
