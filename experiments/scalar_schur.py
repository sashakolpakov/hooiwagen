"""Exact checks for SCALAR_SCHUR.md, without a shortest-vector oracle.

The counterexample minimum is certified by integral isometries, and its
lower Schur minimum by an exact sum-of-squares identity. Unit descent is
proved polynomial only on the stated one-parameter family. This is not a
universal cyclotomic SVP algorithm.
"""
from fractions import Fraction
from pathlib import Path
import json

from box_union import identity
from exact_svp import energy, matmul, matrix_vector, transpose
from ramified_filtration import shift


def add(a, b):
    return tuple(tuple(x + y for x, y in zip(row, other))
                 for row, other in zip(a, b))


def scale(c, a):
    return tuple(tuple(c * x for x in row) for row in a)


def power(a, exponent):
    assert exponent >= 0
    result = identity(len(a))
    while exponent:
        if exponent % 2:
            result = matmul(result, a)
        a = matmul(a, a)
        exponent //= 2
    return result


def inverse(a):
    n = len(a)
    rows = [[Fraction(z) for z in row]
            + [Fraction(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        divisor = rows[j][j]
        rows[j] = [z / divisor for z in rows[j]]
        for i in range(n):
            if i != j:
                multiplier = rows[i][j]
                rows[i] = [z - multiplier * w for z, w in zip(rows[i], rows[j])]
    result = tuple(tuple(row[n:]) for row in rows)
    assert matmul(a, result) == identity(n)
    return result


def shift_matrix(n):
    columns = [shift(tuple(int(i == j) for i in range(n)), n) for j in range(n)]
    return tuple(zip(*columns))


def scalar_units(n):
    assert n >= 4 and n & (n - 1) == 0
    j = shift_matrix(n)
    u, v = scale(0, j), scale(0, j)
    p = identity(n)
    for i in range(1, n):
        p = matmul(p, j)
        u = add(u, p)
        v = add(v, scale((-1) ** i, p))
    assert matmul(u, v) == matmul(v, u) == identity(n)
    assert matmul(j, u) == matmul(u, j)
    assert sum(row[0] for row in u) % 2 == 1
    return j, u, v


def congruence(g, u):
    return matmul(transpose(u), matmul(g, u))


def schur_blocks(g):
    n = len(g)
    m = n // 2
    a = tuple(tuple(g[2 * i][2 * j] for j in range(m)) for i in range(m))
    b = tuple(tuple(g[2 * i][2 * j + 1] for j in range(m)) for i in range(m))
    assert a == tuple(tuple(g[2 * i + 1][2 * j + 1] for j in range(m))
                      for i in range(m))
    s = add(a, scale(-1, matmul(transpose(b), matmul(inverse(a), b))))
    return a, b, s


def counterexample():
    n = 8
    j, u, v = scalar_units(n)
    g = congruence(identity(n), power(u, 2))
    assert g[0] == (161, 148, 112, 60, 0, -60, -112, -148)
    assert congruence(g, power(v, 2)) == identity(n)
    assert congruence(g, j) == g
    shortest = matrix_vector(power(v, 2), (1,) + (0,) * 7)
    assert shortest == (-7, 6, -4, 2, 0, -2, 4, -6)
    assert energy(g, shortest) == 1
    a, b, s = schur_blocks(g)
    k = shift_matrix(4)
    k2, k3 = power(k, 2), power(k, 3)
    adjacency = add(k, transpose(k))
    assert a == add(scale(161, identity(4)), scale(112, adjacency))
    assert b == add(add(scale(148, identity(4)), scale(148, k)),
                    add(scale(60, k2), scale(-60, k3)))
    assert scale(119, s) == add(scale(23, identity(4)), scale(-16, adjacency))
    d = add(identity(4), add(k, scale(-1, k3)))
    dinv = add(scale(-1, identity(4)), add(k, scale(-1, k3)))
    assert matmul(d, dinv) == identity(4)
    certificate = congruence(scale(119, s), d)
    two_minus_k = add(scale(2, identity(4)), scale(-1, k))
    assert certificate == congruence(identity(4), two_minus_k)
    assert certificate == add(scale(5, identity(4)), scale(-2, adjacency))
    witness = (0, -1, -1, -1)
    assert sum(witness) % 2 and energy(s, witness) == Fraction(5, 119)
    # All shortest vectors are images of coordinate units under V^2.
    # Check each sign/rotation's odd projection, not just one minimizer.
    projection_energies = []
    for _ in range(n):
        assert energy(g, shortest) == 1 and sum(shortest) % 2
        halves = shortest[::2], shortest[1::2]
        odd = [h for h in halves if sum(h) % 2]
        assert len(odd) == 1
        value = energy(s, odd[0])
        assert value == Fraction(71, 119)
        projection_energies.append(str(value))
        shortest = shift(shortest, n)
    return {"degree": n, "ring_rank": 1, "gram_first_row": g[0],
            "ambient_minimum_from_isometry": 1,
            "kernel_minimum_from_parity_isometry": 2,
            "lower_primitive_minimum_from_identity": "5/119",
            "all_shortest_odd_projection_energies": projection_energies,
            "raw_greedy_retention_false": True}


def normalize_promised_unit_family(g):
    n = len(g)
    _, u, v = scalar_units(n)
    transport, steps = identity(n), 0
    while True:
        candidates = [(congruence(g, w), w) for w in (u, v)]
        better = [(h, w) for h, w in candidates if h[0][0] < g[0][0]]
        if not better:
            break
        assert len(better) == 1
        g, w = better[0]
        transport = matmul(transport, w)
        steps += 1
    # This postcondition is justified only for the promised input family.
    assert g == identity(n)
    return transport, steps


def locally_reduced_counterexample():
    from arithmetic_descent import quartic_gram, quartic_svp
    from math import lcm

    j, u, v = scalar_units(8)
    f = add(identity(8), add(j, power(j, 2)))
    finv = inverse(f)
    assert all(z.denominator == 1 for row in finv for z in row)
    finv = tuple(tuple(int(z) for z in row) for row in finv)
    c = matmul(power(finv, 3), power(u, 3))
    g = congruence(identity(8), c)
    assert g[0] == (141, -44, -89, 126, 0, -126, 89, 44)
    neighbors = [congruence(g, w)[0][0] for w in (u, v)]
    assert neighbors == [251, 299]
    assert all(z > g[0][0] for z in neighbors)
    cinv = inverse(c)
    assert all(z.denominator == 1 for row in cinv for z in row)
    cinv = tuple(tuple(int(z) for z in row) for row in cinv)
    assert congruence(g, cinv) == identity(8)
    shortest = tuple(row[0] for row in cinv)
    assert shortest == (18, -14, 7, 0, -7, 14, -18, 19)
    _, _, s = schur_blocks(g)
    den = lcm(*(z.denominator for row in s for z in row))
    assert den == 4039 and s == scale(Fraction(1, den), quartic_gram(1499, -1059))
    lower_witness, certificate = quartic_svp(1499, -1059)
    assert lower_witness == (3, 2, 0, -2)
    assert certificate["lambda1_squared"] == 67
    assert certificate["terminal_off_diagonal"] == -15
    assert energy(s, lower_witness) == Fraction(67, den)
    projections = []
    for _ in range(8):
        assert energy(g, shortest) == 1 and sum(shortest) % 2
        odd = next(h for h in (shortest[::2], shortest[1::2]) if sum(h) % 2)
        assert energy(s, odd) == Fraction(1971, den)
        projections.append(str(energy(s, odd)))
        shortest = shift(shortest, 8)
    return {"degree": 8, "ring_rank": 1, "gram_first_row": g[0],
            "current_diagonal": 141, "unit_neighbor_diagonals": neighbors,
            "ambient_minimum_from_isometry": 1,
            "lower_primitive_minimum_from_quartic_reduction": "67/4039",
            "all_shortest_odd_projection_energies": projections,
            "two_unit_local_reduction_suffices": False}


def normalization_checks():
    cases = []
    for n, exponents in ((4, (-64, -3, 0, 3, 64)),
                         (8, (-16, -2, 0, 2, 16)),
                         (16, (-8, -2, 0, 2, 8)),
                         (32, (-2, 0, 2))):
        _, u, v = scalar_units(n)
        for t in exponents:
            twisting = power(u if t >= 0 else v, abs(t))
            g = congruence(identity(n), twisting)
            transport, steps = normalize_promised_unit_family(g)
            assert steps == abs(t)
            assert congruence(g, transport) == identity(n)
            shortest = tuple(row[0] for row in transport)
            assert energy(g, shortest) == 1
            assert sum(shortest) % 2
            cases.append({"degree": n, "test_exponent_not_given_to_solver": t,
                          "steps": steps, "input_diagonal_bits": g[0][0].bit_length(),
                          "output_coordinate_bits":
                              max(abs(z).bit_length() for z in shortest),
                          "isometry_certificate_verified": True})
    return cases


def main():
    result = {"counterexample": counterexample(),
              "locally_reduced_counterexample": locally_reduced_counterexample(),
              "normalization_checks": normalization_checks(),
              "all_checks_passed": True,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"all_checks_passed": True,
                      "normalization_cases": len(result["normalization_checks"]),
                      "counterexample_degree": result["counterexample"]["degree"],
                      "results": str(target)}))


if __name__ == "__main__":
    main()
