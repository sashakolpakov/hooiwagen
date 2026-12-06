"""Exact coefficient-metric descent and quartic unit reduction.

The descent branch requires the given free coefficient basis, whose scalar
action is the standard negacyclic shift. It verifies a full Gram identity.
The quartic solver handles every c>0, c^2>2a^2; its mathematical correctness is
proved in lean/QuarticReduction.lean. This is not a solver for the full target.
"""
from functools import reduce
from math import gcd
from pathlib import Path
import json
import random

from box_union import identity, matmul, transpose
from ramified_filtration import energy, integer_ball, shift


PLUS = ((1, 1, 0, -1), (1, 1, 1, 0), (0, 1, 1, 1), (-1, 0, 1, 1))
MINUS = ((-1, 1, 0, -1), (1, -1, 1, 0), (0, 1, -1, 1), (-1, 0, 1, -1))
assert matmul(PLUS, MINUS) == matmul(MINUS, PLUS) == identity(4)


def quartic_gram(c, a):
    return ((c, a, 0, -a), (a, c, a, 0), (0, a, c, a), (-a, 0, a, c))


def quartic_svp(c, a):
    assert c > 0 and c * c > 2 * a * a
    original = quartic_gram(c, a)
    initial_bits = c.bit_length()
    transport, inverse, steps, contractions = identity(4), identity(4), 0, 0
    while 2 * abs(a) > c:
        old_c, old_a = c, a
        if a >= 0:
            c, a = 3 * c - 4 * a, -2 * c + 3 * a
            u, uinv = MINUS, PLUS
        else:
            c, a = 3 * c + 4 * a, 2 * c + 3 * a
            u, uinv = PLUS, MINUS
        assert 0 < c < old_c and c * c > 2 * a * a
        assert c * c - 2 * a * a == old_c * old_c - 2 * old_a * old_a
        if 2 * abs(a) > c:
            assert 5 * c < old_c
            contractions += 1
        transport, inverse = matmul(transport, u), matmul(uinv, inverse)
        steps += 1
    assert steps <= initial_bits + 1
    assert matmul(transport, inverse) == identity(4)
    assert matmul(transpose(transport), matmul(original, transport)) == quartic_gram(c, a)
    vector = tuple(transport[i][0] for i in range(4))
    assert any(vector) and energy(original, vector) == c
    return vector, {"steps": steps, "nonterminal_contractions": contractions,
                    "input_c_bits": initial_bits, "lambda1_squared": c,
                    "terminal_off_diagonal": a,
                    "output_coordinate_bits": max(abs(z).bit_length() for z in vector)}


def coefficient_descent(gram, n, r):
    d = n * r
    assert len(gram) == d and all(len(row) == d for row in gram)
    basis = [tuple(int(i == j) for i in range(d)) for j in range(d)]
    rotations = [shift(x, n) for x in basis]
    action = tuple(tuple(rotations[j][i] for j in range(d)) for i in range(d))
    assert matmul(transpose(action), matmul(gram, action)) == gram
    differences = [abs(i % n - j % n) for i in range(d) for j in range(d)
                   if gram[i][j] != 0]
    copies = reduce(gcd, differences, n)
    small_n = n // copies
    indices = [[block * n + residue + copies * j for block in range(r)
                for j in range(small_n)] for residue in range(copies)]
    lower = tuple(tuple(gram[i][j] for j in indices[0]) for i in indices[0])
    # Full, exact block identity: no Fourier approximation and no omitted cosets.
    for a in range(copies):
        for b in range(copies):
            assert all(gram[i][j] == (lower[u][v] if a == b else 0)
                       for u, i in enumerate(indices[a]) for v, j in enumerate(indices[b]))
    return lower, indices, small_n


def lift_quartic_form(n, c, a):
    assert n >= 4 and n % 4 == 0
    copies = n // 4
    small = quartic_gram(c, a)
    return tuple(tuple(small[i // copies][j // copies] if i % copies == j % copies else 0
                       for j in range(n)) for i in range(n))


def ramified_unit_gap(n):
    assert n >= 4 and n & (n - 1) == 0
    # A=2/(1+X), with all entries +/-1, in the negacyclic coefficient basis.
    column = tuple((-1) ** i for i in range(n))
    columns = [column]
    for _ in range(n - 1):
        columns.append(shift(columns[-1], n))
    a = tuple(tuple(columns[j][i] for j in range(n)) for i in range(n))
    basis = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    shifted = [shift(x, n) for x in basis]
    b = tuple(tuple(int(i == j) + shifted[j][i] for j in range(n)) for i in range(n))
    twice_identity = tuple(tuple(2 * int(i == j) for j in range(n)) for i in range(n))
    assert matmul(a, b) == matmul(b, a) == twice_identity
    assert all(z in (-1, 1) for row in a for z in row)
    gram = matmul(transpose(a), a)
    generator = (1, 1) + (0,) * (n - 2)
    assert energy(gram, generator) == 4
    assert energy(gram, basis[0]) == n
    return {"degree": n, "ring_rank": 1,
            "integer_inverse_identity_verified": True,
            "all_inverse_numerators_odd": True,
            "gram_first_row": gram[0],
            "lambda1_squared_from_parity_argument": 4,
            "best_unit_squared_energy_from_parity_argument": n,
            "shortest_nonunit": generator,
            "unit_only_optimization_fails": n > 4}


def main():
    rng = random.Random(20261203)
    small_cases = [(3, 2), (7, 4), (7, -4), (11, 7), (11, -7)]
    while len(small_cases) < 45:
        c = rng.randint(2, 80)
        a = rng.randint(-c, c)
        disc = c * c - 2 * a * a
        if disc > 0 and 2 * c * c // disc <= 24:
            small_cases.append((c, a))
    enumerated, small_results = 0, []
    for c, a in small_cases:
        vector, certificate = quartic_svp(c, a)
        radius = 2 * c * c // (c * c - 2 * a * a)
        true_minimum = c
        for x in integer_ball(4, radius):
            if any(x):
                true_minimum = min(true_minimum, energy(quartic_gram(c, a), x))
                enumerated += 1
        assert certificate["lambda1_squared"] == true_minimum
        small_results.append({"c": c, "a": a, "vector": vector, **certificate})

    large_results = []
    for exponent in (1, 2, 8, 64, 512, 2048):
        for c0, a0 in ((1, 0), (5, 2), (7, -3)):
            c, a = c0, a0
            for _ in range(exponent):
                c, a = 3 * c + 4 * a, 2 * c + 3 * a
            vector, certificate = quartic_svp(c, a)
            assert certificate["lambda1_squared"] == c0
            large_results.append({"unit_exponent": exponent,
                                  "initial_reduced_c": c0, **certificate})

    descents = []
    for n in (4, 8, 16, 32, 64):
        for c, a in ((7, 4), (17, 12)):
            gram = lift_quartic_form(n, c, a)
            lower, indices, small_n = coefficient_descent(gram, n, 1)
            assert small_n == 4 and lower == quartic_gram(c, a)
            v, certificate = quartic_svp(c, a)
            full = [0] * n
            for i, z in zip(indices[0], v):
                full[i] = z
            assert energy(gram, full) == certificate["lambda1_squared"]
            descents.append({"degree_before": n, "degree_after": small_n,
                             "ring_rank_before": 1, "ring_rank_after": 1,
                             "orthogonal_copies": len(indices),
                             "lambda1_squared": certificate["lambda1_squared"],
                             "full_gram_identity_verified": True})

    # A full-support invariant form does not satisfy this descent criterion.
    gram = tuple(tuple((3 if i == j else 0)
                       + (1 if (i - j) % 16 in (1, 15) else 0)
                       - (2 if {i, j} == {0, 15} else 0)
                       for j in range(16)) for i in range(16))
    _, indices, small_n = coefficient_descent(gram, 16, 1)
    assert small_n == 16 and len(indices) == 1

    result = {"globally_enumerated_quartic_cases": small_results,
              "integer_vectors_enumerated": enumerated,
              "large_input_certificates": large_results,
              "unbounded_degree_descent_examples": descents,
              "ramified_nonunit_examples": [ramified_unit_gap(n) for n in (4, 8, 16, 32, 64)],
              "full_support_form_left_for_general_solver": True,
              "all_checks_passed": True,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"small_cases": len(small_results),
                      "integer_vectors_enumerated": enumerated,
                      "large_cases": len(large_results),
                      "max_input_bits": max(x["input_c_bits"] for x in large_results),
                      "descent_cases": len(descents), "all_checks_passed": True,
                      "results": str(target)}))


if __name__ == "__main__":
    main()
