"""Exact algebraic checks for CORRELATION_ROUTE.md.

This checks the cyclic quotient, orbit Gram matrices, and the norm-97
reconstruction. It does not implement Green--Sanders, ideal allocation
search, or Lenstra--Silverberg, and is not a quasipolynomial SVP solver.
"""
from fractions import Fraction
from pathlib import Path
import json
import random

from dyadic_counterexample import make_gram
from exact_svp import enumerate_minimum, ldl
from ramified_filtration import gram_from_operator, random_module_operator, shift
from scalar_schur import (
    add, congruence, energy, identity, inverse, matmul, matrix_vector,
    power, scale, shift_matrix, transpose,
)
from sunit_probe import determinant, multiplication_matrix


def pairing(g, x, y):
    return sum(a * b for a, b in zip(x, matrix_vector(g, y)))


def orbit_data(g, v, n):
    full_orbit, x = [], v
    for _ in range(2 * n):
        full_orbit.append(x)
        x = shift(x, n)
    assert x == v
    f = tuple(pairing(g, v, x) for x in full_orbit)
    assert all(f[a + n] == -f[a] for a in range(n))
    assert all(f[-a % (2 * n)] == f[a] for a in range(2 * n))
    columns = full_orbit[:n]
    orbit_matrix = tuple(zip(*columns))
    gram = congruence(g, orbit_matrix)
    sigma = f[:n]
    assert gram == multiplication_matrix(sigma)
    ldl(gram)  # Exact positivity of the odd-character spectrum.
    assert sum(abs(z) for z in f) == 2 * sum(abs(z) for z in sigma)
    assert energy(g, v) == sigma[0]
    return sigma, gram


def quotient_checks():
    killed, singletons = 0, 0
    for n in (2, 4, 8, 16, 32):
        step = 1
        while step <= n:
            for a in range(step):
                indicator = tuple(int((x - a) % step == 0) for x in range(2 * n))
                assert all(indicator[x] == indicator[(x + n) % (2 * n)]
                           for x in range(2 * n))
                killed += 1
            step *= 2
        for a in range(2 * n):
            delta = tuple(int(x == a) for x in range(2 * n))
            anti = tuple(Fraction(delta[x] - delta[(x + n) % (2 * n)], 2)
                         for x in range(2 * n))
            assert sum(abs(z) for z in anti) == 1
            singletons += 1
    return {"nontrivial_subgroup_cosets_annihilated": killed,
            "singleton_antisymmetrizer_norms_checked": singletons}


def orbit_checks():
    rng = random.Random(20261130)
    records = []
    for n in (4, 8, 16):
        for r in (1, 2):
            operator = random_module_operator(n, r, rng)
            g = gram_from_operator(operator)
            for v in ((1,) + (0,) * (n * r - 1),
                      tuple(rng.choice((-1, 0, 1)) for _ in range(n * r))):
                assert any(v)
                sigma, _ = orbit_data(g, v, n)
                records.append({"degree": n, "ring_rank": r,
                                "energy": sigma[0],
                                "correlation_coefficient_l1": sum(abs(z) for z in sigma),
                                "positive_orbit_gram_identity_verified": True})
    return records


def norm97():
    n = 16
    j = shift_matrix(n)
    g = make_gram()
    a = (1, -1, 0, 1) + (0,) * 12
    b = (1, 0, -1, 1) + (0,) * 12
    am, bm = multiplication_matrix(a), multiplication_matrix(b)
    assert bm == matmul(power(j, 3), transpose(am))
    assert determinant(am) == determinant(bm) == 97
    norm = matmul(am, transpose(am))
    assert norm == matmul(bm, transpose(bm))
    sigma, orbit_gram = orbit_data(g, a, n)
    assert sigma == (10, -1, 0, -1, -1, -1, 2, -1,
                     0, 1, -2, 1, 1, 1, 0, 1)
    assert orbit_data(g, b, n)[0] == sigma
    assert matmul(inverse(g), orbit_gram) == norm
    assert determinant(norm) == 97 ** 2
    assert determinant(orbit_gram) == determinant(g) * 97 ** 2
    # alpha R and beta R are exactly the two norm-97 evaluation ideals:
    # containment is checked columnwise; equal index makes it equality.
    ideals = []
    for root, matrix in ((46, am), (19, bm)):
        powers = [pow(root, k, 97) for k in range(n)]
        assert all(sum(powers[k] * matrix[k][col] for k in range(n)) % 97 == 0
                   for col in range(n))
        basis = tuple(tuple(97 if i == col == 0 else
                            -powers[col] if i == 0 else int(i == col)
                            for col in range(n)) for i in range(n))
        assert determinant(basis) == 97
        coordinates = matmul(inverse(basis), matrix)
        assert all(z.denominator == 1 for row in coordinates for z in row)
        coordinates = tuple(tuple(int(z) for z in row) for row in coordinates)
        assert abs(determinant(coordinates)) == 1
        ideals.append({"evaluation_root": root, "ideal_index": 97,
                       "generator_image_equality_verified": True})
    assert 19 * 46 % 97 == 1
    vectors = set()
    for v in (a, b):
        for _ in range(2 * n):
            assert energy(g, v) == 10 and sum(v) % 2
            vectors.add(v)
            v = shift(v, n)
    assert len(vectors) == 64
    return {"degree": n, "candidate_sigma": sigma,
            "candidate_sigma_coefficient_l1": sum(abs(z) for z in sigma),
            "gram_determinant": str(determinant(g)),
            "candidate_norm": str(determinant(orbit_gram)),
            "residual_ideal_norm": 97 ** 2,
            "relative_norm_polynomial": tuple(row[0] for row in norm),
            "conjugate_prime_ideal_checks": ideals,
            "ideal_allocations_for_this_candidate": 2,
            "reconstructed_primitive_vectors_in_two_scalar_orbits": 64,
            "global_minimum_proof_source": "Existing dyadic counterexample certificate"}


def energy_three():
    n = 16
    j = shift_matrix(n)
    coefficients = (-1, -1, 1, 0, -1, 1, 0)
    g = scale(3, identity(n))
    for a, c in enumerate(coefficients, 1):
        g = add(g, scale(c, add(power(j, a), transpose(power(j, a)))))
    minimum, vectors, nodes = enumerate_minimum(g, 3, node_limit=100000)
    assert minimum == 3
    v = (1,) + (0,) * (n - 1)
    sigma, _ = orbit_data(g, v, n)
    assert sum(abs(z) for z in sigma) == 13
    assert sum(1 for z in coefficients if z) == 5
    kernel_witness = (1, 1) + (0,) * (n - 2)
    assert energy(g, kernel_witness) == 4
    return {"degree": n, "ring_rank": 1, "gram_parameters": (3,) + coefficients,
            "exact_minimum": minimum, "minimum_vectors": len(vectors),
            "exact_enumeration_nodes": nodes,
            "kernel_minimum_from_even_energy_and_witness": 4,
            "primitive_bound_three_promise_holds": True,
            "nonzero_off_diagonal_correlation_pairs": 5,
            "correlation_polynomial_l1": 13,
            "sum_of_integral_hermitian_squares_l1_upper_bound_if_it_existed": 9}


def main():
    result = {"cyclic_quotient": quotient_checks(),
              "orbit_gram_checks": orbit_checks(),
              "norm97_reconstruction": norm97(),
              "energy_three_example": energy_three(),
              "all_checks_passed": True,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"all_checks_passed": True,
                      "orbit_cases": len(result["orbit_gram_checks"]),
                      "cyclic_quotient": result["cyclic_quotient"],
                      "norm97_allocations": result["norm97_reconstruction"][
                          "ideal_allocations_for_this_candidate"],
                      "results": str(target)}))


if __name__ == "__main__":
    main()
