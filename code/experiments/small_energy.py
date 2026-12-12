"""Exact consistency checks for the prose proposition in SMALL_ENERGY.md.

The general algorithm in that note invokes Lenstra--Silverberg, which is
not implemented here. A bounded exact SVP enumeration supplies witnesses
only for these finite checks; it is not part of the claimed polynomial
recognition algorithm.
"""
from fractions import Fraction
from itertools import product
from pathlib import Path
import json

from exact_svp import enumerate_minimum, ldl
from ramified_filtration import divide_pi
from scalar_schur import (
    add, congruence, energy, identity, inverse, matmul, matrix_vector,
    power, scale, shift_matrix, transpose,
)
from sunit_probe import determinant, multiplication_matrix


def divide_power(x, exponent):
    n = len(x)
    for _ in range(exponent):
        x = divide_pi(x, n)
        if x is None:
            return None
    return x


def root_valuation(x):
    """Exact pi valuation of a nonzero norm-two coefficient vector."""
    n = len(x)
    valuation = 0
    while True:
        y = divide_pi(x, n)
        if y is None:
            return valuation
        x = y
        valuation += 1
        assert valuation <= n


def ramified_models():
    records = []
    for n in (2, 4, 8, 16, 32):
        j = shift_matrix(n)
        pi = add(identity(n), scale(-1, j))
        root_values = []
        for i in range(n):
            for k in range(i + 1, n):
                for a, b in product((-1, 1), repeat=2):
                    root = tuple((a if h == i else b if h == k else 0)
                                 for h in range(n))
                    root_values.append(root_valuation(root))
        assert max(root_values) == n // 2
        p = identity(n)
        for s in range(n // 2 + 1):
            if s:
                p = matmul(p, pi)
            g = congruence(identity(n), p)
            assert determinant(p) == 2 ** s and determinant(g) == 4 ** s
            if s == 0:
                x = (1,) + (0,) * (n - 1)
                minimum = 1
                expected_roots = 2 * n * (n - 1)
            else:
                e = 1 << (s - 1).bit_length()
                y = tuple(int(i == 0) - int(i == e) for i in range(n))
                x = divide_power(y, s)
                assert x is not None and matrix_vector(p, x) == y
                minimum = 2
                expected_roots = 2 * n * (n // e - 1)
            assert energy(g, x) == minimum
            count = sum(v >= s for v in root_values)
            assert count == expected_roots
            if s == n // 2:
                assert sum(v >= s + 1 for v in root_values) == 0
                twice_one = (2,) + (0,) * (n - 1)
                assert divide_power(twice_one, s + 1) is not None
            records.append({"degree": n, "ramified_exponent": s,
                            "minimum_from_integer_norm_argument": minimum,
                            "gram_determinant": str(4 ** s),
                            "norm_two_vector_count": count,
                            "explicit_shortest_vector_in_ideal_basis": x})
    return records


def explicit_isometry_certificate(g, minimum, witness):
    """Use an already enumerated short vector to audit the classification.

    This finite certificate search is not how the prose polynomial
    recognition algorithm obtains an unknown short vector.
    """
    n = len(g)
    det = determinant(g)
    s, remaining = 0, det
    while remaining > 1 and remaining % 4 == 0:
        s, remaining = s + 1, remaining // 4
    assert remaining == 1 and 0 <= s <= n // 2
    assert (s == 0) == (minimum == 1)
    j = shift_matrix(n)
    pi = add(identity(n), scale(-1, j))
    p = power(pi, s)
    pinv = inverse(p)
    w = multiplication_matrix(witness)
    winv = inverse(w)
    orbit_gram = congruence(g, w)
    if minimum == 1:
        candidates = [identity(n)]
    else:
        candidates = [add(identity(n), scale(sign, power(j, d)))
                      for d in range(1, n) for sign in (-1, 1)]
    for target in candidates:
        if congruence(identity(n), target) != orbit_gram:
            continue
        a = matmul(target, winv)
        coordinates = matmul(pinv, a)
        if not all(z.denominator == 1 for row in coordinates for z in row):
            continue
        coordinates = tuple(tuple(int(z) for z in row) for row in coordinates)
        if abs(determinant(coordinates)) != 1:
            continue
        assert congruence(identity(n), a) == g
        # a sends the input coefficient lattice onto pi^s R exactly.
        assert a == matmul(p, coordinates)
        assert all(z.denominator == 1 for row in a for z in row)
        integral_a = tuple(tuple(int(z) for z in row) for row in a)
        return {"ramified_exponent": s, "gram_determinant": str(det),
                "rational_isometry_verified": True,
                "ideal_image_verified_by_unimodular_matrix": True,
                "isometry_to_coefficient_space": integral_a,
                "image_unimodular_coordinates": coordinates,
                "enumerated_shortest_witness_for_this_audit": witness}
    raise AssertionError("No certificate for the proposed small-energy classification")


def bounded_metric_checks():
    summaries, certificates = [], []
    for n, diagonals, coefficients in (
            (2, range(1, 7), range(0, 1)),
            (4, range(1, 11), range(-6, 7)),
            (8, range(1, 7), range(-2, 3))):
        j = shift_matrix(n)
        basis = [add(power(j, d), transpose(power(j, d))) for d in range(1, n // 2)]
        tested, positive, small, nodes = 0, 0, 0, 0
        histogram = {}
        for c in diagonals:
            for coefficients_tuple in product(coefficients, repeat=len(basis)):
                tested += 1
                g = scale(c, identity(n))
                for z, b in zip(coefficients_tuple, basis):
                    g = add(g, scale(z, b))
                try:
                    ldl(g)
                except ValueError:
                    continue
                positive += 1
                minimum, minima, visited = enumerate_minimum(g, c, node_limit=100000)
                nodes += visited
                histogram[str(minimum)] = histogram.get(str(minimum), 0) + 1
                if minimum <= 2:
                    small += 1
                    certificate = explicit_isometry_certificate(g, minimum, minima[0])
                    certificates.append({"degree": n, "gram_parameters":
                                         [c] + list(coefficients_tuple),
                                         "minimum": minimum, **certificate})
        summaries.append({"degree": n, "parameter_tuples": tested,
                          "positive_forms_completely_enumerated": positive,
                          "small_energy_forms_with_exact_isometry_certificates": small,
                          "minimum_histogram": histogram,
                          "exact_enumeration_nodes": nodes})
    return summaries, certificates


def parity_checks():
    n = 8
    j = shift_matrix(n)
    basis = [add(power(j, d), transpose(power(j, d))) for d in range(1, n // 2)]
    checked = 0
    for c in range(5):
        for coefficients in product(range(-1, 2), repeat=3):
            g = scale(c, identity(n))
            for z, b in zip(coefficients, basis):
                g = add(g, scale(z, b))
            assert determinant(g) % 2 == c ** n % 2
            checked += 1
    hadamard = ((1, 1, 1, 1), (1, 1, -1, -1),
                (1, -1, 1, -1), (1, -1, -1, 1))
    half = scale(Fraction(1, 2), hadamard)
    assert congruence(identity(4), half) == identity(4)
    # Every column is in the same spinor coset of D4.
    first = tuple(row[0] for row in half)
    for column in zip(*half):
        difference = tuple(x - y for x, y in zip(column, first))
        assert all(z.denominator == 1 for z in difference)
        assert sum(difference) % 2 == 0
    return {"negacyclic_determinant_parities": checked,
            "D4_spinor_orthonormal_basis_checked": True}


def main():
    models = ramified_models()
    summaries, certificates = bounded_metric_checks()
    result = {"ramified_models": models,
              "bounded_metric_checks": summaries,
              "bounded_metric_isometry_certificates": certificates,
              "local_parity_checks": parity_checks(),
              "all_checks_passed": True,
              "lenstra_silverberg_algorithm_implemented": False,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"all_checks_passed": True, "ramified_models": len(models),
                      "bounded_metrics": summaries,
                      "results": str(target)}))


if __name__ == "__main__":
    main()
