"""Exact matrix checks for INTEGRAL_MIXING.md.

The field-norm inequality has a mathematical proof for every degree.
These checks verify the coefficient matrices, indices, transported
energies, and finite uniform acceptance on representative input metrics.
They are not a lower bound for arbitrary quantum algorithms.
"""
from fractions import Fraction
from pathlib import Path
import json

from correlation_search import relative_norm
from scalar_schur import (
    add, congruence, identity, matmul, power, scale, shift_matrix, transpose,
)
from sunit_probe import determinant, multiplication_matrix


def block(a, b, c, d):
    return tuple(tuple(x)+tuple(y) for x, y in zip(a, b)) + \
        tuple(tuple(x)+tuple(y) for x, y in zip(c, d))


def diagonal(a, b):
    zero_a = tuple((0,)*len(b) for _ in a)
    zero_b = tuple((0,)*len(a) for _ in b)
    return block(a, zero_a, zero_b, b)


def conjugate(a):
    return (a[0],) + tuple(-z for z in reversed(a[1:]))


def evaluate_scalar(j, coefficients):
    result, eye = scale(0, j), identity(len(j))
    for coefficient in reversed(coefficients):
        result = add(matmul(result, j), scale(coefficient, eye))
    return result


def rank_mod_two(matrix):
    rows = [sum((int(z) % 2) << k for k, z in enumerate(row)) for row in matrix]
    pivot_row = 0
    for column in range(len(matrix[0])):
        pivot = next((i for i in range(pivot_row, len(rows))
                      if (rows[i] >> column) & 1), None)
        if pivot is None:
            continue
        rows[pivot], rows[pivot_row] = rows[pivot_row], rows[pivot]
        for i in range(len(rows)):
            if i != pivot_row and ((rows[i] >> column) & 1):
                rows[i] ^= rows[pivot_row]
        pivot_row += 1
    return pivot_row


def check(g, j, n, ring_rank, a, b, name):
    dimension = n*ring_rank
    assert len(g) == len(j) == dimension
    assert any(a) and any(b)
    assert power(j, n) == scale(-1, identity(dimension))
    assert congruence(g, j) == g
    na, nb = relative_norm(a), relative_norm(b)
    c = tuple(x+y for x, y in zip(na, nb))
    norm_a = determinant(multiplication_matrix(a))
    norm_b = determinant(multiplication_matrix(b))
    norm_c = determinant(multiplication_matrix(c))
    assert norm_a > 0 and norm_b > 0
    assert norm_c >= 2**n * norm_a*norm_b
    ma, mb = evaluate_scalar(j, a), evaluate_scalar(j, b)
    mabar, mbbar = evaluate_scalar(j, conjugate(a)), evaluate_scalar(j, conjugate(b))
    mixer = block(ma, mb, scale(-1, mbbar), mabar)
    index = abs(determinant(mixer))
    assert index == norm_c**ring_rank >= 2**dimension
    transported = matmul(g, evaluate_scalar(j, c))
    assert transported == transpose(transported)
    assert congruence(diagonal(g, g), mixer) == diagonal(transported, transported)
    record = {"name": name, "field_degree": n, "ring_rank": ring_rank,
              "dimension_of_each_input": dimension,
              "a": a, "b": b, "multiplier": c,
              "norm_a": str(norm_a), "norm_b": str(norm_b),
              "norm_multiplier": str(norm_c), "image_index": str(index),
              "index_lower_bound": str(2**dimension),
              "energy_transport_identity_verified": True}
    if c == (2,)+(0,)*(n-1):
        # Here A* A = 2I, so 2L^2 is contained in A L^2. Uniform
        # membership modulo 2 has exactly the reciprocal-index probability.
        dual = block(mabar, scale(-1, mb), mbbar, ma)
        assert matmul(dual, mixer) == scale(2, identity(2*dimension))
        rank = rank_mod_two(mixer)
        assert rank == dimension
        accepted = 2**rank
        total = 2**(2*dimension)
        assert Fraction(accepted, total) == Fraction(1, index)
        record.update({"finite_modulus": 2, "image_rank_mod_two": rank,
                       "uniform_accepted_residues": str(accepted),
                       "uniform_total_residues": str(total),
                       "uniform_acceptance_exactly_reciprocal_index": True})
    return record


def main():
    records = []
    for n in (2, 4, 8, 16):
        one, zeta = (1,)+(0,)*(n-1), (0, 1)+(0,)*(n-2)
        plus, minus = (1, 1)+(0,)*(n-2), (1, -1)+(0,)*(n-2)
        unit = (0,)+(1,)*(n-1)
        unit_inverse = (0,)+tuple((-1)**i for i in range(1, n))
        pairs = ((one, one), (one, zeta), (one, plus),
                 (plus, minus), (minus, minus), (unit, unit_inverse))
        for a, b in pairs:
            records.append(check(identity(n), shift_matrix(n), n, 1, a, b,
                                 "standard_coefficient_metric"))

    from dyadic_counterexample import make_gram
    n = 16
    records.append(check(make_gram(), shift_matrix(n), n, 1,
                         (1,)+(0,)*(n-1), (0, 1)+(0,)*(n-2),
                         "norm_97_metric"))

    n = 8
    j = diagonal(shift_matrix(n), shift_matrix(n))
    eye, zero = identity(n), scale(0, identity(n))
    shear = block(eye, add(eye, shift_matrix(n)), zero, eye)
    g = congruence(identity(2*n), shear)
    records.append(check(g, j, n, 2, (1,)+(0,)*(n-1),
                         (0, 1)+(0,)*(n-2), "rank_two_cross_terms"))

    data = json.loads(Path(__file__).with_name("nonfree_class.json").read_text())
    n = data["field_degree"]
    records.append(check(tuple(map(tuple, data["gram"])),
                         tuple(map(tuple, data["action"])), n, 1,
                         (1,)+(0,)*(n-1), (0, 1)+(0,)*(n-2),
                         "nonfree_order_17_ideal"))

    result = {"records": records, "cases": len(records), "all_checks_passed": True,
              "arithmetic": "unbounded integers and exact rational comparisons",
              "scope": "integral two-copy scalar conformal mixers",
              "lower_bound_for_arbitrary_quantum_svp": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"all_checks_passed": True, "cases": len(records),
                      "largest_input_dimension": max(r["dimension_of_each_input"]
                                                     for r in records)}))


if __name__ == "__main__":
    main()
