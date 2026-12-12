"""Exact checks of binary generators for the full ramified affine shells.

All matrices, unit tests, coset tests and metric inequalities use rational
or integer arithmetic. This script does not optimize an affine shell.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import json

from integral_mixing import block, diagonal
from scalar_schur import (
    add, congruence, identity, matmul, matrix_vector, power, scale, shift_matrix,
)
from sunit_probe import determinant, multiplication_matrix


def ring_multiply(x, y):
    n = len(x)
    result = [0]*n
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            result[(i+j) % n] += (-1 if i+j >= n else 1)*a*b
    return tuple(result)


def binary_coefficients(n, j):
    result = tuple((-1)**s.bit_count() if s & j == s else 0 for s in range(n))
    expected = (1,)+(0,)*(n-1)
    for b in range(n.bit_length()-1):
        if j >> b & 1:
            factor = tuple(int(i == 0)-int(i == 2**b) for i in range(n))
            expected = ring_multiply(expected, factor)
    assert result == expected
    assert sum(z*z for z in result) == 2**j.bit_count()
    return result


@lru_cache(None)
def unit_table(n):
    # pi^-1 = (1+zeta+...+zeta^(n-1))/2.
    pi_inv = (F(1, 2),)*n
    inv_power = (1,)+(0,)*(n-1)
    result = []
    for j in range(n):
        a = binary_coefficients(n, j)
        u = ring_multiply(inv_power, a)
        assert all(F(z).denominator == 1 for z in u)
        u = tuple(map(int, u))
        assert abs(determinant(multiplication_matrix(u))) == 1
        assert sum(u) % 2 == 1
        pi_power = tuple((-1)**i*comb(j, i) if i <= j else 0 for i in range(n))
        assert ring_multiply(pi_power, u) == a
        result.append((a, u))
        inv_power = ring_multiply(inv_power, pi_inv)
    return tuple(result)


def evaluate(coefficients, powers):
    d = len(powers[0])
    return tuple(tuple(sum(c*p[i][j] for c, p in zip(coefficients, powers))
                       for j in range(d)) for i in range(d))


def psd(matrix):
    n = len(matrix)
    assert all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(n))
    remaining = [list(map(F, row)) for row in matrix]
    for i in range(n):
        pivot = remaining[i][i]
        assert pivot >= 0, "Negative rational LDL pivot"
        if pivot == 0:
            assert all(remaining[i][j] == 0 for j in range(i+1, n))
            continue
        for j in range(i+1, n):
            for k in range(j, n):
                remaining[j][k] -= remaining[i][j]*remaining[i][k]/pivot
                remaining[k][j] = remaining[j][k]
    return True


def check_case(name, g, j_action, n, ring_rank, delta, layers):
    d = len(g)
    assert d == n*ring_rank
    eye, zero = identity(d), scale(0, identity(d))
    powers = [eye]
    for _ in range(n):
        powers.append(matmul(powers[-1], j_action))
    assert powers[-1] == scale(-1, eye)
    pi = add(eye, scale(-1, j_action))
    pi_inverse = scale(F(1, 2), evaluate((1,)*n, powers))
    assert matmul(pi, pi_inverse) == eye
    assert any(F(a).denominator != 1 for a in matrix_vector(pi_inverse, delta))
    assert congruence(g, j_action) == g
    k = n.bit_length()-1
    records = []
    for layer in layers:
        a, u = unit_table(n)[layer]
        a_matrix, u_matrix = evaluate(a, powers), evaluate(u, powers)
        assert matmul(power(pi, layer), u_matrix) == a_matrix
        assert abs(determinant(u_matrix)) == 1
        assert abs(determinant(a_matrix)) == 2**(ring_rank*layer)
        difference = tuple(x-y for x, y in zip(matrix_vector(u_matrix, delta), delta))
        assert all(F(z).denominator == 1
                   for z in matrix_vector(pi_inverse, difference))
        transformed = congruence(g, a_matrix)
        assert congruence(transformed, j_action) == transformed
        assert psd(add(scale(n**(2*k), transformed), scale(-1, g)))
        assert psd(add(scale(n*n, g), scale(-1, transformed)))
        records.append({
            "input": name, "degree": n, "ring_rank": ring_rank,
            "layer": layer, "binary_support": 2**layer.bit_count(),
            "binary_coefficient_squared_norm": sum(x*x for x in a),
            "naive_coefficient_squared_norm": comb(2*layer, layer),
            "unit_change_of_layer_basis_verified": True,
            "same_primitive_coset_verified": True,
            "both_metric_inequalities_verified_by_rational_LDL": True,
        })
    return records


def main():
    records = []
    for n in (2, 4, 8, 16):
        records += check_case("standard", identity(n), shift_matrix(n), n, 1,
                              (1,)+(0,)*(n-1), range(n))
    from dyadic_counterexample import make_gram
    g, j = make_gram(), shift_matrix(16)
    records += check_case("norm_97", g, j, 16, 1, (1,)+(0,)*15, range(16))

    data = json.loads(Path(__file__).with_name("nonfree_class.json").read_text())
    records += check_case("nonfree_order_17", tuple(map(tuple, data["gram"])),
                          tuple(map(tuple, data["action"])), 32, 1,
                          tuple(data["norm_three_witness"]), (0, 1, 2, 3, 7, 15, 16, 17, 31))

    n = 4
    eye, z = identity(n), scale(0, identity(n))
    j2 = diagonal(shift_matrix(n), shift_matrix(n))
    shear = block(eye, add(eye, shift_matrix(n)), z, eye)
    records += check_case("rank_two_cross_terms", congruence(identity(2*n), shear),
                          j2, n, 2, (1,)+(0,)*(2*n-1), range(n))

    n, bits = 16, 160
    shear = [list(row) for row in identity(n)]
    shear[0][-1] = 2**bits
    shear = tuple(map(tuple, shear))
    shear_inv = [list(row) for row in identity(n)]
    shear_inv[0][-1] = -2**bits
    shear_inv = tuple(map(tuple, shear_inv))
    changed_action = matmul(shear_inv, matmul(j, shear))
    changed_delta = matrix_vector(shear_inv, (0,)*15+(1,))
    records += check_case("norm_97_basis_shear_160", congruence(g, shear),
                          changed_action, n, 1, changed_delta, (3, 15))

    output = {
        "all_checks_passed": True, "records": records,
        "checked_metric_layers": len(records),
        "arithmetic": "Exact integer/rational arithmetic throughout",
        "affine_optimizer_implemented": False,
        "universal_exact_svp_proved": False,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"all_checks_passed": True, "checked_metric_layers": len(records),
                      "nonfree_inputs_included": True, "arbitrary_basis_check_bits": bits}))


if __name__ == "__main__":
    main()
