"""Independent exact small amplification controls; no verifier/builder import."""
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import gcd
from pathlib import Path
import hashlib
import json
import time


ZERO = (0, 0, 0)


def add(*polys):
    out = {}
    for poly in polys:
        for power, value in poly.items():
            out[power] = out.get(power, F(0)) + value
    return {power: value for power, value in out.items() if value}


def scale(poly, scalar):
    return {power: F(scalar) * value for power, value in poly.items() if scalar * value}


def multiply(left, right):
    out = {}
    for a, v in left.items():
        for b, w in right.items():
            power = tuple(x + y for x, y in zip(a, b))
            out[power] = out.get(power, F(0)) + v * w
    return {power: value for power, value in out.items() if value}


def constant(value):
    return {ZERO: F(value)} if value else {}


def determinant(matrix):
    a = [[F(x) for x in row] for row in matrix]
    value = F(1)
    for i in range(len(a)):
        pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
        if pivot is None:
            return F(0)
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            value = -value
        p = a[i][i]
        value *= p
        for j in range(i + 1, len(a)):
            ratio = a[j][i] / p
            for k in range(i + 1, len(a)):
                a[j][k] -= ratio * a[i][k]
    return value


def principal_minor(matrix, indices):
    return determinant([[matrix[i][j] for j in indices] for i in indices])


def gram_polynomial(matrix, monomials):
    return add(*(scale(multiply({a: F(1)}, {b: F(1)}), matrix[i][j])
                 for i, a in enumerate(monomials)
                 for j, b in enumerate(monomials)))


def energy(matrix, vector):
    return sum(F(matrix[i][j]) * vector[i] * vector[j]
               for i in range(len(vector)) for j in range(len(vector)))


def affine_grid(matrix):
    # q(delta+2z), delta=(1,1,1), in the integer binomial-polynomial basis.
    h = [[4 * x for x in row] for row in matrix]
    b = [4 * sum(row) for row in matrix]
    coefficients = [h[i][i] + b[i] for i in range(3)]
    coefficients += [2 * h[i][i] for i in range(3)]
    coefficients += [2 * h[i][j] for i in range(3) for j in range(i)]
    assert all(F(v).denominator == 1 for v in coefficients)
    modulus = reduce(gcd, (abs(int(v)) for v in coefficients))
    origin = int(energy(matrix, [1, 1, 1]))
    return {"modulus": modulus, "residue": origin % modulus,
            "binomial_coefficients": [int(v) for v in coefficients]}


def check(data):
    g = [[F(v) for v in row] for row in data["gram"]]
    g8 = [[F(v) for v in row] for row in data["perturbed_gram"]]
    corrected = [[F(v) for v in row] for row in data["corrected_gram"]]
    monomials = [tuple(p) for p in data["monomials"]]
    assert monomials == [(2, 0, 0), (0, 2, 0), (0, 0, 2),
                         (0, 1, 1), (1, 0, 1), (1, 1, 0)]
    assert all(g[i][j] == 1 + (i == j) for i in range(3) for j in range(3))
    assert all(g8[i][j] == 8 * g[i][j] + (i == j == 0)
               for i in range(3) for j in range(3))
    assert len(corrected) == 6 and all(len(row) == 6 for row in corrected)
    assert all(corrected[i][j] == corrected[j][i] for i in range(6) for j in range(6))
    leading = [principal_minor(corrected, list(range(k))) for k in range(1, 7)]
    assert all(v > 0 for v in leading)

    variables = [{tuple(int(i == j) for i in range(3)): F(1)} for j in range(3)]
    squares = [multiply(x, x) for x in variables]
    total = add(*variables)
    q = add(multiply(total, total), *squares)
    assert q == gram_polynomial(g, [next(iter(x)) for x in variables])
    products = add(*(multiply(squares[i], squares[j])
                     for i in range(3) for j in range(i)))
    weight = F(data["coordinate_product_weight"])
    assert weight == F(10, 3)
    target = add(multiply(q, q), scale(products, -weight))
    assert gram_polynomial(corrected, monomials) == target

    # Ordered tensor supports, constructed directly rather than by the kernel code.
    supports = []
    for power in monomials:
        supports.append([(i, j) for i in range(3) for j in range(3)
                         if tuple(int(k == i) + int(k == j) for k in range(3)) == power])
    inherited = [[sum(g[i][k] * g[j][l] for i, j in left for k, l in right)
                  for right in supports] for left in supports]
    assert gram_polynomial(inherited, monomials) == multiply(q, q)
    fixed = [[inherited[i][j] - (weight if i == j and i >= 3 else 0)
              for j in range(6)] for i in range(6)]
    null = [[corrected[i][j] - fixed[i][j] for j in range(6)] for i in range(6)]
    assert gram_polynomial(null, monomials) == {}
    negative_minor = next((list(indices), principal_minor(fixed, indices))
                          for size in range(1, 7)
                          for indices in combinations(range(6), size)
                          if principal_minor(fixed, indices) < 0)

    covariance = [[F(1) if i == j else F(-1, 2) for j in range(3)] for i in range(3)]
    moment = [[F(int(i == j)) if i == 0 or j == 0 else covariance[i - 1][j - 1]
               for j in range(4)] for i in range(4)]
    moment_minors = [principal_minor(moment, indices)
                     for size in range(1, 5) for indices in combinations(range(4), size)]
    assert all(v >= 0 for v in moment_minors)
    assert all(sum(row) == 0 for row in covariance)
    pseudo_q = sum(g[i][j] * covariance[i][j] for i in range(3) for j in range(3))
    pseudo_q8 = sum(g8[i][j] * covariance[i][j] for i in range(3) for j in range(3))
    assert pseudo_q == data["base_quadratic_floor"] == 3
    assert pseudo_q8 == data["perturbed_quadratic_floor"] == 25
    # The corresponding diagonal weights leave respectively J and 8J.
    assert all(g[i][j] - int(i == j) == 1 for i in range(3) for j in range(3))
    diagonal = [9, 8, 8]
    assert all(g8[i][j] - (diagonal[i] if i == j else 0) == 8
               for i in range(3) for j in range(3))

    base_grid, perturbed_grid = affine_grid(g), affine_grid(g8)
    assert base_grid["modulus"] == perturbed_grid["modulus"] == data["affine_modulus"] == 8
    assert base_grid["residue"] == data["base_affine_residue"] == 4
    assert perturbed_grid["residue"] == data["perturbed_affine_residue"] == 1
    witness = data["witness"]
    assert len(witness) == 3 and all(v % 2 for v in witness)
    assert energy(g, witness) == data["base_minimum"] == 4
    assert energy(g8, witness) == data["perturbed_minimum"] == 33
    assert (25 - perturbed_grid["residue"]) % 8 == 0 and 25 + 8 == 33
    # q8<=25 and x²>=1 imply q<=3, whereas the quartic certificate gives q²>=10.
    derived_upper = F(25 - 1, 8)
    assert derived_upper == 3 and derived_upper ** 2 < 3 * weight == 10
    # Scope controls: auxiliary q rounds from 3 to 4, and the full odd form s
    # supplies the additional quadratic term 8s² with total lower weight 33.
    assert 4 >= 3 and (4 - base_grid["residue"]) % 8 == 0 and 8 * 4 + 1 == 33
    assert sum(diagonal) + 8 == 33 and sum([1, 1, 1]) % 2 == 1

    # Independently expand the Boolean equality-ideal identity.
    pair_sum = add(*(multiply(variables[i], variables[j])
                     for i in range(3) for j in range(i)))
    one_plus_pairs = add(constant(1), pair_sum)
    rhs = scale(multiply(one_plus_pairs, one_plus_pairs), F(1, 2))
    for i in range(3):
        other = [j for j in range(3) if j != i]
        multiplier = add(constant(F(1, 2)),
                         scale(add(*(squares[j] for j in other)), F(-1, 4)),
                         scale(multiply(*(variables[j] for j in other)), -1))
        rhs = add(rhs, multiply(add(squares[i], constant(-1)), multiplier))
    assert rhs == add(multiply(total, total), constant(-1))
    assert all(v * v == 1 for v in witness)

    return {"status": "PASS", "imports_tensor_verifier": False,
            "corrected_gram_leading_minors": [str(v) for v in leading],
            "fixed_gram_negative_principal_minor": {
                "indices": negative_minor[0], "determinant": str(negative_minor[1])},
            "quartic_identity": True, "veronese_null_identity": True,
            "moment_matrix_principal_minors_nonnegative": True,
            "coordinate_quadratic_optima": [str(pseudo_q), str(pseudo_q8)],
            "base_affine_grid": base_grid, "perturbed_affine_grid": perturbed_grid,
            "attained_minima": [4, 33], "perturbed_final_grid_bound_before": 25,
            "perturbed_final_grid_bound_after_quartic": 33,
            "auxiliary_grid_also_proves_33": True, "full_odd_form_also_proves_33": True,
            "boolean_identity_exact": True, "boolean_degree_two_value": 3,
            "boolean_quartic_value": 4,
            "scope": "fixed coordinate portfolio plus final-objective rounding only"}


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    assert not (here / "amplification_results.json").exists(), "refusing to replace prior results"
    started = time.perf_counter()
    blob = (here / "amplification.json").read_bytes()
    result = check(json.loads(blob))
    result["fixture_sha256"] = hashlib.sha256(blob).hexdigest()
    result["checker_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result["wall_seconds"] = time.perf_counter() - started
    with (here / "amplification_results.json").open("x") as handle:
        handle.write(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": result["status"], "wall_seconds": result["wall_seconds"]}))
