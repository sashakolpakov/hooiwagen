"""Exact prime-17 scalar descent certificates in the zeta_16 subfield.

The polynomial norm identity is metric independent. Tests instantiate it with
arbitrary nonorthogonal integral bases, invariant cross terms, module ranks one
and two, and growing field degree. This preprocessing is not a full SVP solver.
"""
from pathlib import Path
import json
import random

from ramified_filtration import shift, matrix_vector, random_module_operator
from sunit_probe import determinant, multiplication_matrix


A = (1, 1, 0, 1, 0, 0, 0, 0)
A_INV_NUM = (7, -4, -5, -2, 6, -1, 3, -9)
COMPARISONS = (
    (1, 0, 1, 0, 0, 0, -1, 0),
    (1, 0, 0, 0, -1, -1, -1, -1),
    (0, -1, 0, 0, -1, 0, 0, 0),
    (1, 0, 0, 0, 0, 0, 0, 0),
)
INVERSES = (
    (-1, 0, 1, 0, 0, 0, -1, 0),
    (0, 0, 1, 0, 0, -1, 0, 1),
    (-1, -1, 1, 1, 1, -1, -1, 1),
    (1, 0, 0, 0, 0, 0, 0, 0),
)
DENOMINATORS = (1, 1, 2, 1)
WEIGHTS = (1, 2, 4, 3)
ONE = (1, 0, 0, 0, 0, 0, 0, 0)


def multiply(x, y):
    out = [0] * 8
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[(i + j) % 8] += a * b * (1 if i + j < 8 else -1)
    return tuple(out)


def conjugate(x):
    return (x[0],) + tuple(-x[8 - i] for i in range(1, 8))


def galois(x, g):
    out = [0] * 8
    for i, a in enumerate(x):
        exponent = i * g % 16
        out[exponent % 8] += a * (1 if exponent < 8 else -1)
    return tuple(out)


def scale(x, d):
    return tuple(d * a for a in x)


def eval_vector(p, scalar, y):
    result = [0] * len(y)
    orbit = y
    for coefficient in p:
        result = [a + coefficient * b for a, b in zip(result, orbit)]
        orbit = scalar(orbit)
    return tuple(result)


def certificate():
    assert multiply(A, A_INV_NUM) == scale(ONE, 17)
    assert abs(determinant(multiplication_matrix(A))) == 17
    for p, inv, d in zip(COMPARISONS, INVERSES, DENOMINATORS):
        assert multiply(p, inv) == scale(ONE, d)
        assert abs(determinant(multiplication_matrix(p))) in (1, 2)
    lhs = scale(multiply(A, conjugate(A)), 8)
    rhs = tuple(sum(w * multiply(p, conjugate(p))[i]
                    for w, p in zip(WEIGHTS, COMPARISONS)) for i in range(8))
    assert lhs == rhs
    return {"divisor": A, "inverse_numerator": A_INV_NUM,
            "algebraic_norm": 17, "comparisons": COMPARISONS,
            "comparison_inverse_numerators": INVERSES,
            "comparison_inverse_denominators": DENOMINATORS,
            "weights": WEIGHTS, "energy_multiplier": 8,
            "weight_sum": sum(WEIGHTS),
            "norm_polynomial_identity": lhs,
            "all_integer_polynomial_identities_verified": True}


def divide(scalar, x, g):
    numerator = eval_vector(galois(A_INV_NUM, g), scalar, x)
    if any(z % 17 for z in numerator):
        return None
    y = tuple(z // 17 for z in numerator)
    assert eval_vector(galois(A, g), scalar, y) == x
    return y


def normalize(scalar, q, x):
    """Apply the proved scalar rule until all eight divisor tests fail."""
    assert any(x) and q(x) > 0
    initial_energy, history = q(x), []
    while True:
        for g in range(1, 16, 2):
            y = divide(scalar, x, g)
            if y is None:
                continue
            candidates = [eval_vector(galois(p, g), scalar, y) for p in COMPARISONS]
            assert all(any(v) for v in candidates)
            new = min(candidates, key=q)
            before, after = q(x), q(new)
            assert 0 < after < before and 5 * after <= 4 * before
            history.append({"odd_power": g, "energy_before": before, "energy_after": after})
            x = new
            assert len(history) <= 4 * initial_energy.bit_length()
            break
        else:
            return x, history


def check_case(n, r):
    rng = random.Random(20261204 + n + r)
    d = n * r
    shears = ((0, d - 1, 3), (d - 1, 1, -2), (1, 0, 1))
    def change(x):
        x = list(x)
        for i, j, c in shears:
            x[i] += c * x[j]
        return tuple(x)
    def change_inverse(x):
        x = list(x)
        for i, j, c in reversed(shears):
            x[i] -= c * x[j]
        return tuple(x)
    operator = random_module_operator(n, r, rng)
    def scalar(x):
        x = change(x)
        for _ in range(n // 8):
            x = shift(x, n)
        return change_inverse(x)
    def q(x):
        x = change(x)
        bx = matrix_vector(operator, x)
        return sum(a * a for a in x) + sum(a * a for a in bx)
    divisions, descents, recovery_checks = 0, 0, 0
    for trial in range(6):
        y = tuple(rng.randint(-2, 2) for _ in range(d))
        assert any(y)
        assert change_inverse(change(y)) == y
        z = y
        for _ in range(8):
            z = scalar(z)
        assert z == tuple(-a for a in y)
        assert q(scalar(y)) == q(y)
        for g in range(1, 16, 2):
            a, inv = galois(A, g), galois(A_INV_NUM, g)
            x = eval_vector(a, scalar, y)
            numerator = eval_vector(inv, scalar, x)
            assert all(z % 17 == 0 for z in numerator)
            assert tuple(z // 17 for z in numerator) == y
            divisions += 1
            outputs = [eval_vector(galois(p, g), scalar, y) for p in COMPARISONS]
            assert all(any(w) for w in outputs)
            energies = [q(w) for w in outputs]
            assert 8 * q(x) == sum(w * e for w, e in zip(WEIGHTS, energies))
            assert 5 * min(energies) <= 4 * q(x)
            assert min(energies) < q(x)
            descents += 1
            # An arbitrary point may or may not be divisible. The inverse
            # numerator is an exact membership test in either case.
            numerator = eval_vector(inv, scalar, y)
            if all(z % 17 == 0 for z in numerator):
                recovered = tuple(z // 17 for z in numerator)
                assert eval_vector(a, scalar, recovered) == y
            recovery_checks += 1
    # Exercise repeated normalization on a vector with three forced factors.
    x = y
    for _ in range(3):
        x = eval_vector(A, scalar, x)
    result, history = normalize(scalar, q, x)
    assert len(history) >= 3
    assert all(divide(scalar, result, g) is None for g in range(1, 16, 2))
    return {"field_degree": n, "ring_rank": r, "dimension": d,
            "basis_is_nonorthogonal": True, "metric_has_module_cross_terms": r > 1,
            "verified_divisions": divisions, "verified_strict_descents": descents,
            "arbitrary_point_membership_checks": recovery_checks,
            "normalization_chain": history,
            "normalizer_output_passes_all_eight_divisor_tests": True}


def main():
    cert = certificate()
    cases = [check_case(n, r) for n in (8, 16, 32, 64) for r in (1, 2)]
    result = {"certificate": cert, "cases": cases, "all_checks_passed": True,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"cases": len(cases),
                      "strict_descents": sum(c["verified_strict_descents"] for c in cases),
                      "all_checks_passed": True, "results": str(target)}))


if __name__ == "__main__":
    main()
