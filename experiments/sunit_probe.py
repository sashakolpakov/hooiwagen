"""Exact finite probe of a possible dyadic-unit extension of quartic reduction.

For G=I+B^T B in degree eight, a complete integer ball contains all shortest
vectors. Multiplication determinants test whether a shortest element is a
{1+zeta}-unit (equivalently its algebraic norm is a power of two).
The finite family explored here is explicitly bounded and is not a theorem for
all forms. All energy and determinant comparisons use exact integers.
"""
from pathlib import Path
import json

from ramified_filtration import integer_ball, shift, gram_from_operator


def determinant(a):
    a = [list(map(int, row)) for row in a]
    previous, sign, d = 1, 1, len(a)
    for k in range(d - 1):
        if a[k][k] == 0:
            row = next((i for i in range(k + 1, d) if a[i][k]), None)
            if row is None:
                return 0
            a[k], a[row] = a[row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, d):
            for j in range(k + 1, d):
                value = a[i][j] * pivot - a[i][k] * a[k][j]
                assert value % previous == 0
                a[i][j] = value // previous
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def multiplication_matrix(x):
    columns = [tuple(map(int, x))]
    for _ in range(len(x) - 1):
        columns.append(shift(columns[-1], len(x)))
    return tuple(tuple(columns[j][i] for j in range(len(x))) for i in range(len(x)))


def canonical(x):
    orbit, y = [], tuple(map(int, x))
    for _ in range(2 * len(y)):
        orbit.append(y)
        y = shift(y, len(y))
    return min(orbit)


def main():
    import numpy as np

    n = 8
    candidates = np.array([x for x in integer_ball(n, 9) if any(x)], dtype=np.int64)
    norms = (candidates * candidates).sum(axis=1)
    correlations, power = [], candidates.copy()
    for _ in range(1, n // 2):
        power = np.column_stack((-power[:, -1], power[:, :-1]))
        correlations.append((power * candidates).sum(axis=1))
    features = np.column_stack((norms, *(2 * c for c in correlations)))
    assert int(np.abs(features).max()) <= 18
    coefficient_basis = [np.eye(n, dtype=np.int64)]
    for h in range(1, n // 2):
        power_matrix = np.array(multiplication_matrix(tuple(int(i == h) for i in range(n))),
                                dtype=np.int64)
        coefficient_basis.append(power_matrix + power_matrix.T)
    assert np.array_equal(features, np.column_stack([
        ((candidates @ form) * candidates).sum(axis=1) for form in coefficient_basis]))
    # All norm<=8 operator polynomials, including every ternary polynomial
    # and some coefficients of magnitude two. Duplicate Gram forms are
    # skipped; no restriction is imposed on the norm of a minimizing vector.
    seen, norm_cache, tested, counterexample = set(), {}, 0, None
    for operator_poly in integer_ball(n, 8):
        operator = multiplication_matrix(operator_poly)
        gram = gram_from_operator(operator)
        parameters = (gram[0][0], *(gram[0][h] for h in range(1, n // 2)))
        assert max(map(abs, parameters)) <= 9
        assert np.array_equal(np.array(gram, dtype=np.int64), sum(
            z * form for z, form in zip(parameters, coefficient_basis)))
        if parameters in seen:
            continue
        seen.add(parameters)
        values = features @ np.array(parameters, dtype=np.int64)
        minimum = int(values.min())
        assert minimum <= parameters[0]
        minima = candidates[values == minimum]
        orbits = sorted({canonical(x) for x in minima})
        tested += 1
        orbit_norms = []
        for x in orbits:
            if x not in norm_cache:
                norm_cache[x] = abs(determinant(multiplication_matrix(x)))
            norm = norm_cache[x]
            assert norm > 0
            orbit_norms.append(norm)
        if not any(z & (z - 1) == 0 for z in orbit_norms):
            counterexample = {
                "operator_polynomial_coefficients": operator_poly,
                "gram_parameters": parameters,
                "integral_gram": gram,
                "certified_lambda1_squared": minimum,
                "all_minimizing_scalar_orbit_representatives": orbits,
                "algebraic_norms_of_minimizers": orbit_norms,
                "minimum_vector_count": int(len(minima)),
                "all_minimizers_fail_dyadic_unit_norm_criterion": True,
            }
            break
    result = {"degree": n, "ring_rank": 1,
              "operator_coefficient_norm_squared_bound": 8,
              "global_enumeration_coefficient_norm_squared_bound": 9,
              "nonzero_candidate_vectors": int(len(candidates)),
              "distinct_forms_tested": tested,
              "all_energy_comparisons_are_exact_int64": True,
              "int64_range_safe_from_explicit_small_bounds": True,
              "multiplication_determinants_are_exact_unbounded_integers": True,
              "counterexample": counterexample,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"forms_tested": tested, "counterexample_found": counterexample is not None,
                      "results": str(target)}))


if __name__ == "__main__":
    main()
