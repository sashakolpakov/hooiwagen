"""Search beyond I+B^T B for a failure of dyadic-unit reduction in degree 8.

Linear programming proposes metrics; any reported counterexample is rechecked
with integer energies, exact multiplication determinants, and an integer
Sylvester certificate giving a complete global enumeration bound. A failed
bounded search is not evidence for a universal theorem.
"""
from functools import reduce
from math import gcd
from pathlib import Path
import json

import numpy as np
from scipy.optimize import linprog

from ramified_filtration import integer_ball
from sunit_probe import determinant, multiplication_matrix, canonical


def main():
    n, radius = 8, 9
    candidates = np.array([x for x in integer_ball(n, radius) if any(x)], dtype=np.int64)
    basis = [np.eye(n, dtype=np.int64)]
    for h in range(1, n // 2):
        power = np.array(multiplication_matrix(tuple(int(i == h) for i in range(n))),
                         dtype=np.int64)
        basis.append(power + power.T)
    all_features = np.column_stack([((candidates @ f) * candidates).sum(axis=1) for f in basis])
    features, chosen = np.unique(all_features, axis=0, return_index=True)
    algebraic_norms = [abs(determinant(multiplication_matrix(candidates[i]))) for i in chosen]
    assert all(z > 0 for z in algebraic_norms)
    dyadic = np.array([z & (z - 1) == 0 for z in algebraic_norms])
    unit_features, other_features = features[dyadic], features[~dyadic]
    embedding_rows = np.array([[1] + [2 * np.cos(h * (2 * j + 1) * np.pi / n)
                                     for h in range(1, n // 2)] for j in range(n // 2)])
    # All dyadic-unit candidates cost >=1; the numerical spectral margin is
    # stronger than 1/radius. Exact certification is still mandatory below.
    lhs = -np.vstack((unit_features, embedding_rows))
    rhs = -np.r_[np.ones(len(unit_features)), np.full(len(embedding_rows), 1 / radius + 0.005)]
    counterexample, proposals, certified_metrics = None, 0, 0
    for objective in other_features:
        proposal = linprog(objective.astype(float), A_ub=lhs, b_ub=rhs,
                           bounds=[(1, 4)] + [(-4, 4)] * (n // 2 - 1), method="highs")
        proposals += 1
        if not proposal.success or proposal.fun >= 1 - 1e-5:
            continue
        coefficients = tuple(int(round(z * 10 ** 6)) for z in proposal.x)
        content = reduce(gcd, map(abs, coefficients))
        coefficients = tuple(z // content for z in coefficients)
        values = [sum(int(a) * b for a, b in zip(row, coefficients)) for row in features]
        dyadic_min = min(v for v, flag in zip(values, dyadic) if flag)
        minimum = min(values)
        if minimum >= dyadic_min:
            continue
        gram = tuple(tuple(sum(z * int(form[i, j]) for z, form in zip(coefficients, basis))
                           for j in range(n)) for i in range(n))
        # G >= (dyadic_min/radius) I proves every point outside this integer
        # ball has energy >dyadic_min, so omitted units cannot invalidate the gap.
        margin = tuple(tuple(radius * gram[i][j] - int(i == j) * dyadic_min
                             for j in range(n)) for i in range(n))
        minors = [determinant(tuple(tuple(margin[i][j] for j in range(k)) for i in range(k)))
                  for k in range(1, n + 1)]
        if dyadic_min <= 0 or not all(z > 0 for z in minors):
            continue
        certified_metrics += 1
        actual_values = [sum(int(a) * b for a, b in zip(row, coefficients))
                         for row in all_features]
        minimizing_points = [tuple(map(int, x)) for x, e in zip(candidates, actual_values)
                             if e == minimum]
        minimizing_orbits = sorted({canonical(x) for x in minimizing_points})
        minimizing_norms = [abs(determinant(multiplication_matrix(x))) for x in minimizing_orbits]
        assert all(z & (z - 1) != 0 for z in minimizing_norms)
        counterexample = {
            "gram_parameters": coefficients, "integral_gram": gram,
            "certified_global_lambda1_squared": minimum,
            "certified_global_minimum_over_dyadic_units": dyadic_min,
            "sylvester_matrix": "radius*G-dyadic_min*I",
            "positive_leading_principal_minors": [str(z) for z in minors],
            "all_minimizing_scalar_orbit_representatives": minimizing_orbits,
            "algebraic_norms_of_all_minimizing_orbits": minimizing_norms,
            "minimum_vector_count": len(minimizing_points),
        }
        break
    result = {"degree": n, "ring_rank": 1,
              "integer_ball_squared_radius": radius,
              "nonzero_candidate_count": int(len(candidates)),
              "distinct_autocorrelation_features": int(len(features)),
              "dyadic_unit_features": int(dyadic.sum()),
              "linear_programs_solved": proposals,
              "exactly_certified_metrics": certified_metrics,
              "counterexample": counterexample,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"linear_programs": proposals,
                      "counterexample_found": counterexample is not None,
                      "results": str(target)}))


if __name__ == "__main__":
    main()
