"""Adversarial search for a failure of dyadic-unit exact-SVP reduction.

Linear programs choose an invariant metric favoring a specified non-dyadic
element against the known dyadic elements. A complete exact SVP enumeration
then supplies new dyadic cuts, or a counterexample with all minimum vectors.
Numerical LP infeasibility is not interpreted as a theorem. PARI supplies only
the proposed basis and upper bound used by the rational exact enumerator.
"""
from functools import reduce
from itertools import combinations, product
from math import gcd
from pathlib import Path
import json
import random
import subprocess

import numpy as np
from scipy.optimize import linprog

from exact_svp import solve, ldl, NodeLimit
from sunit_probe import determinant, multiplication_matrix, canonical


def features(x):
    n = len(x)
    result = [sum(z * z for z in x)]
    y = tuple(x)
    for _ in range(1, n // 2):
        y = (-y[-1],) + y[:-1]
        result.append(2 * sum(a * b for a, b in zip(x, y)))
    return tuple(result)


def gram(coefficients):
    n = 2 * len(coefficients)
    g = [[int(i == j) * coefficients[0] for j in range(n)] for i in range(n)]
    for h, c in enumerate(coefficients[1:], 1):
        t = multiplication_matrix(tuple(int(i == h) for i in range(n)))
        for i in range(n):
            for j in range(n):
                g[i][j] += c * (t[i][j] + t[j][i])
    return tuple(tuple(row) for row in g)


def integral_metric(real_coefficients):
    coefficients = tuple(int(round(10 ** 10 * c)) for c in real_coefficients)
    content = reduce(gcd, map(abs, coefficients))
    coefficients = tuple(c // content for c in coefficients)
    g = gram(coefficients)
    ldl(g)
    return g, coefficients


def main():
    n, rng = 16, random.Random(20261206)
    angles = (2 * np.arange(n // 2) + 1) * np.pi / n
    eigen_rows = np.column_stack((np.ones(n // 2),
                                 *(2 * np.cos(h * angles) for h in range(1, n // 2))))
    dyadic = {features((1,) + (0,) * (n - 1))}
    # Cyclotomic units (1-z^a)/(1-z), a odd, and elementary dyadic elements.
    for a in range(1, n, 2):
        for power in range(1, 2 * n, 2):
            x = [0] * n
            for i in range(a):
                q, r = divmod(i * power, n)
                x[r] += (-1) ** q
            assert abs(determinant(multiplication_matrix(x))) == 1
            dyadic.add(features(x))
    for h in range(1, n):
        for sign in (-1, 1):
            x = tuple(int(i == 0) + sign * int(i == h) for i in range(n))
            norm = abs(determinant(multiplication_matrix(x)))
            assert norm and norm & (norm - 1) == 0
            dyadic.add(features(x))
    candidates = {}
    for i, j in combinations(range(1, n), 2):
        for a, b in product((-1, 1), repeat=2):
            x = tuple(int(t == 0) + a * int(t == i) + b * int(t == j) for t in range(n))
            norm = abs(determinant(multiplication_matrix(x)))
            if norm & (norm - 1):
                candidates.setdefault(features(x), (x, norm))
    targets = list(candidates.values())
    rng.shuffle(targets)
    records, counterexample = [], None
    for target_index, (x, norm) in enumerate(targets[:60]):
        status, iterations = "iteration_limit", 0
        for iteration in range(80):
            iterations = iteration + 1
            cuts = sorted(dyadic)
            lhs = np.column_stack((-np.array(cuts, dtype=float), np.ones(len(cuts))))
            lhs = np.vstack((lhs, np.column_stack((-eigen_rows, np.zeros(n // 2)))))
            rhs = np.r_[-np.ones(len(cuts)), -np.full(n // 2, 1e-7)]
            proposal = linprog(np.r_[np.zeros(n // 2), -1.], A_ub=lhs, b_ub=rhs,
                               A_eq=[features(x) + (0,)], b_eq=[1.],
                               bounds=[(None, None)] * (n // 2) + [(0, None)],
                               method="highs")
            if not proposal.success or proposal.x[-1] < 1e-6:
                status = "no_separating_metric_found_numerically"
                break
            try:
                g, coefficients = integral_metric(proposal.x[:-1])
                result = solve(g, node_limit=300000)
            except (NodeLimit, RuntimeError, ValueError, subprocess.TimeoutExpired) as exc:
                status = "enumeration_inconclusive: " + str(exc)
                break
            orbits = sorted({canonical(v) for v in result["minima"]})
            norms = [abs(determinant(multiplication_matrix(v))) for v in orbits]
            assert all(z > 0 for z in norms)
            new_cuts = {features(v) for v, z in zip(orbits, norms) if z & (z - 1) == 0}
            if not new_cuts:
                status = "counterexample"
                counterexample = {"degree": n, "ring_rank": 1, "integral_gram": g,
                                  "gram_parameters": coefficients, **result,
                                  "all_minimizing_scalar_orbits": orbits,
                                  "algebraic_norms_of_all_minimizing_orbits": norms,
                                  "chosen_target": x, "chosen_target_norm": norm}
                break
            if new_cuts <= dyadic:
                status = "rounding_or_numerical_stall"
                break
            dyadic.update(new_cuts)
        records.append({"target_index": target_index, "target": x,
                        "target_algebraic_norm": norm, "iterations": iterations,
                        "dyadic_cuts": len(dyadic), "status": status})
        print(json.dumps(records[-1]), flush=True)
        if counterexample:
            break
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps({"degree": n, "trials": records,
                                 "counterexample": counterexample,
                                 "no_counterexample_is_not_a_coverage_theorem": True,
                                 "universal_svp_solver_implemented": False}, indent=2) + "\n")
    print(json.dumps({"trials": len(records), "counterexample_found": bool(counterexample),
                      "results": str(target)}), flush=True)


if __name__ == "__main__":
    main()
