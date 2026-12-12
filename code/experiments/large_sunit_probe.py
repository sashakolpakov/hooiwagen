"""Probe the dyadic-unit hypothesis using general invariant integral metrics.

Floating-point embedding weights propose forms. Exact integer Gram symmetry,
exact LDL positivity, and complete rational enumeration provide the evidence.
PARI/GP is used only for basis and witness proposals. No quantum speed bound is
claimed by this research enumeration.
"""
from functools import reduce
from math import gcd
from pathlib import Path
import json
import random
import subprocess

import numpy as np

from exact_svp import solve, NodeLimit, ldl
from sunit_probe import determinant, multiplication_matrix, canonical


def metric(n, sigma, rng):
    logs = np.array([rng.gauss(0, sigma) for _ in range(n // 2)])
    logs -= logs.mean()
    weights = np.exp(logs)
    scale = 100 * n / weights.min()
    angles = (2 * np.arange(n // 2) + 1) * np.pi / n
    coefficients = [int(round(scale * weights.mean()))]
    coefficients += [int(round(scale * np.mean(weights * np.cos(h * angles))))
                     for h in range(1, n // 2)]
    content = reduce(gcd, map(abs, coefficients))
    coefficients = tuple(x // content for x in coefficients)
    basis = [np.eye(n, dtype=object)]
    for h in range(1, n // 2):
        t = np.array(multiplication_matrix(tuple(int(i == h) for i in range(n))), dtype=object)
        basis.append(t + t.T)
    g = tuple(tuple(int(sum(c * b[i, j] for c, b in zip(coefficients, basis)))
                    for j in range(n)) for i in range(n))
    assert all(g[i][j] == g[j][i] for i in range(n) for j in range(n))
    action = np.array(multiplication_matrix((0, 1) + (0,) * (n - 2)), dtype=object)
    assert np.array_equal(action.T @ np.array(g, dtype=object) @ action, np.array(g, dtype=object))
    ldl(g)
    return g, coefficients


def main():
    rng = random.Random(20261205)
    trials, counterexample = [], None
    for trial in range(48):
        n = 16 if trial < 36 else 32
        sigma = (2, 4, 6)[trial % 3]
        g, coefficients = metric(n, sigma, rng)
        try:
            result = solve(g, node_limit=300000)
        except (NodeLimit, RuntimeError, TimeoutError, subprocess.TimeoutExpired) as exc:
            trials.append({"trial": trial, "degree": n, "sigma": sigma,
                           "status": "inconclusive", "reason": str(exc)})
            print(json.dumps({"trial": trial, "degree": n, "status": "inconclusive",
                              "reason": str(exc)}), flush=True)
            continue
        orbits = sorted({canonical(x) for x in result["minima"]})
        norms = [abs(determinant(multiplication_matrix(x))) for x in orbits]
        assert all(z > 0 for z in norms)
        has_dyadic = any(z & (z - 1) == 0 for z in norms)
        record = {"trial": trial, "degree": n, "ring_rank": 1, "sigma": sigma,
                  "gram_parameters": coefficients, "lambda1_squared": result["minimum"],
                  "minimum_vector_count": len(result["minima"]),
                  "minimal_scalar_orbit_norms": norms,
                  "exact_enumeration_nodes": result["enumeration_nodes"],
                  "status": "complete", "has_dyadic_unit_minimizer": has_dyadic}
        trials.append(record)
        print(json.dumps({"trial": trial, "degree": n, "nodes": result["enumeration_nodes"],
                          "dyadic_minimizer": has_dyadic}), flush=True)
        if not has_dyadic:
            counterexample = {"integral_gram": g, **result,
                              "all_minimizing_scalar_orbits": orbits,
                              "algebraic_norms_of_all_minimizing_orbits": norms,
                              "gram_parameters": coefficients, "degree": n}
            break
    output = {"seed": 20261205, "trials": trials, "counterexample": counterexample,
              "enumeration_uses_exact_rational_pruning": True,
              "universal_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"trials": len(trials), "counterexample_found": counterexample is not None,
                      "results": str(target)}), flush=True)


if __name__ == "__main__":
    main()
