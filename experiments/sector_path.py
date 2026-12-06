"""Numerical diagnostic for an explicit sector-preserving Hamiltonian path.

The initial state is uniform over canonical scalar orbits in a nontrivial
character sector. The endpoint tests an energy threshold, with a bounded random
bit-score to isolate an orbit. A sparse translation Laplacian supplies mixing.
These small numerical gaps do not prove a worst-case asymptotic gap bound.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from collections import defaultdict
from itertools import product
from pathlib import Path
import json
import random

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, eigsh

from ramified_filtration import (
    shift, gram_from_operator, integer_ball, energy)


def make_case(n):
    # I+B^T B, B=1+2*X^(n/4)+X^(n/2). Every coordinate unit has
    # energy 7, while the true minimum is 5. The benchmark must move
    # beyond a coordinate-unit orbit to return a shortest vector.
    polynomial = [0] * n
    polynomial[0], polynomial[n // 4], polynomial[n // 2] = 1, 2, 1
    columns = [tuple(polynomial)]
    for _ in range(n - 1):
        columns.append(shift(columns[-1], n))
    operator = tuple(tuple(columns[j][i] for j in range(n)) for i in range(n))
    gram = gram_from_operator(operator)
    upper = min(gram[i][i] for i in range(n))
    shortest, minima, enumeration_size = upper, [], 0
    for x in integer_ball(n, upper):
        if not any(x):
            continue
        enumeration_size += 1
        e = energy(gram, x)
        if e < shortest:
            shortest, minima = e, [x]
        elif e == shortest:
            minima.append(x)
    assert shortest == 5 < upper == 7
    assert minima and all(max(map(abs, x)) <= 1 for x in minima)
    return gram, upper, shortest, minima, enumeration_size


def check_case(n, seed):
    gram, upper, shortest, true_minima, enumeration_size = make_case(n)
    m = 2 * n
    points = tuple(product((-1, 0, 1), repeat=n))
    zero = (0,) * n
    point_data, representatives = {}, []
    for x in points:
        if x == zero or x in point_data:
            continue
        orbit = []
        y = x
        for _ in range(m):
            orbit.append(y)
            y = shift(y, n)
        assert y == x and len(set(orbit)) == m
        representative = min(orbit)
        assert representative == x  # points are traversed lexicographically
        a = len(representatives)
        representatives.append(x)
        for h, y in enumerate(orbit):
            point_data[y] = (a, h)
            assert energy(gram, y) == energy(gram, x)
    size = len(representatives)
    assert size * m == len(points) - 1

    # P_chi Delta P_chi, chi=1, computed from actual coordinate edges of the box.
    entries = defaultdict(complex)
    for x, (a, h) in point_data.items():
        degree = 0
        for i in range(n):
            for step in (-1, 1):
                y = list(x)
                y[i] += step
                if abs(y[i]) > 1:
                    continue
                degree += 1
                y = tuple(y)
                if y != zero:
                    b, k = point_data[y]
                    entries[b, a] -= np.exp(2j * np.pi * (k - h) / m) / m
        entries[a, a] += degree / m
    rows, cols, values = zip(*((a, b, z / (4 * n)) for (a, b), z in entries.items()))
    mixer = coo_matrix((values, (rows, cols)), shape=(size, size)).tocsr()
    residual = mixer - mixer.conj().T
    assert max(abs(residual.data), default=0) < 1e-12
    if size <= 20:
        extremal = np.linalg.eigvalsh(mixer.toarray())[[0, -1]]
    else:
        extremal = [eigsh(mixer, k=1, which=which, return_eigenvectors=False)[0]
                    for which in ("SA", "LA")]
    assert extremal[0] >= -1e-10 and extremal[1] <= 1 + 1e-10

    # The benchmark obtains this threshold by complete enumeration; an actual
    # algorithm would query thresholds by binary search, without such an oracle.
    bit_count = 2 * n
    rng = random.Random(seed + 91)
    weights = [rng.randint(1, 2 * bit_count) for _ in range(bit_count)]
    def score(x):
        return sum(weights[2 * i + bit] for i, z in enumerate(x)
                   for bit in (0, 1) if ((z + 1) >> bit) & 1)
    denominator = 2 * bit_count ** 2 + 1
    potentials = np.array([2 * (energy(gram, x) > shortest) + score(x) / denominator
                           for x in representatives])
    ground = np.flatnonzero(potentials == min(potentials))
    assert all(energy(gram, representatives[a]) == shortest for a in ground)
    uniform = np.ones(size, dtype=complex) / np.sqrt(size)
    start_vector = np.random.default_rng(seed).normal(size=size).astype(complex)
    start_vector += 1j * np.random.default_rng(seed + 1).normal(size=size)
    paths = []
    for strength in (0, 8):
        evaluations = 0
        def gap(s):
            nonlocal evaluations
            evaluations += 1
            def action(v):
                return ((1 - s) * (v - uniform * np.vdot(uniform, v))
                        + s * potentials * v + strength * s * (1 - s) * (mixer @ v))
            if size <= 20:
                matrix = np.column_stack([action(np.eye(size, dtype=complex)[:, j])
                                          for j in range(size)])
                eig = np.linalg.eigvalsh(matrix)[:2]
            else:
                operator = LinearOperator((size, size), matvec=action, dtype=complex)
                eig = sorted(eigsh(operator, k=2, which="SA", v0=start_vector,
                                    tol=1e-10, maxiter=10000, ncv=min(40, size),
                                    return_eigenvectors=False))
            return float(eig[1] - eig[0])
        grid = np.linspace(0, 1, 17)
        gaps = [gap(s) for s in grid]
        best = int(np.argmin(gaps))
        lo, hi = grid[max(0, best - 1)], grid[min(len(grid) - 1, best + 1)]
        refined = minimize_scalar(gap, bounds=(lo, hi), method="bounded",
                                  options={"xatol": 1e-7, "maxiter": 35})
        chosen_s, chosen_gap = ((float(refined.x), float(refined.fun))
                                if refined.fun < gaps[best]
                                else (float(grid[best]), gaps[best]))
        paths.append({"mixer_strength": strength,
                      "smallest_observed_gap": chosen_gap,
                      "parameter_at_smallest_observation": chosen_s,
                      "spectral_evaluations": evaluations,
                      "rigorous_gap_lower_bound": False})
    return {"degree": n, "ring_rank": 1, "box_bound": 1,
            "integral_gram": gram, "coordinate_upper_bound": upper,
            "operator_polynomial": "1+2*X^(n/4)+X^(n/2)",
            "certified_global_lambda1_squared": shortest,
            "global_minima_count": len(true_minima),
            "all_global_minima_in_chosen_box": True,
            "integer_ball_vectors_checked": enumeration_size,
            "character": 1, "sector_dimension": size,
            "isolated_endpoint_ground_count": len(ground),
            "initial_state_known": True,
            "threshold_from_exhaustive_benchmark_ground_truth": True,
            "mixer_extremal_eigenvalues_approximate": list(map(float, extremal)),
            "paths": paths}


def main():
    cases = [check_case(n, seed) for n, seed in ((4, 20261201), (8, 20261202))]
    result = {"cases": cases, "floating_point_diagnostics_only": True,
              "worst_case_gap_theorem_proved": False,
              "quasipolynomial_svp_algorithm_proved": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"cases": [{"degree": c["degree"], "paths": c["paths"]}
                                 for c in cases], "results": str(target)}))


if __name__ == "__main__":
    main()
