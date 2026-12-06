"""Input-only primitive search through correlation polynomials.

This research algorithm assumes the given free coefficient basis. Its
correlation enumeration uses the primitive decoder promise, and can take
exponential time. The exact relative-norm enumeration is also not a
polynomial-time general norm solver. No shortest vector or its correlation
polynomial is supplied to the search.
"""
from math import isqrt, lcm
from pathlib import Path
import json

from exact_svp import ldl
from scalar_schur import (
    congruence, energy, inverse, matmul, matrix_vector,
    shift_matrix,
)
from sunit_probe import multiplication_matrix


class SearchBudget(Exception):
    pass


def l1_shell(dimension, total, bound):
    if total < 0 or total > dimension * bound:
        return
    if dimension == 0:
        if total == 0:
            yield ()
        return
    for z in range(-min(total, bound), min(total, bound) + 1):
        for tail in l1_shell(dimension - 1, total - abs(z), bound):
            yield (z,) + tail


def integer_sphere(dimension, squared_norm):
    if squared_norm < 0:
        return
    if dimension == 0:
        if squared_norm == 0:
            yield ()
        return
    radius = isqrt(squared_norm)
    for z in range(-radius, radius + 1):
        for tail in integer_sphere(dimension - 1, squared_norm - z * z):
            yield (z,) + tail


def relative_norm(x):
    n = len(x)
    result = [0] * n
    support = [(i, z) for i, z in enumerate(x) if z]
    for i, a in support:
        for j, b in support:
            exponent = i - j
            if exponent < 0:
                result[exponent + n] -= a * b
            else:
                result[exponent] += a * b
    return tuple(result)


def solve_relative_norm_by_sphere(target, counts, norm_budget):
    """Complete finite search, modulo roots of unity, unless budget raises."""
    n, squared_norm = len(target), target[0]
    if squared_norm <= 0:
        return None
    # Every solution can be rotated and signed to have positive coefficient 0.
    for first in range(1, isqrt(squared_norm) + 1):
        for tail in integer_sphere(n - 1, squared_norm - first * first):
            counts["relative_norm_candidates"] += 1
            if counts["relative_norm_candidates"] > norm_budget:
                raise SearchBudget("Relative-norm sphere budget exceeded")
            x = (first,) + tail
            if relative_norm(x) == target:
                return x
    return None


def primitive_search(g, bound, candidate_budget=2000000, norm_budget=1000000):
    n = len(g)
    assert n >= 4 and n & (n - 1) == 0
    assert bound >= 1
    j = shift_matrix(n)
    assert congruence(g, j) == g
    ldl(g)
    lower = bound // 2 + 1
    half = n // 2
    real_basis = [(1,) + (0,) * (n - 1)] + [
        tuple(int(i == a) - int(i == n - a) for i in range(n))
        for a in range(1, half)]
    division = matmul(inverse(g), tuple(zip(*real_basis)))[:half]
    denominator = lcm(*(z.denominator for row in division for z in row))
    rows = tuple(tuple(int(denominator * z) for z in row) for row in division)
    # Use the strongest single congruence first. The other rows are still checked.
    from functools import reduce
    from math import gcd
    order = sorted(range(half),
                   key=lambda i: reduce(gcd, map(abs, rows[i]), denominator))
    first_row = rows[order[0]]
    counts = {"correlation_candidates": 0, "first_congruence_passes": 0,
              "integral_relative_norms": 0, "positive_correlations": 0,
              "relative_norm_candidates": 0}
    # The endpoint n*bound is complete for the promised correlation bounds.
    # Iteration stops earlier on a verified answer; no optimal mass is supplied.
    for mass in range(lower, n * bound + 1):
        for c in range(lower, bound + 1):
            # For primitive x, q(x) == G_00 modulo two in this free basis.
            if c % 2 != g[0][0] % 2 or mass < c or (mass - c) % 2:
                continue
            correlation_bound = c - lower
            total = (mass - c) // 2
            for off in l1_shell(half - 1, total, correlation_bound):
                parameters = (c,) + off
                counts["correlation_candidates"] += 1
                if counts["correlation_candidates"] > candidate_budget:
                    raise SearchBudget("Correlation candidate budget exceeded")
                if sum(a * b for a, b in zip(first_row, parameters)) % denominator:
                    continue
                counts["first_congruence_passes"] += 1
                numerators = tuple(sum(a * b for a, b in zip(row, parameters))
                                   for row in rows)
                if any(z % denominator for z in numerators):
                    continue
                counts["integral_relative_norms"] += 1
                sigma = parameters + (0,) + tuple(-z for z in reversed(off))
                sigma_matrix = multiplication_matrix(sigma)
                try:
                    ldl(sigma_matrix)
                except ValueError:
                    continue
                counts["positive_correlations"] += 1
                quotient_half = tuple(z // denominator for z in numerators)
                target = quotient_half + (0,) + tuple(-z for z in reversed(quotient_half[1:]))
                assert matrix_vector(g, target) == sigma
                if target[0] % 2 == 0:
                    continue  # No primitive integral norm solution is possible.
                vector = solve_relative_norm_by_sphere(target, counts, norm_budget)
                if vector is None:
                    continue
                assert sum(vector) % 2 and energy(g, vector) == c <= bound
                assert congruence(g, multiplication_matrix(vector)) == sigma_matrix
                return vector, {"bound": bound, "correlation_mass_found": mass,
                                "sigma": sigma, "relative_norm": target,
                                "division_denominator": denominator, **counts}
    return None, {"bound": bound, "complete_promised_search_exhausted": True, **counts}


def independent_quartic_checks():
    from arithmetic_descent import quartic_gram, quartic_svp

    records = []
    for c, a, bounds in ((1, 0, (1,)), (2, 0, (1, 2)),
                         (3, 1, (2, 3)), (7, 4, (4, 5)),
                         (11, 7, (4, 5))):
        g = quartic_gram(c, a)
        witness, certificate = quartic_svp(c, a)
        _, kernel_certificate = quartic_svp(2 * c - 2 * a, 2 * a - c)
        minimum = certificate["lambda1_squared"]
        kernel_minimum = kernel_certificate["lambda1_squared"]
        assert sum(witness) % 2
        for bound in bounds:
            assert kernel_minimum > bound
            vector, data = primitive_search(g, bound)
            assert (vector is not None) == (minimum <= bound)
            records.append({"gram_parameters": (c, a), "bound": bound,
                            "independent_minimum": minimum,
                            "independent_kernel_minimum": kernel_minimum,
                            "answer": vector,
                            "correlation_candidates": data["correlation_candidates"],
                            "matches_independent_quartic_solver": True})
    return records


def main():
    # Only the input Gram matrix is imported; no known minimum vector,
    # candidate sigma, relative norm, or optimal l1 threshold is supplied.
    from dyadic_counterexample import make_gram

    g = make_gram()
    vector, data = primitive_search(g, 10)
    assert vector is not None and energy(g, vector) == 10
    result = {"input": "degree-16 invariant Gram matrix and primitive bound 10",
              "short_vector_discovered": vector, **data,
              "independent_quartic_checks": independent_quartic_checks(),
              "all_checks_passed": True,
              "promise_proof_source": "Existing dyadic counterexample certificate",
              "universal_quasipolynomial_bound_proved": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"all_checks_passed": True, "energy": energy(g, vector),
                      "correlation_candidates": data["correlation_candidates"],
                      "relative_norm_candidates": data["relative_norm_candidates"],
                      "correlation_mass_found": data["correlation_mass_found"],
                      "vector": vector, "results": str(target)}))


if __name__ == "__main__":
    main()
