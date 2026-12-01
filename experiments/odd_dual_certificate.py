"""Discover and exactly replay odd-dual lower certificates for norm-97.

Use --discover to regenerate weights with an exponential sign-covector
pool and a numerical LP. The default replay imports neither scipy nor
numpy and verifies every inequality over Q. Primal enumeration is not
used in the lower bound. The upper witness uses a separate sparse search.
This is not a uniform quasipolynomial SVP solver.
"""
import argparse
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import ceil, floor, gcd
from pathlib import Path
import json

from binary_ramified import binary_coefficients, unit_table
from dyadic_counterexample import make_gram
from exact_svp import energy, ldl
from scalar_schur import congruence, matrix_vector, shift_matrix
from sunit_probe import multiplication_matrix


DENOMINATOR = 1000
DATA = Path(__file__).with_suffix(".json")


def discover():
    import numpy as np
    from scipy.optimize import linprog

    n = 16
    transform = np.exp(-1j*np.pi*np.outer(2*np.arange(n)+1, np.arange(n))/n)/np.sqrt(n)
    base = np.array([(1,)+t for t in product((-1, 1), repeat=n-1)], dtype=int).T
    unit = np.array(multiplication_matrix((1, 1, 1)+(0,)*(n-3)), dtype=int)
    pools = {False: base, True: np.column_stack((base, unit.T@base))}
    spectra = {key: np.abs(transform@pool)**2 for key, pool in pools.items()}
    output = []
    for j in range(n//2):
        g = congruence(make_gram(), multiplication_matrix(binary_coefficients(n, j)))
        eig = np.diag(transform@np.array(g)@transform.conj().T).real[:n//2]
        enriched = j == 6
        pool, columns = pools[enriched], spectra[enriched][:n//2]
        result = linprog(-np.ones(pool.shape[1]), A_ub=columns,
                         b_ub=eig, bounds=(0, None), method="highs")
        assert result.success
        active = np.flatnonzero(result.x > 1e-8)
        forms = [{"numerator": floor(990*float(result.x[i])),
                  "form": pool[:, i].tolist()} for i in active]
        assert all(term["numerator"] > 0 for term in forms)
        output.append({"layer": j, "denominator": DENOMINATOR,
                       "pool_size": pool.shape[1],
                       "numerical_discovery_bound": -float(result.fun),
                       "terms": forms})
    return output


def orbit_sum(form, action):
    n = len(form)
    dual_action = tuple(zip(*action))
    total = [[0]*n for _ in range(n)]
    v = tuple(form)
    for _ in range(n):
        assert all(z % 2 == 1 for z in v)
        for i in range(n):
            for j in range(n):
                total[i][j] += v[i]*v[j]
        v = matrix_vector(dual_action, v)
    assert v == tuple(-z for z in form)
    return tuple(map(tuple, total))


def content(g):
    return reduce(gcd, (abs(g[i][i] if i == j else 2*g[i][j])
                        for i in range(len(g)) for j in range(i, len(g))))


def affine_energy_progression(g, pi, delta):
    """Largest c such that q(delta+pi*z) == q(delta) modulo c for every z.

    Use z_i^2 = z_i + 2*binom(z_i,2); evaluations at +/-e_i
    and e_i+e_j also show that this value is the largest possible gcd.
    """
    h = congruence(g, pi)
    b = matrix_vector(tuple(zip(*pi)), matrix_vector(g, delta))
    b = tuple(2*z for z in b)
    coefficients = [h[i][i]+b[i] for i in range(len(g))]
    coefficients += [2*h[i][i] for i in range(len(g))]
    coefficients += [2*h[i][j] for i in range(len(g)) for j in range(i+1, len(g))]
    modulus = reduce(gcd, map(abs, coefficients))
    assert modulus > 0
    return energy(g, delta) % modulus, modulus


def verify_layer(record):
    n, layer = 16, record["layer"]
    g = congruence(make_gram(), multiplication_matrix(binary_coefficients(n, layer)))
    action = shift_matrix(n)
    assert congruence(g, action) == g
    denominator = record["denominator"]
    assert isinstance(denominator, int) and denominator > 0
    remainder = [[denominator*n*g[i][j] for j in range(n)] for i in range(n)]
    total_weight = 0
    for term in record["terms"]:
        m, form = term["numerator"], term["form"]
        assert isinstance(m, int) and m >= 0
        assert len(form) == n and all(isinstance(z, int) and z % 2 for z in form)
        total_weight += m
        s = orbit_sum(form, action)
        assert congruence(s, action) == s
        for i in range(n):
            for j in range(n):
                remainder[i][j] -= m*s[i][j]
    _, pivots = ldl(remainder)
    lower = F(total_weight, denominator)
    c = content(g)
    pi = tuple(tuple(int(i == k)-action[i][k] for k in range(n)) for i in range(n))
    residue, affine_modulus = affine_energy_progression(g, pi, (1,)+(0,)*(n-1))
    rounded = residue+affine_modulus*ceil((lower-residue)/affine_modulus)
    return {"layer": layer, "dual_orbits": len(record["terms"]),
            "rational_lower_bound": str(lower), "energy_content": c,
            "affine_energy_residue": residue, "affine_energy_modulus": affine_modulus,
            "integral_lower_bound": rounded,
            "smallest_exact_LDL_pivot": str(min(pivots)),
            "remainder_positive_definite_over_Q": True}


def sparse_upper_bound(g):
    n = len(g)
    best_vector = (1,)+(0,)*(n-1)
    best = energy(g, best_vector)
    count = 1
    for j, k in combinations(range(1, n), 2):
        for a, b in product((-1, 1), repeat=2):
            v = tuple(int(i == 0)+a*int(i == j)+b*int(i == k) for i in range(n))
            value = energy(g, v)
            count += 1
            if value < best:
                best, best_vector = value, v
    return best, best_vector, count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--discover", action="store_true")
    parser.add_argument("--replay-file", type=Path,
                        help="exactly replay another certificate report without modifying it")
    args = parser.parse_args()
    assert not (args.discover and args.replay_file)
    source = args.replay_file or DATA
    certificates = discover() if args.discover else json.loads(source.read_text())["certificates"]
    assert [record["layer"] for record in certificates] == list(range(8))
    # Exact units prove that these are all the original ramified shells.
    unit_table(16)
    checks = [verify_layer(record) for record in certificates]
    for layer in range(8):
        first = congruence(make_gram(), multiplication_matrix(binary_coefficients(16, layer)))
        second = congruence(make_gram(), multiplication_matrix(binary_coefficients(16, layer+8)))
        assert second == tuple(tuple(2*z for z in row) for row in first)
    layer_bounds = [c["integral_lower_bound"] for c in checks]
    layer_bounds += [2*b for b in layer_bounds]
    lower = min(layer_bounds)
    upper, vector, count = sparse_upper_bound(make_gram())
    assert lower == upper
    result = {
        "all_exact_checks_passed": True, "degree": 16, "ring_rank": 1,
        "certificates": certificates, "layer_checks": checks,
        "all_16_layer_lower_bounds": layer_bounds,
        "global_lower_bound_via_ramified_layer_cover": lower,
        "upper_witness": vector, "upper_witness_energy": upper,
        "sparse_upper_search_points": count,
        "lower_bound_uses_primal_enumeration": False,
        "replay_uses_floating_point": False,
        "discovery_uses_exponential_covector_pool": True,
        "certificate_search_uniformly_quasipolynomial": False,
        "certificate_completeness_proved": False,
        "universal_exact_svp_proved": False,
    }
    if not args.replay_file:
        DATA.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"all_exact_checks_passed": True,
                      "certified_global_minimum": lower,
                      "all_16_layer_lower_bounds": layer_bounds,
                      "dual_orbits_in_eight_certificates": sum(c["dual_orbits"] for c in checks),
                      "lower_bound_uses_primal_enumeration": False}))


if __name__ == "__main__":
    main()
