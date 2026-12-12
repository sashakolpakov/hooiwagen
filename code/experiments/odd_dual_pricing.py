"""Bounded covector generation with exact certificate verification.

This partial search uses complementary towers, O(n^2) random sign starts,
and coordinate descent for LP column generation. It never enumerates the
sign cube. A successful output is an exact lower certificate; failure
means only that this bounded search did not find one. No uniform success
or quasipolynomial exact-SVP theorem is asserted.
"""
from pathlib import Path
import json

from binary_ramified import binary_coefficients, unit_table
from dyadic_counterexample import make_gram
from exact_svp import ldl
from odd_dual_certificate import sparse_upper_bound, verify_layer
from odd_dual_standard import complementary_pair
from scalar_schur import congruence, shift_matrix
from sunit_probe import multiplication_matrix


def canonical_sign(v):
    v = tuple(map(int, v))
    assert v[0] != 0
    return v if v[0] > 0 else tuple(-z for z in v)


def galois(v, exponent):
    n = len(v)
    result = [0]*n
    for i, c in enumerate(v):
        j = i*exponent % (2*n)
        result[j % n] += (-1 if j >= n else 1)*c
    return tuple(result)


def pricing_candidates(g, seed=731):
    import numpy as np
    from scipy.optimize import linprog

    n = len(g)
    assert n >= 4 and n & (n-1) == 0
    assert congruence(g, shift_matrix(n)) == g
    ldl(g)
    transform = np.exp(-1j*np.pi*np.outer(2*np.arange(n)+1, np.arange(n))/n)/np.sqrt(n)
    seed_vectors = sorted({canonical_sign(galois(v, a))
                           for v in complementary_pair(n)+((1,)*n,)
                           for a in range(1, 2*n, 2)})
    rng = np.random.default_rng(seed)
    starts = [np.array(v) for v in seed_vectors]
    starts += [rng.choice((-1, 1), size=n) for _ in range(n*n)]
    maps = [np.eye(n, dtype=int),
            np.array(multiplication_matrix((1, 1, 1)+(0,)*(n-3)), dtype=int).T]
    forms = {canonical_sign(m@v) for m in maps for v in seed_vectors}
    eig = np.diag(transform@np.array(g)@transform.conj().T).real[:n//2]
    generated, flips = 0, 0
    for iteration in range(2*n):
        pool = np.array(sorted(forms), dtype=int).T
        columns = np.abs(transform@pool)**2
        lp = linprog(-np.ones(pool.shape[1]), A_ub=columns[:n//2],
                     b_ub=eig, bounds=(0, None), method="highs")
        assert lp.success
        active = np.flatnonzero(lp.x > 1e-8)
        terms = [{"numerator": int(np.floor(990*lp.x[i])),
                  "form": pool[:, i].tolist()} for i in active
                 if np.floor(990*lp.x[i]) > 0]
        candidate = {"denominator": 1000, "pool_size": pool.shape[1],
                     "numerical_discovery_bound": float(-lp.fun),
                     "terms": terms}
        # Verification below uses the original benchmark layer; the caller
        # supplies its index through an equivalent full exact check.
        yield candidate, {"LP_rounds": iteration+1,
                          "coordinate_flips": flips,
                          "local_pricing_runs": generated,
                          "random_sign_starts": n*n,
                          "random_seed": seed}

        y = -lp.ineqlin.marginals
        pricing = (transform[:n//2].conj().T@
                   (y[:, None]*transform[:n//2])).real
        before = len(forms)
        for m in maps:
            h = m.T@pricing@m
            for initial in starts:
                s = initial.copy()
                gradient = h@s
                for _ in range(8*n):
                    change = -4*s*gradient+4*np.diag(h)
                    k = np.argmin(change)
                    if change[k] > -1e-9:
                        break
                    old = s[k]
                    s[k] = -old
                    gradient -= 2*old*h[:, k]
                    flips += 1
                generated += 1
                if s@h@s < 1-1e-7:
                    forms.add(canonical_sign(m@s))
        if len(forms) == before:
            return


def main():
    g = make_gram()
    n = len(g)
    upper, vector, upper_points = sparse_upper_bound(g)
    certificates, checks, statistics = [], [], []
    unit_table(n)
    for layer in range(n//2):
        normalized = congruence(g, multiplication_matrix(binary_coefficients(n, layer)))
        success = False
        for candidate, stats in pricing_candidates(normalized):
            candidate["layer"] = layer
            try:
                check = verify_layer(candidate)
            except (AssertionError, ValueError):
                continue  # Numerical candidates have no authority over the proof.
            if check["integral_lower_bound"] >= upper:
                certificates.append(candidate)
                checks.append(check)
                statistics.append({"layer": layer, **stats})
                success = True
                break
        assert success, f"Bounded certificate search did not close layer {layer}"
    for layer in range(n//2):
        first = congruence(g, multiplication_matrix(binary_coefficients(n, layer)))
        second = congruence(g, multiplication_matrix(binary_coefficients(n, layer+n//2)))
        assert second == tuple(tuple(2*z for z in row) for row in first)
    lower = min(check["integral_lower_bound"] for check in checks)
    assert lower == upper
    output = {
        "all_exact_checks_passed": True, "degree": n, "ring_rank": 1,
        "certified_global_minimum": lower, "upper_witness": vector,
        "sparse_upper_search_points": upper_points,
        "certificates": certificates, "layer_checks": checks,
        "discovery_statistics": statistics,
        "largest_covector_pool": max(c["pool_size"] for c in certificates),
        "lower_bound_uses_primal_enumeration": False,
        "discovery_enumerates_sign_cube": False,
        "discovery_uses_floating_point": True,
        "certificate_verification_uses_floating_point": False,
        "nonfree_input_implementation": False,
        "uniform_success_bound_proved": False,
        "universal_exact_svp_proved": False,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"all_exact_checks_passed": True,
                      "certified_global_minimum": lower,
                      "largest_covector_pool": output["largest_covector_pool"],
                      "LP_rounds_by_layer": [s["LP_rounds"] for s in statistics],
                      "discovery_enumerates_sign_cube": False}))


if __name__ == "__main__":
    main()
