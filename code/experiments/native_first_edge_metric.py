"""Exact metric-menu rescue of the degree-128 first-edge example.

Run: python3 experiments/native_first_edge_metric.py
Requires python-flint and the neighboring repository helpers.

The menu depends only on the degree: |1 +/- X^j|^2, its reciprocal, and
1+|1 +/- X^j|^2 for odd j. Its generation does not use a minimum. We audit
the supplied principal guide fR, not every original ideal or every seed.
The original-root LLL basis already contains f, so this is a metric/path
certificate, not an improvement in native witness acquisition.

The successful weight is beta=1+|1-X^9|^2. Every conductor ratio on fR is
strictly below 8/5, using exact rational resultants. Original energies are
retained for final pricing: the Gaussian leaf has original Gram 5I, whereas
its guide Gram is 13I. The independent shell check runs after acquisition.
"""

import json
from fractions import Fraction
from time import perf_counter

from flint import fmpq_poly
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_first_edge_certificate import coefficients, verify


def conjugate(polynomial, n):
    return fmpq_poly([polynomial[0]] + [-polynomial[n - j] for j in range(1, n)])


def metric_menu(n):
    """A blanket menu, ordered without reference to any candidate word."""
    x = fmpq_poly([0, 1])
    modulus = x**n + 1
    for mode in ("one_plus", "base", "inverse"):
        for exponent in range(1, n, 2):
            for sign in (1, -1):
                binomial = 1 + sign * x**exponent
                beta = binomial * conjugate(binomial, n) % modulus
                if mode == "one_plus":
                    beta += 1
                elif mode == "inverse":
                    divisor, beta, _ = beta.xgcd(modulus)
                    assert divisor == 1
                    beta %= modulus
                yield mode, exponent, sign, beta


def profile_determinants(profile, n):
    """Gram determinants of the guide restricted to f O_m, down to Q(i).

    In power-of-two coefficient normalization, normalized relative trace
    keeps exactly coefficients whose indices are multiples of n/m.
    """
    x = fmpq_poly([0, 1])
    determinants = {}
    m = n
    while m >= 2:
        relative_trace = fmpq_poly([profile[j * (n // m)] for j in range(m)])
        value = (x**m + 1).resultant(relative_trace)
        value = Fraction(int(value.p), int(value.q))
        assert value > 0
        determinants[m] = value
        m //= 2
    return determinants


def qualifies(determinants, numerator=8, denominator=5):
    # g_child/g_parent < c iff det(child)^2 < c^m det(parent).
    return all(
        determinants[m // 2] ** 2 * denominator**m < determinants[m] * numerator**m
        for m in determinants
        if m > 2
    )


def main():
    started = perf_counter()
    n, prime, root = 128, 6394600193, 2277866849
    support = ((0, 1), (1, 1), (10, 1), (14, 1), (106, 1))
    charts, pulled_bases = [], {}
    for exponent in (1, 3):
        rows = reduce_rows(native_basis(n, prime, pow(root, exponent, prime)), 0.99)
        pulled = []
        for row in rows:
            word = [0] * n
            for j, digit in enumerate(row):
                wrap, place = divmod(exponent * j, n)
                word[place] = -digit if wrap % 2 else digit
            assert energy(word) == energy(row) and evaluate(word, root, prime) == 0
            pulled.append(word)
        pulled_bases[exponent] = pulled
        charts.append(
            {"exponent": exponent, "minimum_row_energy": min(map(energy, rows))}
        )

    # The displayed word is matched only after the two input-only LLL runs.
    word = pulled_bases[1][85]
    assert tuple(word) == coefficients(n, support) and energy(word) == 5
    f = fmpq_poly(word)
    x = fmpq_poly([0, 1])
    modulus = x**n + 1
    original_profile = f * conjugate(f, n) % modulus
    raw = profile_determinants(original_profile, n)

    for tests, (mode, exponent, sign, beta) in enumerate(metric_menu(n), 1):
        guided_profile = beta * original_profile % modulus
        determinants = profile_determinants(guided_profile, n)
        if qualifies(determinants):
            break
    else:
        raise AssertionError("the complete metric menu had no qualifying guide")
    assert (tests, mode, exponent, sign) == (10, "one_plus", 9, -1)
    assert beta == 3 - x**9 + x**119
    assert qualifies(determinants, 8, 5)

    # f has Gaussian constant coefficient 1. Thus cf integral implies c in
    # Z[i], and P intersect f Q(i)=f Z[i]. The cross term vanishes exactly.
    assert f[0] == 1 and f[n // 2] == 0
    assert original_profile[0] == 5 and original_profile[n // 2] == 0
    assert guided_profile[0] == 13 and guided_profile[n // 2] == 0
    original_gram, guided_gram = [[5, 0], [0, 5]], [[13, 0], [0, 13]]

    # Check whether either tested basis offers a strictly nonminimal integral
    # multiple of f. This finite negative check makes no broader source claim.
    divisor, inverse_f, _ = f.xgcd(modulus)
    assert divisor == 1
    nonminimal_multiples = []
    for chart, rows in pulled_bases.items():
        for index, row in enumerate(rows):
            if energy(row) <= 5:
                continue
            quotient = fmpq_poly(row) * inverse_f % modulus
            if all(coefficient.q == 1 for coefficient in quotient):
                nonminimal_multiples.append([chart, index])
    assert not nonminimal_multiples

    verify(
        n,
        prime,
        root,
        support,
        378237111323794174433537,
        373481947529429498680049902698141931009,
    )
    ratios = {
        f"{m}->{m // 2}": float(determinants[m // 2] ** 2 / determinants[m]) ** (1 / m)
        for m in determinants
        if m > 2
    }
    print(
        json.dumps(
            {
                "status": "PASS",
                "charts": charts,
                "exact_f_row": [1, 85],
                "metrics_tested": tests,
                "metric": "1+|1-zeta^9|^2",
                "distortion": "q <= q_beta <= 5q",
                "guide_audited": "fR",
                "strict_bound": "8/5 at every edge",
                "raw_first_ratio_display": float(raw[64] ** 2 / raw[128]) ** (1 / 128),
                "guided_ratio_displays": ratios,
                "exact_guided_determinants": {
                    m: str(v) for m, v in determinants.items()
                },
                "original_gaussian_gram": original_gram,
                "guided_gaussian_gram": guided_gram,
                "original_leaf_minimum": 5,
                "nonminimal_integral_f_multiples_in_tested_bases": nonminimal_multiples,
                "seconds": round(perf_counter() - started, 3),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
