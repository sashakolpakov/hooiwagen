"""Replay one strictly nonminimal seed for the weighted-divisor theorem.

Run: python3 experiments/weighted_divisor_anchor.py
Requires python-flint. Reuse the repository's exact LLL transform checks and
independent native lower-shell certificate from reordered_prime_witness.py.

The declared finite fixture is row 125 of the chart at omega**89. Its energy
is 10. The search below is over all signed binomials, without a supplied
divisor or minimum word. Only charts 1 and 89 are computed; the larger menu
of all odd reorderings is not replayed. Chart 89 itself also has energy-7
rows, so this is a nonminimal-seed certificate, not an LLL improvement.

For a recovered f with g=(1+sign*X**j)f and j odd, the binomial has norm 2.
Writing P=(p,X-omega), T=(g)P^-1 and a=(f)P^-1 gives T=a*(binomial).
For this matched panel, c=8/5 and B=7, the weighted-divisor inequality is
exactly 2*(5*B)**64 < 8**64*abs(Norm(f)). This script checks that integer
inequality, ideal norm identities, ring multiplication and membership.
It does not implement a general divisor-list or binary-form optimizer.
"""

import json
from math import gcd
from time import perf_counter

from flint import fmpz, fmpz_poly
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from reordered_prime_witness import certify_through_six


def rotate(word, exponent):
    """Multiply in Z[X]/(X**n+1), including the negacyclic wrap sign."""
    n = len(word)
    result = [0] * n
    for i, digit in enumerate(word):
        wrap, place = divmod(i + exponent, n)
        result[place] = -digit if wrap % 2 else digit
    return result


def binomial_divide(word, exponent, sign):
    """Exact division by 1+sign*X**exponent, or None if not integral.

    For length L=n/gcd(n,j), (X**j)**L=-1 and L is even. Thus twice the
    inverse binomial is sum_{k<L}(-sign*X**j)**k.
    """
    n = len(word)
    numerator = [0] * n
    term = list(word)
    for _ in range(n // gcd(n, exponent)):
        numerator = [a + b for a, b in zip(numerator, term)]
        term = [-sign * a for a in rotate(term, exponent)]
    if any(a % 2 for a in numerator):
        return None
    quotient = [a // 2 for a in numerator]
    product = [a + sign * b for a, b in zip(quotient, rotate(quotient, exponent))]
    assert product == word
    return quotient


def absolute_norm(word):
    n = len(word)
    modulus = fmpz_poly([1] + [0] * (n - 1) + [1])
    return abs(int(modulus.resultant(fmpz_poly(word))))


def sparse(word):
    return [[i, digit] for i, digit in enumerate(word) if digit]


def main():
    started = perf_counter()
    n, prime, omega, cap = 128, 5233184513, 3567123032, 7
    assert fmpz(prime).is_prime() and pow(omega, n, prime) == prime - 1
    charts = []
    anchor = None
    for exponent in (1, 89):
        rows = reduce_rows(native_basis(n, prime, pow(omega, exponent, prime)), 0.99)
        pulled = []
        for row in rows:
            word = [0] * n
            for j, digit in enumerate(row):
                wrap, place = divmod(exponent * j, n)
                word[place] = -digit if wrap % 2 else digit
            assert energy(word) == energy(row)
            assert any(word) and evaluate(word, omega, prime) == 0
            pulled.append(word)
        charts.append(
            {"exponent": exponent, "minimum_row_energy": min(map(energy, rows))}
        )
        if exponent == 89:
            anchor = pulled[125]
    assert anchor is not None and energy(anchor) == 10 > cap
    anchor_norm = absolute_norm(anchor)
    assert anchor_norm % prime == 0

    attempts = integral = 0
    candidates = []
    for exponent in range(1, n):
        for sign in (-1, 1):
            attempts += 1
            word = binomial_divide(anchor, exponent, sign)
            if word is None:
                continue
            integral += 1
            assert any(word) and evaluate(word, omega, prime) == 0
            binomial_norm = 2 ** gcd(n, exponent)
            assert anchor_norm % binomial_norm == 0
            if energy(word) > cap:
                continue
            norm = absolute_norm(word)
            assert binomial_norm == 2 and anchor_norm == 2 * norm
            assert norm % prime == 0
            # No floating point or approximate logarithms enter the threshold.
            lhs, rhs = 2 * (5 * cap) ** (n // 2), 8 ** (n // 2) * norm
            assert lhs < rhs
            candidates.append((exponent, sign, word, norm))
    assert attempts == 254 and integral == 128 and len(candidates) == 2
    first = candidates[0][2]
    assert all(
        any(word == rotate(first, j) for j in range(2 * n))
        for _, _, word, _ in candidates
    )
    search_seconds = perf_counter() - started

    # This separate exhaustive MITM check runs only after acquisition. It uses
    # p and omega, not any acquired word, and excludes every energy <=6.
    lower = certify_through_six(n, prime, omega)
    assert all(
        energy(word) == lower["excluded_through"] + 1 for _, _, word, _ in candidates
    )
    norm = candidates[0][3]
    print(
        json.dumps(
            {
                "status": "PASS",
                "n": n,
                "prime": prime,
                "root": omega,
                "charts": charts,
                "anchor_row": 125,
                "anchor_energy": energy(anchor),
                "anchor": sparse(anchor),
                "anchor_norm": anchor_norm,
                "signed_binomials_tested": attempts,
                "integral_divisions": integral,
                "qualified_divisors": [
                    {
                        "exponent": j,
                        "sign": sign,
                        "energy": energy(word),
                        "word": sparse(word),
                    }
                    for j, sign, word, _ in candidates
                ],
                "signed_root_orbits": 1,
                "divisor_norm": norm,
                "panel_norm": anchor_norm // prime,
                "matched_cofactor_norm": norm // prime,
                "exact_threshold": "2*35^64 < 8^64*abs(Norm(f))",
                "threshold_verified": True,
                "independent_lower_bound": lower,
                "exact_minimum": 7,
                "search_seconds": round(search_seconds, 3),
                "total_seconds": round(perf_counter() - started, 3),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
