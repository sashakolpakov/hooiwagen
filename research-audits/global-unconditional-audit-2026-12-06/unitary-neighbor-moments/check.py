"""Exact first two centered-neighbor baseline moments, without a p-sized loop.

The large computation uses Euclidean weighted floor sums only. Small exhaustive
controls are independent and deliberately do enumerate their tiny prime fields.
These moments are not the integer-energy theta coefficients.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import json
import time


# S_a(N) = sum_{0 <= t < N} t**a, as coefficient lists in N.
SUM = [
    [F(0), F(1)],
    [F(0), F(-1, 2), F(1, 2)],
    [F(0), F(1, 6), F(-1, 2), F(1, 3)],
    [F(0), F(0), F(1, 4), F(-1, 2), F(1, 4)],
    [F(0), F(-1, 30), F(0), F(1, 3), F(-1, 2), F(1, 5)],
]


def power_sum(a, count):
    return sum(c * count**j for j, c in enumerate(SUM[a]))


def shift_one(coeffs):
    return [sum(coeffs[j] * comb(j, k) for j in range(k, len(coeffs)))
            for k in range(len(coeffs))]


@lru_cache(None)
def floor_moment(count, slope, offset, modulus, a, b):
    """Sum t**a floor((slope*t+offset)/modulus)**b; a+b <= 4."""
    assert count >= 0 and modulus > 0 and a >= 0 and b >= 0 and a + b <= 4
    if count == 0:
        return F(0)
    if b == 0:
        return power_sum(a, count)
    qs, slope0 = divmod(slope, modulus)
    qo, offset0 = divmod(offset, modulus)
    if qs or qo:
        return sum(
            comb(b, k) * comb(b-k, j) * qs**j * qo**(b-k-j)
            * floor_moment(count, slope0, offset0, modulus, a+j, k)
            for k in range(b+1) for j in range(b-k+1)
        )
    if slope == 0:
        return F(0)
    top = (slope*(count-1)+offset)//modulus
    if top == 0:
        return F(0)
    # Swap the sums over 1 <= y <= floor((slope*t+offset)/modulus).
    # The excluded prefix ends at floor((modulus*y-offset-1)/slope).
    inclusive = shift_one(SUM[a])
    answer = power_sum(a, count) * top**b
    for k in range(b):
        for ell, coefficient in enumerate(inclusive):
            if coefficient:
                answer -= comb(b, k) * coefficient * floor_moment(
                    top, modulus, modulus-offset-1, slope, k, ell)
    assert answer.denominator == 1
    return answer


def shifted_floor_moment(p, multiplier, a, b):
    h = (p-1)//2
    return sum(
        comb(a, j)*(-h)**(a-j)
        * floor_moment(p, multiplier, h*(1-multiplier), p, j, b)
        for j in range(a+1)
    )


def residue_correlation(p, multiplier):
    """Sum_{u=-h}^h u^2 center(multiplier*u mod p)^2."""
    k = multiplier % p
    return (k*k*shifted_floor_moment(p, k, 4, 0)
            - 2*k*p*shifted_floor_moment(p, k, 3, 1)
            + p*p*shifted_floor_moment(p, k, 2, 2))


def rational_json(value):
    return {"numerator": value.numerator, "denominator": value.denominator}


def baseline_moments(n, p, root):
    assert pow(root, n, p) == p-1
    floor_moment.cache_clear()
    start = time.perf_counter()
    correlations = [residue_correlation(p, pow(root, j, p)) for j in range(n)]
    mean = F(n*(p+1), 12*p)
    second = F(n*sum(correlations), p**4*(p-1))
    variance = second-mean*mean
    assert variance >= 0
    return {
        "n": n, "p": p, "root": root,
        "mean": rational_json(mean), "second": rational_json(second),
        "variance": rational_json(variance),
        "floor_sum_states": floor_moment.cache_info().currsize,
        "elapsed_seconds": time.perf_counter()-start,
        "iterations_over_prime_field": 0,
    }


def check():
    checks = 0
    for count in range(8):
        for slope in range(8):
            for offset in (-9, -1, 0, 3, 10):
                for modulus in range(1, 8):
                    for a in range(5):
                        for b in range(5-a):
                            literal = sum(t**a*((slope*t+offset)//modulus)**b
                                          for t in range(count))
                            assert floor_moment(count, slope, offset, modulus, a, b) == literal
                            checks += 1
    correlation_checks = 0
    for p in (5, 17, 193):
        h = (p-1)//2
        for k in range(1, p):
            literal = sum(u*u*(((k*u+h) % p)-h)**2 for u in range(-h, h+1))
            assert residue_correlation(p, k) == literal
            correlation_checks += 1
    small = baseline_moments(32, 193, 94)
    baselines = [F(s, 193) for s in (431, 627, 494)]
    mean = sum(baselines)/3
    second = sum(x*x for x in baselines)/3
    assert small["mean"] == rational_json(mean)
    assert small["second"] == rational_json(second)
    large = baseline_moments(128, 4294968833, 3579871529)
    return {"scope": "First two baseline moments only; not theta coefficients or SVP",
            "literal_floor_sum_checks": checks,
            "literal_correlation_checks": correlation_checks,
            "cases": [small, large]}


if __name__ == "__main__":
    result = check()
    target = Path(__file__).with_name("results.json")
    target.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))
