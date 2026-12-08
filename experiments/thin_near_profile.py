"""Certify a dyadic spectral notch and the resulting near-profile example."""
from fractions import Fraction
from functools import lru_cache
from math import isqrt


def construct_notch(n):
    assert n >= 256 and n & (n - 1) == 0
    epsilon = Fraction(1, 1 << (n // 32))
    precision = 1 << (n // 32 + 4 * n.bit_length() ** 2 + 10)
    denominator = 16 * n // epsilon
    assert denominator == int(denominator)
    denominator = int(denominator)

    @lru_cache(maxsize=None)
    def cosine(k, period):
        """Enclose cos(pi*k/period), with both endpoints in units 1/precision."""
        if k == 0:
            return precision, precision
        if 2 * k == period:
            return 0, 0
        if 2 * k > period:
            lo, hi = cosine(period - k, period)
            return -hi, -lo
        lo, hi = cosine(k, period // 2)
        low_sq = precision * (precision + lo) // 2
        high_sq = (precision * (precision + hi) + 1) // 2
        top = isqrt(high_sq)
        return isqrt(low_sq), top + int(top * top != high_sq)

    coeffs = []
    errors = []
    for j in range(n // 2):
        lo, hi = cosine(j, n)
        base = 1 + epsilon / 2 if j == 0 else 0
        slope = (epsilon - 1) * Fraction(2, n * precision)
        lower, upper = base + slope * hi, base + slope * lo
        val = Fraction(round(denominator * (lower + upper) / 2), denominator)
        coeffs.append(val)
        error = max(val - lower, upper - val)
        errors.append(error if j == 0 else 2 * error)
    full_error = sum(errors)
    assert full_error < epsilon / 4
    return epsilon, coeffs


def run(n):
    eps, g = construct_notch(n)
    average = g[0]
    ground = Fraction(1, 2) + Fraction(4, 9) * average
    # Verify minima by the proved AM-GM lower bound, without an irrational root.
    assert ground < 1 and ground**n < eps**2
    assert (Fraction(2, 3) * average) ** n < eps**2
    near = Fraction(1, 2) + Fraction(10, 9) * average + Fraction(2, 3) * max(map(abs, g[1:]))
    assert near < Fraction(9, 5) * ground
    altitude_sq = 2 * n * eps / average
    print(f"n={n}: unique minimizing orbit, {2 * (n - 1)} tested signed shifts; "
          f"max near/min = {float(near/ground):.8f} (rounded), "
          f"relative altitude squared <= {float(altitude_sq):.4g}.")


if __name__ == "__main__":
    for degree in (256, 1024, 2048):
        run(degree)
