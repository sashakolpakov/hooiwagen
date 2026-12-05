"""Verify a finite block-cube obstruction to enriched Schur trace and norm tests."""

from fractions import Fraction
from math import log2

from flint import fmpz
from overflow_regression_cuts import first_overflow, terminal_targets


def main():
    n = 64
    prime = 105312291668557186697918027683670432318895095400549111254310978049
    root = 100565021806602599317774497773751139014431395937064296644601994449
    assert fmpz(prime).is_prime() and pow(root, n, prime) == prime - 1
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    left = [i for i in range(n // 2) if 4 * abs(weights[i]) >= prime][:12]
    right = [i for i in range(n // 2, n) if 4 * abs(weights[i]) >= prime][:12]
    assert len(left) == len(right) == 12
    sites = left + right
    bound = len(sites)
    assert (4 * bound) ** (n // 2) < prime
    scale, live, edges, generated, width = first_overflow(weights, prime, bound, bound)
    assert scale == 1 and width == bound + 1

    state = (0, 0)
    occupied = set(sites)
    for i, row in enumerate(edges):
        transitions = {(source, digit): (dest, e) for source, dest, digit, e in row}
        if i in occupied:
            positive = transitions[state, 1]
            negative = transitions[state, -1]
            assert positive == (negative[0], -negative[1])
            state = positive[0]
        else:
            state, e = transitions[state, 0]
            assert e == 0
        if i + 1 == n // 2:
            assert state == (12, 0) and state in live[n // 2]
    assert state == (bound, 0)
    assert (state, 0) in set(terminal_targets(edges, prime, scale))

    s = sum(weights[i] ** 2 for i in sites)
    largest = max(weights[i] ** 2 for i in sites)
    assert s > 4 * largest
    covariance_factor = Fraction(s - 4 * largest, 3 * s - 4 * largest)
    assert covariance_factor > Fraction(1, 4)
    count = 1 << bound
    trace_mass = count * covariance_factor * Fraction(bound - 1, bound)
    # The first two monomials give a nonzero integral imaginary area word.
    gap = left[1] - left[0]
    assert 0 < gap < n // 2
    profile_mean = count * covariance_factor / (16 * n)
    assert profile_mean.numerator ** (n // 2) > prime * profile_mean.denominator ** (
        n // 2
    )
    assert trace_mass > 1_000_000
    print(
        f"n={n}, empty grade {bound}, first overflow {scale}, width {width}, generated {generated}"
    )
    print(
        f"{count} actual paired sign paths; covariance factor {float(covariance_factor):.9g}"
    )
    print(f"enriched vector mass ≥ {float(trace_mass):.9g}")
    native_threshold = 2 ** (log2(prime) / (n // 2))
    print(
        f"real-profile norm mean ≥ {float(profile_mean):.9g} versus native threshold {native_threshold:.9g}"
    )


if __name__ == "__main__":
    main()
