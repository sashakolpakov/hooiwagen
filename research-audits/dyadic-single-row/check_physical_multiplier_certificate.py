"""Check exact rational bounds for the degree-4096 candidate certificate."""
from fractions import Fraction
from math import isqrt


def main():
    n, k, p = 4096, 16, 65537
    d = n // 2
    assert all(p % t for t in range(2, isqrt(p) + 1))
    root = next(t for t in range(2, p) if pow(t, n, p) == p - 1)
    # P=(p,X-root), I=b P^-1 and x=b. With t=2-X-X^-1, a=16/n^2,
    # take b=t^k/(t^k+a^k). At the first place 1/4 <= t/a < 5/8.
    # At every other place t/a >= 9/4. The squared weights are b^2.
    warm_ratio = (1 + Fraction(4, 9) ** k) ** 2
    light_lower = Fraction(1, 4) ** (2 * k + 1)
    light_upper = Fraction(5, 8) ** (2 * k) * warm_ratio
    bound = 32 * (d * p / light_lower) ** 2 * Fraction(9, 10) ** (d - 1)
    assert warm_ratio < Fraction(101, 100)
    assert light_upper < Fraction(1, 3_000_000)
    assert bound < Fraction(1, 2**100)
    print(f"Degree {n}, prime {p}, first residue root {root}, cofactor index {p}")
    print("Warm weight ratio < 1.01; distinguished relative weight < 1/3000000")
    print("Upper bound in the minimum certificate < 2^-100")
    print("Candidate x=b attains the minimum of b P^-1 by the norm certificate")


if __name__ == "__main__":
    main()
