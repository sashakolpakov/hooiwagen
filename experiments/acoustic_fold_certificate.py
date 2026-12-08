"""Exact determinant tests for the degree-four relative-norm algorithm."""
from fractions import Fraction

from acoustic_first_shell import rail_diagonal


def scaled_chebyshev(n, diagonal, coupling):
    """Return B^(n/2) 2 T_(n/2)(A/(2B)) using only integers."""
    degree, value, power = 1, diagonal, coupling
    while 2 * degree <= n // 2:
        power *= power
        value = value * value - 2 * power
        degree *= 2
    return value


def bracket(numerator, denominator, power):
    """Enclose (numerator/denominator)^(1/power) to one thousandth."""
    def fits(j):
        return numerator * 1000**power <= denominator * j**power

    lo, hi = 0, 1000
    while not fits(hi):
        hi *= 2
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if fits(mid):
            hi = mid
        else:
            lo = mid
    return Fraction(lo, 1000), Fraction(hi, 1000)


def ratios(n, exponent_denominator):
    coupling = 1 << (n // exponent_denominator)
    diagonal = rail_diagonal(n, coupling)
    assert diagonal < 2 * coupling
    determinant = scaled_chebyshev(n, diagonal, coupling) ** 2
    down_degree = n // 4
    # The two squared cutoff ratios are (1/2)/g_H^4 and 2B/g_G.
    folded = bracket(4 * coupling**n, 2**down_degree * determinant, down_degree)
    original = bracket((2 * coupling)**n, determinant, n)
    return folded, original


def describe(interval):
    return f"({float(interval[0]):.3f}, {float(interval[1]):.3f}]"


if __name__ == "__main__":
    for n in (256, 512, 1024):
        for exponent_denominator in (5, 1):
            folded, original = ratios(n, exponent_denominator)
            assert original[0] > Fraction(1735, 1000)
            if exponent_denominator == 5:
                assert folded[1] < Fraction(17, 10)
            else:
                assert folded[0] > 2
            print(f"n={n} B=2^{n//exponent_denominator}  folded {describe(folded)}  original {describe(original)}")
