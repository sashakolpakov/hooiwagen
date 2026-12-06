"""Rational certificate for the 1.23 dyadic denominator shell cutoff."""

from fractions import Fraction


def quadratic(t):
    return 5 * t**2 - 5 * t + 1


def logarithmic_derivative(t):
    return (24 / t + 8 / (2 * t - 1) + (10 * t - 5) / quadratic(t)
            + 3 / (3 * t - 1) - 15934 / (279 + 2 * t))


def verify():
    # These five sign changes exhaust a numerator of degree at most five.
    # Every bracket also avoids the quadratic's only turning point at 1/2.
    left_numerators = (229302, 304458, 381043, 647674, 816196)
    cap = Fraction(100, 123)**124
    upper_percentages = (98, 47, 90, 96, 98)
    for j, percent in zip(left_numerators, upper_percentages):
        left = Fraction(j, 10**6)
        right = Fraction(j + 1, 10**6)
        assert not left <= Fraction(1, 2) <= right
        assert quadratic(left) * quadratic(right) > 0
        assert (3 * left - 1) * (3 * right - 1) > 0
        assert logarithmic_derivative(left) > 0 > logarithmic_derivative(right)
        numerator_bound = (right**24 * max(abs(2 * left - 1), abs(2 * right - 1))**4
                           * max(abs(quadratic(left)), abs(quadratic(right)))
                           * max(abs(3 * left - 1), abs(3 * right - 1)))
        upper_bound = numerator_bound / ((279 + 2 * left) / 280)**7967
        assert 100 * upper_bound < percent * cap
    cutoff = Fraction(123, 100)
    assert 3 > cutoff**4 and cutoff**8 < 8
    print("5 rational maximum bounds verified; normalized cutoff 123/100")


if __name__ == "__main__":
    verify()
